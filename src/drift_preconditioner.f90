!======================================================================
! Solver v27 (21 October 2026). Drift-aware separable preconditioner for
! the coupled general-operator stage systems of the Radau route,
!
!     (I - theta C (x) L) x = b,        C real 3x3, theta >= 0,
!
! with L the general operator of gen_op_apply (centred diffusion, upwind
! drift, reaction).  L is replaced by the separable mean-coefficient operator
! Lbar = Lx (+) Ly, where Lx and Ly are the 1D tridiagonal operators of
! gen_op_apply built from the coefficient means (reaction in Lx; the cross
! term is ignored).  For a field stored as Y(i,j), Lbar Y = Lx Y + Y Ly^T.
!
! Ly = U T U^T is a real Schur form (U orthogonal, T upper triangular).  Ly
! has positive off-diagonal product and diagonal -(sub+sup), so its
! eigenvalues are real and negative; at large Peclet numbers it is far from
! normal and its eigenvectors are useless, which is why the unitary Schur
! factor is used.  The form is computed once per operator by implicit single-
! shift QR iteration and cached in the caller's workspace.  With W = Y U and
! Zhat = Z U the system splits into Ny block-tridiagonal systems in x, solved
! for j = Ny, ..., 1:
!
!   [I - theta C (x) (Lx + T(j,j) I)] W_j
!                         = Zhat_j + theta (C (x) I) sum_{k>j} T(j,k) W_k,
!
! by 3x3-block Thomas elimination (every block is a polynomial in C).  For
! the couplings of the Radau route the eigenvalues of theta*C lie in the
! closed right half plane, and with T(j,j) < 0 the scalar systems behind the
! blocks are strictly diagonally dominant, so no pivoting across blocks is
! needed.  Exact to rounding for constant coefficients without cross term;
! otherwise an approximation that the Krylov solver corrects.  No LAPACK.
! Cost O(Nx Ny^2) per application and O(Ny^3) per setup.
!
! Development study: benchmark_v6_campaign/p2_stage_solver (variant V3, a
! two-sided complex-Schur version built on LAPACK).
!======================================================================
module drift_preconditioner
    use precision_mod, only: dp
    use general_operator, only: GeneralOperator2D
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private

    integer, parameter, public :: DRIFT_SUCCESS = 0
    integer, parameter, public :: DRIFT_SETUP_FAILURE = 1
    integer, parameter, public :: DRIFT_SOLVE_FAILURE = 2

    ! Accepted backward error and loss of orthogonality of the Schur form,
    ! relative to ||Ly||_max and 1.
    real(dp), parameter :: SCHUR_TOL = 1.0e-10_dp

    ! Cache for one operator.  Components are private; one object must not be
    ! shared by simultaneous calls.
    type, public :: DriftSeparablePreconditioner
        private
        logical :: ready = .false.
        logical :: failed = .false.
        integer :: nx = 0, ny = 0
        real(dp) :: key(7) = 0.0_dp            ! dx, dy and the means of a, c, d, e, g
        real(dp) :: xsub = 0.0_dp, xdia = 0.0_dp, xsup = 0.0_dp
        real(dp), allocatable :: u(:,:), ut(:,:), tt(:,:), tdiag(:)
        real(dp), allocatable :: z(:,:), w(:,:), s(:), y(:,:), dinv(:,:,:)
    end type DriftSeparablePreconditioner

    ! Process-wide counters, for drivers.
    integer(int64), save :: count_setups = 0, count_setup_failures = 0
    integer(int64), save :: count_applications = 0, count_failures = 0

    public :: drift_precond_apply, drift_precond_reset, drift_precond_counters
    public :: real_schur_tridiagonal, drift_tridiagonal

contains

    subroutine drift_precond_reset(p)
        type(DriftSeparablePreconditioner), intent(inout) :: p
        p%ready = .false.
        p%failed = .false.
        p%nx = 0
        p%ny = 0
        p%key = 0.0_dp
        if (allocated(p%u)) deallocate(p%u)
        if (allocated(p%ut)) deallocate(p%ut)
        if (allocated(p%tt)) deallocate(p%tt)
        if (allocated(p%tdiag)) deallocate(p%tdiag)
        if (allocated(p%z)) deallocate(p%z)
        if (allocated(p%w)) deallocate(p%w)
        if (allocated(p%s)) deallocate(p%s)
        if (allocated(p%y)) deallocate(p%y)
        if (allocated(p%dinv)) deallocate(p%dinv)
    end subroutine drift_precond_reset

    subroutine drift_precond_counters(setups, setup_failures, applications, failures)
        integer(int64), intent(out) :: setups, setup_failures, applications, failures
        setups = count_setups
        setup_failures = count_setup_failures
        applications = count_applications
        failures = count_failures
    end subroutine drift_precond_counters

    ! The 1D operator of gen_op_apply for constant coefficients: diffusion
    ! coefficient a > 0, drift d (forward difference for d > 0, backward for
    ! d < 0), reaction g, spacing h.
    pure subroutine drift_tridiagonal(h, a, d, g, sub, dia, sup)
        real(dp), intent(in) :: h, a, d, g
        real(dp), intent(out) :: sub, dia, sup
        sub = a/h**2
        dia = -2.0_dp*a/h**2+g
        sup = a/h**2
        if (d > 0.0_dp) then
            dia = dia-d/h
            sup = sup+d/h
        else if (d < 0.0_dp) then
            dia = dia+d/h
            sub = sub-d/h
        end if
    end subroutine drift_tridiagonal

    ! Real Schur form A = U T U^T of the n x n tridiagonal Toeplitz matrix
    ! with constant sub-, main and super-diagonal, assuming real eigenvalues.
    ! Implicit single-shift QR on the full matrix with Wilkinson shifts and an
    ! exceptional shift every tenth iteration on a block.  info = 0 on
    ! convergence; T is exactly upper triangular on return.
    subroutine real_schur_tridiagonal(n, sub, dia, sup, u, t, info)
        integer, intent(in) :: n
        real(dp), intent(in) :: sub, dia, sup
        real(dp), intent(out) :: u(n,n), t(n,n)
        integer, intent(out) :: info
        real(dp), parameter :: eps = epsilon(1.0_dp)
        integer :: i, j, k, lo, hi, its, total
        real(dp) :: mu, x, z, c, s, r, a, b, cc, d, p, disc, denom

        info = 1
        t = 0.0_dp
        u = 0.0_dp
        do i = 1, n
            u(i,i) = 1.0_dp
            t(i,i) = dia
            if (i > 1) t(i,i-1) = sub
            if (i < n) t(i,i+1) = sup
        end do
        hi = n
        its = 0
        total = 0
        do while (hi > 1)
            lo = hi
            do while (lo > 1)
                if (abs(t(lo,lo-1)) <= eps*(abs(t(lo-1,lo-1))+abs(t(lo,lo)))) exit
                lo = lo-1
            end do
            if (lo > 1) t(lo,lo-1) = 0.0_dp
            if (lo == hi) then
                hi = hi-1
                its = 0
                cycle
            end if
            its = its+1
            total = total+1
            if (total > 30*n) return
            a = t(hi-1,hi-1)
            b = t(hi-1,hi)
            cc = t(hi,hi-1)
            d = t(hi,hi)
            if (mod(its,10) == 0) then
                mu = d+abs(cc)
            else
                p = 0.5_dp*(a-d)
                disc = p*p+b*cc
                mu = d
                if (disc >= 0.0_dp) then
                    denom = p+sign(sqrt(disc),p)
                    if (denom /= 0.0_dp) mu = d-b*cc/denom
                end if
            end if
            x = t(lo,lo)-mu
            z = t(lo+1,lo)
            do k = lo, hi-1
                r = hypot(x,z)
                if (r > 0.0_dp) then
                    c = x/r
                    s = z/r
                else
                    c = 1.0_dp
                    s = 0.0_dp
                end if
                do j = max(lo,k-1), n
                    a = t(k,j)
                    b = t(k+1,j)
                    t(k,j) = c*a+s*b
                    t(k+1,j) = -s*a+c*b
                end do
                if (k > lo) t(k+1,k-1) = 0.0_dp
                do i = 1, min(k+2,hi)
                    a = t(i,k)
                    b = t(i,k+1)
                    t(i,k) = c*a+s*b
                    t(i,k+1) = -s*a+c*b
                end do
                do i = 1, n
                    a = u(i,k)
                    b = u(i,k+1)
                    u(i,k) = c*a+s*b
                    u(i,k+1) = -s*a+c*b
                end do
                if (k < hi-1) then
                    x = t(k+1,k)
                    z = t(k+2,k)
                end if
            end do
        end do
        do j = 1, n-1
            t(j+1:n,j) = 0.0_dp
        end do
        if (.not. all(ieee_is_finite(t)) .or. .not. all(ieee_is_finite(u))) return
        info = 0
    end subroutine real_schur_tridiagonal

    subroutine operator_key(op, key, ok)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(out) :: key(7)
        logical, intent(out) :: ok
        real(dp) :: count
        count = real(op%Nx,dp)*real(op%Ny,dp)
        key(1) = op%dx
        key(2) = op%dy
        key(3) = sum(op%a_coef)/count
        key(4) = sum(op%c_coef)/count
        key(5) = sum(op%d_coef)/count
        key(6) = sum(op%e_coef)/count
        key(7) = sum(op%g_coef)/count
        ok = all(ieee_is_finite(key)) .and. key(1) > 0.0_dp .and. key(2) > 0.0_dp .and. &
            key(3) > 0.0_dp .and. key(4) > 0.0_dp
    end subroutine operator_key

    subroutine setup(p, nx, ny, key)
        type(DriftSeparablePreconditioner), intent(inout) :: p
        integer, intent(in) :: nx, ny
        real(dp), intent(in) :: key(7)
        real(dp), allocatable :: t(:,:), check(:,:)
        real(dp) :: ysub, ydia, ysup, scale
        integer :: info, i, alloc_status

        call drift_precond_reset(p)
        count_setups = count_setups+1
        p%nx = nx
        p%ny = ny
        p%key = key
        p%ready = .true.
        p%failed = .true.
        call drift_tridiagonal(key(1),key(3),key(5),key(7),p%xsub,p%xdia,p%xsup)
        call drift_tridiagonal(key(2),key(4),key(6),0.0_dp,ysub,ydia,ysup)
        allocate(p%u(ny,ny),p%ut(ny,ny),p%tt(ny,ny),p%tdiag(ny),t(ny,ny),check(ny,ny), &
                 p%z(3*nx,ny),p%w(3*nx,ny),p%s(3*nx),p%y(3,nx),p%dinv(3,3,nx), &
                 stat=alloc_status)
        if (alloc_status /= 0) then
            count_setup_failures = count_setup_failures+1
            return
        end if
        if (ny == 1) then
            p%u = 1.0_dp
            t = ydia
            info = 0
        else
            call real_schur_tridiagonal(ny,ysub,ydia,ysup,p%u,t,info)
        end if
        if (info /= 0) then
            count_setup_failures = count_setup_failures+1
            return
        end if
        ! Accept the form only if it reproduces Ly and U is orthogonal, and if
        ! every eigenvalue is negative (the stability argument above).
        scale = max(abs(ysub),abs(ydia),abs(ysup))
        check = matmul(p%u,matmul(t,transpose(p%u)))
        do i = 1, ny
            check(i,i) = check(i,i)-ydia
            if (i > 1) check(i,i-1) = check(i,i-1)-ysub
            if (i < ny) check(i,i+1) = check(i,i+1)-ysup
        end do
        if (maxval(abs(check)) > SCHUR_TOL*scale) then
            count_setup_failures = count_setup_failures+1
            return
        end if
        check = matmul(transpose(p%u),p%u)
        do i = 1, ny
            check(i,i) = check(i,i)-1.0_dp
        end do
        if (maxval(abs(check)) > SCHUR_TOL) then
            count_setup_failures = count_setup_failures+1
            return
        end if
        do i = 1, ny
            p%tdiag(i) = t(i,i)
        end do
        if (.not. all(p%tdiag < 0.0_dp)) then
            count_setup_failures = count_setup_failures+1
            return
        end if
        p%ut = transpose(p%u)
        p%tt = transpose(t)
        p%failed = .false.
    end subroutine setup

    ! Inverse of a 3x3 matrix by cofactors; ok = .false. if singular or
    ! not finite.
    pure subroutine inverse3(m, inv, ok)
        real(dp), intent(in) :: m(3,3)
        real(dp), intent(out) :: inv(3,3)
        logical, intent(out) :: ok
        real(dp) :: det
        inv(1,1) = m(2,2)*m(3,3)-m(2,3)*m(3,2)
        inv(1,2) = m(1,3)*m(3,2)-m(1,2)*m(3,3)
        inv(1,3) = m(1,2)*m(2,3)-m(1,3)*m(2,2)
        inv(2,1) = m(2,3)*m(3,1)-m(2,1)*m(3,3)
        inv(2,2) = m(1,1)*m(3,3)-m(1,3)*m(3,1)
        inv(2,3) = m(1,3)*m(2,1)-m(1,1)*m(2,3)
        inv(3,1) = m(2,1)*m(3,2)-m(2,2)*m(3,1)
        inv(3,2) = m(1,2)*m(3,1)-m(1,1)*m(3,2)
        inv(3,3) = m(1,1)*m(2,2)-m(1,2)*m(2,1)
        det = m(1,1)*inv(1,1)+m(1,2)*inv(2,1)+m(1,3)*inv(3,1)
        ok = ieee_is_finite(det) .and. det /= 0.0_dp
        if (.not. ok) return
        inv = inv/det
        ok = all(ieee_is_finite(inv))
    end subroutine inverse3

    ! sol = Pbar^{-1} rhs with Pbar = I - theta C (x) Lbar.  Fields are
    ! (3, Nx, Ny), component index first.  status: DRIFT_SUCCESS, or
    ! DRIFT_SETUP_FAILURE / DRIFT_SOLVE_FAILURE (sol undefined; the caller
    ! falls back to another preconditioner).
    subroutine drift_precond_apply(p, op, theta, coupling, rhs, sol, status)
        type(DriftSeparablePreconditioner), intent(inout) :: p
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: rhs(3,op%Nx,op%Ny)
        real(dp), intent(out) :: sol(3,op%Nx,op%Ny)
        integer, intent(out) :: status
        real(dp) :: key(7), a(3,3), bm(3,3), bp(3,3), mlt(3,3), d(3,3)
        integer :: nx, ny, i, j, k
        logical :: ok

        status = DRIFT_SOLVE_FAILURE
        count_applications = count_applications+1
        nx = op%Nx
        ny = op%Ny
        call operator_key(op,key,ok)
        if (.not. ok .or. .not. ieee_is_finite(theta) .or. theta < 0.0_dp .or. &
            .not. all(ieee_is_finite(coupling))) then
            count_failures = count_failures+1
            return
        end if
        if (.not. p%ready .or. p%nx /= nx .or. p%ny /= ny .or. any(p%key /= key)) &
            call setup(p,nx,ny,key)
        if (p%failed) then
            status = DRIFT_SETUP_FAILURE
            count_failures = count_failures+1
            return
        end if
        if (theta == 0.0_dp) then
            sol = rhs
            status = DRIFT_SUCCESS
            return
        end if

        p%z = reshape(rhs,[3*nx,ny])
        p%w = matmul(p%z,p%u)
        bm = -theta*p%xsub*coupling
        bp = -theta*p%xsup*coupling
        do j = ny, 1, -1
            if (j < ny) then
                p%s = matmul(p%w(:,j+1:ny),p%tt(j+1:ny,j))
                do i = 1, nx
                    k = 3*(i-1)
                    p%w(k+1:k+3,j) = p%w(k+1:k+3,j)+theta*matmul(coupling,p%s(k+1:k+3))
                end do
            end if
            ! Block Thomas elimination along x for column j.
            a = -theta*(p%xdia+p%tdiag(j))*coupling
            a(1,1) = a(1,1)+1.0_dp
            a(2,2) = a(2,2)+1.0_dp
            a(3,3) = a(3,3)+1.0_dp
            call inverse3(a,p%dinv(:,:,1),ok)
            if (.not. ok) then
                count_failures = count_failures+1
                return
            end if
            p%y(:,1) = p%w(1:3,j)
            do i = 2, nx
                k = 3*(i-1)
                mlt = matmul(bm,p%dinv(:,:,i-1))
                d = a-matmul(mlt,bp)
                call inverse3(d,p%dinv(:,:,i),ok)
                if (.not. ok) then
                    count_failures = count_failures+1
                    return
                end if
                p%y(:,i) = p%w(k+1:k+3,j)-matmul(mlt,p%y(:,i-1))
            end do
            k = 3*(nx-1)
            p%w(k+1:k+3,j) = matmul(p%dinv(:,:,nx),p%y(:,nx))
            do i = nx-1, 1, -1
                k = 3*(i-1)
                p%w(k+1:k+3,j) = matmul(p%dinv(:,:,i),p%y(:,i)-matmul(bp,p%w(k+4:k+6,j)))
            end do
        end do
        p%z = matmul(p%w,p%ut)
        sol = reshape(p%z,[3,nx,ny])
        if (.not. all(ieee_is_finite(sol))) then
            count_failures = count_failures+1
            return
        end if
        status = DRIFT_SUCCESS
    end subroutine drift_precond_apply

end module drift_preconditioner
