!======================================================================
! p2d_solver study (21 October 2026): direct solves of the coupled
! general-operator stage systems
!
!     (I - theta C (x) L) x = b,        C real 3x3, theta > 0,
!
! for operators the separable preconditioners cannot see (rotating or
! strongly varying drift).  C = V diag(lambda) V^{-1} by a closed-form 3x3
! eigen-split (a diagonal C is used as it is); each shifted system
! (I - sigma L) y = z, sigma = theta*lambda_k, is solved by a banded LU of
! the actual operator.
!
!  * L's band (natural order, half-bandwidth Nx+1) is assembled once per
!    operator by 9-colour probing of gen_op_apply, so it is exact for every
!    stencil gen_op_apply uses, cross term included.
!  * The LU has no pivoting.  Without a cross term, -L has nonpositive
!    off-diagonal entries and weakly dominant diagonal (reaction <= 0), so
!    I - sigma L is strictly row diagonally dominant for Re sigma >= 0 and
!    Gaussian elimination is stable without pivoting.  Every pivot is checked;
!    the caller certifies the result by its own residual.
!  * Factorisations are cached per shift (relative match 1e-12, least
!    recently used of NCACHE entries replaced); a real shift is factorised
!    in real arithmetic.
! Cost per factorisation O(N (Nx+1)^2), per solve O(N (Nx+1)); storage
! (2Nx+3) N reals (complex: twice) per cached factor.  No LAPACK.
!======================================================================
module general_direct
    use precision_mod, only: dp
    use general_operator, only: GeneralOperator2D, gen_op_apply
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private

    integer, parameter, public :: GDIRECT_SUCCESS = 0
    integer, parameter, public :: GDIRECT_FAILURE = 1
    integer, parameter :: NCACHE = 4
    real(dp), parameter :: SHIFT_MATCH = 1.0e-12_dp

    type :: BandFactor
        logical :: used = .false.
        logical :: is_real = .true.
        complex(dp) :: shift = (0.0_dp,0.0_dp)
        integer(int64) :: stamp = 0
        real(dp), allocatable :: br(:,:)
        complex(dp), allocatable :: bc(:,:)
    end type BandFactor

    type, public :: GeneralDirectSolver
        private
        logical :: ready = .false.
        integer :: nx = 0, ny = 0, nn = 0, w = 0
        real(dp) :: key(4) = 0.0_dp
        real(dp) :: lnorm = 0.0_dp
        real(dp), allocatable :: lband(:,:)
        type(BandFactor) :: f(NCACHE)
        integer(int64) :: clock = 0
        real(dp), allocatable :: yr(:)
        complex(dp), allocatable :: yc(:)
    end type GeneralDirectSolver

    integer(int64), save :: count_factorizations = 0, count_solves = 0, count_failures = 0

    public :: gdirect_reset, gdirect_prepare, gdirect_norm, gdirect_apply_inverse, gdirect_counters
    public :: gdirect_eigen_split

contains

    subroutine gdirect_reset(s)
        type(GeneralDirectSolver), intent(inout) :: s
        integer :: k
        s%ready = .false.
        s%nx = 0; s%ny = 0; s%nn = 0; s%w = 0
        s%key = 0.0_dp
        s%lnorm = 0.0_dp
        if (allocated(s%lband)) deallocate(s%lband)
        if (allocated(s%yr)) deallocate(s%yr)
        if (allocated(s%yc)) deallocate(s%yc)
        do k = 1, NCACHE
            s%f(k)%used = .false.
            if (allocated(s%f(k)%br)) deallocate(s%f(k)%br)
            if (allocated(s%f(k)%bc)) deallocate(s%f(k)%bc)
        end do
    end subroutine gdirect_reset

    subroutine gdirect_counters(factorizations, solves, failures)
        integer(int64), intent(out) :: factorizations, solves, failures
        factorizations = count_factorizations
        solves = count_solves
        failures = count_failures
    end subroutine gdirect_counters

    real(dp) function gdirect_norm(s)
        type(GeneralDirectSolver), intent(in) :: s
        gdirect_norm = s%lnorm
    end function gdirect_norm

    ! Identity of the operator: grid, spacing and two checksums of its
    ! coefficient arrays (recomputed per call, O(N)).
    subroutine operator_key(op, key)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(out) :: key(4)
        key(1) = op%dx
        key(2) = op%dy
        key(3) = sum(op%a_coef)+2.0_dp*sum(op%b_coef)+3.0_dp*sum(op%c_coef)+5.0_dp*sum(op%d_coef)+ &
                 7.0_dp*sum(op%e_coef)+11.0_dp*sum(op%g_coef)
        key(4) = sum(op%a_coef**2)+sum(op%b_coef**2)+sum(op%c_coef**2)+sum(op%d_coef**2)+ &
                 sum(op%e_coef**2)+sum(op%g_coef**2)
    end subroutine operator_key

    ! Band of L by 9-colour probing: L(p,q) at lband(q-p ... stored as lband(p-q, q)).
    subroutine gdirect_prepare(s, op, status)
        type(GeneralDirectSolver), intent(inout) :: s
        type(GeneralOperator2D), intent(in) :: op
        integer, intent(out) :: status
        real(dp) :: key(4)
        real(dp), allocatable :: probe(:,:), lu(:,:), rowsum(:)
        integer :: nx, ny, n, w, c, i, j, di, dj, ii, jj, p, q, alloc_status

        status = GDIRECT_FAILURE
        call operator_key(op,key)
        if (.not. all(ieee_is_finite(key))) return
        if (s%ready .and. s%nx == op%Nx .and. s%ny == op%Ny .and. all(s%key == key)) then
            status = GDIRECT_SUCCESS
            return
        end if
        call gdirect_reset(s)
        nx = op%Nx; ny = op%Ny; n = nx*ny; w = nx+1
        allocate(s%lband(-w:w,n),probe(nx,ny),lu(nx,ny),rowsum(n),s%yr(n),s%yc(n),stat=alloc_status)
        if (alloc_status /= 0) return
        s%lband = 0.0_dp
        do c = 0, 8
            probe = 0.0_dp
            do j = 1, ny
                do i = 1, nx
                    if (mod(i-1,3)+3*mod(j-1,3) == c) probe(i,j) = 1.0_dp
                end do
            end do
            call gen_op_apply(op,probe,lu)
            do j = 1, ny
                do i = 1, nx
                    p = i+nx*(j-1)
                    do dj = -1, 1
                        jj = j+dj
                        if (jj < 1 .or. jj > ny) cycle
                        do di = -1, 1
                            ii = i+di
                            if (ii < 1 .or. ii > nx) cycle
                            if (mod(ii-1,3)+3*mod(jj-1,3) /= c) cycle
                            q = ii+nx*(jj-1)
                            s%lband(p-q,q) = lu(i,j)
                        end do
                    end do
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(s%lband))) return
        rowsum = 0.0_dp
        do q = 1, n
            do p = max(1,q-w), min(n,q+w)
                rowsum(p) = rowsum(p)+abs(s%lband(p-q,q))
            end do
        end do
        s%lnorm = maxval(rowsum)
        s%nx = nx; s%ny = ny; s%nn = n; s%w = w
        s%key = key
        s%ready = .true.
        status = GDIRECT_SUCCESS
    end subroutine gdirect_prepare

    ! C = V diag(lam) V^{-1}: eigenvalues from the characteristic cubic (a real
    ! root by bisection and Newton, the other two from the deflated quadratic),
    ! eigenvectors as the largest cross product of two rows of C - lam I.
    ! A diagonal C gives V = I.  status 0 if the split reproduces C to 1e-10.
    subroutine gdirect_eigen_split(c, lam, v, vinv, status)
        real(dp), intent(in) :: c(3,3)
        complex(dp), intent(out) :: lam(3), v(3,3), vinv(3,3)
        integer, intent(out) :: status
        real(dp) :: a2, a1, a0, lo, hi, r, fr, bound, scale
        complex(dp) :: m(3,3), cand(3), det, disc, bq, cq, best(3)
        real(dp) :: bn
        integer :: k, it, i, j

        status = 1
        v = (0.0_dp,0.0_dp); vinv = (0.0_dp,0.0_dp); lam = (0.0_dp,0.0_dp)
        if (.not. all(ieee_is_finite(c))) return
        if (abs(c(1,2))+abs(c(1,3))+abs(c(2,1))+abs(c(2,3))+abs(c(3,1))+abs(c(3,2)) == 0.0_dp) then
            do k = 1, 3
                lam(k) = cmplx(c(k,k),0.0_dp,dp)
                v(k,k) = (1.0_dp,0.0_dp)
                vinv(k,k) = (1.0_dp,0.0_dp)
            end do
            status = 0
            return
        end if
        scale = maxval(abs(c))
        a2 = -(c(1,1)+c(2,2)+c(3,3))
        a1 = c(1,1)*c(2,2)-c(1,2)*c(2,1)+c(1,1)*c(3,3)-c(1,3)*c(3,1)+c(2,2)*c(3,3)-c(2,3)*c(3,2)
        a0 = -(c(1,1)*(c(2,2)*c(3,3)-c(2,3)*c(3,2))-c(1,2)*(c(2,1)*c(3,3)-c(2,3)*c(3,1))+ &
               c(1,3)*(c(2,1)*c(3,2)-c(2,2)*c(3,1)))
        bound = 1.0_dp+max(abs(a2),abs(a1),abs(a0))
        lo = -bound; hi = bound
        do it = 1, 200
            r = 0.5_dp*(lo+hi)
            fr = ((r+a2)*r+a1)*r+a0
            if (fr == 0.0_dp) exit
            if (sign(1.0_dp,fr) == sign(1.0_dp,((lo+a2)*lo+a1)*lo+a0)) then
                lo = r
            else
                hi = r
            end if
            if (hi-lo <= 4.0_dp*spacing(max(abs(lo),abs(hi)))) exit
        end do
        do it = 1, 3
            fr = ((r+a2)*r+a1)*r+a0
            if ((3.0_dp*r+2.0_dp*a2)*r+a1 /= 0.0_dp) r = r-fr/((3.0_dp*r+2.0_dp*a2)*r+a1)
        end do
        ! deflate: lambda^2 + bq lambda + cq
        bq = cmplx(a2+r,0.0_dp,dp)
        cq = cmplx(a1+r*(a2+r),0.0_dp,dp)
        disc = sqrt(bq*bq-4.0_dp*cq)
        lam(1) = cmplx(r,0.0_dp,dp)
        lam(2) = 0.5_dp*(-bq+disc)
        lam(3) = 0.5_dp*(-bq-disc)
        if (aimag(lam(2)) < 0.0_dp) then
            det = lam(2); lam(2) = lam(3); lam(3) = det
        end if
        do k = 1, 3
            m = cmplx(c,0.0_dp,dp)
            do i = 1, 3
                m(i,i) = m(i,i)-lam(k)
            end do
            bn = -1.0_dp
            do i = 1, 2
                do j = i+1, 3
                    cand(1) = m(i,2)*m(j,3)-m(i,3)*m(j,2)
                    cand(2) = m(i,3)*m(j,1)-m(i,1)*m(j,3)
                    cand(3) = m(i,1)*m(j,2)-m(i,2)*m(j,1)
                    if (sqrt(sum(abs(cand)**2)) > bn) then
                        bn = sqrt(sum(abs(cand)**2))
                        best = cand
                    end if
                end do
            end do
            if (bn <= 0.0_dp) return
            v(:,k) = best/bn
        end do
        ! a real eigenvalue gets a real eigenvector
        v(:,1) = cmplx(real(v(:,1)*conjg(v(maxloc(abs(v(:,1)),1),1))/abs(v(maxloc(abs(v(:,1)),1),1)),dp), &
                       0.0_dp,dp)
        v(:,1) = v(:,1)/sqrt(sum(abs(v(:,1))**2))
        m = v
        det = m(1,1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2))-m(1,2)*(m(2,1)*m(3,3)-m(2,3)*m(3,1))+ &
              m(1,3)*(m(2,1)*m(3,2)-m(2,2)*m(3,1))
        if (abs(det) <= 1.0e-12_dp) return
        vinv(1,1) = m(2,2)*m(3,3)-m(2,3)*m(3,2)
        vinv(1,2) = m(1,3)*m(3,2)-m(1,2)*m(3,3)
        vinv(1,3) = m(1,2)*m(2,3)-m(1,3)*m(2,2)
        vinv(2,1) = m(2,3)*m(3,1)-m(2,1)*m(3,3)
        vinv(2,2) = m(1,1)*m(3,3)-m(1,3)*m(3,1)
        vinv(2,3) = m(1,3)*m(2,1)-m(1,1)*m(2,3)
        vinv(3,1) = m(2,1)*m(3,2)-m(2,2)*m(3,1)
        vinv(3,2) = m(1,2)*m(3,1)-m(1,1)*m(3,2)
        vinv(3,3) = m(1,1)*m(2,2)-m(1,2)*m(2,1)
        vinv = vinv/det
        m = matmul(v,matmul(reshape([lam(1),(0.0_dp,0.0_dp),(0.0_dp,0.0_dp),(0.0_dp,0.0_dp),lam(2), &
                   (0.0_dp,0.0_dp),(0.0_dp,0.0_dp),(0.0_dp,0.0_dp),lam(3)],[3,3]),vinv))
        if (maxval(abs(m-cmplx(c,0.0_dp,dp))) > 1.0e-10_dp*max(scale,tiny(1.0_dp))) return
        if (abs(aimag(lam(1))) > 0.0_dp) return
        status = 0
    end subroutine gdirect_eigen_split

    ! Index of the cached factor of I - shift L, factorising it if needed.
    subroutine factor_of(s, shift, is_real, idx, status)
        type(GeneralDirectSolver), intent(inout) :: s
        complex(dp), intent(in) :: shift
        logical, intent(in) :: is_real
        integer, intent(out) :: idx, status
        integer :: k, n, w, kk, m, jj, j, alloc_status
        real(dp) :: pr, ukr
        complex(dp) :: pc, ukc

        status = GDIRECT_FAILURE
        s%clock = s%clock+1
        do k = 1, NCACHE
            if (s%f(k)%used .and. (s%f(k)%is_real .eqv. is_real)) then
                if (abs(s%f(k)%shift-shift) <= SHIFT_MATCH*abs(shift)) then
                    idx = k
                    s%f(k)%stamp = s%clock
                    status = GDIRECT_SUCCESS
                    return
                end if
            end if
        end do
        idx = 1
        do k = 1, NCACHE
            if (.not. s%f(k)%used) then
                idx = k
                exit
            end if
            if (s%f(k)%stamp < s%f(idx)%stamp) idx = k
        end do
        n = s%nn; w = s%w
        s%f(idx)%used = .false.
        if (allocated(s%f(idx)%br)) deallocate(s%f(idx)%br)
        if (allocated(s%f(idx)%bc)) deallocate(s%f(idx)%bc)
        count_factorizations = count_factorizations+1
        if (is_real) then
            allocate(s%f(idx)%br(-w:w,n),stat=alloc_status)
            if (alloc_status /= 0) return
            associate(b => s%f(idx)%br)
                b = -real(shift,dp)*s%lband
                b(0,:) = b(0,:)+1.0_dp
                do kk = 1, n
                    pr = b(0,kk)
                    if (.not. ieee_is_finite(pr) .or. pr == 0.0_dp) return
                    m = min(w,n-kk)
                    if (m == 0) cycle
                    b(1:m,kk) = b(1:m,kk)/pr
                    do jj = 1, m
                        j = kk+jj
                        ukr = b(-jj,j)
                        if (ukr /= 0.0_dp) b(1-jj:m-jj,j) = b(1-jj:m-jj,j)-ukr*b(1:m,kk)
                    end do
                end do
                if (.not. all(ieee_is_finite(b))) return
            end associate
        else
            allocate(s%f(idx)%bc(-w:w,n),stat=alloc_status)
            if (alloc_status /= 0) return
            associate(b => s%f(idx)%bc)
                b = -shift*s%lband
                b(0,:) = b(0,:)+(1.0_dp,0.0_dp)
                do kk = 1, n
                    pc = b(0,kk)
                    if (pc == (0.0_dp,0.0_dp) .or. .not. ieee_is_finite(abs(pc))) return
                    m = min(w,n-kk)
                    if (m == 0) cycle
                    b(1:m,kk) = b(1:m,kk)/pc
                    do jj = 1, m
                        j = kk+jj
                        ukc = b(-jj,j)
                        if (ukc /= (0.0_dp,0.0_dp)) b(1-jj:m-jj,j) = b(1-jj:m-jj,j)-ukc*b(1:m,kk)
                    end do
                end do
            end associate
        end if
        s%f(idx)%used = .true.
        s%f(idx)%is_real = is_real
        s%f(idx)%shift = shift
        s%f(idx)%stamp = s%clock
        status = GDIRECT_SUCCESS
    end subroutine factor_of

    subroutine solve_real(s, idx, y)
        type(GeneralDirectSolver), intent(in) :: s
        integer, intent(in) :: idx
        real(dp), intent(inout) :: y(:)
        integer :: k, m, n, w
        n = s%nn; w = s%w
        associate(b => s%f(idx)%br)
            do k = 1, n
                m = min(w,n-k)
                if (m > 0 .and. y(k) /= 0.0_dp) y(k+1:k+m) = y(k+1:k+m)-y(k)*b(1:m,k)
            end do
            do k = n, 1, -1
                y(k) = y(k)/b(0,k)
                m = min(w,k-1)
                if (m > 0 .and. y(k) /= 0.0_dp) y(k-m:k-1) = y(k-m:k-1)-y(k)*b(-m:-1,k)
            end do
        end associate
    end subroutine solve_real

    subroutine solve_complex(s, idx, y)
        type(GeneralDirectSolver), intent(in) :: s
        integer, intent(in) :: idx
        complex(dp), intent(inout) :: y(:)
        integer :: k, m, n, w
        n = s%nn; w = s%w
        associate(b => s%f(idx)%bc)
            do k = 1, n
                m = min(w,n-k)
                if (m > 0 .and. y(k) /= (0.0_dp,0.0_dp)) y(k+1:k+m) = y(k+1:k+m)-y(k)*b(1:m,k)
            end do
            do k = n, 1, -1
                y(k) = y(k)/b(0,k)
                m = min(w,k-1)
                if (m > 0 .and. y(k) /= (0.0_dp,0.0_dp)) y(k-m:k-1) = y(k-m:k-1)-y(k)*b(-m:-1,k)
            end do
        end associate
    end subroutine solve_complex

    ! sol = (I - theta C (x) L)^{-1} rhs, fields (3, Nx, Ny).  gdirect_prepare
    ! must have succeeded for this operator.
    subroutine gdirect_apply_inverse(s, theta, coupling, rhs, sol, status)
        type(GeneralDirectSolver), intent(inout) :: s
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: rhs(:,:,:)
        real(dp), intent(out) :: sol(:,:,:)
        integer, intent(out) :: status
        complex(dp) :: lam(3), v(3,3), vinv(3,3)
        integer :: k, m, idx, split_status, i, j, p
        logical :: real_eig

        status = GDIRECT_FAILURE
        sol = 0.0_dp
        if (.not. s%ready) return
        call gdirect_eigen_split(coupling,lam,v,vinv,split_status)
        if (split_status /= 0) then
            count_failures = count_failures+1
            return
        end if
        do k = 1, 3
            real_eig = aimag(lam(k)) == 0.0_dp
            if (.not. real_eig .and. aimag(lam(k)) < 0.0_dp) cycle     ! the conjugate of lam(k-1)
            ! z = (V^{-1} rhs)_k on the grid, p = i + Nx (j-1)
            if (real_eig) then
                s%yr = 0.0_dp
                do m = 1, 3
                    if (vinv(k,m) == (0.0_dp,0.0_dp)) cycle
                    do j = 1, s%ny
                        do i = 1, s%nx
                            p = i+s%nx*(j-1)
                            s%yr(p) = s%yr(p)+real(vinv(k,m),dp)*rhs(m,i,j)
                        end do
                    end do
                end do
                if (theta*real(lam(k),dp) /= 0.0_dp) then
                    call factor_of(s,cmplx(theta*real(lam(k),dp),0.0_dp,dp),.true.,idx,status)
                    if (status /= GDIRECT_SUCCESS) then
                        count_failures = count_failures+1
                        return
                    end if
                    call solve_real(s,idx,s%yr)
                end if
                do m = 1, 3
                    if (v(m,k) == (0.0_dp,0.0_dp)) cycle
                    do j = 1, s%ny
                        do i = 1, s%nx
                            sol(m,i,j) = sol(m,i,j)+real(v(m,k),dp)*s%yr(i+s%nx*(j-1))
                        end do
                    end do
                end do
            else
                s%yc = (0.0_dp,0.0_dp)
                do m = 1, 3
                    do j = 1, s%ny
                        do i = 1, s%nx
                            p = i+s%nx*(j-1)
                            s%yc(p) = s%yc(p)+vinv(k,m)*rhs(m,i,j)
                        end do
                    end do
                end do
                call factor_of(s,theta*lam(k),.false.,idx,status)
                if (status /= GDIRECT_SUCCESS) then
                    count_failures = count_failures+1
                    return
                end if
                call solve_complex(s,idx,s%yc)
                do m = 1, 3
                    do j = 1, s%ny
                        do i = 1, s%nx
                            sol(m,i,j) = sol(m,i,j)+2.0_dp*real(v(m,k)*s%yc(i+s%nx*(j-1)),dp)
                        end do
                    end do
                end do
            end if
        end do
        count_solves = count_solves+1
        status = GDIRECT_SUCCESS
        if (.not. all(ieee_is_finite(sol))) then
            status = GDIRECT_FAILURE
            count_failures = count_failures+1
        end if
    end subroutine gdirect_apply_inverse

end module general_direct
