!======================================================================
! Solver v25: setup-time dissipativity check for the general-operator route
!
! Bound-based acceptance on the general route (Radau2DOptions%general_bound_acceptance)
! rests on the paper's Proposition 4.3 (prop:physical_dissipative): L must be
! dissipative in the inner product of the indicator's norms. The route measures
! fields in the Euclidean norm (M = I_N), so the requirement is
!     lambda_max(S) <= 0,   S = (L + L^T)/2,
! for the matrix L that gen_op_apply applies.
!
! Assembly. gen_op_apply has a 3x3 stencil (centred diffusion, the cross term on
! the diagonals, first-order upwind drift, reaction). Nine probes with the colour
! classes (mod(i,3), mod(j,3)) recover every entry; the assembled stencil is then
! checked against gen_op_apply on a pseudo-random field (relative 1e-12 of
! nu_L*max|w|), so an operator with a wider stencil is refused, not misread.
!
! Tier 1 (a proof for the assembled entries, to rounding). Gershgorin's bound
!     g = max_k ( S_kk + sum_{k' /= k} |S_kk'| ),   nu = max_k sum_k' |S_kk'| >= ||S||_2,
! passes if g <= 32 eps nu. Upwinding with a drift coefficient that is constant
! along each grid line has the symmetric part (|d| dx/2) D_xx on that line, so
! constant drift (P2's p2a, p2b) and the rotating drift p2d pass here, as does
! constant-coefficient diffusion.
! Tier 2 (a numerical estimate). Otherwise two Lanczos runs on S, from
! independent pseudo-random starts and without reorthogonalisation, estimate
! lambda_max(S) by the largest Ritz value theta and the residual r of its Ritz
! pair. The operator passes if both runs converge (r and the change of theta
! between checks below 1e-10 nu), agree (|theta_a - theta_b| <= 10 r + 1e-9 nu),
! and max(theta) + max(r) <= -margin*nu. Variable drift with divergence (p2c),
! variable non-conservative diffusion and mixed derivatives are decided here.
! Anything else (failed assembly, no convergence, disagreement, or an estimate
! above -margin*nu) refuses. The check costs nine operator applications and, in
! tier 2, two Lanczos runs of up to min(N, 20000) steps on a 9-point stencil.
!======================================================================
module dissipativity_check
    use precision_mod, only: dp
    use general_operator, only: GeneralOperator2D, gen_op_apply
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private

    integer, parameter, public :: DISS_NOT_RUN = 0
    integer, parameter, public :: DISS_GERSHGORIN = 1
    integer, parameter, public :: DISS_LANCZOS = 2
    integer, parameter, public :: DISS_NOT_DISSIPATIVE = 3
    integer, parameter, public :: DISS_UNDECIDED = 4
    integer, parameter, public :: DISS_ASSEMBLY_FAILED = 5

    real(dp), parameter :: TIER1_ROUNDING = 32.0_dp
    real(dp), parameter :: PROBE_TOLERANCE = 1.0e-12_dp
    real(dp), parameter :: LANCZOS_TOLERANCE = 1.0e-10_dp
    real(dp), parameter :: LANCZOS_AGREEMENT = 1.0e-9_dp
    integer, parameter :: LANCZOS_MAX_STEPS = 20000
    integer, parameter :: SEED_PROBE = 20261019, SEED_A = 1234567, SEED_B = 7654321

    type, public :: DissipativityResult
        integer :: status = DISS_NOT_RUN
        logical :: dissipative = .false.
        real(dp) :: gershgorin = 0.0_dp       ! max_k (S_kk + sum_{k'/=k} |S_kk'|)
        real(dp) :: norm_bound = 0.0_dp       ! nu = max_k sum_k' |S_kk'|
        real(dp) :: lambda_max = 0.0_dp       ! tier 1: g; tier 2: max(theta_a, theta_b)
        real(dp) :: residual = 0.0_dp         ! tier 2: max(r_a, r_b)
        real(dp) :: lambda_spread = 0.0_dp    ! tier 2: |theta_a - theta_b|
        real(dp) :: margin = 0.0_dp           ! tier 2: margin*nu
        real(dp) :: probe_mismatch = 0.0_dp
        integer :: lanczos_steps = 0          ! both runs together
        real(dp) :: seconds = 0.0_dp
    end type DissipativityResult

    public :: check_general_dissipative, dissipativity_status_name

contains

    function dissipativity_status_name(status) result(name)
        integer, intent(in) :: status
        character(len=40) :: name
        select case (status)
        case (DISS_NOT_RUN); name = 'not run'
        case (DISS_GERSHGORIN); name = 'dissipative (Gershgorin tier 1)'
        case (DISS_LANCZOS); name = 'dissipative (Lanczos estimate tier 2)'
        case (DISS_NOT_DISSIPATIVE); name = 'not dissipative (Lanczos estimate)'
        case (DISS_UNDECIDED); name = 'undecided (Lanczos failed)'
        case (DISS_ASSEMBLY_FAILED); name = 'operator assembly failed'
        case default; name = 'unknown'
        end select
    end function dissipativity_status_name

    subroutine check_general_dissipative(op, margin, result)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: margin
        type(DissipativityResult), intent(out) :: result
        real(dp), allocatable :: probe(:,:), out(:,:,:), coef(:,:,:,:), w(:,:), lw(:,:), cw(:,:)
        real(dp) :: offsum, nu_l, theta_a, theta_b, r_a, r_b
        integer :: nx, ny, ci, cj, i, j, p, q, ii, jj, k_a, k_b, kmax
        logical :: ok_a, ok_b
        integer(int64) :: t0, t1, rate

        call system_clock(t0,rate)
        result = DissipativityResult()
        result%status = DISS_ASSEMBLY_FAILED
        nx = op%Nx; ny = op%Ny
        if (nx < 1 .or. ny < 1 .or. .not. ieee_is_finite(margin) .or. margin < 0.0_dp) goto 900
        if (.not. allocated(op%a_coef)) goto 900

        ! Nine probes recover the 3x3 stencil: coef(p,q,i,j) = L((i,j),(i+p,j+q)).
        allocate(probe(nx,ny),out(nx,ny,0:8),coef(-1:1,-1:1,nx,ny))
        do cj = 0, 2
            do ci = 0, 2
                do j = 1, ny
                    do i = 1, nx
                        probe(i,j) = merge(1.0_dp,0.0_dp,mod(i,3) == ci .and. mod(j,3) == cj)
                    end do
                end do
                call gen_op_apply(op,probe,out(:,:,ci+3*cj))
            end do
        end do
        coef = 0.0_dp
        do j = 1, ny
            do i = 1, nx
                do q = -1, 1
                    jj = j+q
                    if (jj < 1 .or. jj > ny) cycle
                    do p = -1, 1
                        ii = i+p
                        if (ii < 1 .or. ii > nx) cycle
                        coef(p,q,i,j) = out(i,j,mod(ii,3)+3*mod(jj,3))
                    end do
                end do
            end do
        end do
        deallocate(out,probe)
        if (.not. all(ieee_is_finite(coef))) goto 900

        ! The assembled stencil must reproduce gen_op_apply.
        allocate(w(nx,ny),lw(nx,ny),cw(nx,ny))
        call fill_random(w,SEED_PROBE)
        call gen_op_apply(op,w,lw)
        call stencil_apply_unpadded(coef,w,cw)
        nu_l = 0.0_dp
        do j = 1, ny
            do i = 1, nx
                nu_l = max(nu_l,sum(abs(coef(:,:,i,j))))
            end do
        end do
        if (nu_l <= 0.0_dp .or. .not. ieee_is_finite(nu_l)) then
            ! L = 0 is dissipative; nothing else has a zero stencil.
            if (nu_l == 0.0_dp .and. all(lw == 0.0_dp)) then
                result%status = DISS_GERSHGORIN
                result%dissipative = .true.
            end if
            goto 900
        end if
        result%probe_mismatch = maxval(abs(lw-cw))/(nu_l*maxval(abs(w)))
        deallocate(w,lw,cw)
        if (.not. ieee_is_finite(result%probe_mismatch) .or. &
            result%probe_mismatch > PROBE_TOLERANCE) goto 900

        ! Symmetric part, overwriting the stencil:
        ! S((i,j),(i+p,j+q)) = (coef(p,q,i,j) + coef(-p,-q,i+p,j+q))/2.
        call symmetrize(coef)
        result%gershgorin = -huge(1.0_dp)
        result%norm_bound = 0.0_dp
        do j = 1, ny
            do i = 1, nx
                offsum = sum(abs(coef(:,:,i,j)))-abs(coef(0,0,i,j))
                result%gershgorin = max(result%gershgorin,coef(0,0,i,j)+offsum)
                result%norm_bound = max(result%norm_bound,abs(coef(0,0,i,j))+offsum)
            end do
        end do
        if (.not. ieee_is_finite(result%gershgorin) .or. &
            .not. ieee_is_finite(result%norm_bound)) goto 900
        result%lambda_max = result%gershgorin
        if (result%gershgorin <= TIER1_ROUNDING*epsilon(1.0_dp)*result%norm_bound) then
            result%status = DISS_GERSHGORIN
            result%dissipative = .true.
            goto 900
        end if

        ! Tier 2: two Lanczos runs from independent starts.
        kmax = int(min(int(nx,int64)*int(ny,int64),int(LANCZOS_MAX_STEPS,int64)))
        result%margin = margin*result%norm_bound
        call lanczos_top(coef,nx,ny,SEED_A,kmax,result%norm_bound,theta_a,r_a,k_a,ok_a)
        call lanczos_top(coef,nx,ny,SEED_B,kmax,result%norm_bound,theta_b,r_b,k_b,ok_b)
        result%lanczos_steps = k_a+k_b
        result%lambda_max = max(theta_a,theta_b)
        result%residual = max(r_a,r_b)
        result%lambda_spread = abs(theta_a-theta_b)
        result%status = DISS_UNDECIDED
        if (.not. (ok_a .and. ok_b)) goto 900
        if (result%lambda_spread > 10.0_dp*result%residual+LANCZOS_AGREEMENT*result%norm_bound) goto 900
        if (result%lambda_max+result%residual <= -result%margin) then
            result%status = DISS_LANCZOS
            result%dissipative = .true.
        else
            result%status = DISS_NOT_DISSIPATIVE
        end if

900     continue
        if (allocated(coef)) deallocate(coef)
        call system_clock(t1)
        result%seconds = real(t1-t0,dp)/real(max(rate,1_int64),dp)
    end subroutine check_general_dissipative

    subroutine symmetrize(s)
        real(dp), intent(inout) :: s(-1:,-1:,:,:)
        integer :: nx, ny, i, j, p, q, ii, jj
        real(dp) :: avg
        nx = size(s,3); ny = size(s,4)
        ! Visit each unordered neighbour pair once: (p,q) in the upper half of the stencil.
        do j = 1, ny
            do i = 1, nx
                do q = -1, 1
                    do p = -1, 1
                        if (q < 0 .or. (q == 0 .and. p <= 0)) cycle
                        ii = i+p; jj = j+q
                        if (ii < 1 .or. ii > nx .or. jj < 1 .or. jj > ny) cycle
                        avg = 0.5_dp*(s(p,q,i,j)+s(-p,-q,ii,jj))
                        s(p,q,i,j) = avg
                        s(-p,-q,ii,jj) = avg
                    end do
                end do
            end do
        end do
    end subroutine symmetrize

    subroutine stencil_apply_unpadded(s, u, su)
        real(dp), intent(in) :: s(-1:,-1:,:,:), u(:,:)
        real(dp), intent(out) :: su(:,:)
        integer :: nx, ny, i, j, p, q, ii, jj
        real(dp) :: acc
        nx = size(u,1); ny = size(u,2)
        do j = 1, ny
            do i = 1, nx
                acc = 0.0_dp
                do q = -1, 1
                    jj = j+q
                    if (jj < 1 .or. jj > ny) cycle
                    do p = -1, 1
                        ii = i+p
                        if (ii < 1 .or. ii > nx) cycle
                        acc = acc+s(p,q,i,j)*u(ii,jj)
                    end do
                end do
                su(i,j) = acc
            end do
        end do
    end subroutine stencil_apply_unpadded

    ! su = S u on the interior; u carries a zero halo, and S's entries towards the
    ! halo are zero by construction.
    subroutine stencil_apply_padded(s, nx, ny, u, su)
        integer, intent(in) :: nx, ny
        real(dp), intent(in) :: s(-1:1,-1:1,nx,ny), u(0:nx+1,0:ny+1)
        real(dp), intent(out) :: su(0:nx+1,0:ny+1)
        integer :: i, j
        do j = 1, ny
            do i = 1, nx
                su(i,j) = s(-1,-1,i,j)*u(i-1,j-1)+s(0,-1,i,j)*u(i,j-1)+s(1,-1,i,j)*u(i+1,j-1) &
                        + s(-1,0,i,j)*u(i-1,j)+s(0,0,i,j)*u(i,j)+s(1,0,i,j)*u(i+1,j) &
                        + s(-1,1,i,j)*u(i-1,j+1)+s(0,1,i,j)*u(i,j+1)+s(1,1,i,j)*u(i+1,j+1)
            end do
        end do
    end subroutine stencil_apply_padded

    ! Largest Ritz value of S and the residual bound beta_k |s_k| of its Ritz pair.
    subroutine lanczos_top(s, nx, ny, seed, kmax, nu, theta, resid, steps, converged)
        integer, intent(in) :: nx, ny, seed, kmax
        real(dp), intent(in) :: s(-1:1,-1:1,nx,ny), nu
        real(dp), intent(out) :: theta, resid
        integer, intent(out) :: steps
        logical, intent(out) :: converged
        real(dp), allocatable :: v(:,:), vprev(:,:), wv(:,:), alpha(:), beta(:)
        real(dp) :: betaprev, theta_old, vnorm, slast
        integer :: k, next_check

        theta = -huge(1.0_dp); resid = huge(1.0_dp); steps = 0; converged = .false.
        allocate(v(0:nx+1,0:ny+1),vprev(0:nx+1,0:ny+1),wv(0:nx+1,0:ny+1),alpha(kmax),beta(kmax))
        v = 0.0_dp; vprev = 0.0_dp; wv = 0.0_dp
        call fill_random(v(1:nx,1:ny),seed)
        vnorm = norm2(v(1:nx,1:ny))
        v(1:nx,1:ny) = v(1:nx,1:ny)/vnorm
        betaprev = 0.0_dp
        theta_old = -huge(1.0_dp)
        next_check = 10
        do k = 1, kmax
            call stencil_apply_padded(s,nx,ny,v,wv)
            wv(1:nx,1:ny) = wv(1:nx,1:ny)-betaprev*vprev(1:nx,1:ny)
            alpha(k) = sum(wv(1:nx,1:ny)*v(1:nx,1:ny))
            wv(1:nx,1:ny) = wv(1:nx,1:ny)-alpha(k)*v(1:nx,1:ny)
            beta(k) = norm2(wv(1:nx,1:ny))
            steps = k
            if (.not. ieee_is_finite(alpha(k)) .or. .not. ieee_is_finite(beta(k))) return
            if (k == next_check .or. k == kmax .or. beta(k) <= epsilon(1.0_dp)*nu) then
                call tridiag_top(alpha(1:k),beta(1:k),theta,slast)
                resid = beta(k)*abs(slast)
                if (resid <= LANCZOS_TOLERANCE*nu .and. &
                    (abs(theta-theta_old) <= LANCZOS_TOLERANCE*nu .or. k == kmax .or. &
                     beta(k) <= epsilon(1.0_dp)*nu)) then
                    converged = .true.
                    return
                end if
                if (beta(k) <= epsilon(1.0_dp)*nu) return
                theta_old = theta
                next_check = k+max(10,k/16)
            end if
            vprev(1:nx,1:ny) = v(1:nx,1:ny)
            v(1:nx,1:ny) = wv(1:nx,1:ny)/beta(k)
            betaprev = beta(k)
        end do
    end subroutine lanczos_top

    ! Largest eigenvalue of the symmetric tridiagonal T (diagonal a, off-diagonal
    ! b(1:k-1)) by Sturm bisection, and the last component of its unit eigenvector
    ! by two steps of inverse iteration with partial pivoting.
    subroutine tridiag_top(a, b, theta, slast)
        real(dp), intent(in) :: a(:), b(:)
        real(dp), intent(out) :: theta, slast
        real(dp), allocatable :: d(:), du(:), dl(:), x(:)
        real(dp) :: lo, hi, mid, tnorm, off, pert, fact, temp
        integer :: k, i, it, sweep

        k = size(a)
        lo = huge(1.0_dp); hi = -huge(1.0_dp); tnorm = 0.0_dp
        do i = 1, k
            off = 0.0_dp
            if (i > 1) off = off+abs(b(i-1))
            if (i < k) off = off+abs(b(i))
            lo = min(lo,a(i)-off); hi = max(hi,a(i)+off)
            tnorm = max(tnorm,abs(a(i))+off)
        end do
        do it = 1, 200
            mid = 0.5_dp*(lo+hi)
            if (mid <= lo .or. mid >= hi) exit
            if (count_below(mid) >= k) then
                hi = mid
            else
                lo = mid
            end if
            if (hi-lo <= 2.0_dp*epsilon(1.0_dp)*tnorm) exit
        end do
        theta = 0.5_dp*(lo+hi)
        if (k == 1) then
            slast = 1.0_dp
            return
        end if
        pert = epsilon(1.0_dp)*max(tnorm,tiny(1.0_dp))
        allocate(d(k),du(k),dl(k),x(k))
        x = 1.0_dp/sqrt(real(k,dp))
        do sweep = 1, 3
            d = a-theta
            du(1:k-1) = b(1:k-1); du(k) = 0.0_dp
            dl(1:k-1) = b(1:k-1); dl(k) = 0.0_dp
            ! Gaussian elimination with partial pivoting (LAPACK dgtsv); dl is reused
            ! for the second superdiagonal.
            do i = 1, k-1
                if (abs(d(i)) >= abs(dl(i))) then
                    if (d(i) == 0.0_dp) d(i) = pert
                    fact = dl(i)/d(i)
                    d(i+1) = d(i+1)-fact*du(i)
                    x(i+1) = x(i+1)-fact*x(i)
                    dl(i) = 0.0_dp
                else
                    fact = d(i)/dl(i)
                    d(i) = dl(i)
                    temp = d(i+1)
                    d(i+1) = du(i)-fact*temp
                    if (i < k-1) then
                        dl(i) = du(i+1)
                        du(i+1) = -fact*dl(i)
                    else
                        dl(i) = 0.0_dp
                    end if
                    du(i) = temp
                    temp = x(i)
                    x(i) = x(i+1)
                    x(i+1) = temp-fact*x(i+1)
                end if
            end do
            if (d(k) == 0.0_dp) d(k) = pert
            x(k) = x(k)/d(k)
            x(k-1) = (x(k-1)-du(k-1)*x(k))/d(k-1)
            do i = k-2, 1, -1
                x(i) = (x(i)-du(i)*x(i+1)-dl(i)*x(i+2))/d(i)
            end do
            temp = maxval(abs(x))
            if (.not. ieee_is_finite(temp) .or. temp == 0.0_dp) then
                slast = 1.0_dp
                return
            end if
            x = x/temp
            x = x/norm2(x)
        end do
        slast = x(k)
    contains
        integer function count_below(sigma) result(nbelow)
            ! Number of eigenvalues of T below sigma (Sturm sequence of T - sigma I).
            real(dp), intent(in) :: sigma
            real(dp) :: q
            integer :: ii
            nbelow = 0
            q = a(1)-sigma
            if (q == 0.0_dp) q = -pert_sturm()
            if (q < 0.0_dp) nbelow = nbelow+1
            do ii = 2, k
                q = a(ii)-sigma-b(ii-1)**2/q
                if (q == 0.0_dp) q = -pert_sturm()
                if (q < 0.0_dp) nbelow = nbelow+1
            end do
        end function count_below
        real(dp) function pert_sturm()
            pert_sturm = epsilon(1.0_dp)*max(tnorm,tiny(1.0_dp))
        end function pert_sturm
    end subroutine tridiag_top

    ! Deterministic pseudo-random field in (-1, 1) (Park-Miller minimal standard).
    subroutine fill_random(w, seed)
        real(dp), intent(out) :: w(:,:)
        integer, intent(in) :: seed
        integer(int64) :: state
        integer :: i, j
        state = int(mod(abs(seed),2147483646)+1,int64)
        do j = 1, size(w,2)
            do i = 1, size(w,1)
                state = mod(16807_int64*state,2147483647_int64)
                w(i,j) = 2.0_dp*real(state,dp)/2147483647.0_dp-1.0_dp
            end do
        end do
    end subroutine fill_random

end module dissipativity_check
