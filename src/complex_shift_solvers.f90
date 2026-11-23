!======================================================================
! Complex shifted spatial solvers for the homogeneous-Dirichlet
! five-point Laplacian.
!
! The Radau stage transformation produces systems
!     (I - eta*A_h) u = b,  eta in C.
! The DST routine is the exact discrete solve in exact arithmetic.  The
! BiCGStab routine is a matrix-free fallback with Jacobi preconditioning.
! Recursive residuals drive the iteration, but success is returned only after
! recomputing the residual of the original shifted system.
! Public B and U actual arrays must be distinct and disjoint from components
! of the solver object; the routines deliberately solve into separate output
! storage.
!======================================================================
module complex_shift_solvers
    use precision_mod
    use frac_pde_2d, only: FracPDESolver2D, &
                           LINEAR_SOLVER_SUCCESS, LINEAR_SOLVER_MAX_ITER, &
                           LINEAR_SOLVER_BREAKDOWN, LINEAR_SOLVER_NONFINITE, &
                           LINEAR_SOLVER_INVALID_INPUT
    use dst_backend, only: dst2_complex_out_of_place, DST_SUCCESS, DST_BAD_INPUT
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    public :: apply_laplacian_complex
    public :: solve_dst_complex
    public :: solve_bicgstab_complex
    public :: LINEAR_SOLVER_SUCCESS, LINEAR_SOLVER_MAX_ITER
    public :: LINEAR_SOLVER_BREAKDOWN, LINEAR_SOLVER_NONFINITE
    public :: LINEAR_SOLVER_INVALID_INPUT

contains

    pure logical function finite_complex_scalar(z)
        complex(dp), intent(in) :: z
        finite_complex_scalar = ieee_is_finite(real(z,dp)) .and. &
                                ieee_is_finite(aimag(z))
    end function finite_complex_scalar

    pure logical function finite_complex_2d(a)
        complex(dp), intent(in) :: a(:,:)
        finite_complex_2d = all(ieee_is_finite(real(a,dp))) .and. &
                            all(ieee_is_finite(aimag(a)))
    end function finite_complex_2d

    pure real(dp) function frobenius_norm_complex(a) result(value)
        ! Scaled sum of squares over real and imaginary parts.
        complex(dp), intent(in) :: a(:,:)
        real(dp) :: scale, ssq, ax
        integer :: i, j, part

        if (.not. finite_complex_2d(a)) then
            value = huge(1.0_dp)
            return
        end if
        scale = 0.0_dp
        ssq = 1.0_dp
        do j = 1, size(a,2)
            do i = 1, size(a,1)
                do part = 1, 2
                    if (part == 1) then
                        ax = abs(real(a(i,j),dp))
                    else
                        ax = abs(aimag(a(i,j)))
                    end if
                    if (ax > 0.0_dp) then
                        if (scale < ax) then
                            ssq = 1.0_dp + ssq*(scale/ax)**2
                            scale = ax
                        else
                            ssq = ssq + (ax/scale)**2
                        end if
                    end if
                end do
            end do
        end do
        if (scale <= 0.0_dp) then
            value = 0.0_dp
        else
            value = scale*sqrt(ssq)
        end if
    end function frobenius_norm_complex

    subroutine apply_laplacian_complex(self, u, Au)
        type(FracPDESolver2D), intent(in) :: self
        complex(dp), intent(in) :: u(self%Nx,self%Ny)
        complex(dp), intent(out) :: Au(self%Nx,self%Ny)
        complex(dp), allocatable :: padded(:,:)
        real(dp) :: ax, ay
        integer :: i, j

        ax = 1.0_dp / self%dx**2
        ay = 1.0_dp / self%dy**2
        allocate(padded(0:self%Nx+1,0:self%Ny+1))
        padded = cmplx(0.0_dp,0.0_dp,dp)
        padded(1:self%Nx,1:self%Ny) = u
        do j = 1, self%Ny
            do i = 1, self%Nx
                Au(i,j) = ax*(padded(i+1,j)-2.0_dp*padded(i,j)+padded(i-1,j)) &
                        + ay*(padded(i,j+1)-2.0_dp*padded(i,j)+padded(i,j-1))
            end do
        end do
        deallocate(padded)
    end subroutine apply_laplacian_complex

    subroutine solve_dst_complex(self, eta, b, u, info, residual)
        type(FracPDESolver2D), intent(in) :: self
        complex(dp), intent(in) :: eta
        complex(dp), intent(in) :: b(self%Nx,self%Ny)
        complex(dp), intent(out) :: u(self%Nx,self%Ny)
        integer, intent(out) :: info
        real(dp), intent(out), optional :: residual
        complex(dp), allocatable :: bhat(:,:), uhat(:,:), Au(:,:), tmp(:,:)
        complex(dp) :: denom
        real(dp) :: mu, nu, scale, bnorm
        integer :: i, j, transform_info

        u = cmplx(0.0_dp,0.0_dp,dp)
        if (present(residual)) residual = huge(1.0_dp)
        info = LINEAR_SOLVER_INVALID_INPUT
        if (.not. self%dst_plan%valid()) return
        if (.not. finite_complex_scalar(eta) .or. .not. finite_complex_2d(b)) then
            info = LINEAR_SOLVER_NONFINITE
            return
        end if
        allocate(bhat(self%Nx,self%Ny), uhat(self%Nx,self%Ny), &
                 tmp(self%Nx,self%Ny))
        call dst2_complex_out_of_place(self%dst_plan,b,bhat,tmp,transform_info)
        if (transform_info /= DST_SUCCESS) then
            if (transform_info == DST_BAD_INPUT) then
                info = LINEAR_SOLVER_INVALID_INPUT
            else
                info = LINEAR_SOLVER_NONFINITE
            end if
            deallocate(bhat,uhat,tmp)
            return
        end if
        info = LINEAR_SOLVER_SUCCESS
        do j = 1, self%Ny
            nu = self%dst_plan%nu(j)
            do i = 1, self%Nx
                mu = self%dst_plan%mu(i)
                denom = cmplx(1.0_dp,0.0_dp,dp) + eta*(mu+nu)
                scale = 1.0_dp + abs(eta)*(mu+nu)
                if (.not. finite_complex_scalar(denom) .or. &
                    .not. ieee_is_finite(scale)) then
                    info = LINEAR_SOLVER_NONFINITE
                    u = cmplx(0.0_dp,0.0_dp,dp)
                    deallocate(bhat,uhat,tmp)
                    return
                else if (abs(denom) <= 100.0_dp*spacing(1.0_dp)*scale) then
                    info = LINEAR_SOLVER_BREAKDOWN
                    u = cmplx(0.0_dp,0.0_dp,dp)
                    deallocate(bhat,uhat,tmp)
                    return
                end if
                uhat(i,j) = bhat(i,j)/denom
            end do
        end do
        ! The orthonormal DST-I is its own inverse.
        call dst2_complex_out_of_place(self%dst_plan,uhat,u,tmp,transform_info)
        if (transform_info /= DST_SUCCESS .or. .not. finite_complex_2d(u)) then
            if (transform_info == DST_BAD_INPUT) then
                info = LINEAR_SOLVER_INVALID_INPUT
            else
                info = LINEAR_SOLVER_NONFINITE
            end if
            u = cmplx(0.0_dp,0.0_dp,dp)
            deallocate(bhat,uhat,tmp)
            return
        end if

        if (present(residual)) then
            allocate(Au(self%Nx,self%Ny))
            call apply_laplacian_complex(self, u, Au)
            bnorm = max(frobenius_norm_complex(b),tiny(1.0_dp))
            residual = frobenius_norm_complex(b-(u-eta*Au))/bnorm
            if (.not. ieee_is_finite(residual)) then
                residual = huge(1.0_dp)
                info = LINEAR_SOLVER_NONFINITE
            end if
            deallocate(Au)
        end if
        deallocate(bhat,uhat,tmp)
    end subroutine solve_dst_complex

    subroutine apply_shifted(self, eta, x, y)
        type(FracPDESolver2D), intent(in) :: self
        complex(dp), intent(in) :: eta
        complex(dp), intent(in) :: x(self%Nx,self%Ny)
        complex(dp), intent(out) :: y(self%Nx,self%Ny)
        complex(dp), allocatable :: Ax(:,:)
        allocate(Ax(self%Nx,self%Ny))
        call apply_laplacian_complex(self, x, Ax)
        y = x - eta*Ax
        deallocate(Ax)
    end subroutine apply_shifted

    subroutine solve_bicgstab_complex(self, eta, b, u, tol, max_iter, &
                                      n_iter, info, residual, atol)
        type(FracPDESolver2D), intent(in) :: self
        complex(dp), intent(in) :: eta
        complex(dp), intent(in) :: b(self%Nx,self%Ny)
        complex(dp), intent(out) :: u(self%Nx,self%Ny)
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter, info
        real(dp), intent(out) :: residual
        real(dp), intent(in), optional :: atol
        complex(dp), allocatable :: r(:,:), r0(:,:), p(:,:), v(:,:), &
                                     s(:,:), t(:,:), phat(:,:), shat(:,:)
        complex(dp) :: rho, rho_old, alpha, omega, beta, den, diag, omega_num
        real(dp) :: bnorm, bscale, rnorm, r0norm, vnorm, snorm, tnorm
        real(dp) :: stop_abs, atol_eff, breakdown_factor, diag_scale
        integer :: iter, status

        u = cmplx(0.0_dp,0.0_dp,dp)
        n_iter = 0
        status = LINEAR_SOLVER_SUCCESS
        residual = huge(1.0_dp)
        atol_eff = 0.0_dp
        if (present(atol)) atol_eff = atol
        stop_abs = 0.0_dp
        bnorm = 0.0_dp
        bscale = tiny(1.0_dp)
        breakdown_factor = 100.0_dp*epsilon(1.0_dp)

        if (.not. finite_complex_scalar(eta) .or. &
            .not. ieee_is_finite(tol) .or. tol < 0.0_dp .or. &
            .not. ieee_is_finite(atol_eff) .or. atol_eff < 0.0_dp .or. &
            max_iter < 0) then
            info = LINEAR_SOLVER_INVALID_INPUT
            return
        end if
        if (.not. finite_complex_2d(b)) then
            info = LINEAR_SOLVER_NONFINITE
            return
        end if

        allocate(r(self%Nx,self%Ny), r0(self%Nx,self%Ny), &
                 p(self%Nx,self%Ny), v(self%Nx,self%Ny), &
                 s(self%Nx,self%Ny), t(self%Nx,self%Ny), &
                 phat(self%Nx,self%Ny), shat(self%Nx,self%Ny))

        r = b
        r0 = r
        p = cmplx(0.0_dp,0.0_dp,dp)
        v = cmplx(0.0_dp,0.0_dp,dp)
        rho_old = cmplx(1.0_dp,0.0_dp,dp)
        alpha = cmplx(1.0_dp,0.0_dp,dp)
        omega = cmplx(1.0_dp,0.0_dp,dp)
        diag = cmplx(1.0_dp,0.0_dp,dp) + &
               2.0_dp*eta*(1.0_dp/self%dx**2 + 1.0_dp/self%dy**2)
        bnorm = frobenius_norm_complex(b)
        bscale = max(bnorm, tiny(1.0_dp))
        stop_abs = atol_eff + tol*bnorm
        if (.not. ieee_is_finite(stop_abs)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        rnorm = bnorm
        residual = rnorm/bscale
        if (rnorm <= stop_abs) goto 800

        diag_scale = 1.0_dp + 2.0_dp*abs(eta)* &
                     (1.0_dp/self%dx**2 + 1.0_dp/self%dy**2)
        if (.not. finite_complex_scalar(diag) .or. .not. ieee_is_finite(diag_scale)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        if (abs(diag) <= breakdown_factor*diag_scale) then
            status = LINEAR_SOLVER_BREAKDOWN
            goto 800
        end if

        status = LINEAR_SOLVER_MAX_ITER
        do iter = 1, max_iter
            n_iter = iter - 1
            rho = sum(conjg(r0)*r)
            r0norm = frobenius_norm_complex(r0)
            rnorm = frobenius_norm_complex(r)
            if (.not. finite_complex_scalar(rho)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (r0norm <= 0.0_dp .or. rnorm <= 0.0_dp .or. &
                abs(rho)/r0norm <= breakdown_factor*rnorm) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            beta = (rho/rho_old)*(alpha/omega)
            if (.not. finite_complex_scalar(beta)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            p = r + beta*(p - omega*v)
            phat = p/diag
            if (.not. finite_complex_2d(p) .or. .not. finite_complex_2d(phat)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            call apply_shifted(self, eta, phat, v)
            if (.not. finite_complex_2d(v)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            den = sum(conjg(r0)*v)
            vnorm = frobenius_norm_complex(v)
            if (.not. finite_complex_scalar(den)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (r0norm <= 0.0_dp .or. vnorm <= 0.0_dp .or. &
                abs(den)/r0norm <= breakdown_factor*vnorm) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            alpha = rho/den
            if (.not. finite_complex_scalar(alpha)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            s = r - alpha*v
            if (.not. finite_complex_2d(s)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            snorm = frobenius_norm_complex(s)
            if (snorm <= stop_abs) then
                ! Verify the early s-test against the original shifted system
                ! before accepting it.  If it fails, use the replaced true
                ! residual for the second BiCGStab correction.
                shat = u + alpha*phat
                call apply_shifted(self, eta, shat, t)
                r = b - t
                if (.not. finite_complex_2d(shat) .or. .not. finite_complex_2d(r)) then
                    status = LINEAR_SOLVER_NONFINITE
                    exit
                end if
                rnorm = frobenius_norm_complex(r)
                if (rnorm <= stop_abs) then
                    u = shat
                    n_iter = iter
                    status = LINEAR_SOLVER_SUCCESS
                    exit
                end if
                s = r
                snorm = rnorm
            end if
            shat = s/diag
            if (.not. finite_complex_2d(shat)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            call apply_shifted(self, eta, shat, t)
            if (.not. finite_complex_2d(t)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            den = sum(conjg(t)*t)
            tnorm = frobenius_norm_complex(t)
            if (.not. finite_complex_scalar(den)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (tnorm <= 0.0_dp .or. &
                tnorm <= breakdown_factor*max(snorm,tiny(1.0_dp))) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            omega_num = sum(conjg(t)*s)
            if (.not. finite_complex_scalar(omega_num)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (abs(omega_num)/tnorm <= breakdown_factor*snorm) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            omega = omega_num/den
            if (.not. finite_complex_scalar(omega)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            u = u + alpha*phat + omega*shat
            r = s - omega*t
            n_iter = iter
            if (.not. finite_complex_2d(u) .or. .not. finite_complex_2d(r)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            rnorm = frobenius_norm_complex(r)
            if (rnorm <= stop_abs) then
                call apply_shifted(self, eta, u, t)
                r = b - t
                if (.not. finite_complex_2d(r)) then
                    status = LINEAR_SOLVER_NONFINITE
                    exit
                end if
                rnorm = frobenius_norm_complex(r)
                if (rnorm <= stop_abs) then
                    status = LINEAR_SOLVER_SUCCESS
                    exit
                end if

                ! Residual replacement is a safe restart, not merely a change
                ! to the recursive vector inside an ongoing BiCG recurrence.
                r0 = r
                p = cmplx(0.0_dp,0.0_dp,dp)
                v = cmplx(0.0_dp,0.0_dp,dp)
                rho_old = cmplx(1.0_dp,0.0_dp,dp)
                alpha = cmplx(1.0_dp,0.0_dp,dp)
                omega = cmplx(1.0_dp,0.0_dp,dp)
                cycle
            end if
            rho_old = rho
        end do

800     continue
        ! Report the recomputed true relative residual on every finite exit.
        if (finite_complex_2d(u)) then
            call apply_shifted(self, eta, u, t)
            r = b - t
            if (finite_complex_2d(r)) then
                rnorm = frobenius_norm_complex(r)
                residual = rnorm/bscale
                if (rnorm <= stop_abs .and. status /= LINEAR_SOLVER_INVALID_INPUT .and. &
                    status /= LINEAR_SOLVER_NONFINITE) status = LINEAR_SOLVER_SUCCESS
            else
                residual = huge(1.0_dp)
                status = LINEAR_SOLVER_NONFINITE
            end if
        end if
        info = status
        deallocate(r,r0,p,v,s,t,phat,shat)
    end subroutine solve_bicgstab_complex

end module complex_shift_solvers
