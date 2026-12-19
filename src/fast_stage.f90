!======================================================================
! Faster stage solves for the integrator (prototype, 1 November 2026; campaign/fast_stage_solve, nothing in code/).
!
! Wraps the three linear solves of radau_iia5_2d: the coupled stage system on the linear route, the coupled system
! on the general route, and the scalar estimator system. FAST_STAGE_MODE selects:
!   0 or unset   the production solve, untouched
!   1  lean      the same coupled system and BiCGStab with plain dot products, without per-operation finiteness checks,
!                3 x 3 modal inverses formed once per (theta, Q); the estimator by plain CG on the symmetric route, and on the
!                general route as one field when the coupling is e1 e1^T
!   2  split BB  lean, with the stage system split: one real and one complex N x N system, BiCGStab on both; a coupling
!                that is not a function of A goes to the production solve
!   3  split CB  CG on the real system, BiCGStab on the complex one where the operator is symmetric (BB otherwise)
!   4  split CO  CG on the real system, COCG on the complex symmetric one where the operator is symmetric (BB otherwise)
!
! The split applies where the coupling is a function of A (checked: V^-1 Q V diagonal); otherwise the solve stays coupled.
! What the integrator receives is unchanged in kind: every solve ends with a fresh residual of the system it was asked
! to solve, against its own target (atol + rtol max|b|). Anything else (a Krylov failure, a NaN from an unguarded
! dot product, a residual above the target) falls back to the production solve from the original start, so robustness
! and the certificate's input are production's. The split's tolerances guarantee the coupled target:
!     |r(p)| <= |V(p,1)| |r_r| + 2 |V(p,2)| |r_c|   (max norms), half of the budget to each system.
!
! The drift-aware option on the general route: the same preconditioner computed through a diagonal scaling and the DST (setup_drift), in every mode.
! Declined, to production: the drift-aware option where that scaling is too ill-conditioned, non-BiCGStab options on the general route, and theta <= 0.
! Memory: one pool at offsets staggered round 1 MiB (packages/cluster_v6_p27/pilot/PILOT.md explains the risk).
! FAST_STAGE_STATS names a file for the counters, written at exit.
!======================================================================
module fast_stage
    use precision_mod, only: dp
    use frac_pde_2d, only: FracPDESolver2D, apply_diffusion_divergence
    use general_operator, only: GeneralOperator2D, gen_op_apply
    use dst_backend, only: dst2_real_grid, DST_SUCCESS
    use drift_preconditioner, only: drift_tridiagonal
    use spatial_backend, only: SpatialSolveOptions, SpatialSolveResult, SpatialBlockWorkspace, SpatialVariableWorkspace, &
        solve_coupled_variable_diffusion, solve_coupled_general_operator, solve_shifted_variable_diffusion, SPATIAL_SUCCESS, &
        SPATIAL_AUTO, SPATIAL_VARIABLE_BLOCK_BICGSTAB, SPATIAL_GENERAL_BLOCK_BICGSTAB, SPATIAL_VARIABLE_CG, &
        SPATIAL_GENERAL_SOLVER_BICGSTAB
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_f_pointer, c_loc, c_funloc, c_funptr, c_int
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: fast_coupled_variable, fast_coupled_general, fast_shifted_variable

    interface
        function c_atexit(f) bind(c, name='atexit') result(r)
            import :: c_funptr, c_int
            type(c_funptr), value :: f
            integer(c_int) :: r
        end function c_atexit
    end interface

    integer, parameter :: MODE_PROD = 0, MODE_LEAN = 1, MODE_BB = 2, MODE_CB = 3, MODE_CO = 4
    integer, parameter :: MAX_RESTART = 10
    integer, save :: mode = -1
    character(len=1024), save :: stats_path = ''

    ! the operator of the current solve
    logical, save :: general_route = .false.
    real(dp), pointer, contiguous, save :: cur_d(:,:) => null()
    type(GeneralOperator2D), pointer, save :: cur_op => null()
    real(dp), save :: a_bar = 0.0_dp, c_bar = 0.0_dp

    ! the eigenbasis of A
    logical, save :: basis_ready = .false.
    real(dp), save :: vr(3), vr_max, vc_max
    complex(dp), save :: vc(3), vinv(3,3), vfull(3,3)

    ! the current system
    integer, save :: nx = 0, ny = 0
    real(dp), save :: theta, qm(3,3), lam_r
    complex(dp), save :: lam_c
    integer, save :: max_iter = 500, its_used = 0
    real(dp), save :: last_real_residual = huge(1.0_dp)
    logical, save :: krylov_failed = .false.
    ! the drift-aware option (setup_drift)
    real(dp), parameter :: DRIFT_LOG10_COND = 10.0_dp
    logical, save :: drift_scaled = .false., drift_usable = .false.
    real(dp), save :: key_drift(7) = huge(1.0_dp)
    real(dp), allocatable, save :: d_field(:,:), d_inv(:,:), d_buf(:,:), lam_x(:), lam_y(:)
    integer(int64), save :: n_drift = 0
    ! keys of the modal arrays
    real(dp), save :: key_inv(12) = -1.0_dp, key_prec(5) = -1.0_dp, key_c(5) = -1.0_dp

    ! the pool
    real(dp), allocatable, target, save :: pool(:)
    integer(int64), save :: pool_used = 0
    integer, save :: n_placed = 0
    real(dp), pointer, contiguous, save :: prec_r(:,:), rhs_r(:,:), x_r(:,:), inv_modal(:,:,:), rhs3(:,:,:), x3(:,:,:), &
        w1(:,:), w2(:,:), w3(:,:), w4(:,:), wd(:,:), rr(:,:), rs(:,:), pp(:,:), vv(:,:), ss(:,:), tt(:,:), ph(:,:), sh(:,:), &
        qq(:,:), zz(:,:), r3(:,:,:), rs3(:,:,:), p3(:,:,:), v3(:,:,:), s3(:,:,:), t3(:,:,:), ph3(:,:,:), sh3(:,:,:), l3(:,:,:), &
        h3(:,:,:), save3(:,:,:), save2(:,:)
    complex(dp), pointer, contiguous, save :: prec_c(:,:), rhs_c(:,:), x_c(:,:), cr(:,:), crs(:,:), cp(:,:), cv(:,:), cs(:,:), &
        ct(:,:), cph(:,:), csh(:,:), cq(:,:), cz(:,:)

    ! counters
    integer(int64), save :: n_prod = 0, n_lean = 0, n_split = 0, n_scalar = 0, n_cg = 0, n_fallback = 0, n_declined = 0
    integer(int64), save :: its_lean = 0, its_real = 0, its_complex = 0, its_scalar = 0
    real(dp), save :: t_stage = 0.0_dp, t_scalar = 0.0_dp
contains

    real(dp) function clock_now()
        integer(int64) :: tick, rate
        call system_clock(tick, rate)
        clock_now = real(tick, dp)/real(rate, dp)
    end function clock_now

    integer function get_mode()
        character(len=32) :: v
        integer :: n, status, ios, r
        if (mode < 0) then
            mode = MODE_PROD
            call get_environment_variable('FAST_STAGE_MODE', v, n, status)
            if (status == 0 .and. n > 0) then
                read(v, *, iostat=ios) mode
                if (ios /= 0 .or. mode < 0 .or. mode > 4) mode = MODE_PROD
            end if
            call get_environment_variable('FAST_STAGE_STATS', stats_path, n, status)
            if (status == 0 .and. n > 0) r = c_atexit(c_funloc(write_stats))
        end if
        get_mode = mode
    end function get_mode

    subroutine write_stats() bind(c)
        integer :: u, ios
        open(newunit=u, file=trim(stats_path), status='replace', action='write', iostat=ios)
        if (ios /= 0) return
        write(u, '(a)') 'mode,production,lean,split,scalar,cg_estimator,fallback,declined,drift,its_lean,its_real,its_complex,its_scalar,t_coupled_s,t_scalar_s'
        write(u, '(i0,12(",",i0),2(",",es14.6))') mode, n_prod, n_lean, n_split, n_scalar, n_cg, n_fallback, n_declined, n_drift, &
            its_lean, its_real, its_complex, its_scalar, t_stage, t_scalar
        close(u)
    end subroutine write_stats

    ! ---------------------------------------------------------------- entry points
    subroutine fast_coupled_variable(solver, h, coupling, diffusion, b, x, options, result, workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: h, coupling(3,3)
        real(dp), target, contiguous :: diffusion(:,:)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        real(dp) :: t0, d_scale, d_mean
        logical :: ok
        ok = .false.
        t0 = clock_now()
        if (get_mode() /= MODE_PROD .and. h > 0.0_dp .and. (options%backend == SPATIAL_AUTO .or. &
                options%backend == SPATIAL_VARIABLE_BLOCK_BICGSTAB)) then
            call set_drift(.false.)
            d_scale = maxval(diffusion)
            d_mean = d_scale*(sum(diffusion/d_scale)/real(size(diffusion), dp))
            general_route = .false.
            cur_d => diffusion
            a_bar = d_mean; c_bar = d_mean
            call solve_lean(solver, h, coupling, b, x, options, result, .true., ok)
        end if
        if (.not. ok) then
            if (mode == MODE_PROD) n_prod = n_prod+1
            call solve_coupled_variable_diffusion(solver, h, coupling, diffusion, b, x, options, result, workspace)
        end if
        t_stage = t_stage+(clock_now()-t0)
    end subroutine fast_coupled_variable

    subroutine fast_coupled_general(solver, op, h, coupling, b, x, options, result, workspace)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), target :: op
        real(dp), intent(in) :: h, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        real(dp) :: t0
        logical :: ok, symmetric, usable
        ok = .false.
        t0 = clock_now()
        usable = get_mode() /= MODE_PROD .and. h > 0.0_dp .and. options%general_solver == SPATIAL_GENERAL_SOLVER_BICGSTAB .and. &
            (options%backend == SPATIAL_AUTO .or. options%backend == SPATIAL_GENERAL_BLOCK_BICGSTAB)
        if (usable) then
            if (options%drift_preconditioner) then
                call ensure_pool(solver)
                call setup_drift(op, usable)
            else
                call set_drift(.false.)
            end if
        end if
        if (usable) then
            call general_means(op)
            general_route = .true.
            cur_op => op
            ! CG and COCG need a symmetric definite family. The general stencil is a(x) u_xx + c(x) u_yy + upwinded drift + cross
            ! term + g u: the drift of the uptake drivers, a cross term or variable a, c break the symmetry, and g > 0 (Allen-Cahn)
            ! the definiteness.
            ! The coupled BiCGStab path never selects CG or COCG.
            ! Preserve the symmetry check for scalar or split solves.
            symmetric = .false.
            if (mode /= MODE_LEAN .or. (coupling(1,1) > 0.0_dp .and. sum(abs(coupling))-abs(coupling(1,1)) == 0.0_dp)) then
                symmetric = maxval(abs(op%d_coef)) == 0.0_dp .and. maxval(abs(op%e_coef)) == 0.0_dp .and. &
                    maxval(abs(op%b_coef)) == 0.0_dp .and. maxval(op%a_coef) == minval(op%a_coef) .and. &
                    maxval(op%c_coef) == minval(op%c_coef) .and. maxval(op%g_coef) <= 0.0_dp
            end if
            call solve_lean(solver, h, coupling, b, x, options, result, symmetric, ok)
            if (ok .and. drift_scaled) n_drift = n_drift+1
        else if (mode /= MODE_PROD) then
            n_declined = n_declined+1
        end if
        if (.not. ok) then
            if (mode == MODE_PROD) n_prod = n_prod+1
            call solve_coupled_general_operator(solver, op, h, coupling, b, x, options, result, workspace)
        end if
        t_stage = t_stage+(clock_now()-t0)
    end subroutine fast_coupled_general

    subroutine fast_shifted_variable(solver, shift, diffusion, b, u, options, result, workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: shift
        real(dp), target, contiguous :: diffusion(:,:)
        real(dp), intent(in) :: b(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: u(solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialVariableWorkspace), intent(inout) :: workspace
        real(dp) :: t0, d_scale, tol, bnorm
        logical :: ok
        ok = .false.
        t0 = clock_now()
        if (get_mode() /= MODE_PROD .and. shift > 0.0_dp .and. (options%backend == SPATIAL_AUTO .or. &
                options%backend == SPATIAL_VARIABLE_CG)) then
            call ensure_pool(solver)
            call set_drift(.false.)
            d_scale = maxval(diffusion)
            a_bar = d_scale*(sum(diffusion/d_scale)/real(size(diffusion), dp)); c_bar = a_bar
            general_route = .false.
            cur_d => diffusion
            theta = shift; lam_r = 1.0_dp
            max_iter = options%max_iterations
            bnorm = maxval(abs(b))
            tol = options%atol+options%rtol*bnorm
            if (tol > 0.0_dp .and. solver%dst_plan%valid()) then
                call copy2(u, save2)
                call setup_prec_real(solver, prec_r)
                krylov_failed = .false.; its_used = 0
                call cg_real(solver, b, tol, u, prec_r, w1, w2, wd, rr, zz, pp, qq)
                ok = .not. krylov_failed
                if (ok) then
                    call finish_result(result, its_used, SPATIAL_VARIABLE_CG, last_real_residual, bnorm)
                    n_cg = n_cg+1
                    its_scalar = its_scalar+its_used
                else
                    n_fallback = n_fallback+1
                    call copy2(save2, u)
                end if
            end if
        end if
        if (.not. ok) then
            if (mode == MODE_PROD) n_prod = n_prod+1
            call solve_shifted_variable_diffusion(solver, shift, diffusion, b, u, options, result, workspace)
        end if
        t_scalar = t_scalar+(clock_now()-t0)
    end subroutine fast_shifted_variable

    subroutine copy2(a, c)
        real(dp), intent(in) :: a(nx,ny)
        real(dp), intent(out) :: c(nx,ny)
        c = a
    end subroutine copy2

    ! The drift-aware option. Production's preconditioner is the exact inverse of I - theta Q (x) Lbar, with Lbar = Lx (+) Ly the tridiagonal operators of the
    ! coefficient means, computed through a dense real Schur factor of Ly at O(Nx Ny^2) per application. A constant tridiagonal with positive off-diagonals is
    ! similar to a symmetric one: Lx = Dx Sx Dx^-1, Dx = diag(rho^i), rho = sqrt(sub/sup), and the DST diagonalizes Sx. So the same inverse costs a scaling and
    ! the DST of the other routes. D grows like the exponential of the cell Peclet sum, and rounding in the transforms is amplified by cond(D), which is why
    ! production uses the Schur factor at large Peclet numbers. Above DRIFT_LOG10_COND the solve is declined and stays on production's path.
    subroutine setup_drift(op, ok)
        type(GeneralOperator2D), intent(in) :: op
        logical, intent(out) :: ok
        real(dp) :: key(7), count, xsub, xdia, xsup, ysub, ydia, ysup, rx, ry, cx, cy, pi_value
        integer :: i, j
        count = real(op%Nx, dp)*real(op%Ny, dp)
        key = [op%dx, op%dy, sum(op%a_coef)/count, sum(op%c_coef)/count, sum(op%d_coef)/count, sum(op%e_coef)/count, sum(op%g_coef)/count]
        if (.not. all(key == key_drift)) then
            key_drift = key
            drift_usable = all(ieee_is_finite(key)) .and. key(3) > 0.0_dp .and. key(4) > 0.0_dp
            if (drift_usable) then
                call drift_tridiagonal(key(1), key(3), key(5), key(7), xsub, xdia, xsup)
                call drift_tridiagonal(key(2), key(4), key(6), 0.0_dp, ysub, ydia, ysup)
                rx = sqrt(xsub/xsup); ry = sqrt(ysub/ysup)
                drift_usable = real(nx-1, dp)*abs(log10(rx))+real(ny-1, dp)*abs(log10(ry)) <= DRIFT_LOG10_COND
            end if
            if (drift_usable) then
                if (.not. allocated(d_field)) allocate(d_field(nx,ny), d_inv(nx,ny), d_buf(nx,ny), lam_x(nx), lam_y(ny))
                pi_value = 4.0_dp*atan(1.0_dp)
                cx = 0.5_dp*real(nx+1, dp); cy = 0.5_dp*real(ny+1, dp)
                do i = 1, nx
                    lam_x(i) = xdia+2.0_dp*sqrt(xsub*xsup)*cos(real(i, dp)*pi_value/real(nx+1, dp))
                end do
                do j = 1, ny
                    lam_y(j) = ydia+2.0_dp*sqrt(ysub*ysup)*cos(real(j, dp)*pi_value/real(ny+1, dp))
                end do
                do j = 1, ny
                    do i = 1, nx
                        d_field(i,j) = rx**(real(i, dp)-cx)*ry**(real(j, dp)-cy)
                        d_inv(i,j) = 1.0_dp/d_field(i,j)
                    end do
                end do
                drift_scaled = .false.        ! the factors below change: forces the caches to reset
            end if
        end if
        ok = drift_usable
        if (ok) call set_drift(.true.)
    end subroutine setup_drift

    subroutine set_drift(on)
        logical, intent(in) :: on
        if (on .neqv. drift_scaled) then
            key_inv = huge(1.0_dp); key_prec = huge(1.0_dp); key_c = huge(1.0_dp)
        end if
        drift_scaled = on
    end subroutine set_drift

    real(dp) function modal_any(solver, i, j)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: i, j
        if (drift_scaled) then
            modal_any = -(lam_x(i)+lam_y(j))
        else
            modal_any = modal_value(solver, i, j)
        end if
    end function modal_any

    subroutine general_means(op)
        type(GeneralOperator2D), intent(in) :: op
        real(dp) :: a_scale, c_scale, n
        a_scale = maxval(op%a_coef); c_scale = maxval(op%c_coef)
        n = real(size(op%a_coef), dp)
        a_bar = a_scale*(sum(op%a_coef/a_scale)/n)
        c_bar = c_scale*(sum(op%c_coef/c_scale)/n)
    end subroutine general_means

    subroutine finish_result(result, iterations, backend, abs_res, bnorm)
        type(SpatialSolveResult), intent(out) :: result
        integer, intent(in) :: iterations, backend
        real(dp), intent(in) :: abs_res, bnorm
        result = SpatialSolveResult()
        result%status = SPATIAL_SUCCESS
        result%backend_requested = backend
        result%backend_used = backend
        result%iterations = iterations
        result%admissible = .true.
        result%residual_certified = .true.
        result%absolute_residual = abs_res
        result%relative_residual = merge(abs_res/bnorm, 0.0_dp, bnorm > 0.0_dp)
    end subroutine finish_result

    ! ---------------------------------------------------------------- the coupled system, three ways
    subroutine solve_lean(solver, h, coupling, b, x, options, result, symmetric, ok)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: h, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        logical, intent(in) :: symmetric
        logical, intent(out) :: ok
        real(dp) :: bnorm, thr, res
        complex(dp) :: t(3,3)
        logical :: scalar_case, split
        integer :: backend
        ok = .false.
        call ensure_pool(solver)
        ! No callback or mutation of this intent(in) plan until the solve returns.
        if (.not. solver%dst_plan%valid()) return
        call ensure_basis()
        bnorm = maxval(abs(b))
        thr = options%atol+options%rtol*bnorm
        if (bnorm <= 0.0_dp .or. thr <= 0.0_dp .or. .not. ieee_is_finite(thr)) return    ! production's own early paths
        theta = h
        qm = coupling
        max_iter = options%max_iterations
        krylov_failed = .false.
        its_used = 0
        backend = merge(SPATIAL_GENERAL_BLOCK_BICGSTAB, SPATIAL_VARIABLE_BLOCK_BICGSTAB, general_route)
        call layout_in(x, save3)

        ! the general route's estimator: coupling e1 e1^T, one real field
        scalar_case = coupling(1,1) > 0.0_dp .and. sum(abs(coupling))-abs(coupling(1,1)) == 0.0_dp
        split = .false.
        if (.not. scalar_case .and. mode >= MODE_BB) then
            t = matmul(vinv, matmul(cmplx(coupling, 0.0_dp, dp), vfull))
            split = max(abs(t(1,2)), abs(t(1,3)), abs(t(2,1)), abs(t(2,3)), abs(t(3,1)), abs(t(3,2))) <= 1.0e-10_dp*maxval(abs(coupling))
        end if
        if (scalar_case) then
            call solve_scalar_case(solver, b, x, thr, symmetric, res)
            if (.not. krylov_failed) n_scalar = n_scalar+1
            if (.not. krylov_failed) its_scalar = its_scalar+its_used
        else if (split) then
            lam_r = real(t(1,1), dp)
            lam_c = t(2,2)
            call solve_split(solver, b, x, thr, symmetric, res)
            if (.not. krylov_failed) n_split = n_split+1
        else if (mode == MODE_LEAN) then
            call solve_coupled_plain(solver, b, x, thr, res)
            if (.not. krylov_failed) n_lean = n_lean+1
            if (.not. krylov_failed) its_lean = its_lean+its_used
        else
            n_declined = n_declined+1      ! a split build keeps no coupled arrays; this coupling is not a function of A
            return
        end if
        if (krylov_failed .or. .not. (res <= thr)) then
            n_fallback = n_fallback+1
            call layout_out(save3, x)
            return
        end if
        call finish_result(result, its_used, backend, res, bnorm)
        ok = .true.
    end subroutine solve_lean

    subroutine solve_scalar_case(solver, b, x, thr, symmetric, res)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: b(3,nx,ny), thr
        real(dp), intent(inout) :: x(3,nx,ny)
        logical, intent(in) :: symmetric
        real(dp), intent(out) :: res
        integer :: i, j
        lam_r = qm(1,1)
        do j = 1, ny
            do i = 1, nx
                rhs_r(i,j) = b(1,i,j)
                x_r(i,j) = x(1,i,j)
            end do
        end do
        call setup_prec_real(solver, prec_r)
        if (symmetric) then
            call cg_real(solver, rhs_r, thr, x_r, prec_r, w1, w2, wd, rr, zz, pp, qq)
        else
            call bicgstab_real(solver, rhs_r, thr, x_r, prec_r, w1, w2, wd, rr, rs, pp, vv, ss, tt, ph, sh)
        end if
        res = last_real_residual
        do j = 1, ny
            do i = 1, nx
                x(1,i,j) = x_r(i,j)
                x(2,i,j) = b(2,i,j)      ! rows 2 and 3 of the system are the identity
                x(3,i,j) = b(3,i,j)
            end do
        end do
    end subroutine solve_scalar_case

    subroutine solve_coupled_plain(solver, b, x, thr, res)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: b(3,nx,ny), thr
        real(dp), intent(inout) :: x(3,nx,ny)
        real(dp), intent(out) :: res
        call setup_inverse(solver, inv_modal)
        call layout_in(b, rhs3)
        call layout_in(x, x3)
        call bicgstab_coupled(solver, rhs3, x3, thr, inv_modal, r3, rs3, p3, v3, s3, t3, ph3, sh3, l3, h3, wd, res)
        call layout_out(x3, x)
    end subroutine solve_coupled_plain

    subroutine solve_split(solver, b, x, thr, symmetric, res)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: b(3,nx,ny), thr
        real(dp), intent(inout) :: x(3,nx,ny)
        logical, intent(in) :: symmetric
        real(dp), intent(out) :: res
        real(dp) :: tau_r, tau_c
        integer :: its_r
        call setup_prec_real(solver, prec_r)
        call setup_prec_complex(solver, prec_c)
        call transform(b, rhs_r, rhs_c)
        call transform(x, x_r, x_c)
        tau_r = thr/(2.0_dp*vr_max)
        tau_c = thr/(4.0_dp*vc_max)
        its_used = 0
        if (symmetric .and. mode >= MODE_CB) then
            call cg_real(solver, rhs_r, tau_r, x_r, prec_r, w1, w2, wd, rr, zz, pp, qq)
        else
            call bicgstab_real(solver, rhs_r, tau_r, x_r, prec_r, w1, w2, wd, rr, rs, pp, vv, ss, tt, ph, sh)
        end if
        if (krylov_failed) return
        its_r = its_used
        its_real = its_real+its_r
        its_used = 0
        if (symmetric .and. mode == MODE_CO) then
            call cocg_complex(solver, rhs_c, tau_c, x_c, prec_c, w1, w2, w3, w4, wd, cr, cz, cp, cq)
        else
            call bicgstab_complex(solver, rhs_c, tau_c, x_c, prec_c, w1, w2, w3, w4, wd, cr, crs, cp, cv, cs, ct, cph, csh)
        end if
        if (krylov_failed) return
        its_complex = its_complex+its_used
        its_used = max(its_used, its_r)
        ! back to the stages; the coupled residual is what the integrator is promised
        call back_transform(x_r, x_c, x)
        call layout_in(b, rhs3)
        call layout_in(x, x3)
        call op_coupled(solver, x3, t3, l3)
        call max_diff3(rhs3, t3, res)
    end subroutine solve_split

    subroutine layout_in(a, c)
        real(dp), intent(in) :: a(3,nx,ny)
        real(dp), intent(out) :: c(nx,ny,3)
        integer :: i, j
        do j = 1, ny
            do i = 1, nx
                c(i,j,1) = a(1,i,j); c(i,j,2) = a(2,i,j); c(i,j,3) = a(3,i,j)
            end do
        end do
    end subroutine layout_in

    subroutine layout_out(c, a)
        real(dp), intent(in) :: c(nx,ny,3)
        real(dp), intent(out) :: a(3,nx,ny)
        integer :: i, j
        do j = 1, ny
            do i = 1, nx
                a(1,i,j) = c(i,j,1); a(2,i,j) = c(i,j,2); a(3,i,j) = c(i,j,3)
            end do
        end do
    end subroutine layout_out

    subroutine max_diff3(a, c, d)
        real(dp), intent(in) :: a(nx,ny,3), c(nx,ny,3)
        real(dp), intent(out) :: d
        d = checked_max3(a-c)
    end subroutine max_diff3

    ! Fresh residuals only. A non-finite residual is never "converged": gfortran's maxval skips a NaN unless every entry is one, while a sum carries
    ! NaN and Inf. Every entry of the candidate reaches the residual at its own point, so a finite residual also says the candidate is finite.
    real(dp) function checked_max3(r)
        real(dp), intent(in) :: r(nx,ny,3)
        checked_max3 = huge(1.0_dp)
        if (ieee_is_finite(sum(abs(r)))) checked_max3 = maxval(abs(r))
    end function checked_max3

    real(dp) function checked_max2(r)
        real(dp), intent(in) :: r(nx,ny)
        checked_max2 = huge(1.0_dp)
        if (ieee_is_finite(sum(abs(r)))) checked_max2 = maxval(abs(r))
    end function checked_max2

    subroutine transform(b, r_out, c_out)
        real(dp), intent(in) :: b(3,nx,ny)
        real(dp), intent(out) :: r_out(nx,ny)
        complex(dp), intent(out) :: c_out(nx,ny)
        complex(dp) :: a1, a2, a3
        real(dp) :: r1, r2, r3v
        integer :: i, j
        r1 = real(vinv(1,1), dp); r2 = real(vinv(1,2), dp); r3v = real(vinv(1,3), dp)
        a1 = vinv(2,1); a2 = vinv(2,2); a3 = vinv(2,3)
        do j = 1, ny
            do i = 1, nx
                r_out(i,j) = r1*b(1,i,j)+r2*b(2,i,j)+r3v*b(3,i,j)
                c_out(i,j) = a1*b(1,i,j)+a2*b(2,i,j)+a3*b(3,i,j)
            end do
        end do
    end subroutine transform

    subroutine back_transform(xr, xc, s)
        real(dp), intent(in) :: xr(nx,ny)
        complex(dp), intent(in) :: xc(nx,ny)
        real(dp), intent(out) :: s(3,nx,ny)
        integer :: a, i, j
        do j = 1, ny
            do i = 1, nx
                do a = 1, 3
                    s(a,i,j) = vr(a)*xr(i,j)+2.0_dp*(real(vc(a), dp)*real(xc(i,j), dp)-aimag(vc(a))*aimag(xc(i,j)))
                end do
            end do
        end do
    end subroutine back_transform

    ! ---------------------------------------------------------------- setups
    subroutine ensure_pool(solver)
        type(FracPDESolver2D), intent(in) :: solver
        integer(int64) :: nn, need
        real(dp), save :: cached_mesh(4) = 0.0_dp
        real(dp) :: mesh(4)
        ! A serial application may change resolution or spacing between solves.
        ! mu(1) and nu(1) also distinguish a periodic transform from Dirichlet.
        mesh = [solver%dx,solver%dy,0.0_dp,0.0_dp]
        if (allocated(solver%dst_plan%mu)) mesh(3) = solver%dst_plan%mu(1)
        if (allocated(solver%dst_plan%nu)) mesh(4) = solver%dst_plan%nu(1)
        if (allocated(pool)) then
            if (nx == solver%Nx .and. ny == solver%Ny .and. all(cached_mesh == mesh)) return
            key_inv = -1.0_dp
            key_prec = -1.0_dp
            key_c = -1.0_dp
            key_drift = huge(1.0_dp)
            drift_usable = .false.
            drift_scaled = .false.
            if (allocated(d_field)) deallocate(d_field,d_inv,d_buf,lam_x,lam_y)
            cached_mesh = mesh
            if (nx == solver%Nx .and. ny == solver%Ny) return
            ! All active pointers are reassociated below, in the original order.
            deallocate(pool)
            pool_used = 0_int64
            n_placed = 0
        end if
        cached_mesh = mesh
        nx = solver%Nx; ny = solver%Ny
        nn = int(nx, int64)*int(ny, int64)
        ! always: 19 real fields, 5 stage fields; lean: 8 more stage fields and the modal inverses; split: 13 complex fields
        need = nn*(19+3*5)+131072_int64*60_int64
        if (mode == MODE_LEAN) need = need+nn*(3*8+9)
        if (mode >= MODE_BB) need = need+nn*2*13
        allocate(pool(need))
        call take2(prec_r); call take2(rhs_r); call take2(x_r); call take2(w1); call take2(w2); call take2(w3); call take2(w4)
        call take2(wd); call take2(rr); call take2(rs); call take2(pp); call take2(vv); call take2(ss); call take2(tt)
        call take2(ph); call take2(sh); call take2(qq); call take2(zz); call take2(save2)
        call take3(rhs3); call take3(x3); call take3(t3); call take3(l3); call take3(save3)
        if (mode == MODE_LEAN) then
            call take3(r3); call take3(rs3); call take3(p3); call take3(v3); call take3(s3); call take3(ph3); call take3(sh3)
            call take3(h3); call take_inv()
        else
            call takec(prec_c); call takec(rhs_c); call takec(x_c); call takec(cr); call takec(crs); call takec(cp); call takec(cv)
            call takec(cs); call takec(ct); call takec(cph); call takec(csh); call takec(cq); call takec(cz)
        end if
    contains
        subroutine next_offset(entries, off)
            integer(int64), intent(in) :: entries
            integer(int64), intent(out) :: off
            integer(int64) :: target_mod
            ! each array starts about 32 KiB further round a 1 MiB cycle than the last (and at a different offset modulo 4 KiB),
            ! whatever the array sizes: staggering modulo 4 KiB alone left arrays 2.09 MB apart (511^2) on nearly the same L2 sets
            target_mod = mod(int(n_placed, int64)*3989_int64, 131072_int64)
            off = pool_used+mod(target_mod-mod(pool_used, 131072_int64)+131072_int64, 131072_int64)
            pool_used = off+entries
            n_placed = n_placed+1
            if (pool_used > size(pool, kind=int64)) error stop 'fast_stage: pool too small'
        end subroutine next_offset
        subroutine take2(p)
            real(dp), pointer, contiguous, intent(out) :: p(:,:)
            integer(int64) :: off
            call next_offset(nn, off)
            p(1:nx, 1:ny) => pool(off+1:off+nn)
        end subroutine take2
        subroutine take3(p)
            real(dp), pointer, contiguous, intent(out) :: p(:,:,:)
            integer(int64) :: off
            call next_offset(nn*3, off)
            p(1:nx, 1:ny, 1:3) => pool(off+1:off+nn*3)
        end subroutine take3
        subroutine take_inv()
            integer(int64) :: off
            call next_offset(nn*9, off)
            inv_modal(1:9, 1:nx, 1:ny) => pool(off+1:off+nn*9)
        end subroutine take_inv
        subroutine takec(p)
            complex(dp), pointer, contiguous, intent(out) :: p(:,:)
            integer(int64) :: off
            call next_offset(nn*2, off)
            call c_f_pointer(c_loc(pool(off+1)), p, [nx, ny])
        end subroutine takec
    end subroutine ensure_pool

    ! The eigenvectors of the Radau IIA(5) matrix and their inverse: the nearest doubles of the exact values (tools/basis_constants.py), so that the
    ! split's rounding does not depend on how a compiler treats a calculation of them.
    subroutine ensure_basis()
        if (basis_ready) return
        vfull(1,1) = cmplx(0.09123239487089294279155_dp, 0.0_dp, dp)
        vfull(2,1) = cmplx(0.2417179327071070189575_dp, 0.0_dp, dp)
        vfull(3,1) = cmplx(0.9660481826150929361906_dp, 0.0_dp, dp)
        vfull(1,2) = cmplx(-0.01059518958225206741067_dp, 0.1309006429344304422436_dp, dp)
        vfull(2,2) = cmplx(0.3215421381504712846339_dp, -0.2287982935299258722364_dp, dp)
        vfull(3,2) = cmplx(-0.1167219496781501966877_dp, -0.9018817795985332886009_dp, dp)
        vfull(1,3) = cmplx(-0.01059518958225206741067_dp, -0.1309006429344304422436_dp, dp)
        vfull(2,3) = cmplx(0.3215421381504712846339_dp, 0.2287982935299258722364_dp, dp)
        vfull(3,3) = cmplx(-0.1167219496781501966877_dp, 0.9018817795985332886009_dp, dp)
        vinv(1,1) = cmplx(4.325579890063155351024_dp, 0.0_dp, dp)
        vinv(2,1) = cmplx(0.02068676158361160558803_dp, -2.313989198850846940326_dp, dp)
        vinv(3,1) = cmplx(0.02068676158361160558803_dp, 2.313989198850846940326_dp, dp)
        vinv(1,2) = cmplx(0.3391992518158098695428_dp, 0.0_dp, dp)
        vinv(2,2) = cmplx(1.425501667111347280050_dp, 0.002822901550679954898774_dp, dp)
        vinv(3,2) = cmplx(1.425501667111347280050_dp, -0.002822901550679954898774_dp, dp)
        vinv(1,3) = cmplx(0.5417705399358748711865_dp, 0.0_dp, dp)
        vinv(2,3) = cmplx(-0.3586328560840799230144_dp, 0.2178239493395099213638_dp, dp)
        vinv(3,3) = cmplx(-0.3586328560840799230144_dp, -0.2178239493395099213638_dp, dp)
        vr = real(vfull(:,1), dp)
        vc = vfull(:,2)
        vr_max = maxval(abs(vr))
        vc_max = maxval(abs(vc))
        basis_ready = .true.
    end subroutine ensure_basis

    subroutine setup_inverse(solver, inv)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(inout) :: inv(9,nx,ny)
        real(dp) :: f, m(3,3), c(3,3), det, key(12)
        integer :: i, j
        key = [theta, a_bar, c_bar, reshape(qm, [9])]
        if (all(key == key_inv)) return
        key_inv = key
        do j = 1, ny
            do i = 1, nx
                f = theta*modal_any(solver, i, j)
                m = f*qm
                m(1,1) = m(1,1)+1.0_dp; m(2,2) = m(2,2)+1.0_dp; m(3,3) = m(3,3)+1.0_dp
                c(1,1) = m(2,2)*m(3,3)-m(2,3)*m(3,2)
                c(1,2) = m(1,3)*m(3,2)-m(1,2)*m(3,3)
                c(1,3) = m(1,2)*m(2,3)-m(1,3)*m(2,2)
                c(2,1) = m(2,3)*m(3,1)-m(2,1)*m(3,3)
                c(2,2) = m(1,1)*m(3,3)-m(1,3)*m(3,1)
                c(2,3) = m(1,3)*m(2,1)-m(1,1)*m(2,3)
                c(3,1) = m(2,1)*m(3,2)-m(2,2)*m(3,1)
                c(3,2) = m(1,2)*m(3,1)-m(1,1)*m(3,2)
                c(3,3) = m(1,1)*m(2,2)-m(1,2)*m(2,1)
                det = m(1,1)*c(1,1)+m(1,2)*c(2,1)+m(1,3)*c(3,1)
                inv(1,i,j) = c(1,1)/det; inv(2,i,j) = c(1,2)/det; inv(3,i,j) = c(1,3)/det
                inv(4,i,j) = c(2,1)/det; inv(5,i,j) = c(2,2)/det; inv(6,i,j) = c(2,3)/det
                inv(7,i,j) = c(3,1)/det; inv(8,i,j) = c(3,2)/det; inv(9,i,j) = c(3,3)/det
            end do
        end do
    end subroutine setup_inverse

    subroutine setup_prec_real(solver, pr)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(inout) :: pr(nx,ny)
        real(dp) :: key(5)
        integer :: i, j
        key = [theta, a_bar, c_bar, lam_r, 0.0_dp]
        if (all(key == key_prec)) return
        key_prec = key
        do j = 1, ny
            do i = 1, nx
                pr(i,j) = 1.0_dp/(1.0_dp+theta*lam_r*modal_any(solver, i, j))
            end do
        end do
    end subroutine setup_prec_real

    subroutine setup_prec_complex(solver, pc)
        type(FracPDESolver2D), intent(in) :: solver
        complex(dp), intent(inout) :: pc(nx,ny)
        complex(dp) :: c
        real(dp) :: key(5)
        integer :: i, j
        key = [theta, a_bar, c_bar, real(lam_c, dp), aimag(lam_c)]
        if (all(key == key_c)) return
        key_c = key
        c = theta*lam_c
        do j = 1, ny
            do i = 1, nx
                pc(i,j) = 1.0_dp/(1.0_dp+c*modal_any(solver, i, j))
            end do
        end do
    end subroutine setup_prec_complex

    ! ---------------------------------------------------------------- operators and preconditioners
    ! FAST_DST_BODY_BEGIN (tools/make_trees.py replaces this block in the 3D tree)
    subroutine fast_dst(solver, x, y, wk)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: x(nx,ny)
        real(dp), intent(out) :: y(nx,ny)
        real(dp), intent(inout) :: wk(nx,ny)
        integer :: status
        call dst2_real_grid(solver%dst_plan%nx, solver%dst_plan%ny, x, y, wk, status)
        if (status /= DST_SUCCESS) krylov_failed = .true.
    end subroutine fast_dst

    real(dp) function modal_value(solver, i, j)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: i, j
        modal_value = a_bar*solver%dst_plan%mu(i)+c_bar*solver%dst_plan%nu(j)
    end function modal_value
    ! FAST_DST_BODY_END

    subroutine apply_g(solver, x, y)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: x(nx,ny)
        real(dp), intent(out) :: y(nx,ny)
        if (general_route) then
            call gen_op_apply(cur_op, x, y)
        else
            call apply_diffusion_divergence(solver, cur_d, x, y)
        end if
    end subroutine apply_g

    subroutine op_real(solver, x, y, w)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: x(nx,ny)
        real(dp), intent(out) :: y(nx,ny), w(nx,ny)
        real(dp) :: c
        call apply_g(solver, x, w)
        c = theta*lam_r
        y = x-c*w
    end subroutine op_real

    subroutine prec_real_apply(solver, x, y, pr, w, wk)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: x(nx,ny), pr(nx,ny)
        real(dp), intent(out) :: y(nx,ny), w(nx,ny)
        real(dp), intent(inout) :: wk(nx,ny)
        if (drift_scaled) then
            d_buf = x*d_inv
            call fast_dst(solver, d_buf, w, wk)
        else
            call fast_dst(solver, x, w, wk)
        end if
        w = pr*w
        call fast_dst(solver, w, y, wk)
        if (drift_scaled) y = y*d_field
    end subroutine prec_real_apply

    subroutine op_complex(solver, x, y, a1, a2, a3, a4)
        type(FracPDESolver2D), intent(in) :: solver
        complex(dp), intent(in) :: x(nx,ny)
        complex(dp), intent(out) :: y(nx,ny)
        real(dp), intent(out) :: a1(nx,ny), a2(nx,ny), a3(nx,ny), a4(nx,ny)
        complex(dp) :: c
        a1 = real(x, dp)
        a2 = aimag(x)
        call apply_g(solver, a1, a3)
        call apply_g(solver, a2, a4)
        c = theta*lam_c
        y = x-c*cmplx(a3, a4, dp)
    end subroutine op_complex

    subroutine prec_complex_apply(solver, x, y, pc, a1, a2, a3, a4, wk)
        type(FracPDESolver2D), intent(in) :: solver
        complex(dp), intent(in) :: x(nx,ny), pc(nx,ny)
        complex(dp), intent(out) :: y(nx,ny)
        real(dp), intent(out) :: a1(nx,ny), a2(nx,ny), a3(nx,ny), a4(nx,ny)
        real(dp), intent(inout) :: wk(nx,ny)
        a1 = real(x, dp)
        a2 = aimag(x)
        if (drift_scaled) then
            a1 = a1*d_inv
            a2 = a2*d_inv
        end if
        call fast_dst(solver, a1, a3, wk)
        call fast_dst(solver, a2, a4, wk)
        y = pc*cmplx(a3, a4, dp)
        a1 = real(y, dp)
        a2 = aimag(y)
        call fast_dst(solver, a1, a3, wk)
        call fast_dst(solver, a2, a4, wk)
        if (drift_scaled) then
            a3 = a3*d_field
            a4 = a4*d_field
        end if
        y = cmplx(a3, a4, dp)
    end subroutine prec_complex_apply

    subroutine op_coupled(solver, x, y, l)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: x(nx,ny,3)
        real(dp), intent(out) :: y(nx,ny,3), l(nx,ny,3)
        integer :: a, c, i, j
        real(dp) :: f(3,3)
        do c = 1, 3
            call apply_g(solver, x(:,:,c), l(:,:,c))
        end do
        ! Same three subtractions in increasing column order, no intermediate fields.
        f = theta*qm
        do a = 1, 3
            do j = 1, ny
                do i = 1, nx
                    y(i,j,a) = ((x(i,j,a)-f(a,1)*l(i,j,1))-f(a,2)*l(i,j,2))-f(a,3)*l(i,j,3)
                end do
            end do
        end do
    end subroutine op_coupled

    subroutine prec_coupled(solver, x, y, inv, h, wk)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: x(nx,ny,3), inv(9,nx,ny)
        real(dp), intent(out) :: y(nx,ny,3), h(nx,ny,3)
        real(dp), intent(inout) :: wk(nx,ny)
        integer :: c, i, j
        real(dp) :: h1, h2, h3v
        do c = 1, 3
            if (drift_scaled) then
                d_buf = x(:,:,c)*d_inv
                call fast_dst(solver, d_buf, h(:,:,c), wk)
            else
                call fast_dst(solver, x(:,:,c), h(:,:,c), wk)
            end if
        end do
        do j = 1, ny
            do i = 1, nx
                h1 = h(i,j,1); h2 = h(i,j,2); h3v = h(i,j,3)
                h(i,j,1) = inv(1,i,j)*h1+inv(2,i,j)*h2+inv(3,i,j)*h3v
                h(i,j,2) = inv(4,i,j)*h1+inv(5,i,j)*h2+inv(6,i,j)*h3v
                h(i,j,3) = inv(7,i,j)*h1+inv(8,i,j)*h2+inv(9,i,j)*h3v
            end do
        end do
        do c = 1, 3
            call fast_dst(solver, h(:,:,c), y(:,:,c), wk)
            if (drift_scaled) y(:,:,c) = y(:,:,c)*d_field
        end do
    end subroutine prec_coupled

    real(dp) function cmax(z)
        complex(dp), intent(in) :: z(nx,ny)
        real(dp) :: m
        integer :: i, j
        m = 0.0_dp
        do j = 1, ny
            do i = 1, nx
                m = max(m, real(z(i,j), dp)**2+aimag(z(i,j))**2)
            end do
        end do
        cmax = sqrt(m)
    end function cmax

    logical function any_nonzero2(x)
        real(dp), intent(in) :: x(nx,ny)
        any_nonzero2 = maxval(abs(x)) > 0.0_dp
    end function any_nonzero2

    ! ---------------------------------------------------------------- Krylov solves, from the start in x
    subroutine bicgstab_coupled(solver, rhs, x, tol, inv, r, rs0, p, v, s, t, phat, shat, l, h, wk, res)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: rhs(nx,ny,3), tol, inv(9,nx,ny)
        real(dp), intent(inout) :: x(nx,ny,3), wk(nx,ny)
        real(dp), intent(out) :: r(nx,ny,3), rs0(nx,ny,3), p(nx,ny,3), v(nx,ny,3), s(nx,ny,3), t(nx,ny,3), phat(nx,ny,3), &
            shat(nx,ny,3), l(nx,ny,3), h(nx,ny,3), res
        real(dp) :: alpha, beta, omega, rho, rho_old
        integer :: iter, restarted
        logical :: fresh
        res = huge(1.0_dp)
        if (maxval(abs(x)) > 0.0_dp) then
            call op_coupled(solver, x, t, l)
            r = rhs-t
        else
            r = rhs
        end if
        res = checked_max3(r)
        if (res <= tol) return
        rs0 = r; p = 0.0_dp; v = 0.0_dp
        alpha = 1.0_dp; omega = 1.0_dp; rho_old = 1.0_dp; fresh = .true.; restarted = 0
        do iter = 1, max_iter
            rho = sum(rs0*r)
            if (fresh) then
                p = r
                fresh = .false.
            else
                beta = (rho/rho_old)*(alpha/omega)
                p = r+beta*(p-omega*v)
            end if
            call prec_coupled(solver, p, phat, inv, h, wk)
            call op_coupled(solver, phat, v, l)
            alpha = rho/sum(rs0*v)
            if (.not. ieee_is_finite(alpha)) exit
            s = r-alpha*v
            its_used = iter
            if (maxval(abs(s)) <= tol) then
                x = x+alpha*phat
            else
                call prec_coupled(solver, s, shat, inv, h, wk)
                call op_coupled(solver, shat, t, l)
                omega = sum(t*s)/sum(t*t)
                if (.not. ieee_is_finite(omega)) exit
                x = x+alpha*phat+omega*shat
                r = s-omega*t
                if (maxval(abs(r)) > tol) then
                    rho_old = rho
                    cycle
                end if
            end if
            call op_coupled(solver, x, t, l)
            r = rhs-t
            res = checked_max3(r)
            if (res <= tol) return
            restarted = restarted+1
            if (restarted > MAX_RESTART) exit
            rs0 = r; fresh = .true.; alpha = 1.0_dp; omega = 1.0_dp; rho_old = 1.0_dp
        end do
        krylov_failed = .true.
    end subroutine bicgstab_coupled

    subroutine bicgstab_real(solver, rhs, tol, x, pr, w, wx, wk, r, rs0, p, v, s, t, phat, shat)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: rhs(nx,ny), tol, pr(nx,ny)
        real(dp), intent(inout) :: x(nx,ny), wk(nx,ny)
        real(dp), intent(out) :: w(nx,ny), wx(nx,ny), r(nx,ny), rs0(nx,ny), p(nx,ny), v(nx,ny), s(nx,ny), t(nx,ny), phat(nx,ny), &
            shat(nx,ny)
        real(dp) :: alpha, beta, omega, rho, rho_old
        integer :: iter, restarted
        logical :: fresh
        if (any_nonzero2(x)) then
            call op_real(solver, x, t, wx)
            r = rhs-t
        else
            r = rhs
        end if
        last_real_residual = checked_max2(r)
        if (last_real_residual <= tol) return
        rs0 = r; p = 0.0_dp; v = 0.0_dp
        alpha = 1.0_dp; omega = 1.0_dp; rho_old = 1.0_dp; fresh = .true.; restarted = 0
        do iter = 1, max_iter
            rho = sum(rs0*r)
            if (fresh) then
                p = r
                fresh = .false.
            else
                beta = (rho/rho_old)*(alpha/omega)
                p = r+beta*(p-omega*v)
            end if
            call prec_real_apply(solver, p, phat, pr, w, wk)
            call op_real(solver, phat, v, wx)
            alpha = rho/sum(rs0*v)
            if (.not. ieee_is_finite(alpha)) exit
            s = r-alpha*v
            its_used = iter
            if (maxval(abs(s)) <= tol) then
                x = x+alpha*phat
            else
                call prec_real_apply(solver, s, shat, pr, w, wk)
                call op_real(solver, shat, t, wx)
                omega = sum(t*s)/sum(t*t)
                if (.not. ieee_is_finite(omega)) exit
                x = x+alpha*phat+omega*shat
                r = s-omega*t
                if (maxval(abs(r)) > tol) then
                    rho_old = rho
                    cycle
                end if
            end if
            call op_real(solver, x, t, wx)
            r = rhs-t
            last_real_residual = checked_max2(r)
            if (last_real_residual <= tol) return
            restarted = restarted+1
            if (restarted > MAX_RESTART) exit
            rs0 = r; fresh = .true.; alpha = 1.0_dp; omega = 1.0_dp; rho_old = 1.0_dp
        end do
        krylov_failed = .true.
    end subroutine bicgstab_real

    subroutine cg_real(solver, rhs, tol, x, pr, w, wx, wk, r, z, p, q)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: rhs(nx,ny), tol, pr(nx,ny)
        real(dp), intent(inout) :: x(nx,ny), wk(nx,ny)
        real(dp), intent(out) :: w(nx,ny), wx(nx,ny), r(nx,ny), z(nx,ny), p(nx,ny), q(nx,ny)
        real(dp) :: alpha, rz, rz_new
        integer :: iter, restarted
        logical :: fresh
        if (any_nonzero2(x)) then
            call op_real(solver, x, q, wx)
            r = rhs-q
        else
            r = rhs
        end if
        last_real_residual = checked_max2(r)
        if (last_real_residual <= tol) return
        fresh = .true.; rz = 1.0_dp; restarted = 0
        do iter = 1, max_iter
            call prec_real_apply(solver, r, z, pr, w, wk)
            rz_new = sum(r*z)
            if (fresh) then
                p = z
                fresh = .false.
            else
                p = z+(rz_new/rz)*p
            end if
            rz = rz_new
            call op_real(solver, p, q, wx)
            alpha = rz/sum(p*q)
            if (.not. ieee_is_finite(alpha)) exit
            x = x+alpha*p
            r = r-alpha*q
            its_used = iter
            if (maxval(abs(r)) > tol) cycle
            call op_real(solver, x, q, wx)
            r = rhs-q
            last_real_residual = checked_max2(r)
            if (last_real_residual <= tol) return
            restarted = restarted+1
            if (restarted > MAX_RESTART) exit
            fresh = .true.
        end do
        krylov_failed = .true.
    end subroutine cg_real

    subroutine bicgstab_complex(solver, rhs, tol, x, pc, a1, a2, a3, a4, wk, r, rs0, p, v, s, t, phat, shat)
        type(FracPDESolver2D), intent(in) :: solver
        complex(dp), intent(in) :: rhs(nx,ny), pc(nx,ny)
        real(dp), intent(in) :: tol
        complex(dp), intent(inout) :: x(nx,ny)
        complex(dp), intent(out) :: r(nx,ny), rs0(nx,ny), p(nx,ny), v(nx,ny), s(nx,ny), t(nx,ny), phat(nx,ny), shat(nx,ny)
        real(dp), intent(out) :: a1(nx,ny), a2(nx,ny), a3(nx,ny), a4(nx,ny)
        real(dp), intent(inout) :: wk(nx,ny)
        complex(dp) :: alpha, beta, omega, rho, rho_old
        integer :: iter, restarted
        logical :: fresh
        if (cmax(x) > 0.0_dp) then
            call op_complex(solver, x, t, a1, a2, a3, a4)
            r = rhs-t
        else
            r = rhs
        end if
        if (cmax(r) <= tol) return
        rs0 = r; p = (0.0_dp, 0.0_dp); v = (0.0_dp, 0.0_dp)
        alpha = (1.0_dp, 0.0_dp); omega = (1.0_dp, 0.0_dp); rho_old = (1.0_dp, 0.0_dp); fresh = .true.; restarted = 0
        do iter = 1, max_iter
            rho = sum(conjg(rs0)*r)
            if (fresh) then
                p = r
                fresh = .false.
            else
                beta = (rho/rho_old)*(alpha/omega)
                p = r+beta*(p-omega*v)
            end if
            call prec_complex_apply(solver, p, phat, pc, a1, a2, a3, a4, wk)
            call op_complex(solver, phat, v, a1, a2, a3, a4)
            alpha = rho/sum(conjg(rs0)*v)
            if (.not. (ieee_is_finite(real(alpha, dp)) .and. ieee_is_finite(aimag(alpha)))) exit
            s = r-alpha*v
            its_used = iter
            if (cmax(s) <= tol) then
                x = x+alpha*phat
            else
                call prec_complex_apply(solver, s, shat, pc, a1, a2, a3, a4, wk)
                call op_complex(solver, shat, t, a1, a2, a3, a4)
                omega = sum(conjg(t)*s)/sum(conjg(t)*t)
                if (.not. (ieee_is_finite(real(omega, dp)) .and. ieee_is_finite(aimag(omega)))) exit
                x = x+alpha*phat+omega*shat
                r = s-omega*t
                if (cmax(r) > tol) then
                    rho_old = rho
                    cycle
                end if
            end if
            call op_complex(solver, x, t, a1, a2, a3, a4)
            r = rhs-t
            if (cmax(r) <= tol) return
            restarted = restarted+1
            if (restarted > MAX_RESTART) exit
            rs0 = r; fresh = .true.
            alpha = (1.0_dp, 0.0_dp); omega = (1.0_dp, 0.0_dp); rho_old = (1.0_dp, 0.0_dp)
        end do
        krylov_failed = .true.
    end subroutine bicgstab_complex

    subroutine cocg_complex(solver, rhs, tol, x, pc, a1, a2, a3, a4, wk, r, z, p, q)
        type(FracPDESolver2D), intent(in) :: solver
        complex(dp), intent(in) :: rhs(nx,ny), pc(nx,ny)
        real(dp), intent(in) :: tol
        complex(dp), intent(inout) :: x(nx,ny)
        complex(dp), intent(out) :: r(nx,ny), z(nx,ny), p(nx,ny), q(nx,ny)
        real(dp), intent(out) :: a1(nx,ny), a2(nx,ny), a3(nx,ny), a4(nx,ny)
        real(dp), intent(inout) :: wk(nx,ny)
        complex(dp) :: alpha, rz, rz_new
        integer :: iter, restarted
        logical :: fresh
        if (cmax(x) > 0.0_dp) then
            call op_complex(solver, x, q, a1, a2, a3, a4)
            r = rhs-q
        else
            r = rhs
        end if
        if (cmax(r) <= tol) return
        fresh = .true.; rz = (1.0_dp, 0.0_dp); restarted = 0
        do iter = 1, max_iter
            call prec_complex_apply(solver, r, z, pc, a1, a2, a3, a4, wk)
            rz_new = sum(r*z)
            if (fresh) then
                p = z
                fresh = .false.
            else
                p = z+(rz_new/rz)*p
            end if
            rz = rz_new
            call op_complex(solver, p, q, a1, a2, a3, a4)
            alpha = rz/sum(p*q)
            if (.not. (ieee_is_finite(real(alpha, dp)) .and. ieee_is_finite(aimag(alpha)))) exit
            x = x+alpha*p
            r = r-alpha*q
            its_used = iter
            if (cmax(r) > tol) cycle
            call op_complex(solver, x, q, a1, a2, a3, a4)
            r = rhs-q
            if (cmax(r) <= tol) return
            restarted = restarted+1
            if (restarted > MAX_RESTART) exit
            fresh = .true.
        end do
        krylov_failed = .true.
    end subroutine cocg_complex
end module fast_stage
