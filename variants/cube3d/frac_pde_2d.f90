!======================================================================
! 2D Fractional PDE Solver with ADI
!
! Performance improvements over original:
!   1. Pre-allocated work arrays (no per-step malloc/free)
!   2. Fused Laplacian: single nested loop for both x and y
!   3. Vectorised z-update with pre-computed rhs_z
!   4. OpenMP on implicit solves and Laplacian
!
! Public shifted-solver calls use separate read-only right-hand sides and
! writable outputs.  Those actual arrays, and any additional coefficient
! arrays, must not overlap one another or components of the solver object.
! State-owning time drivers satisfy this contract by solving into local
! candidates and committing only after a certified success.
!======================================================================
module frac_pde_2d
    use precision_mod
    use kernel_approx
    use tridiag_solver
    use dst_backend, only: DstPlan2D, dst_plan_init, dst_plan_destroy, &
                           dst2_real_out_of_place, DST_SUCCESS, DST_BAD_INPUT, &
                           DST_NONFINITE
    ! 3D port (cluster_3d_v1): flattened-cube operator and transforms.
    use grid3d_backend, only: grid3d_matches, grid3d_dst, grid3d_eigenvalue, &
                              grid3d_apply_diffusion, grid3d_h, GRID3D_SUCCESS, &
                              GRID3D_BAD_INPUT, &
                              grid3d_diffusion_running_bound, grid3d_diffusion_abs_apply, &
                              grid3d_diffusion_abs_norm
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none

    ! Common status values for iterative spatial solvers.  Existing callers
    ! that do not request a status remain source compatible.
    integer, parameter, public :: LINEAR_SOLVER_SUCCESS       = 0
    integer, parameter, public :: LINEAR_SOLVER_MAX_ITER      = 1
    integer, parameter, public :: LINEAR_SOLVER_BREAKDOWN     = 2
    integer, parameter, public :: LINEAR_SOLVER_NONFINITE     = 3
    integer, parameter, public :: LINEAR_SOLVER_INVALID_INPUT = 4
    integer, parameter, public :: LINEAR_SOLVER_ALLOCATION_FAILURE = 5

    integer, parameter, public :: VARIABLE_CG_WORKSPACE_SUCCESS = 0
    integer, parameter, public :: VARIABLE_CG_WORKSPACE_BAD_DIMENSIONS = 1
    integer, parameter, public :: VARIABLE_CG_WORKSPACE_ENTRY_LIMIT = 2
    integer, parameter, public :: VARIABLE_CG_WORKSPACE_ALLOCATION_FAILURE = 3
    integer, parameter, public :: VARIABLE_CG_WORKSPACE_SIZE_OVERFLOW = 4
    integer(int64), parameter, public :: VARIABLE_CG_WORKSPACE_FIELD_COUNT = 7_int64

    ! Reusable storage for the variable-coefficient CG solve.  Capacity
    ! changes are transactional: a failed reserve leaves every existing
    ! allocation and the generation counter unchanged.  The generation is
    ! incremented exactly once by a successful cold reserve, resize, or
    ! nontrivial clear; a same-size reserve and a redundant clear are no-ops.
    type, public :: VariableCGWorkspace
        private
        integer :: capacity_nx_ = 0
        integer :: capacity_ny_ = 0
        integer(int64) :: reserved_entries_ = 0_int64
        integer(int64) :: generation_ = 0_int64
        real(dp), allocatable :: r_(:,:), z_(:,:), p_(:,:), q_(:,:), operator_(:,:)
        real(dp), allocatable :: modal_(:,:), transform_(:,:)
    contains
        procedure, public :: reserve => variable_cg_workspace_reserve
        procedure, public :: clear => variable_cg_workspace_clear
        procedure, public :: query => variable_cg_workspace_query
        procedure, private :: ready => variable_cg_workspace_ready
    end type VariableCGWorkspace

    type :: FracPDESolver2D
        integer :: Nx = 0, Ny = 0, n_exp = 0, M_idx = 0, N_idx = 0
        logical :: kernel_modes_external = .false.
        real(dp) :: dx = 0.0_dp, dy = 0.0_dp, Lx = 0.0_dp, Ly = 0.0_dp
        real(dp) :: alpha_val = 0.0_dp, kernel_beta = 0.0_dp
        real(dp) :: epsilon_val = 0.0_dp, T_final_val = 0.0_dp
        real(dp) :: delta_val = 0.0_dp, h_kernel = 0.0_dp, t_current = 0.0_dp
        ! Provenance of the compressed memory variables.  False denotes the
        ! original/legacy representation; true denotes startup-subtracted
        ! remainder memory.  A state-owning path that does not implement the
        ! latter representation must reject it rather than silently clear it.
        ! Only initialization, an explicit IC reset, or finalization clears
        ! active provenance; a successful startup-aware driver commit sets it.
        logical :: startup_remainder_state = .false.
        real(dp), allocatable :: x_grid(:), y_grid(:)
        real(dp), allocatable :: c_coef(:), gam_coef(:)
        real(dp), allocatable :: u0_arr(:,:), u1_arr(:,:), u_current_arr(:,:)
        real(dp), allocatable :: z_arr(:,:,:)
        ! Pre-allocated work arrays (avoid per-step allocation)
        real(dp), allocatable :: w_denom(:)
        real(dp), allocatable :: w_rhs(:,:), w_ustar(:,:), w_Au(:,:)
        real(dp), allocatable :: w_residual(:,:), w_delta(:,:), w_uold(:,:)
        type(DstPlan2D) :: dst_plan
    end type FracPDESolver2D

    private :: finite_real_2d, frobenius_norm_real, require_subdiffusive_fixed_step
    private :: scaled_norm_real_2d, scaled_dot_real_2d, cg_scaled_breakdown
    private :: variable_cg_workspace_reserve, variable_cg_workspace_clear
    private :: variable_cg_workspace_query, variable_cg_workspace_ready
    private :: apply_shifted_dst_workspace

contains

    pure logical function variable_cg_workspace_ready(self, nx, ny) result(ready)
        class(VariableCGWorkspace), intent(in) :: self
        integer, intent(in), optional :: nx, ny

        ready = self%capacity_nx_ > 0 .and. self%capacity_ny_ > 0 .and. &
            allocated(self%r_) .and. allocated(self%z_) .and. &
            allocated(self%p_) .and. allocated(self%q_) .and. &
            allocated(self%operator_) .and. allocated(self%modal_) .and. &
            allocated(self%transform_)
        if (.not. ready) return
        ready = size(self%r_,1) == self%capacity_nx_ .and. &
            size(self%r_,2) == self%capacity_ny_ .and. &
            size(self%z_,1) == self%capacity_nx_ .and. &
            size(self%z_,2) == self%capacity_ny_ .and. &
            size(self%p_,1) == self%capacity_nx_ .and. &
            size(self%p_,2) == self%capacity_ny_ .and. &
            size(self%q_,1) == self%capacity_nx_ .and. &
            size(self%q_,2) == self%capacity_ny_ .and. &
            size(self%operator_,1) == self%capacity_nx_ .and. &
            size(self%operator_,2) == self%capacity_ny_ .and. &
            size(self%modal_,1) == self%capacity_nx_ .and. &
            size(self%modal_,2) == self%capacity_ny_ .and. &
            size(self%transform_,1) == self%capacity_nx_ .and. &
            size(self%transform_,2) == self%capacity_ny_
        if (.not. ready) return
        if (present(nx)) ready = ready .and. self%capacity_nx_ == nx
        if (present(ny)) ready = ready .and. self%capacity_ny_ == ny
    end function variable_cg_workspace_ready

    subroutine variable_cg_workspace_reserve(self, nx, ny, status, entry_limit)
        class(VariableCGWorkspace), intent(inout) :: self
        integer, intent(in) :: nx, ny
        integer, intent(out) :: status
        integer(int64), intent(in), optional :: entry_limit
        real(dp), allocatable :: new_r(:,:), new_z(:,:), new_p(:,:), new_q(:,:)
        real(dp), allocatable :: new_operator(:,:), new_modal(:,:), new_transform(:,:)
        integer(int64) :: nx64, ny64, grid_entries, required_entries, limit
        integer :: alloc_status

        status = VARIABLE_CG_WORKSPACE_BAD_DIMENSIONS
        if (nx < 1 .or. ny < 1) return
        nx64 = int(nx,int64)
        ny64 = int(ny,int64)
        if (nx64 > huge(0_int64)/ny64) then
            status = VARIABLE_CG_WORKSPACE_SIZE_OVERFLOW
            return
        end if
        grid_entries = nx64*ny64
        if (grid_entries > huge(0_int64)/VARIABLE_CG_WORKSPACE_FIELD_COUNT) then
            status = VARIABLE_CG_WORKSPACE_SIZE_OVERFLOW
            return
        end if
        required_entries = VARIABLE_CG_WORKSPACE_FIELD_COUNT*grid_entries
        limit = huge(0_int64)
        if (present(entry_limit)) then
            if (entry_limit < 0_int64) return
            limit = entry_limit
        end if
        if (required_entries > limit) then
            status = VARIABLE_CG_WORKSPACE_ENTRY_LIMIT
            return
        end if
        if (self%ready(nx,ny) .and. self%reserved_entries_ == required_entries) then
            status = VARIABLE_CG_WORKSPACE_SUCCESS
            return
        end if

        ! Allocate an entirely new bank first.  MOVE_ALLOC cannot fail, so
        ! committing only after this statement succeeds gives a strong
        ! reserve guarantee even when SELF already owns a valid workspace.
        allocate(new_r(nx,ny),new_z(nx,ny),new_p(nx,ny),new_q(nx,ny), &
                 new_operator(nx,ny),new_modal(nx,ny),new_transform(nx,ny), &
                 stat=alloc_status)
        if (alloc_status /= 0) then
            status = VARIABLE_CG_WORKSPACE_ALLOCATION_FAILURE
            return
        end if
        call move_alloc(new_r,self%r_)
        call move_alloc(new_z,self%z_)
        call move_alloc(new_p,self%p_)
        call move_alloc(new_q,self%q_)
        call move_alloc(new_operator,self%operator_)
        call move_alloc(new_modal,self%modal_)
        call move_alloc(new_transform,self%transform_)
        self%capacity_nx_ = nx
        self%capacity_ny_ = ny
        self%reserved_entries_ = required_entries
        if (self%generation_ < huge(0_int64)) self%generation_ = self%generation_+1_int64
        status = VARIABLE_CG_WORKSPACE_SUCCESS
    end subroutine variable_cg_workspace_reserve

    subroutine variable_cg_workspace_clear(self)
        class(VariableCGWorkspace), intent(inout) :: self
        logical :: changed

        changed = self%capacity_nx_ /= 0 .or. self%capacity_ny_ /= 0 .or. &
            self%reserved_entries_ /= 0_int64 .or. allocated(self%r_) .or. &
            allocated(self%z_) .or. allocated(self%p_) .or. &
            allocated(self%q_) .or. allocated(self%operator_) .or. &
            allocated(self%modal_) .or. allocated(self%transform_)
        if (allocated(self%r_)) deallocate(self%r_)
        if (allocated(self%z_)) deallocate(self%z_)
        if (allocated(self%p_)) deallocate(self%p_)
        if (allocated(self%q_)) deallocate(self%q_)
        if (allocated(self%operator_)) deallocate(self%operator_)
        if (allocated(self%modal_)) deallocate(self%modal_)
        if (allocated(self%transform_)) deallocate(self%transform_)
        self%capacity_nx_ = 0
        self%capacity_ny_ = 0
        self%reserved_entries_ = 0_int64
        if (changed .and. self%generation_ < huge(0_int64)) &
            self%generation_ = self%generation_+1_int64
    end subroutine variable_cg_workspace_clear

    subroutine variable_cg_workspace_query(self, nx, ny, reserved_entries, &
                                            generation, is_allocated)
        class(VariableCGWorkspace), intent(in) :: self
        integer, intent(out), optional :: nx, ny
        integer(int64), intent(out), optional :: reserved_entries, generation
        logical, intent(out), optional :: is_allocated

        if (present(nx)) nx = self%capacity_nx_
        if (present(ny)) ny = self%capacity_ny_
        if (present(reserved_entries)) reserved_entries = self%reserved_entries_
        if (present(generation)) generation = self%generation_
        if (present(is_allocated)) is_allocated = self%ready()
    end subroutine variable_cg_workspace_query

    pure logical function finite_real_2d(a)
        real(dp), intent(in) :: a(:,:)
        finite_real_2d = all(ieee_is_finite(a))
    end function finite_real_2d

    pure real(dp) function frobenius_norm_real(a) result(value)
        ! Scaled sum of squares, avoiding avoidable underflow/overflow in the
        ! breakdown tests.  The caller checks finiteness first.
        real(dp), intent(in) :: a(:,:)
        real(dp) :: scale, ssq, ax
        integer :: i, j

        scale = 0.0_dp
        ssq = 1.0_dp
        do j = 1, size(a,2)
            do i = 1, size(a,1)
                ax = abs(a(i,j))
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
        if (scale <= 0.0_dp) then
            value = 0.0_dp
        else
            value = scale*sqrt(ssq)
        end if
    end function frobenius_norm_real

    pure subroutine scaled_norm_real_2d(a, scale_a, norm_scaled, ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: scale_a, norm_scaled
        logical, intent(out) :: ok
        real(dp) :: entry
        integer :: i, j

        scale_a = 0.0_dp
        norm_scaled = 0.0_dp
        ok = .false.
        if (.not. finite_real_2d(a)) return
        scale_a = maxval(abs(a))
        if (scale_a <= 0.0_dp) then
            ok = .true.
            return
        end if
        do j = 1, size(a,2)
            do i = 1, size(a,1)
                entry = a(i,j)/scale_a
                norm_scaled = norm_scaled+entry*entry
            end do
        end do
        norm_scaled = sqrt(norm_scaled)
        ok = ieee_is_finite(norm_scaled)
    end subroutine scaled_norm_real_2d

    ! Return the dot product after separately scaling each field by its max
    ! norm.  The physical scales remain outside the accumulation, preventing
    ! a harmless rescaling of the right-hand side from overflowing or
    ! underflowing the CG geometry tests.
    pure subroutine scaled_dot_real_2d(a, b, scale_a, scale_b, value, ok)
        real(dp), intent(in) :: a(:,:), b(:,:), scale_a, scale_b
        real(dp), intent(out) :: value
        logical, intent(out) :: ok
        integer :: i, j

        value = 0.0_dp
        ok = .false.
        if (.not. finite_real_2d(a) .or. .not. finite_real_2d(b) .or. &
            .not. ieee_is_finite(scale_a) .or. &
            .not. ieee_is_finite(scale_b) .or. &
            scale_a < 0.0_dp .or. scale_b < 0.0_dp) return
        if (scale_a <= 0.0_dp .or. scale_b <= 0.0_dp) then
            ok = .true.
            return
        end if
        do j = 1, size(a,2)
            do i = 1, size(a,1)
                value = value+(a(i,j)/scale_a)*(b(i,j)/scale_b)
            end do
        end do
        ok = ieee_is_finite(value)
    end subroutine scaled_dot_real_2d

    pure logical function cg_scaled_breakdown(product_scaled, norm_a_scaled, &
                                               norm_b_scaled)
        real(dp), intent(in) :: product_scaled, norm_a_scaled, norm_b_scaled
        real(dp), parameter :: breakdown_factor = 100.0_dp*epsilon(1.0_dp)

        cg_scaled_breakdown = .true.
        if (.not. ieee_is_finite(product_scaled) .or. &
            .not. ieee_is_finite(norm_a_scaled) .or. &
            .not. ieee_is_finite(norm_b_scaled)) return
        if (norm_a_scaled <= 0.0_dp .or. norm_b_scaled <= 0.0_dp .or. &
            product_scaled <= 0.0_dp) return
        cg_scaled_breakdown = product_scaled/norm_a_scaled <= &
            breakdown_factor*norm_b_scaled
    end function cg_scaled_breakdown

    subroutine require_subdiffusive_fixed_step(self)
        type(FracPDESolver2D), intent(in) :: self

        if (self%alpha_val >= 1.0_dp) then
            error stop 'legacy Euler/BDF entry points require 0 < alpha < 1; use the diffusion-wave or Radau interface'
        end if
    end subroutine require_subdiffusive_fixed_step

    subroutine solver_init(self, Nx, Ny, alpha, epsilon, T_final, Lx_in, Ly_in, &
                           c_modes, gam_modes)
        type(FracPDESolver2D), intent(inout) :: self
        integer, intent(in) :: Nx, Ny
        real(dp), intent(in) :: alpha, epsilon, T_final
        real(dp), intent(in), optional :: Lx_in, Ly_in
        real(dp), intent(in), optional :: c_modes(:), gam_modes(:)
        real(dp), allocatable :: c_modes_copy(:), gam_modes_copy(:)
        integer :: i, j, dst_info, external_mode_count
        logical :: use_external_modes

        if (Nx < 1 .or. Ny < 1) then
            error stop 'solver_init: Nx and Ny must be positive'
        end if
        if (.not. ieee_is_finite(alpha) .or. .not. ieee_is_finite(epsilon) .or. &
            .not. ieee_is_finite(T_final)) then
            error stop 'solver_init: alpha, epsilon, and T_final must be finite'
        end if
        if (alpha <= 0.0d0 .or. alpha >= 2.0d0 .or. &
            abs(alpha - 1.0d0) < 100.0d0*spacing(1.0d0)) then
            error stop 'solver_init: alpha must lie in (0,1) or (1,2)'
        end if
        if (epsilon <= 0.0_dp .or. epsilon >= 1.0_dp) then
            error stop 'solver_init: epsilon must lie in (0,1)'
        end if
        if (T_final <= 0.0_dp) then
            error stop 'solver_init: T_final must be positive'
        end if

        if (present(c_modes) .neqv. present(gam_modes)) then
            error stop 'solver_init: c_modes and gam_modes must be supplied together'
        end if
        use_external_modes = present(c_modes)
        external_mode_count = 0
        if (use_external_modes) then
            if (size(c_modes) < 1 .or. size(c_modes) /= size(gam_modes)) then
                error stop 'solver_init: external kernel arrays must have the same positive size'
            end if
            if (.not. all(ieee_is_finite(c_modes)) .or. &
                .not. all(ieee_is_finite(gam_modes)) .or. &
                any(c_modes <= 0.0_dp) .or. any(gam_modes <= 0.0_dp)) then
                error stop 'solver_init: external kernel modes must be finite and positive'
            end if
            ! Preserve the validated inputs before tearing down any existing
            ! allocation owned by the solver.
            external_mode_count = size(c_modes)
            allocate(c_modes_copy(external_mode_count), &
                     gam_modes_copy(external_mode_count))
            c_modes_copy = c_modes
            gam_modes_copy = gam_modes
        end if

        if (allocated(self%x_grid)) call solver_finalize(self)
        self%Nx = Nx
        self%Ny = Ny
        self%alpha_val = alpha
        if (alpha < 1.0d0) then
            self%kernel_beta = alpha
        else
            self%kernel_beta = alpha - 1.0d0
        end if
        self%epsilon_val = epsilon
        self%T_final_val = T_final

        if (present(Lx_in)) then
            self%Lx = Lx_in
        else
            self%Lx = 1.0d0
        end if

        if (present(Ly_in)) then
            self%Ly = Ly_in
        else
            self%Ly = 1.0d0
        end if

        if (.not. ieee_is_finite(self%Lx) .or. .not. ieee_is_finite(self%Ly) .or. &
            self%Lx <= 0.0_dp .or. self%Ly <= 0.0_dp) then
            error stop 'solver_init: domain lengths must be finite and positive'
        end if

        self%dx = self%Lx / dble(Nx + 1)
        self%dy = self%Ly / dble(Ny + 1)
        if (grid3d_matches(Nx,Ny)) then
            ! 3D port: the flattened cube needs dy == dz == dx == grid3d_h.
            ! The shared 2D plan is kept only as a small (Nx x Nx) placeholder
            ! so that the unchanged validity checks pass cheaply; every
            ! transform on the 3D path goes through grid3d_dst.
            ! (The argument named epsilon hides the intrinsic; use spacing.)
            if (abs(self%dx-grid3d_h) > 16.0_dp*spacing(grid3d_h) .or. &
                abs(self%dy-grid3d_h) > 16.0_dp*spacing(grid3d_h)) &
                error stop 'solver_init: 3D grid spacing does not match grid3d_h'
            call dst_plan_init(self%dst_plan,Nx,Nx,self%dx,self%dy,dst_info)
        else
            call dst_plan_init(self%dst_plan,Nx,Ny,self%dx,self%dy,dst_info)
        end if
        if (dst_info /= DST_SUCCESS) then
            error stop 'solver_init: failed to construct the shared DST plan'
        end if

        allocate(self%x_grid(Nx), self%y_grid(Ny))
        do i = 1, Nx
            self%x_grid(i) = dble(i) * self%dx
        end do
        do j = 1, Ny
            self%y_grid(j) = dble(j) * self%dy
        end do

        if (use_external_modes) then
            self%n_exp = external_mode_count
            call move_alloc(c_modes_copy,self%c_coef)
            call move_alloc(gam_modes_copy,self%gam_coef)
            self%delta_val = 0.0_dp
            self%h_kernel = 0.0_dp
            self%M_idx = 0
            self%N_idx = self%n_exp
            self%kernel_modes_external = .true.
        else
            call compute_kernel_params(self%kernel_beta, epsilon, T_final, &
                                       self%delta_val, self%h_kernel, &
                                       self%M_idx, self%N_idx, &
                                       self%n_exp, self%c_coef, self%gam_coef)
            self%kernel_modes_external = .false.
        end if

        if (self%n_exp < 1 .or. .not. all(ieee_is_finite(self%c_coef)) .or. &
            .not. all(ieee_is_finite(self%gam_coef)) .or. &
            any(self%c_coef <= 0.0_dp) .or. any(self%gam_coef <= 0.0_dp)) then
            error stop 'solver_init: kernel construction returned invalid modes'
        end if

        if (self%kernel_modes_external) then
            write(*,'(A,I6,A)') '  Kernel: ', self%n_exp, &
                ' externally supplied positive exponentials'
        else
            write(*,'(A,I6,A,I6,A,I6,A)') '  Kernel: ', self%n_exp, &
                ' exponentials (M=', self%M_idx, ', N=', self%N_idx, ')'
        end if

        ! Main state arrays
        allocate(self%u0_arr(Nx, Ny), self%u1_arr(Nx, Ny), &
                 self%u_current_arr(Nx, Ny))
        allocate(self%z_arr(self%n_exp, Nx, Ny))

        ! Pre-allocate work arrays (pooled, reused every step)
        allocate(self%w_denom(self%n_exp))
        allocate(self%w_rhs(Nx, Ny))
        allocate(self%w_ustar(Nx, Ny))
        allocate(self%w_Au(Nx, Ny))
        allocate(self%w_residual(Nx, Ny))
        allocate(self%w_delta(Nx, Ny))
        allocate(self%w_uold(Nx, Ny))

        self%u0_arr = 0.0d0
        self%u1_arr = 0.0d0
        self%u_current_arr = 0.0d0
        self%z_arr = 0.0d0
        self%t_current = 0.0d0
        self%startup_remainder_state = .false.

    end subroutine solver_init

    subroutine solver_set_ic(self, u0, u1)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: u0(self%Nx, self%Ny)
        real(dp), intent(in), optional :: u1(self%Nx, self%Ny)

        if (.not. finite_real_2d(u0)) error stop 'solver_set_ic: u0 must be finite'
        if (present(u1)) then
            if (.not. finite_real_2d(u1)) error stop 'solver_set_ic: u1 must be finite'
        end if
        self%u0_arr = u0
        self%u_current_arr = u0
        if (present(u1)) then
            self%u1_arr = u1
        else
            self%u1_arr = 0.0d0
        end if
        self%z_arr = 0.0d0
        self%t_current = 0.0d0
        self%startup_remainder_state = .false.

    end subroutine solver_set_ic

    !------------------------------------------------------------------
    ! Fused Laplacian: single nested loop computes both ∂²/∂x² + ∂²/∂y²
    ! with boundary handling (homogeneous Dirichlet).
    !------------------------------------------------------------------
    subroutine apply_laplacian(self, u, Au)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: u(self%Nx, self%Ny)
        real(dp), intent(out) :: Au(self%Nx, self%Ny)

        real(dp) :: ax, ay
        integer :: i, j, Nx, Ny

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'apply_laplacian: 2D-only routine called in 3D mode'
        Nx = self%Nx
        Ny = self%Ny
        ax = 1.0d0 / (self%dx * self%dx)
        ay = 1.0d0 / (self%dy * self%dy)

        Au = 0.0_dp
        if (Nx == 1) then
            Au(1,:) = -2.0_dp*ax*u(1,:)
        else
            !$omp parallel do private(i, j)
            do j = 1, Ny
                Au(1,j) = ax*(u(2,j)-2.0_dp*u(1,j))
                do i = 2, Nx-1
                    Au(i,j) = ax*(u(i+1,j)-2.0_dp*u(i,j)+u(i-1,j))
                end do
                Au(Nx,j) = ax*(-2.0_dp*u(Nx,j)+u(Nx-1,j))
            end do
            !$omp end parallel do
        end if

        if (Ny == 1) then
            Au(:,1) = Au(:,1)-2.0_dp*ay*u(:,1)
        else
            !$omp parallel do private(i, j)
            do i = 1, Nx
                Au(i,1) = Au(i,1)+ay*(u(i,2)-2.0_dp*u(i,1))
                do j = 2, Ny-1
                    Au(i,j) = Au(i,j)+ay*(u(i,j+1)-2.0_dp*u(i,j)+u(i,j-1))
                end do
                Au(i,Ny) = Au(i,Ny)+ay*(-2.0_dp*u(i,Ny)+u(i,Ny-1))
            end do
            !$omp end parallel do
        end if

    end subroutine apply_laplacian

    subroutine solve_implicit_x(self, coeff, rhs, u, info)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: coeff
        real(dp), intent(in) :: rhs(self%Nx, self%Ny)
        real(dp), intent(out) :: u(self%Nx, self%Ny)
        integer, intent(out), optional :: info
        integer :: j, line_info, status

        u = 0.0_dp
        status = LINEAR_SOLVER_SUCCESS
        if (.not. ieee_is_finite(coeff) .or. coeff < 0.0_dp .or. &
            .not. finite_real_2d(rhs)) then
            if (.not. finite_real_2d(rhs)) then
                status = LINEAR_SOLVER_NONFINITE
            else
                status = LINEAR_SOLVER_INVALID_INPUT
            end if
            if (present(info)) info = status
            return
        end if

        !$omp parallel do private(j,line_info) reduction(max:status)
        do j = 1, self%Ny
            call solve_implicit_1d(self%Nx, self%dx, coeff, rhs(:,j), u(:,j), line_info)
            if (line_info < 0) then
                status = max(status, LINEAR_SOLVER_NONFINITE)
            else if (line_info > 0) then
                status = max(status, LINEAR_SOLVER_BREAKDOWN)
            end if
        end do
        !$omp end parallel do
        if (present(info)) info = status

    end subroutine solve_implicit_x

    subroutine solve_implicit_y(self, coeff, rhs, u, info)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: coeff
        real(dp), intent(in) :: rhs(self%Nx, self%Ny)
        real(dp), intent(out) :: u(self%Nx, self%Ny)
        integer, intent(out), optional :: info
        integer :: i, line_info, status

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'solve_implicit_y: 2D-only routine called in 3D mode'
        u = 0.0_dp
        status = LINEAR_SOLVER_SUCCESS
        if (.not. ieee_is_finite(coeff) .or. coeff < 0.0_dp .or. &
            .not. finite_real_2d(rhs)) then
            if (.not. finite_real_2d(rhs)) then
                status = LINEAR_SOLVER_NONFINITE
            else
                status = LINEAR_SOLVER_INVALID_INPUT
            end if
            if (present(info)) info = status
            return
        end if

        !$omp parallel do private(i,line_info) reduction(max:status)
        do i = 1, self%Nx
            call solve_implicit_1d(self%Ny, self%dy, coeff, rhs(i,:), u(i,:), line_info)
            if (line_info < 0) then
                status = max(status, LINEAR_SOLVER_NONFINITE)
            else if (line_info > 0) then
                status = max(status, LINEAR_SOLVER_BREAKDOWN)
            end if
        end do
        !$omp end parallel do
        if (present(info)) info = status

    end subroutine solve_implicit_y

    !------------------------------------------------------------------
    ! Implicit Euler + direct ADI (single sweep)
    ! Uses pre-allocated work arrays.
    !------------------------------------------------------------------
    subroutine step_euler_adi(self, dt, f_new, u_new)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)

        real(dp) :: c_hat
        integer :: k

        call require_subdiffusive_fixed_step(self)
        self%w_denom = 1.0d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        self%w_rhs = self%u0_arr
        do k = 1, self%n_exp
            self%w_rhs = self%w_rhs + (self%c_coef(k) / self%w_denom(k)) * self%z_arr(k, :, :)
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        call solve_implicit_x(self, c_hat, self%w_rhs, self%w_ustar)
        call solve_implicit_y(self, c_hat, self%w_ustar, u_new)

        ! Update z: z_k = (z_k + dt*(Au + f)) / denom_k
        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new   ! rhs_z = Au + f
        do k = 1, self%n_exp
            self%z_arr(k, :, :) = (self%z_arr(k, :, :) + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt

    end subroutine step_euler_adi

    !------------------------------------------------------------------
    ! Implicit Euler + iterative ADI refinement
    !------------------------------------------------------------------
    subroutine step_euler_adi_iter(self, dt, f_new, u_new, tol, max_iter, n_iter)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt, tol
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter

        real(dp) :: c_hat, diff
        integer :: k, iter

        call require_subdiffusive_fixed_step(self)
        self%w_denom = 1.0d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build rhs_base (store in w_residual as persistent copy)
        self%w_residual = self%u0_arr
        do k = 1, self%n_exp
            self%w_residual = self%w_residual &
                + (self%c_coef(k) / self%w_denom(k)) * self%z_arr(k, :, :)
        end do
        self%w_residual = self%w_residual + c_hat * f_new

        ! Initial guess: single ADI sweep
        call solve_implicit_x(self, c_hat, self%w_residual, self%w_ustar)
        call solve_implicit_y(self, c_hat, self%w_ustar, u_new)

        ! Iterate to remove splitting error
        do iter = 1, max_iter
            self%w_uold = u_new
            call apply_laplacian(self, self%w_uold, self%w_Au)
            ! rhs = rhs_base - (u_old - c_hat * Au)
            self%w_rhs = self%w_residual - (self%w_uold - c_hat * self%w_Au)

            call solve_implicit_x(self, c_hat, self%w_rhs, self%w_ustar)
            call solve_implicit_y(self, c_hat, self%w_ustar, self%w_delta)

            u_new = self%w_uold + self%w_delta

            diff = maxval(abs(self%w_delta))
            if (diff < tol) exit
        end do
        n_iter = min(iter, max_iter)

        ! Update z
        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k, :, :) = (self%z_arr(k, :, :) + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt

    end subroutine step_euler_adi_iter

    !------------------------------------------------------------------
    ! BDF2 + direct ADI
    !------------------------------------------------------------------
    subroutine step_bdf2_adi(self, dt, f_new, z_prev, u_new, z_prev_out)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%n_exp, self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%n_exp, self%Nx, self%Ny)

        real(dp) :: c_hat
        integer :: k

        call require_subdiffusive_fixed_step(self)
        self%w_denom = 1.5d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        self%w_rhs = self%u0_arr
        do k = 1, self%n_exp
            self%w_rhs = self%w_rhs &
                + (self%c_coef(k) * 2.0d0 / self%w_denom(k)) * self%z_arr(k, :, :) &
                - (self%c_coef(k) * 0.5d0 / self%w_denom(k)) * z_prev(k, :, :)
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        call solve_implicit_x(self, c_hat, self%w_rhs, self%w_ustar)
        call solve_implicit_y(self, c_hat, self%w_ustar, u_new)

        z_prev_out = self%z_arr

        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k, :, :) = (2.0d0 * self%z_arr(k, :, :) - 0.5d0 * z_prev(k, :, :) &
                              + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt

    end subroutine step_bdf2_adi

    !------------------------------------------------------------------
    ! BDF2 + iterative ADI refinement
    !------------------------------------------------------------------
    subroutine step_bdf2_adi_iter(self, dt, f_new, z_prev, u_new, z_prev_out, &
                                   tol, max_iter, n_iter)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt, tol
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%n_exp, self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%n_exp, self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter

        real(dp) :: c_hat, diff
        integer :: k, iter

        call require_subdiffusive_fixed_step(self)
        self%w_denom = 1.5d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build rhs_base (store in w_residual)
        self%w_residual = self%u0_arr
        do k = 1, self%n_exp
            self%w_residual = self%w_residual &
                + (self%c_coef(k) * 2.0d0 / self%w_denom(k)) * self%z_arr(k, :, :) &
                - (self%c_coef(k) * 0.5d0 / self%w_denom(k)) * z_prev(k, :, :)
        end do
        self%w_residual = self%w_residual + c_hat * f_new

        ! Initial guess
        call solve_implicit_x(self, c_hat, self%w_residual, self%w_ustar)
        call solve_implicit_y(self, c_hat, self%w_ustar, u_new)

        ! Iterate
        do iter = 1, max_iter
            self%w_uold = u_new
            call apply_laplacian(self, self%w_uold, self%w_Au)
            self%w_rhs = self%w_residual - (self%w_uold - c_hat * self%w_Au)

            call solve_implicit_x(self, c_hat, self%w_rhs, self%w_ustar)
            call solve_implicit_y(self, c_hat, self%w_ustar, self%w_delta)

            u_new = self%w_uold + self%w_delta

            diff = maxval(abs(self%w_delta))
            if (diff < tol) exit
        end do
        n_iter = min(iter, max_iter)

        z_prev_out = self%z_arr

        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k, :, :) = (2.0d0 * self%z_arr(k, :, :) - 0.5d0 * z_prev(k, :, :) &
                              + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt

    end subroutine step_bdf2_adi_iter

    !==================================================================
    ! Utility: compute effective coefficient chat for given dt and
    ! time-integrator type ('E' = Euler, 'B' = BDF2).
    !==================================================================
    function compute_chat(self, dt, method) result(c_hat)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        character(len=1), intent(in) :: method
        real(dp) :: c_hat
        real(dp) :: base
        integer :: k

        call require_subdiffusive_fixed_step(self)
        if (method == 'B' .or. method == 'b') then
            base = 1.5d0
        else
            base = 1.0d0
        end if
        self%w_denom = base + dt * self%gam_coef
        c_hat = 0.0d0
        do k = 1, self%n_exp
            c_hat = c_hat + self%c_coef(k) * dt / self%w_denom(k)
        end do
    end function compute_chat

    !==================================================================
    ! Compute sharp spectral radius rho(M) of the ADI iteration matrix.
    !
    ! M = P^{-1} chat^2 A_x A_y, where P = (I - chat A_x)(I - chat A_y)
    ! Eigenvalues: lambda_{jk} = chat^2 |mu_j||nu_k| / ((1+chat|mu_j|)(1+chat|nu_k|))
    ! Maximum at highest frequencies j=Nx, k=Ny.
    !==================================================================
    function compute_spectral_radius(self, c_hat) result(rho)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: c_hat
        real(dp) :: rho
        real(dp) :: mu_max, nu_max

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'compute_spectral_radius: 2D-only routine called in 3D mode'
        mu_max = 4.0d0 / (self%dx * self%dx) &
               * sin(dble(self%Nx) * PI / (2.0d0 * dble(self%Nx + 1)))**2
        nu_max = 4.0d0 / (self%dy * self%dy) &
               * sin(dble(self%Ny) * PI / (2.0d0 * dble(self%Ny + 1)))**2

        rho = c_hat**2 * mu_max * nu_max &
            / ((1.0d0 + c_hat * mu_max) * (1.0d0 + c_hat * nu_max))
    end function compute_spectral_radius

    !==================================================================
    ! Solve (I - chat * Delta_h) u = b  via PCG with ADI preconditioner.
    !
    ! Preconditioner: P = (I - chat A_x)(I - chat A_y)
    ! The system operator B = I - chat A  is SPD, and P is SPD,
    ! so PCG is applicable and optimal in the B-norm.
    !
    ! If requested, INFO uses the LINEAR_SOLVER_* values above and
    ! FINAL_RESIDUAL is ||b-Bu||_inf/max(||b||_inf,tiny), recomputed from B.
    ! The stopping test is ||b-Bu||_inf <= atol + tol*||b||_inf; atol defaults
    ! to zero, preserving the historical relative-tolerance interface.
    !
    ! Work arrays are allocated locally (4 x Nx x Ny).
    !==================================================================
    subroutine solve_adi_pcg(self, c_hat, b, u, tol, max_iter, n_iter, &
                             info, final_residual, atol)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in)  :: c_hat, tol
        real(dp), intent(in)  :: b(self%Nx, self%Ny)
        real(dp), intent(out) :: u(self%Nx, self%Ny)
        integer, intent(in)   :: max_iter
        integer, intent(out)  :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual
        real(dp), intent(in), optional :: atol

        real(dp), allocatable :: r(:,:), z(:,:), p(:,:), q(:,:)
        real(dp) :: rz, rz_new, alpha_cg, beta_cg, pq
        real(dp) :: r_abs, b_norm, b_scale, stop_abs, atol_eff, final_rel
        real(dp) :: p_norm, q_norm, r_norm_2, z_norm, breakdown_factor
        integer :: iter, Nx, Ny, status, line_info

        Nx = self%Nx; Ny = self%Ny
        u = 0.0_dp
        n_iter = 0
        status = LINEAR_SOLVER_SUCCESS
        final_rel = huge(1.0_dp)
        atol_eff = 0.0_dp
        if (present(atol)) atol_eff = atol
        stop_abs = 0.0_dp
        b_norm = 0.0_dp
        b_scale = tiny(1.0_dp)
        breakdown_factor = 100.0_dp*epsilon(1.0_dp)

        if (.not. ieee_is_finite(c_hat) .or. c_hat < 0.0_dp .or. &
            .not. ieee_is_finite(tol) .or. tol < 0.0_dp .or. &
            .not. ieee_is_finite(atol_eff) .or. atol_eff < 0.0_dp .or. &
            max_iter < 0) then
            status = LINEAR_SOLVER_INVALID_INPUT
            goto 900
        end if
        if (.not. finite_real_2d(b)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 900
        end if

        allocate(r(Nx,Ny), z(Nx,Ny), p(Nx,Ny), q(Nx,Ny))
        b_norm = maxval(abs(b))
        b_scale = max(b_norm, tiny(1.0_dp))
        stop_abs = atol_eff + tol*b_norm
        if (.not. ieee_is_finite(stop_abs)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if

        ! Initial guess: u = P^{-1} b  (single direct ADI sweep)
        call solve_implicit_x(self, c_hat, b, self%w_ustar, line_info)
        if (line_info /= LINEAR_SOLVER_SUCCESS) then
            status = line_info
            goto 800
        end if
        call solve_implicit_y(self, c_hat, self%w_ustar, u, line_info)
        if (line_info /= LINEAR_SOLVER_SUCCESS) then
            status = line_info
            goto 800
        end if
        if (.not. finite_real_2d(u)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if

        ! Initial true residual r = b - (I - chat*A)u.
        call apply_laplacian(self, u, self%w_Au)
        r = b - u + c_hat * self%w_Au
        if (.not. finite_real_2d(r)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        r_abs = maxval(abs(r))
        final_rel = r_abs/b_scale
        if (r_abs <= stop_abs) goto 800

        ! z = P^{-1} r
        call solve_implicit_x(self, c_hat, r, self%w_ustar, line_info)
        if (line_info /= LINEAR_SOLVER_SUCCESS) then
            status = line_info
            goto 800
        end if
        call solve_implicit_y(self, c_hat, self%w_ustar, z, line_info)
        if (line_info /= LINEAR_SOLVER_SUCCESS) then
            status = line_info
            goto 800
        end if
        if (.not. finite_real_2d(z)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if

        p = z
        rz = sum(r * z)
        r_norm_2 = frobenius_norm_real(r)
        z_norm = frobenius_norm_real(z)
        if (.not. ieee_is_finite(rz)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        if (r_norm_2 <= 0.0_dp .or. z_norm <= 0.0_dp .or. rz <= 0.0_dp .or. &
            rz/r_norm_2 <= breakdown_factor*z_norm) then
            status = LINEAR_SOLVER_BREAKDOWN
            goto 800
        end if

        status = LINEAR_SOLVER_MAX_ITER
        do iter = 1, max_iter
            n_iter = iter - 1
            ! q = (I - chat*A) p = p - chat*Ap
            call apply_laplacian(self, p, self%w_Au)
            q = p - c_hat * self%w_Au
            if (.not. finite_real_2d(q)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            pq = sum(p * q)
            p_norm = frobenius_norm_real(p)
            q_norm = frobenius_norm_real(q)
            if (.not. ieee_is_finite(pq)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (p_norm <= 0.0_dp .or. q_norm <= 0.0_dp .or. pq <= 0.0_dp .or. &
                pq/p_norm <= breakdown_factor*q_norm) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            alpha_cg = rz / pq
            if (.not. ieee_is_finite(alpha_cg)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            u = u + alpha_cg * p
            r = r - alpha_cg * q
            n_iter = iter
            if (.not. finite_real_2d(u) .or. .not. finite_real_2d(r)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            r_abs = maxval(abs(r))
            if (r_abs <= stop_abs) then
                ! Recursive residuals can drift.  Success is allowed only
                ! after replacing r by the original-system residual.
                call apply_laplacian(self, u, self%w_Au)
                r = b - u + c_hat*self%w_Au
                if (.not. finite_real_2d(r)) then
                    status = LINEAR_SOLVER_NONFINITE
                    exit
                end if
                r_abs = maxval(abs(r))
                if (r_abs <= stop_abs) then
                    status = LINEAR_SOLVER_SUCCESS
                    exit
                end if
            end if

            ! z = P^{-1} r
            call solve_implicit_x(self, c_hat, r, self%w_ustar, line_info)
            if (line_info /= LINEAR_SOLVER_SUCCESS) then
                status = line_info
                exit
            end if
            call solve_implicit_y(self, c_hat, self%w_ustar, z, line_info)
            if (line_info /= LINEAR_SOLVER_SUCCESS) then
                status = line_info
                exit
            end if
            if (.not. finite_real_2d(z)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            rz_new = sum(r * z)
            r_norm_2 = frobenius_norm_real(r)
            z_norm = frobenius_norm_real(z)
            if (.not. ieee_is_finite(rz_new)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (r_norm_2 <= 0.0_dp .or. z_norm <= 0.0_dp .or. rz_new <= 0.0_dp .or. &
                rz_new/r_norm_2 <= breakdown_factor*z_norm) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            beta_cg = rz_new / rz
            if (.not. ieee_is_finite(beta_cg)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            rz = rz_new

            p = z + beta_cg * p
        end do

800     continue
        ! Return a recomputed original-system residual on every finite exit,
        ! including iteration exhaustion and scalar breakdown.
        if (allocated(r) .and. finite_real_2d(u)) then
            call apply_laplacian(self, u, self%w_Au)
            r = b - u + c_hat*self%w_Au
            if (finite_real_2d(r)) then
                r_abs = maxval(abs(r))
                final_rel = r_abs/b_scale
                if (r_abs <= stop_abs .and. status /= LINEAR_SOLVER_INVALID_INPUT .and. &
                    status /= LINEAR_SOLVER_NONFINITE) status = LINEAR_SOLVER_SUCCESS
            else
                final_rel = huge(1.0_dp)
                status = LINEAR_SOLVER_NONFINITE
            end if
        end if

900     continue
        if (present(info)) info = status
        if (present(final_residual)) final_residual = final_rel
        if (allocated(r)) deallocate(r, z, p, q)
    end subroutine solve_adi_pcg

    !------------------------------------------------------------------
    ! Implicit Euler + PCG-accelerated iterative ADI
    !------------------------------------------------------------------
    subroutine step_euler_adi_pcg(self, dt, f_new, u_new, tol, max_iter, n_iter, &
                                  info, final_residual, atol)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt, tol
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual
        real(dp), intent(in), optional :: atol

        real(dp) :: c_hat, residual_value, atol_value
        integer :: k, solve_info

        call require_subdiffusive_fixed_step(self)
        atol_value = 0.0_dp
        if (present(atol)) atol_value = atol
        self%w_denom = 1.0d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build RHS
        self%w_residual = self%u0_arr
        do k = 1, self%n_exp
            self%w_residual = self%w_residual &
                + (self%c_coef(k) / self%w_denom(k)) * self%z_arr(k, :, :)
        end do
        self%w_residual = self%w_residual + c_hat * f_new

        ! Solve via PCG
        call solve_adi_pcg(self, c_hat, self%w_residual, u_new, tol, max_iter, n_iter, &
                            solve_info, residual_value, atol_value)
        if (present(info)) info = solve_info
        if (present(final_residual)) final_residual = residual_value
        if (solve_info /= LINEAR_SOLVER_SUCCESS) then
            if (.not. present(info)) error stop 'step_euler_adi_pcg: spatial solve failed'
            return
        end if

        ! Update z
        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k, :, :) = (self%z_arr(k, :, :) + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt
    end subroutine step_euler_adi_pcg

    !------------------------------------------------------------------
    ! BDF2 + PCG-accelerated iterative ADI
    !------------------------------------------------------------------
    subroutine step_bdf2_adi_pcg(self, dt, f_new, z_prev, u_new, z_prev_out, &
                                  tol, max_iter, n_iter, info, final_residual, atol)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt, tol
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%n_exp, self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%n_exp, self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual
        real(dp), intent(in), optional :: atol

        real(dp) :: c_hat, residual_value, atol_value
        integer :: k, solve_info

        call require_subdiffusive_fixed_step(self)
        atol_value = 0.0_dp
        if (present(atol)) atol_value = atol
        z_prev_out = self%z_arr
        self%w_denom = 1.5d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build RHS
        self%w_residual = self%u0_arr
        do k = 1, self%n_exp
            self%w_residual = self%w_residual &
                + (self%c_coef(k) * 2.0d0 / self%w_denom(k)) * self%z_arr(k, :, :) &
                - (self%c_coef(k) * 0.5d0 / self%w_denom(k)) * z_prev(k, :, :)
        end do
        self%w_residual = self%w_residual + c_hat * f_new

        ! Solve via PCG
        call solve_adi_pcg(self, c_hat, self%w_residual, u_new, tol, max_iter, n_iter, &
                            solve_info, residual_value, atol_value)
        if (present(info)) info = solve_info
        if (present(final_residual)) final_residual = residual_value
        if (solve_info /= LINEAR_SOLVER_SUCCESS) then
            if (.not. present(info)) error stop 'step_bdf2_adi_pcg: spatial solve failed'
            return
        end if

        ! Save z_prev_out and update z
        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k, :, :) = (2.0d0 * self%z_arr(k, :, :) - 0.5d0 * z_prev(k, :, :) &
                              + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt
    end subroutine step_bdf2_adi_pcg

    !==================================================================
    ! FAST DIAGONALISATION (DST) SOLVER
    ! Solves (I - c_hat * A) u = b exactly using the Discrete Sine
    ! Transform.  Exploits the fact that the discrete Laplacian with
    ! Dirichlet BCs is diagonalised by the DST-I basis.
    !
    ! Cost: O(Nx*Ny*(Nx+Ny)) with direct DST, O(Nx*Ny*log(max(Nx,Ny)))
    !       with FFT-based DST.
    ! Accuracy: machine epsilon (no splitting error, no iteration).
    !==================================================================

    !------------------------------------------------------------------
    ! Solve (I - c_hat * A) u = b  via DST diagonalisation.
    !
    ! Algorithm:
    !   1. 2D DST:  b_hat(j,k) = DST_x[ DST_y[ b ] ]
    !   2. Divide:  u_hat(j,k) = b_hat(j,k) / d(j,k)
    !      where d(j,k) = 1 + c_hat*(mu_j + nu_k)
    !      mu_j = (4/dx^2)*sin^2(j*pi/(2*(Nx+1)))
    !      nu_k = (4/dy^2)*sin^2(k*pi/(2*(Ny+1)))
    !   3. 2D IDST: u = IDST_x[ IDST_y[ u_hat ] ]
    !------------------------------------------------------------------
    subroutine solve_dst(self, c_hat, b, u, info, final_residual)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: c_hat
        real(dp), intent(in) :: b(self%Nx, self%Ny)
        real(dp), intent(out) :: u(self%Nx, self%Ny)
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual

        real(dp) :: d_jk
        real(dp) :: tmp1(self%Nx, self%Ny), tmp2(self%Nx, self%Ny)
        real(dp) :: Au(self%Nx, self%Ny), r(self%Nx, self%Ny)
        real(dp) :: b_scale, relres
        integer :: j, k, Nx, Ny, status, transform_info

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'solve_dst: 2D-only routine called in 3D mode'
        Nx = self%Nx
        Ny = self%Ny
        u = 0.0_dp
        relres = huge(1.0_dp)
        status = LINEAR_SOLVER_SUCCESS
        if (.not. ieee_is_finite(c_hat) .or. c_hat < 0.0_dp) then
            status = LINEAR_SOLVER_INVALID_INPUT
            goto 900
        end if
        if (.not. finite_real_2d(b)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 900
        end if

        ! Step 1: shared orthonormal tensor DST-I.
        call dst2_real_out_of_place(self%dst_plan,b,tmp2,tmp1,transform_info)
        if (transform_info /= DST_SUCCESS) then
            if (transform_info == DST_BAD_INPUT) then
                status = LINEAR_SOLVER_INVALID_INPUT
            else
                status = LINEAR_SOLVER_NONFINITE
            end if
            goto 900
        end if

        ! Step 2: Divide by eigenvalues in spectral space
        do k = 1, Ny
            do j = 1, Nx
                d_jk = 1.0d0 + c_hat * &
                    (self%dst_plan%mu(j)+self%dst_plan%nu(k))
                if (.not. ieee_is_finite(d_jk) .or. d_jk <= 0.0_dp) then
                    status = LINEAR_SOLVER_NONFINITE
                    goto 900
                end if
                tmp2(j,k) = tmp2(j,k) / d_jk
            end do
        end do

        ! Step 3: the orthonormal DST-I is its own inverse.
        call dst2_real_out_of_place(self%dst_plan,tmp2,u,tmp1,transform_info)
        if (transform_info /= DST_SUCCESS) then
            if (transform_info == DST_BAD_INPUT) then
                status = LINEAR_SOLVER_INVALID_INPUT
            else
                status = LINEAR_SOLVER_NONFINITE
            end if
            u = 0.0_dp
            goto 900
        end if

        if (.not. finite_real_2d(u)) then
            status = LINEAR_SOLVER_NONFINITE
            u = 0.0_dp
            goto 900
        end if
        call apply_laplacian(self, u, Au)
        r = b - u + c_hat*Au
        if (.not. finite_real_2d(r)) then
            status = LINEAR_SOLVER_NONFINITE
            relres = huge(1.0_dp)
        else
            b_scale = max(maxval(abs(b)), tiny(1.0_dp))
            relres = maxval(abs(r))/b_scale
            if (.not. ieee_is_finite(relres)) status = LINEAR_SOLVER_NONFINITE
        end if

900     continue
        if (present(info)) info = status
        if (present(final_residual)) final_residual = relres
    end subroutine solve_dst

    !------------------------------------------------------------------
    ! Implicit Euler + DST direct solver (no splitting error)
    !------------------------------------------------------------------
    subroutine step_euler_dst(self, dt, f_new, u_new, info, final_residual)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual

        real(dp) :: c_hat, residual_value
        integer :: k, solve_info

        call require_subdiffusive_fixed_step(self)
        ! Compute c_hat and denominators
        self%w_denom = 1.0d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build RHS: u0 + sum(c_k/d_k * z_k) + c_hat * f
        self%w_rhs = self%u0_arr
        do k = 1, self%n_exp
            self%w_rhs = self%w_rhs + (self%c_coef(k)/self%w_denom(k)) * self%z_arr(k,:,:)
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        ! Solve (I - c_hat*A) u = rhs  via DST (exact, no splitting error)
        call solve_dst(self, c_hat, self%w_rhs, u_new, solve_info, residual_value)
        if (present(info)) info = solve_info
        if (present(final_residual)) final_residual = residual_value
        if (solve_info /= LINEAR_SOLVER_SUCCESS) then
            if (.not. present(info)) error stop 'step_euler_dst: spatial solve failed'
            return
        end if

        ! Update auxiliary variables
        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k,:,:) = (self%z_arr(k,:,:) + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt
    end subroutine step_euler_dst

    !------------------------------------------------------------------
    ! BDF2 + DST direct solver (no splitting error, no iteration)
    !------------------------------------------------------------------
    subroutine step_bdf2_dst(self, dt, f_new, z_prev, u_new, z_prev_out, &
                             info, final_residual)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%n_exp, self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%n_exp, self%Nx, self%Ny)
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual

        real(dp) :: c_hat, residual_value
        integer :: k, solve_info

        call require_subdiffusive_fixed_step(self)
        z_prev_out = self%z_arr
        ! BDF2 denominators: d_k = 3/2 + dt * gamma_k
        self%w_denom = 1.5d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build RHS: u0 + sum(c_k*(2*z_k - 0.5*z_prev_k)/d_k) + c_hat*f
        self%w_rhs = self%u0_arr
        do k = 1, self%n_exp
            self%w_rhs = self%w_rhs + self%c_coef(k) * &
                (2.0d0*self%z_arr(k,:,:) - 0.5d0*z_prev(k,:,:)) / self%w_denom(k)
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        ! Solve (I - c_hat*A) u = rhs  via DST (exact)
        call solve_dst(self, c_hat, self%w_rhs, u_new, solve_info, residual_value)
        if (present(info)) info = solve_info
        if (present(final_residual)) final_residual = residual_value
        if (solve_info /= LINEAR_SOLVER_SUCCESS) then
            if (.not. present(info)) error stop 'step_bdf2_dst: spatial solve failed'
            return
        end if

        ! Save current z as z_prev for next step

        ! Update auxiliary variables
        call apply_laplacian(self, u_new, self%w_Au)
        self%w_Au = self%w_Au + f_new
        do k = 1, self%n_exp
            self%z_arr(k,:,:) = (2.0d0*z_prev_out(k,:,:) - 0.5d0*z_prev(k,:,:) &
                                 + dt * self%w_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt
    end subroutine step_bdf2_dst

    !==================================================================
    ! VARIABLE-COEFFICIENT DST-PRECONDITIONED CG SOLVER
    !
    ! For div(D(x,y) grad u) with spatially varying diffusivity D(x,y),
    ! the DST no longer diagonalises exactly.  We use the constant-
    ! coefficient DST solve (with D_mean) as a preconditioner for CG.
    !
    ! If D_max/D_min <= eta, condition number of preconditioned system
    ! is bounded by eta, giving very fast convergence.
    ! Optional INFO, FINAL_RESIDUAL, and ATOL have the same contract as in
    ! solve_adi_pcg; strictly positive finite D is required for this CG path.
    ! An optional final VariableCGWorkspace retains the seven full-grid CG/DST
    ! buffers across calls.  When it is absent, a call-local workspace preserves
    ! the legacy interface while still avoiding allocations inside iterations.
    !==================================================================

    ! tau_L prototype (campaign/rank3_tauL): running error bound, rho >= |fl(L u) - L u| at every point, for
    ! apply_diffusion_divergence, mirrored operation by operation (x op y = fl(x op y)(1+d), |d| <= u). The face
    ! coefficients fl(0.5 D_i + 0.5 D_j) (D at the boundary) and fl(dx**2), fl(dy**2) are the exact operator's data.
    ! Gradual underflow: 64 * 2^-1074 times the row's coefficient sum per point.
    subroutine diffusion_divergence_running_bound(self,D_coef,u,rho,Lu)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: D_coef(self%Nx,self%Ny)
        real(dp), intent(in) :: u(self%Nx,self%Ny)
        real(dp), intent(out) :: rho(self%Nx,self%Ny)
        ! Optional: the computed L u itself, the same value as apply_diffusion_divergence gives.
        real(dp), intent(out), optional :: Lu(self%Nx,self%Ny)
        real(dp) :: de,dw,dn,ds,ue,uw,un,us,c,dx2,dy2,ur,uf
        real(dp) :: t1,t2,t3,t4,t5,t6,s1,s2,s3,s4,s5,s6,ex,ey,lv
        integer :: i,j,im,ip,jm,jp

        if (grid3d_matches(self%Nx,self%Ny)) then
            ! 3D port (cluster_3d_v3): the seven-point operator's running bound (with LU, its L u
            ! bit for bit as grid3d_apply_diffusion), grid3d_backend.
            call grid3d_diffusion_running_bound(self%dx,D_coef,u,rho,Lu)
            return
        end if
        ur=0.5_dp*epsilon(1.0_dp)
        uf=64.0_dp*tiny(1.0_dp)*epsilon(1.0_dp)
        dx2=self%dx**2
        dy2=self%dy**2
        do j=1,self%Ny
            do i=1,self%Nx
                im=max(1,i-1); ip=min(self%Nx,i+1)
                jm=max(1,j-1); jp=min(self%Ny,j+1)
                if(i<self%Nx) then
                    de=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(ip,j); ue=u(ip,j)
                else
                    de=D_coef(i,j); ue=0.0_dp
                end if
                if(i>1) then
                    dw=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(im,j); uw=u(im,j)
                else
                    dw=D_coef(i,j); uw=0.0_dp
                end if
                if(j<self%Ny) then
                    dn=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jp); un=u(i,jp)
                else
                    dn=D_coef(i,j); un=0.0_dp
                end if
                if(j>1) then
                    ds=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jm); us=u(i,jm)
                else
                    ds=D_coef(i,j); us=0.0_dp
                end if
                c=u(i,j)
                ! Lu = (de*(ue-c)-dw*(c-uw))/dx2 + (dn*(un-c)-ds*(c-us))/dy2, as apply_diffusion_divergence.
                t1=ue-c; t2=de*t1; t3=c-uw; t4=dw*t3; t5=t2-t4; t6=t5/dx2
                ex=(abs(de)*ur*abs(t1)+ur*abs(t2)+abs(dw)*ur*abs(t3)+ur*abs(t4)+ur*abs(t5))/dx2+ur*abs(t6)
                s1=un-c; s2=dn*s1; s3=c-us; s4=ds*s3; s5=s2-s4; s6=s5/dy2
                ey=(abs(dn)*ur*abs(s1)+ur*abs(s2)+abs(ds)*ur*abs(s3)+ur*abs(s4)+ur*abs(s5))/dy2+ur*abs(s6)
                lv=t6+s6
                rho(i,j)=ex+ey+ur*abs(lv)+uf*(1.0_dp+2.0_dp*(abs(de)+abs(dw))/dx2+2.0_dp*(abs(dn)+abs(ds))/dy2)
                if(present(Lu)) Lu(i,j)=lv
            end do
        end do
    end subroutine diffusion_divergence_running_bound

    ! tau_L prototype: out = |L| w for w >= 0, apply_diffusion_divergence's operator with absolute matrix entries.
    subroutine diffusion_divergence_abs_apply(self,D_coef,w,out)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: D_coef(self%Nx,self%Ny)
        real(dp), intent(in) :: w(self%Nx,self%Ny)
        real(dp), intent(out) :: out(self%Nx,self%Ny)
        real(dp) :: de,dw,dn,ds,we,ww,wn,ws,c,dx2,dy2
        integer :: i,j,im,ip,jm,jp

        if (grid3d_matches(self%Nx,self%Ny)) then
            ! 3D port (cluster_3d_v3): |L| w for the seven-point operator, grid3d_backend.
            call grid3d_diffusion_abs_apply(self%dx,D_coef,w,out)
            return
        end if
        dx2=self%dx**2
        dy2=self%dy**2
        do j=1,self%Ny
            do i=1,self%Nx
                im=max(1,i-1); ip=min(self%Nx,i+1)
                jm=max(1,j-1); jp=min(self%Ny,j+1)
                if(i<self%Nx) then
                    de=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(ip,j); we=w(ip,j)
                else
                    de=D_coef(i,j); we=0.0_dp
                end if
                if(i>1) then
                    dw=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(im,j); ww=w(im,j)
                else
                    dw=D_coef(i,j); ww=0.0_dp
                end if
                if(j<self%Ny) then
                    dn=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jp); wn=w(i,jp)
                else
                    dn=D_coef(i,j); wn=0.0_dp
                end if
                if(j>1) then
                    ds=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jm); ws=w(i,jm)
                else
                    ds=D_coef(i,j); ws=0.0_dp
                end if
                c=w(i,j)
                out(i,j)=(abs(de)*(we+c)+abs(dw)*(c+ww))/dx2+(abs(dn)*(wn+c)+abs(ds)*(c+ws))/dy2
            end do
        end do
    end subroutine diffusion_divergence_abs_apply

    ! tau_L prototype, screen: lam >= ||abs(L)||_1 and ||abs(L)||_inf (hence ||abs(L)||_2) for
    ! diffusion_divergence_abs_apply's matrix. The largest 2(|de|+|dw|)/dx2 + 2(|dn|+|ds|)/dy2 bounds every row sum and
    ! every column sum (a face coefficient enters its two rows alike). lam + 1 also bounds the underflow row sum.
    subroutine diffusion_divergence_abs_norm(self,D_coef,lam)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: D_coef(self%Nx,self%Ny)
        real(dp), intent(out) :: lam
        real(dp) :: de,dw,dn,ds,dx2,dy2
        integer :: i,j,im,ip,jm,jp

        if (grid3d_matches(self%Nx,self%Ny)) then
            ! 3D port (cluster_3d_v3): the screen's lam >= ||abs(L)||_2 for the seven-point operator, grid3d_backend.
            call grid3d_diffusion_abs_norm(self%dx,D_coef,lam)
            return
        end if
        dx2=self%dx**2
        dy2=self%dy**2
        lam=0.0_dp
        do j=1,self%Ny
            do i=1,self%Nx
                im=max(1,i-1); ip=min(self%Nx,i+1)
                jm=max(1,j-1); jp=min(self%Ny,j+1)
                de=D_coef(i,j); dw=D_coef(i,j); dn=D_coef(i,j); ds=D_coef(i,j)
                if(i<self%Nx) de=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(ip,j)
                if(i>1) dw=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(im,j)
                if(j<self%Ny) dn=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jp)
                if(j>1) ds=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jm)
                lam=max(lam,2.0_dp*(abs(de)+abs(dw))/dx2+2.0_dp*(abs(dn)+abs(ds))/dy2)
            end do
        end do
    end subroutine diffusion_divergence_abs_norm

    subroutine apply_diffusion_divergence(self,D_coef,u,Lu)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: D_coef(self%Nx,self%Ny)
        real(dp), intent(in) :: u(self%Nx,self%Ny)
        real(dp), intent(out) :: Lu(self%Nx,self%Ny)
        real(dp) :: de,dw,dn,ds,ue,uw,un,us
        integer :: i,j,im,ip,jm,jp

        if (grid3d_matches(self%Nx,self%Ny)) then
            ! 3D port: seven-point conservative operator on the flattened cube.
            call grid3d_apply_diffusion(self%dx,D_coef,u,Lu)
            return
        end if
        do j=1,self%Ny
            do i=1,self%Nx
                im=max(1,i-1); ip=min(self%Nx,i+1)
                jm=max(1,j-1); jp=min(self%Ny,j+1)
                if(i<self%Nx) then
                    de=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(ip,j); ue=u(ip,j)
                else
                    de=D_coef(i,j); ue=0.0_dp
                end if
                if(i>1) then
                    dw=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(im,j); uw=u(im,j)
                else
                    dw=D_coef(i,j); uw=0.0_dp
                end if
                if(j<self%Ny) then
                    dn=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jp); un=u(i,jp)
                else
                    dn=D_coef(i,j); un=0.0_dp
                end if
                if(j>1) then
                    ds=0.5_dp*D_coef(i,j)+0.5_dp*D_coef(i,jm); us=u(i,jm)
                else
                    ds=D_coef(i,j); us=0.0_dp
                end if
                Lu(i,j)=(de*(ue-u(i,j))-dw*(u(i,j)-uw))/self%dx**2 &
                       +(dn*(un-u(i,j))-ds*(u(i,j)-us))/self%dy**2
            end do
        end do
    end subroutine apply_diffusion_divergence

    ! Apply the constant-reference inverse used by variable-coefficient CG,
    ! without the four automatic full-grid arrays owned by SOLVE_DST.  The
    ! surrounding CG routine independently recomputes the original variable-
    ! coefficient residual, so the Laplacian residual check in SOLVE_DST would
    ! be redundant for this internal preconditioner application.
    subroutine apply_shifted_dst_workspace(self, shift, b, u, modal, transform, status)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: shift
        real(dp), intent(in) :: b(self%Nx,self%Ny)
        real(dp), intent(out) :: u(self%Nx,self%Ny)
        real(dp), intent(inout) :: modal(:,:), transform(:,:)
        integer, intent(out) :: status
        real(dp) :: denominator
        integer :: i, j, transform_status

        u = 0.0_dp
        status = LINEAR_SOLVER_INVALID_INPUT
        if (.not. ieee_is_finite(shift) .or. shift < 0.0_dp) return
        if (.not. self%dst_plan%valid() .or. &
            size(modal,1) /= self%Nx .or. size(modal,2) /= self%Ny .or. &
            size(transform,1) /= self%Nx .or. size(transform,2) /= self%Ny) return
        if (.not. finite_real_2d(b)) then
            status = LINEAR_SOLVER_NONFINITE
            return
        end if

        if (grid3d_matches(self%Nx,self%Ny)) then
            ! 3D port: orthonormal 3D DST, eigenvalues mu(i)+mu(jy)+mu(kz).
            call grid3d_dst(b,modal,transform_status)
            if (transform_status /= GRID3D_SUCCESS) then
                if (transform_status == GRID3D_BAD_INPUT) then
                    status = LINEAR_SOLVER_INVALID_INPUT
                else
                    status = LINEAR_SOLVER_NONFINITE
                end if
                return
            end if
            do j = 1, self%Ny
                do i = 1, self%Nx
                    denominator = 1.0_dp+shift*grid3d_eigenvalue(i,j)
                    if (.not. ieee_is_finite(denominator) .or. denominator <= 0.0_dp) then
                        status = LINEAR_SOLVER_NONFINITE
                        return
                    end if
                    modal(i,j) = modal(i,j)/denominator
                end do
            end do
            call grid3d_dst(modal,u,transform_status)
            if (transform_status /= GRID3D_SUCCESS) then
                if (transform_status == GRID3D_BAD_INPUT) then
                    status = LINEAR_SOLVER_INVALID_INPUT
                else
                    status = LINEAR_SOLVER_NONFINITE
                end if
                u = 0.0_dp
                return
            end if
            if (.not. finite_real_2d(u)) then
                status = LINEAR_SOLVER_NONFINITE
                u = 0.0_dp
                return
            end if
            status = LINEAR_SOLVER_SUCCESS
            return
        end if

        call dst2_real_out_of_place(self%dst_plan,b,modal,transform,transform_status)
        if (transform_status /= DST_SUCCESS) then
            if (transform_status == DST_BAD_INPUT) then
                status = LINEAR_SOLVER_INVALID_INPUT
            else
                status = LINEAR_SOLVER_NONFINITE
            end if
            return
        end if
        do j = 1, self%Ny
            do i = 1, self%Nx
                denominator = 1.0_dp+shift* &
                    (self%dst_plan%mu(i)+self%dst_plan%nu(j))
                if (.not. ieee_is_finite(denominator) .or. denominator <= 0.0_dp) then
                    status = LINEAR_SOLVER_NONFINITE
                    return
                end if
                modal(i,j) = modal(i,j)/denominator
            end do
        end do
        call dst2_real_out_of_place(self%dst_plan,modal,u,transform,transform_status)
        if (transform_status /= DST_SUCCESS) then
            if (transform_status == DST_BAD_INPUT) then
                status = LINEAR_SOLVER_INVALID_INPUT
            else
                status = LINEAR_SOLVER_NONFINITE
            end if
            u = 0.0_dp
            return
        end if
        if (.not. finite_real_2d(u)) then
            status = LINEAR_SOLVER_NONFINITE
            u = 0.0_dp
            return
        end if
        status = LINEAR_SOLVER_SUCCESS
    end subroutine apply_shifted_dst_workspace

    subroutine solve_dst_precond_cg(self, c_hat, D_coef, b, u, tol, max_iter, n_iter, &
                                    info, final_residual, atol, workspace)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: c_hat, tol
        real(dp), intent(in) :: D_coef(self%Nx, self%Ny)   ! D(x_i, y_j)
        real(dp), intent(in) :: b(self%Nx, self%Ny)
        real(dp), intent(out) :: u(self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual
        real(dp), intent(in), optional :: atol
        type(VariableCGWorkspace), intent(inout), target, optional :: workspace

        real(dp) :: rz_scaled, rz_new_scaled, pq_scaled
        real(dp) :: alpha_cg, beta_cg
        real(dp) :: r_abs, b_norm, b_scale, stop_abs, atol_eff, final_rel
        real(dp) :: scale_r, scale_z, scale_p, scale_q
        real(dp) :: scale_r_old, scale_z_old
        real(dp) :: norm_r_scaled, norm_z_scaled, norm_p_scaled, norm_q_scaled
        real(dp) :: D_mean, D_scale, c_hat_mean
        integer :: iter, Nx, Ny, status, dst_info, workspace_status
        logical :: geometry_ok
        type(VariableCGWorkspace), target :: local_workspace
        type(VariableCGWorkspace), pointer :: cg_workspace

        Nx = self%Nx; Ny = self%Ny
        u = 0.0_dp
        n_iter = 0
        status = LINEAR_SOLVER_SUCCESS
        final_rel = huge(1.0_dp)
        atol_eff = 0.0_dp
        if (present(atol)) atol_eff = atol
        stop_abs = 0.0_dp
        b_norm = 0.0_dp
        b_scale = tiny(1.0_dp)
        nullify(cg_workspace)

        if (.not. ieee_is_finite(c_hat) .or. c_hat < 0.0_dp .or. &
            .not. ieee_is_finite(tol) .or. tol < 0.0_dp .or. &
            .not. ieee_is_finite(atol_eff) .or. atol_eff < 0.0_dp .or. &
            max_iter < 0) then
            status = LINEAR_SOLVER_INVALID_INPUT
            goto 900
        end if
        if (.not. finite_real_2d(b) .or. .not. finite_real_2d(D_coef)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 900
        end if
        if (any(D_coef <= 0.0_dp)) then
            status = LINEAR_SOLVER_INVALID_INPUT
            goto 900
        end if

        if (Nx < 1 .or. Ny < 1) then
            status = LINEAR_SOLVER_INVALID_INPUT
            goto 900
        end if
        b_norm = maxval(abs(b))
        b_scale = max(b_norm, tiny(1.0_dp))
        stop_abs = atol_eff + tol*b_norm
        if (.not. ieee_is_finite(stop_abs)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 900
        end if

        ! The identity system and a homogeneous right-hand side have exact
        ! solutions that require neither a DST nor any retained CG storage.
        if (c_hat <= 0.0_dp .or. b_norm <= 0.0_dp) then
            if (c_hat <= 0.0_dp) then
                u = b
            else
                u = 0.0_dp
            end if
            final_rel = 0.0_dp
            goto 900
        end if

        ! Mean diffusivity for the constant-reference preconditioner.
        D_scale = maxval(D_coef)
        D_mean = D_scale*(sum(D_coef/D_scale)/(real(Nx,dp)*real(Ny,dp)))
        c_hat_mean = c_hat*D_mean
        if (.not. ieee_is_finite(D_mean) .or. .not. ieee_is_finite(c_hat_mean)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 900
        end if

        if (present(workspace)) then
            cg_workspace => workspace
        else
            cg_workspace => local_workspace
        end if
        call cg_workspace%reserve(Nx,Ny,workspace_status)
        if (workspace_status /= VARIABLE_CG_WORKSPACE_SUCCESS) then
            select case (workspace_status)
            case (VARIABLE_CG_WORKSPACE_ALLOCATION_FAILURE, &
                  VARIABLE_CG_WORKSPACE_SIZE_OVERFLOW)
                status = LINEAR_SOLVER_ALLOCATION_FAILURE
            case default
                status = LINEAR_SOLVER_INVALID_INPUT
            end select
            goto 900
        end if

        ! Initial guess: DST solve with mean coefficient
        call apply_shifted_dst_workspace(self,c_hat_mean,b,u,cg_workspace%modal_, &
                                         cg_workspace%transform_,dst_info)
        if (dst_info /= LINEAR_SOLVER_SUCCESS) then
            status = dst_info
            goto 800
        end if
        if (.not. finite_real_2d(u)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if

        ! Initial true residual r = b - (I - c_hat*div(D grad))u.
        call apply_diffusion_divergence(self,D_coef,u,cg_workspace%operator_)
        cg_workspace%r_ = b-u+c_hat*cg_workspace%operator_
        if (.not. finite_real_2d(cg_workspace%r_)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        r_abs = maxval(abs(cg_workspace%r_))
        final_rel = r_abs/b_scale
        if (r_abs <= stop_abs) goto 800

        ! z = P^{-1} r  (DST solve with mean D)
        call apply_shifted_dst_workspace(self,c_hat_mean,cg_workspace%r_, &
                                         cg_workspace%z_,cg_workspace%modal_, &
                                         cg_workspace%transform_,dst_info)
        if (dst_info /= LINEAR_SOLVER_SUCCESS) then
            status = dst_info
            goto 800
        end if
        if (.not. finite_real_2d(cg_workspace%z_)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if

        cg_workspace%p_ = cg_workspace%z_
        call scaled_norm_real_2d(cg_workspace%r_,scale_r,norm_r_scaled,geometry_ok)
        if (.not. geometry_ok) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        call scaled_norm_real_2d(cg_workspace%z_,scale_z,norm_z_scaled,geometry_ok)
        if (.not. geometry_ok) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        call scaled_dot_real_2d(cg_workspace%r_,cg_workspace%z_,scale_r,scale_z, &
                                rz_scaled,geometry_ok)
        if (.not. geometry_ok) then
            status = LINEAR_SOLVER_NONFINITE
            goto 800
        end if
        if (cg_scaled_breakdown(rz_scaled,norm_r_scaled,norm_z_scaled)) then
            status = LINEAR_SOLVER_BREAKDOWN
            goto 800
        end if
        scale_r_old = scale_r
        scale_z_old = scale_z

        status = LINEAR_SOLVER_MAX_ITER
        do iter = 1, max_iter
            n_iter = iter - 1
            ! q = (I - c_hat * div(D grad)) p
            call apply_diffusion_divergence(self,D_coef,cg_workspace%p_, &
                                            cg_workspace%operator_)
            cg_workspace%q_ = cg_workspace%p_-c_hat*cg_workspace%operator_
            if (.not. finite_real_2d(cg_workspace%q_)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            call scaled_norm_real_2d(cg_workspace%p_,scale_p,norm_p_scaled,geometry_ok)
            if (.not. geometry_ok) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            call scaled_norm_real_2d(cg_workspace%q_,scale_q,norm_q_scaled,geometry_ok)
            if (.not. geometry_ok) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            call scaled_dot_real_2d(cg_workspace%p_,cg_workspace%q_,scale_p,scale_q, &
                                    pq_scaled,geometry_ok)
            if (.not. geometry_ok) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (cg_scaled_breakdown(pq_scaled,norm_p_scaled,norm_q_scaled)) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            alpha_cg = (rz_scaled/pq_scaled)*(scale_r_old/scale_p)* &
                (scale_z_old/scale_q)
            if (.not. ieee_is_finite(alpha_cg)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            u = u+alpha_cg*cg_workspace%p_
            cg_workspace%r_ = cg_workspace%r_-alpha_cg*cg_workspace%q_
            n_iter = iter
            if (.not. finite_real_2d(u) .or. &
                .not. finite_real_2d(cg_workspace%r_)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            r_abs = maxval(abs(cg_workspace%r_))
            if (r_abs <= stop_abs) then
                call apply_diffusion_divergence(self,D_coef,u,cg_workspace%operator_)
                cg_workspace%r_ = b-u+c_hat*cg_workspace%operator_
                if (.not. finite_real_2d(cg_workspace%r_)) then
                    status = LINEAR_SOLVER_NONFINITE
                    exit
                end if
                r_abs = maxval(abs(cg_workspace%r_))
                if (r_abs <= stop_abs) then
                    status = LINEAR_SOLVER_SUCCESS
                    exit
                end if
            end if

            ! z = P^{-1} r
            call apply_shifted_dst_workspace(self,c_hat_mean,cg_workspace%r_, &
                                             cg_workspace%z_,cg_workspace%modal_, &
                                             cg_workspace%transform_,dst_info)
            if (dst_info /= LINEAR_SOLVER_SUCCESS) then
                status = dst_info
                exit
            end if
            if (.not. finite_real_2d(cg_workspace%z_)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if

            call scaled_norm_real_2d(cg_workspace%r_,scale_r,norm_r_scaled,geometry_ok)
            if (.not. geometry_ok) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            call scaled_norm_real_2d(cg_workspace%z_,scale_z,norm_z_scaled,geometry_ok)
            if (.not. geometry_ok) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            call scaled_dot_real_2d(cg_workspace%r_,cg_workspace%z_,scale_r,scale_z, &
                                    rz_new_scaled,geometry_ok)
            if (.not. geometry_ok) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            if (cg_scaled_breakdown(rz_new_scaled,norm_r_scaled,norm_z_scaled)) then
                status = LINEAR_SOLVER_BREAKDOWN
                exit
            end if
            beta_cg = (rz_new_scaled/rz_scaled)*(scale_r/scale_r_old)* &
                (scale_z/scale_z_old)
            if (.not. ieee_is_finite(beta_cg)) then
                status = LINEAR_SOLVER_NONFINITE
                exit
            end if
            rz_scaled = rz_new_scaled
            scale_r_old = scale_r
            scale_z_old = scale_z

            cg_workspace%p_ = cg_workspace%z_+beta_cg*cg_workspace%p_
        end do

800     continue
        if (associated(cg_workspace) .and. cg_workspace%ready(Nx,Ny) .and. &
            finite_real_2d(u)) then
            call apply_diffusion_divergence(self,D_coef,u,cg_workspace%operator_)
            cg_workspace%r_ = b-u+c_hat*cg_workspace%operator_
            if (finite_real_2d(cg_workspace%r_)) then
                r_abs = maxval(abs(cg_workspace%r_))
                final_rel = r_abs/b_scale
                if (r_abs <= stop_abs .and. status /= LINEAR_SOLVER_INVALID_INPUT .and. &
                    status /= LINEAR_SOLVER_NONFINITE) status = LINEAR_SOLVER_SUCCESS
            else
                final_rel = huge(1.0_dp)
                status = LINEAR_SOLVER_NONFINITE
            end if
        end if

900     continue
        if (present(info)) info = status
        if (present(final_residual)) final_residual = final_rel
    end subroutine solve_dst_precond_cg

    !------------------------------------------------------------------
    ! BDF2 + Variable-coefficient DST-preconditioned CG
    !------------------------------------------------------------------
    subroutine step_bdf2_varcoef_dst(self, dt, D_coef, f_new, z_prev, &
                                      u_new, z_prev_out, tol, max_iter, n_iter, &
                                      info, final_residual, atol)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt, tol
        real(dp), intent(in) :: D_coef(self%Nx, self%Ny)
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%n_exp, self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%n_exp, self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual
        real(dp), intent(in), optional :: atol

        real(dp) :: c_hat, residual_value, atol_value
        real(dp) :: tmp_Au(self%Nx, self%Ny)
        integer :: k, solve_info

        call require_subdiffusive_fixed_step(self)
        atol_value = 0.0_dp
        if (present(atol)) atol_value = atol
        z_prev_out = self%z_arr
        self%w_denom = 1.5d0 + dt * self%gam_coef
        c_hat = sum(self%c_coef * dt / self%w_denom)

        ! Build RHS
        self%w_rhs = self%u0_arr
        do k = 1, self%n_exp
            self%w_rhs = self%w_rhs + self%c_coef(k) * &
                (2.0d0*self%z_arr(k,:,:) - 0.5d0*z_prev(k,:,:)) / self%w_denom(k)
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        ! Solve (I - c_hat * div(D grad)) u = rhs via DST-preconditioned CG
        call solve_dst_precond_cg(self, c_hat, D_coef, self%w_rhs, u_new, &
                                   tol, max_iter, n_iter, solve_info, &
                                   residual_value, atol_value)
        if (present(info)) info = solve_info
        if (present(final_residual)) final_residual = residual_value
        if (solve_info /= LINEAR_SOLVER_SUCCESS) then
            if (.not. present(info)) error stop 'step_bdf2_varcoef_dst: spatial solve failed'
            return
        end if

        ! Save z_prev_out and update z
        call apply_diffusion_divergence(self,D_coef,u_new,tmp_Au)
        tmp_Au = tmp_Au+f_new
        do k = 1, self%n_exp
            self%z_arr(k,:,:) = (2.0d0*self%z_arr(k,:,:) - 0.5d0*z_prev(k,:,:) &
                                 + dt * tmp_Au) / self%w_denom(k)
        end do

        self%t_current = self%t_current + dt
    end subroutine step_bdf2_varcoef_dst

    !------------------------------------------------------------------
    ! Euler startup for hybrid solver (always uses DST for accuracy)
    !------------------------------------------------------------------
    subroutine step_euler_hybrid(self, dt, f_new, u_new)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)

        ! For the startup step, always use DST for maximum accuracy
        call step_euler_dst(self, dt, f_new, u_new)
    end subroutine step_euler_hybrid

    !------------------------------------------------------------------
    ! Sylvester-ADI: compute Zolotarev-optimal geometric shifts
    !------------------------------------------------------------------
    subroutine compute_sylvester_shifts(self, c_hat, n_shifts, shifts)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: c_hat
        integer, intent(out) :: n_shifts
        real(dp), intent(out) :: shifts(50)  ! max 50 shifts
        real(dp) :: h, gamma_min, gamma_max, pi_val, ratio
        integer :: l, N_mesh

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'compute_sylvester_shifts: 2D-only routine called in 3D mode'
        pi_val = 4.0d0 * atan(1.0d0)
        N_mesh = max(self%Nx, self%Ny)
        h = min(self%dx, self%dy)

        ! Spectral bounds for combined interval [gamma_min, gamma_max]
        ! gamma_min = c_hat * |nu_1| ~ c_hat * pi^2 / L^2
        gamma_min = c_hat * 4.0d0 / (h*h) * sin(pi_val / (2.0d0*(N_mesh+1)))**2
        gamma_min = max(gamma_min, 1.0d-15)  ! safety floor
        ! gamma_max = 1 + c_hat * mu_max ~ 1 + 4*c_hat/h^2
        gamma_max = 1.0d0 + c_hat * 4.0d0 / (h*h)

        ! Number of shifts: J ~ 0.6 * ln(N) + 2
        ratio = gamma_max / gamma_min
        n_shifts = ceiling(0.6d0 * log(dble(N_mesh+1))) + 2
        n_shifts = min(n_shifts, 50)
        n_shifts = max(n_shifts, 3)

        ! Geometric (Zolotarev-approximate) shifts
        do l = 1, n_shifts
            shifts(l) = gamma_min * (ratio)**((2.0d0*l - 1.0d0) / (2.0d0*n_shifts))
        end do

    end subroutine compute_sylvester_shifts

    !------------------------------------------------------------------
    ! Sylvester-ADI: solve (I - c_hat * A) U = b via Sylvester
    ! Peaceman-Rachford ADI with optimal shifts
    !
    ! The resolvent equation in matrix form:
    !   (I + c_hat*Hx) U + U*(c_hat*Hy) = b
    ! which is Sylvester: A*U + U*B = C
    ! with A = I + c_hat*Hx, B = c_hat*Hy (both SPD, tridiagonal)
    !
    ! Half-steps with shift p_l:
    !   (A + p_l*I) Z = b - U_{l-1} * (B - p_l*I)
    !   U_l * (B + p_l*I) = b - (A - p_l*I) * Z
    !------------------------------------------------------------------
    subroutine solve_sylvester_adi(self, c_hat, b, u, tol, max_cycles, n_iter)
        type(FracPDESolver2D), intent(in) :: self
        real(dp), intent(in) :: c_hat
        real(dp), intent(in) :: b(self%Nx, self%Ny)
        real(dp), intent(inout) :: u(self%Nx, self%Ny)
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_cycles
        integer, intent(out) :: n_iter
        ! Local variables
        real(dp) :: shifts(50)
        real(dp), allocatable :: Z(:,:), rhs_x(:,:), rhs_y(:,:)
        real(dp), allocatable :: U_Bm(:,:), AZ(:,:), residual(:,:)
        real(dp) :: pl, shift_A, shift_B, bnorm, rnorm
        real(dp) :: ax, ay
        integer :: Nx, Ny, n_shifts, cycle, l, i, j

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'solve_sylvester_adi: 2D-only routine called in 3D mode'
        Nx = self%Nx
        Ny = self%Ny
        ax = 1.0d0 / (self%dx * self%dx)
        ay = 1.0d0 / (self%dy * self%dy)

        allocate(Z(Nx, Ny), rhs_x(Nx, Ny), rhs_y(Nx, Ny))
        allocate(U_Bm(Nx, Ny), AZ(Nx, Ny), residual(Nx, Ny))

        ! Compute optimal shifts
        call compute_sylvester_shifts(self, c_hat, n_shifts, shifts)

        ! Norm of b for relative tolerance
        bnorm = 0.0d0
        do j = 1, Ny
            do i = 1, Nx
                bnorm = bnorm + b(i,j)**2
            end do
        end do
        bnorm = sqrt(bnorm)
        if (bnorm < 1.0d-30) bnorm = 1.0d0

        n_iter = 0

        ! Cycle through shifts (repeat if needed)
        do cycle = 1, max_cycles
            do l = 1, n_shifts
                pl = shifts(l)
                n_iter = n_iter + 1

                ! --- X-sweep: solve (A + pl*I) Z = b - U*(B - pl*I) ---
                ! A + pl*I = (1+pl)*I + c_hat*Hx = (1+pl)*I - c_hat*Ax
                ! B - pl*I = c_hat*Hy - pl*I = -(c_hat*Ay + pl*I)
                !
                ! RHS = b - U*(B - pl*I) = b + U*(pl*I + c_hat*Ay)
                !      = b + pl*U + c_hat * U * Ay^T
                ! where U * Ay^T applies Ay column-wise to rows of U
                shift_A = 1.0d0 + pl

                ! Compute U*(B - pl*I) = U*(c_hat*Hy - pl*I)
                ! = -c_hat * U * Ay^T - pl * U
                ! So RHS = b - U*(B-pl*I) = b + c_hat*U*Ay^T + pl*U
                do i = 1, Nx
                    if (Ny == 1) then
                        U_Bm(i,1) = -2.0_dp*ay*u(i,1)
                    else
                        U_Bm(i,1) = ay*(u(i,2)-2.0_dp*u(i,1))
                        do j = 2, Ny-1
                            U_Bm(i,j) = ay*(u(i,j+1)-2.0_dp*u(i,j)+u(i,j-1))
                        end do
                        U_Bm(i,Ny) = ay*(u(i,Ny-1)-2.0_dp*u(i,Ny))
                    end if
                end do
                ! U_Bm now contains Ay applied to U (y-direction)
                ! Hy = -Ay, so c_hat*Hy*U in y = -c_hat * U_Bm
                ! RHS_x = b - U*(B - pl*I) = b - U*(c_hat*Hy - pl*I)
                !        = b + c_hat*U_Bm + pl*U  (note: B = c_hat*Hy = -c_hat*Ay)
                ! Wait: B = c_hat * Hy, Hy = -Ay. So B - pl*I = -c_hat*Ay - pl*I
                ! U*(B - pl*I) acts as U*(-c_hat*Ay - pl*I)^T for the matrix form
                ! In our convention, A_y acts by right-multiplication: U*Ay^T
                ! So U*B = c_hat * U * Hy^T = -c_hat * U * Ay^T = -c_hat * U_Bm
                ! U*(B - pl*I) = -c_hat*U_Bm - pl*U
                ! RHS = b - U*(B - pl*I) = b + c_hat*U_Bm + pl*U

                rhs_x = b + c_hat * U_Bm + pl * u

                ! Solve (shift_A * I - c_hat * Ax) Z(:,j) = rhs_x(:,j)
                ! This is: ((1+pl) + 2*c_hat*ax) on diagonal, -c_hat*ax off-diagonal
                do j = 1, Ny
                    call solve_implicit_1d_shifted(Nx, self%dx, c_hat, shift_A, &
                                                   rhs_x(:,j), Z(:,j))
                end do

                ! --- Y-sweep: solve U * (B + pl*I) = b - (A - pl*I) * Z ---
                ! B + pl*I = c_hat*Hy + pl*I = -c_hat*Ay + pl*I
                ! A - pl*I = (1 - pl)*I + c_hat*Hx = (1-pl)*I - c_hat*Ax
                shift_B = pl

                ! Compute (A - pl*I) * Z = ((1-pl)*I - c_hat*Ax) * Z
                ! = (1-pl)*Z + c_hat*Hx*Z = (1-pl)*Z - c_hat*Ax*Z
                do j = 1, Ny
                    do i = 1, Nx
                        ! Apply Ax to column j of Z
                        if (i == 1) then
                            AZ(i,j) = ax * (Z(2,j) - 2.0d0*Z(1,j))
                        else if (i == Nx) then
                            AZ(i,j) = ax * (Z(Nx-1,j) - 2.0d0*Z(Nx,j))
                        else
                            AZ(i,j) = ax * (Z(i+1,j) - 2.0d0*Z(i,j) + Z(i-1,j))
                        end if
                    end do
                end do
                ! (A - pl*I)*Z = (1-pl)*Z - c_hat*AZ  (AZ = Ax*Z, Hx = -Ax)
                ! = (1-pl)*Z + c_hat * (-AZ)... wait:
                ! A = I + c_hat*Hx = I - c_hat*Ax
                ! A - pl*I = (1-pl)*I - c_hat*Ax
                ! So (A - pl*I)*Z = (1-pl)*Z - c_hat * (Ax * Z) = (1-pl)*Z - c_hat*AZ
                rhs_y = b - ((1.0d0 - pl) * Z - c_hat * AZ)
                ! = b - (1-pl)*Z + c_hat*AZ

                ! Solve U * (B + pl*I)^T = rhs_y, i.e. for each row i:
                ! (B + pl*I) * u(i,:)^T = rhs_y(i,:)^T
                ! B + pl*I = -c_hat*Ay + pl*I → (pl*I - c_hat*Ay) = shift_B*I - c_hat*Ay
                ! This is: (pl + 2*c_hat*ay) on diagonal, -c_hat*ay off-diagonal
                do i = 1, Nx
                    call solve_implicit_1d_shifted(Ny, self%dy, c_hat, shift_B, &
                                                   rhs_y(i,:), u(i,:))
                end do

            end do  ! end shift loop

            ! Check convergence: compute residual = b - (I - c_hat*A)*U
            call apply_laplacian(self, u, residual)
            rnorm = 0.0d0
            do j = 1, Ny
                do i = 1, Nx
                    residual(i,j) = b(i,j) - u(i,j) + c_hat * residual(i,j)
                    rnorm = rnorm + residual(i,j)**2
                end do
            end do
            rnorm = sqrt(rnorm)

            if (rnorm < tol * bnorm) then
                deallocate(Z, rhs_x, rhs_y, U_Bm, AZ, residual)
                return
            end if

        end do  ! end cycle loop

        deallocate(Z, rhs_x, rhs_y, U_Bm, AZ, residual)

    end subroutine solve_sylvester_adi

    !------------------------------------------------------------------
    ! BDF2 time step using Sylvester-ADI solver
    !------------------------------------------------------------------
    subroutine step_bdf2_sylvester(self, dt, f_new, z_prev, u_new, z_prev_out, &
                                    tol, max_cycles, n_iter)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%Nx, self%Ny, self%n_exp)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%Nx, self%Ny, self%n_exp)
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_cycles
        integer, intent(out) :: n_iter
        ! Local
        real(dp) :: c_hat, di, gi
        integer :: i, j, idx

        call require_subdiffusive_fixed_step(self)
        error stop 'step_bdf2_sylvester is quarantined: its legacy state layout and right-hand side are incomplete'

        ! BDF2 coefficients: (3/2)*u^{n+1} - 2*u^n + (1/2)*u^{n-1}
        ! Precompute denominators and effective coefficient
        c_hat = 0.0d0
        do idx = 1, self%n_exp
            di = 1.5d0 + dt * self%gam_coef(idx)
            self%w_denom(idx) = di
            c_hat = c_hat + self%c_coef(idx) * dt / di
        end do

        ! Build RHS: b = u_0 + S + c_hat * f^{n+1}
        ! where S = sum_i c_i * (2*z_i^n - 0.5*z_i^{n-1}) / d_i
        ! and u_0 = (2*u^n - 0.5*u^{n-1}) / 1.5 (handled via z structure)
        self%w_rhs = 0.0d0
        do idx = 1, self%n_exp
            di = self%w_denom(idx)
            do j = 1, self%Ny
                do i = 1, self%Nx
                    self%w_rhs(i,j) = self%w_rhs(i,j) + &
                        self%c_coef(idx) * (2.0d0*self%z_arr(i,j,idx) - &
                        0.5d0*z_prev(i,j,idx)) / di
                end do
            end do
        end do
        ! Add contributions from u^n and f^{n+1}
        do j = 1, self%Ny
            do i = 1, self%Nx
                self%w_rhs(i,j) = self%w_rhs(i,j) + &
                    (2.0d0*self%u0_arr(i,j) - 0.5d0*self%u0_arr(i,j)) / 1.5d0
                ! Simplified: this should use the BDF2 extrapolation
                ! Actually the structure stores u^n in u0_arr and
                ! the RHS should be properly formed
            end do
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        ! Initial guess via standard ADI
        call solve_implicit_x(self, c_hat, self%w_rhs, self%w_ustar)
        call solve_implicit_y(self, c_hat, self%w_ustar, u_new)

        ! Solve via Sylvester-ADI
        call solve_sylvester_adi(self, c_hat, self%w_rhs, u_new, tol, max_cycles, n_iter)

        ! Update auxiliary variables
        call apply_laplacian(self, u_new, self%w_Au)
        do idx = 1, self%n_exp
            di = self%w_denom(idx)
            do j = 1, self%Ny
                do i = 1, self%Nx
                    gi = self%w_Au(i,j) + f_new(i,j)
                    z_prev_out(i,j,idx) = (2.0d0*self%z_arr(i,j,idx) - &
                        0.5d0*z_prev(i,j,idx) + dt*gi) / di
                end do
            end do
        end do

    end subroutine step_bdf2_sylvester

    !==================================================================
    ! Adaptive hybrid linear solver dispatcher
    !
    ! Selects the optimal solver based on the mesh ratio r = c_hat/h^2:
    !   r < r_low                      -> direct ADI (1 sweep)
    !   r_low <= r <= r_mid            -> PCG with ADI preconditioner
    !   r > r_mid                      -> DST direct solver
    !
    ! Returns solver_id: 1=direct ADI, 2=PCG, 4=DST.
    ! ID 3 is reserved for the quarantined Sylvester prototype.
    !==================================================================
    subroutine solve_hybrid(self, c_hat, b, u, tol, max_iter, n_iter, solver_id, &
                            info, final_residual)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: c_hat, tol
        real(dp), intent(in) :: b(self%Nx, self%Ny)
        real(dp), intent(out) :: u(self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter, solver_id
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual

        real(dp) :: r, r_mid, rho_direct, relres, b_scale
        real(dp) :: ustar(self%Nx,self%Ny), Au(self%Nx,self%Ny)
        integer :: N, status, line_info, pcg_iter

        if (grid3d_matches(self%Nx,self%Ny)) error stop 'solve_hybrid: 2D-only routine called in 3D mode'
        u = 0.0_dp
        n_iter = 0
        solver_id = 0
        status = LINEAR_SOLVER_SUCCESS
        relres = huge(1.0_dp)
        if (.not. ieee_is_finite(c_hat) .or. c_hat < 0.0_dp .or. &
            .not. ieee_is_finite(tol) .or. tol <= 0.0_dp .or. tol >= 1.0_dp .or. &
            max_iter < 0) then
            status = LINEAR_SOLVER_INVALID_INPUT
            goto 900
        end if
        if (.not. finite_real_2d(b)) then
            status = LINEAR_SOLVER_NONFINITE
            goto 900
        end if

        N = max(self%Nx,self%Ny)
        r = max(c_hat/(self%dx*self%dx), c_hat/(self%dy*self%dy))
        rho_direct = compute_spectral_radius(self,c_hat)
        r_mid = max(10.0_dp, log(real(N+1,dp))**2)
        b_scale = max(maxval(abs(b)),tiny(1.0_dp))

        ! A one-product attempt is admitted only by the exact rectangular
        ! spectral predictor, and is accepted only by its true residual.
        if (rho_direct <= tol) then
            call solve_implicit_x(self,c_hat,b,ustar,line_info)
            if (line_info == LINEAR_SOLVER_SUCCESS) &
                call solve_implicit_y(self,c_hat,ustar,u,line_info)
            if (line_info == LINEAR_SOLVER_SUCCESS .and. finite_real_2d(u)) then
                call apply_laplacian(self,u,Au)
                relres = maxval(abs(b-u+c_hat*Au))/b_scale
                if (ieee_is_finite(relres) .and. relres <= tol) then
                    solver_id = 1
                    n_iter = 1
                    status = LINEAR_SOLVER_SUCCESS
                    goto 900
                end if
            end if
        end if

        ! PCG is attempted in its predicted cost range.  A failed PCG call
        ! never escapes as a successful time step: the exact DST is the
        ! admissible fallback for this constant Dirichlet Laplacian branch.
        if (r <= r_mid) then
            call solve_adi_pcg(self,c_hat,b,u,tol,max_iter,pcg_iter,status,relres)
            n_iter = pcg_iter
            if (status == LINEAR_SOLVER_SUCCESS) then
                solver_id = 2
                goto 900
            end if
        end if

        call solve_dst(self,c_hat,b,u,status,relres)
        solver_id = 4
        n_iter = n_iter + 1

900     continue
        if (present(info)) info = status
        if (present(final_residual)) final_residual = relres

    end subroutine solve_hybrid

    !==================================================================
    ! BDF2 time step using the adaptive hybrid solver
    !==================================================================
    subroutine step_bdf2_hybrid(self, dt, f_new, z_prev, u_new, z_prev_out, &
                                 tol, max_iter, n_iter, solver_id, info, final_residual)
        type(FracPDESolver2D), intent(inout) :: self
        real(dp), intent(in) :: dt, tol
        real(dp), intent(in) :: f_new(self%Nx, self%Ny)
        real(dp), intent(in) :: z_prev(self%n_exp, self%Nx, self%Ny)
        real(dp), intent(out) :: u_new(self%Nx, self%Ny)
        real(dp), intent(out) :: z_prev_out(self%n_exp, self%Nx, self%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter, solver_id
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: final_residual

        real(dp) :: c_hat, d_i, beta0, residual_value
        integer :: i, ix, iy, solve_info

        call require_subdiffusive_fixed_step(self)
        z_prev_out = self%z_arr
        beta0 = 1.5d0  ! BDF2 coefficient

        ! Compute c_hat and build RHS (must match step_bdf2_adi_iter)
        c_hat = 0.0d0
        self%w_rhs = self%u0_arr
        do i = 1, self%n_exp
            d_i = beta0 + dt * self%gam_coef(i)
            self%w_denom(i) = d_i
            c_hat = c_hat + self%c_coef(i) * dt / d_i
            do iy = 1, self%Ny
                do ix = 1, self%Nx
                    self%w_rhs(ix,iy) = self%w_rhs(ix,iy) + &
                        self%c_coef(i) * (2.0d0*self%z_arr(i,ix,iy) - &
                        0.5d0*z_prev(i,ix,iy)) / d_i
                end do
            end do
        end do
        self%w_rhs = self%w_rhs + c_hat * f_new

        ! Solve using hybrid dispatcher
        call solve_hybrid(self, c_hat, self%w_rhs, u_new, tol, max_iter, n_iter, &
                          solver_id, solve_info, residual_value)
        if (present(info)) info = solve_info
        if (present(final_residual)) final_residual = residual_value
        if (solve_info /= LINEAR_SOLVER_SUCCESS) then
            if (.not. present(info)) error stop 'step_bdf2_hybrid: spatial solve failed'
            return
        end if

        ! Compute Laplacian of solution for auxiliary variable update
        call apply_laplacian(self, u_new, self%w_Au)

        ! Update auxiliary variables
        do i = 1, self%n_exp
            do iy = 1, self%Ny
                do ix = 1, self%Nx
                    self%z_arr(i,ix,iy) = (2.0d0*self%z_arr(i,ix,iy) - &
                        0.5d0*z_prev(i,ix,iy) + dt * self%w_Au(ix,iy) + &
                        dt * f_new(ix,iy)) / self%w_denom(i)
                end do
            end do
        end do

        ! Update state (do NOT update u0_arr — it must stay at IC, same as step_bdf2_adi_iter)
        self%t_current = self%t_current + dt

    end subroutine step_bdf2_hybrid

    !==================================================================

    subroutine solver_finalize(self)
        type(FracPDESolver2D), intent(inout) :: self

        if (allocated(self%x_grid)) deallocate(self%x_grid)
        if (allocated(self%y_grid)) deallocate(self%y_grid)
        if (allocated(self%c_coef)) deallocate(self%c_coef)
        if (allocated(self%gam_coef)) deallocate(self%gam_coef)
        if (allocated(self%u0_arr)) deallocate(self%u0_arr)
        if (allocated(self%u1_arr)) deallocate(self%u1_arr)
        if (allocated(self%u_current_arr)) deallocate(self%u_current_arr)
        if (allocated(self%z_arr)) deallocate(self%z_arr)
        if (allocated(self%w_denom)) deallocate(self%w_denom)
        if (allocated(self%w_rhs)) deallocate(self%w_rhs)
        if (allocated(self%w_ustar)) deallocate(self%w_ustar)
        if (allocated(self%w_Au)) deallocate(self%w_Au)
        if (allocated(self%w_residual)) deallocate(self%w_residual)
        if (allocated(self%w_delta)) deallocate(self%w_delta)
        if (allocated(self%w_uold)) deallocate(self%w_uold)
        call dst_plan_destroy(self%dst_plan)
        self%Nx = 0
        self%Ny = 0
        self%n_exp = 0
        self%M_idx = 0
        self%N_idx = 0
        self%dx = 0.0_dp
        self%dy = 0.0_dp
        self%Lx = 0.0_dp
        self%Ly = 0.0_dp
        self%alpha_val = 0.0_dp
        self%kernel_beta = 0.0_dp
        self%epsilon_val = 0.0_dp
        self%T_final_val = 0.0_dp
        self%delta_val = 0.0_dp
        self%h_kernel = 0.0_dp
        self%t_current = 0.0_dp
        self%kernel_modes_external = .false.
        self%startup_remainder_state = .false.

    end subroutine solver_finalize

end module frac_pde_2d
