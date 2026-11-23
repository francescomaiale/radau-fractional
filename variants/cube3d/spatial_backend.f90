!======================================================================
! Residual-certified interface for real shifted spatial systems.
!
! Every routine is transactional: U is replaced only when a freshly
! recomputed residual of the original shifted system satisfies the allocated
! absolute-plus-relative tolerance.  The interface deliberately separates
! admissibility from cost selection and records any fallback.
! For FracPDESolver2D entry points, mutable U is caller-owned storage disjoint
! from every component of SOLVER and from every read-only right-hand side or
! coefficient array passed in the same call.  A state-owning driver solves
! into a local candidate and commits the corresponding solver component
! afterward.  General-operator B and U arrays obey the same non-overlap rule.
!======================================================================
module spatial_backend
    use precision_mod
    use dst_backend, only: dst2_real_out_of_place, DST_SUCCESS, &
        DST_BAD_INPUT, DST_NONFINITE
    ! 3D port (cluster_3d_v1): flattened-cube transforms and eigenvalues.
    use grid3d_backend, only: grid3d_matches, grid3d_dst, grid3d_eigenvalue, &
        GRID3D_SUCCESS, GRID3D_NONFINITE
    use frac_pde_2d, only: FracPDESolver2D, VariableCGWorkspace, solve_dst, solve_adi_pcg, &
        solve_dst_precond_cg, solve_implicit_x, solve_implicit_y, &
        apply_laplacian, apply_diffusion_divergence, compute_spectral_radius, &
        VCG_SUCCESS => VARIABLE_CG_WORKSPACE_SUCCESS, &
        VCG_ENTRY_LIMIT => VARIABLE_CG_WORKSPACE_ENTRY_LIMIT, &
        VCG_ALLOCATION_FAILURE => VARIABLE_CG_WORKSPACE_ALLOCATION_FAILURE, &
        VCG_SIZE_OVERFLOW => VARIABLE_CG_WORKSPACE_SIZE_OVERFLOW, &
        F_SUCCESS => LINEAR_SOLVER_SUCCESS, &
        F_MAX_ITER => LINEAR_SOLVER_MAX_ITER, &
        F_BREAKDOWN => LINEAR_SOLVER_BREAKDOWN, &
        F_NONFINITE => LINEAR_SOLVER_NONFINITE, &
        F_BAD_INPUT => LINEAR_SOLVER_INVALID_INPUT, &
        F_ALLOCATION_FAILURE => LINEAR_SOLVER_ALLOCATION_FAILURE
    use general_operator, only: GeneralOperator2D, gen_op_apply, &
        gen_op_solve_richardson, gen_op_solve_bicgstab, &
        G_SUCCESS => GEN_SUCCESS, G_MAX_ITER => GEN_MAX_ITER, &
        G_BREAKDOWN => GEN_BREAKDOWN, &
        G_PRECONDITIONER_FAILURE => GEN_PRECONDITIONER_FAILURE, &
        G_BAD_INPUT => GEN_BAD_INPUT, G_NONFINITE => GEN_NONFINITE
    use drift_preconditioner, only: DriftSeparablePreconditioner, drift_precond_apply, &
        drift_precond_reset, DRIFT_SUCCESS
    use general_direct, only: GeneralDirectSolver, gdirect_prepare, gdirect_norm, &
        gdirect_apply_inverse, gdirect_reset, GDIRECT_SUCCESS
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private

    integer, parameter, public :: SPATIAL_AUTO = 0
    integer, parameter, public :: SPATIAL_PRODUCT_ADI = 1
    integer, parameter, public :: SPATIAL_ADI_PCG = 2
    integer, parameter, public :: SPATIAL_DST = 3
    integer, parameter, public :: SPATIAL_VARIABLE_CG = 4
    integer, parameter, public :: SPATIAL_GENERAL_RICHARDSON = 5
    integer, parameter, public :: SPATIAL_GENERAL_BICGSTAB = 6
    integer, parameter, public :: SPATIAL_VARIABLE_BLOCK_BICGSTAB = 7
    integer, parameter, public :: SPATIAL_GENERAL_BLOCK_BICGSTAB = 8
    ! v28: SpatialSolveOptions%general_solver
    integer, parameter, public :: SPATIAL_GENERAL_SOLVER_BICGSTAB = 0
    integer, parameter, public :: SPATIAL_GENERAL_SOLVER_GMRES = 1
    integer, parameter, public :: SPATIAL_GENERAL_SOLVER_DIRECT = 2
    integer, parameter, public :: SPATIAL_GENERAL_SOLVER_BICGSTAB_GMRES = 3
    integer(int64), save :: count_gmres_takeovers = 0
    public :: spatial_gmres_takeovers

    integer, parameter, public :: SPATIAL_SUCCESS = 0
    integer, parameter, public :: SPATIAL_MAX_ITER = 1
    integer, parameter, public :: SPATIAL_BREAKDOWN = 2
    integer, parameter, public :: SPATIAL_NONFINITE = 3
    integer, parameter, public :: SPATIAL_BAD_INPUT = 4
    integer, parameter, public :: SPATIAL_RESIDUAL_FAILURE = 5
    integer, parameter, public :: SPATIAL_INADMISSIBLE = 6
    integer, parameter, public :: SPATIAL_PRECONDITIONER_FAILURE = 7
    integer, parameter, public :: SPATIAL_ALLOCATION_FAILURE = 8
    integer(int64), parameter, public :: SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT = 26_int64
    integer(int64), parameter, public :: SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT = 9_int64

    type, public :: SpatialSolveOptions
        integer :: backend = SPATIAL_AUTO
        real(dp) :: rtol = 1.0e-10_dp
        real(dp) :: atol = 0.0_dp
        integer :: max_iterations = 500
        ! Zero preserves unlimited legacy residual replacement.
        integer :: max_residual_replacements = 0
        logical :: allow_fallback = .true.
        ! v27: coupled general-operator BiCGStab only. Precondition with the
        ! drift-aware separable mean-coefficient solve (module
        ! drift_preconditioner) instead of the mean-diffusion DST solve.
        logical :: drift_preconditioner = .false.
        ! v28: coupled general-operator solve by BiCGStab (0, v27), GMRES(gmres_restart)
        ! (1), banded direct LU (2: only when theta*||C||_inf*||L||_inf >= direct_threshold,
        ! certified by the residual; otherwise mode 3), or BiCGStab with GMRES taking
        ! over after a breakdown (3).
        integer :: general_solver = 0
        real(dp) :: direct_threshold = 10.0_dp
        integer :: gmres_restart = 60
    end type SpatialSolveOptions

    type, public :: SpatialSolveResult
        integer :: status = SPATIAL_BAD_INPUT
        integer :: backend_requested = SPATIAL_AUTO
        integer :: backend_used = SPATIAL_AUTO
        integer :: iterations = 0
        integer :: fallbacks = 0
        integer :: residual_replacements = 0
        logical :: replacement_limit_reached = .false.
        real(dp) :: relative_residual = huge(1.0_dp)
        real(dp) :: absolute_residual = huge(1.0_dp)
        logical :: admissible = .false.
        logical :: residual_certified = .false.
    end type SpatialSolveResult

    ! Reusable scratch storage for the three-field variable-diffusion and
    ! general-operator block solves.  Components are private so callers cannot
    ! alias the scratch with coefficient, right-hand-side, or solution arrays.
    ! One workspace may be reused sequentially after success or failure, but
    ! must not be shared by simultaneous calls.  Distinct workspaces make both
    ! block backends reentrant because their solver/operator inputs are read-only.
    type, public :: SpatialBlockWorkspace
        private
        integer :: nx_capacity = 0
        integer :: ny_capacity = 0
        integer :: allocation_generation = 0
        real(dp), allocatable :: candidate(:,:,:)
        real(dp), allocatable :: r(:,:,:), r_shadow(:,:,:)
        real(dp), allocatable :: p(:,:,:), p_hat(:,:,:)
        real(dp), allocatable :: v(:,:,:), t(:,:,:), modal(:,:,:)
        real(dp), allocatable :: field(:,:), diffusion_field(:,:)
        ! v27: cache of the drift-aware preconditioner (Schur factor, scratch).
        type(DriftSeparablePreconditioner) :: drift
        ! v28: banded factorisations of the general operator (module general_direct).
        type(GeneralDirectSolver) :: direct
    contains
        procedure, public :: reserve => spatial_block_workspace_reserve
        procedure, public :: clear => spatial_block_workspace_clear
        procedure, public :: ready_for => spatial_block_workspace_ready_for
        procedure, public :: get_capacity => spatial_block_workspace_get_capacity
        procedure, public :: generation => spatial_block_workspace_generation
    end type SpatialBlockWorkspace

    ! Transactional wrapper storage for a scalar variable-diffusion solve:
    ! two fields preserve the caller's candidate and certify its residual,
    ! while the nested seven-field VariableCGWorkspace owns the recurrence
    ! and constant-reference DST scratch.  As for the block pool, callers
    ! must use a distinct object for every simultaneous solve.
    type, public :: SpatialVariableWorkspace
        private
        integer :: nx_capacity = 0
        integer :: ny_capacity = 0
        integer :: allocation_generation = 0
        real(dp), allocatable :: candidate(:,:), operator_image(:,:)
        type(VariableCGWorkspace), allocatable :: cg_workspace
    contains
        procedure, public :: reserve => spatial_variable_workspace_reserve
        procedure, public :: clear => spatial_variable_workspace_clear
        procedure, public :: ready_for => spatial_variable_workspace_ready_for
        procedure, public :: get_capacity => spatial_variable_workspace_get_capacity
        procedure, public :: generation => spatial_variable_workspace_generation
    end type SpatialVariableWorkspace

    public :: solve_shifted_laplacian
    public :: solve_shifted_variable_diffusion
    public :: solve_coupled_variable_diffusion
    public :: solve_coupled_general_operator
    ! v29: cached per-point eliminations of the DST preconditioners' 3x3 modal systems (two entries, least
    ! recently used replaced). Bit-identical to SOLVE_DENSE3_PIVOT. On by default; spatial_set_modal_cache(.false.)
    ! restores the per-point path.
    type :: ModalFactorCache
        logical :: valid = .false.
        integer :: kind = 0, nx = 0, ny = 0, last_use = 0
        real(dp) :: theta = 0.0_dp, p1 = 0.0_dp, p2 = 0.0_dp
        real(dp) :: coupling(3,3) = 0.0_dp
        real(dp), allocatable :: mu(:), nu(:)
        integer, allocatable :: piv(:,:,:)
        real(dp), allocatable :: fac(:,:,:)
    end type ModalFactorCache
    type(ModalFactorCache), save :: modal_cache(2)
    integer, save :: modal_cache_clock = 0
    logical, save :: modal_cache_on = .true.
    public :: spatial_set_modal_cache
    public :: solve_shifted_general_operator
    public :: spatial_status_message, spatial_backend_name

contains

    pure logical function spatial_block_workspace_ready_for(self,nx,ny) result(ready)
        class(SpatialBlockWorkspace), intent(in) :: self
        integer, intent(in) :: nx, ny

        ready = .false.
        if (nx < 1 .or. ny < 1) return
        if (self%nx_capacity /= nx .or. self%ny_capacity /= ny) return
        if (.not. allocated(self%candidate) .or. .not. allocated(self%r) .or. &
            .not. allocated(self%r_shadow) .or. .not. allocated(self%p) .or. &
            .not. allocated(self%p_hat) .or. .not. allocated(self%v) .or. &
            .not. allocated(self%t) .or. .not. allocated(self%modal) .or. &
            .not. allocated(self%field) .or. &
            .not. allocated(self%diffusion_field)) return
        if (any(shape(self%candidate) /= [3,nx,ny]) .or. &
            any(shape(self%r) /= [3,nx,ny]) .or. &
            any(shape(self%r_shadow) /= [3,nx,ny]) .or. &
            any(shape(self%p) /= [3,nx,ny]) .or. &
            any(shape(self%p_hat) /= [3,nx,ny]) .or. &
            any(shape(self%v) /= [3,nx,ny]) .or. &
            any(shape(self%t) /= [3,nx,ny]) .or. &
            any(shape(self%modal) /= [3,nx,ny]) .or. &
            any(shape(self%field) /= [nx,ny]) .or. &
            any(shape(self%diffusion_field) /= [nx,ny])) return
        ready = .true.
    end function spatial_block_workspace_ready_for

    pure subroutine spatial_block_workspace_get_capacity(self,nx,ny)
        class(SpatialBlockWorkspace), intent(in) :: self
        integer, intent(out) :: nx, ny

        nx = self%nx_capacity
        ny = self%ny_capacity
    end subroutine spatial_block_workspace_get_capacity

    pure integer function spatial_block_workspace_generation(self) result(generation)
        class(SpatialBlockWorkspace), intent(in) :: self

        generation = self%allocation_generation
    end function spatial_block_workspace_generation

    subroutine spatial_block_workspace_clear(self)
        class(SpatialBlockWorkspace), intent(inout) :: self

        if (allocated(self%candidate)) deallocate(self%candidate)
        if (allocated(self%r)) deallocate(self%r)
        if (allocated(self%r_shadow)) deallocate(self%r_shadow)
        if (allocated(self%p)) deallocate(self%p)
        if (allocated(self%p_hat)) deallocate(self%p_hat)
        if (allocated(self%v)) deallocate(self%v)
        if (allocated(self%t)) deallocate(self%t)
        if (allocated(self%modal)) deallocate(self%modal)
        if (allocated(self%field)) deallocate(self%field)
        if (allocated(self%diffusion_field)) deallocate(self%diffusion_field)
        call drift_precond_reset(self%drift)
        call gdirect_reset(self%direct)
        self%nx_capacity = 0
        self%ny_capacity = 0
    end subroutine spatial_block_workspace_clear

    subroutine spatial_block_workspace_reserve(self,nx,ny,status)
        class(SpatialBlockWorkspace), intent(inout) :: self
        integer, intent(in) :: nx, ny
        integer, intent(out) :: status
        type(SpatialBlockWorkspace) :: fresh
        integer(int64) :: nxy, field_count
        integer :: alloc_status

        status = SPATIAL_BAD_INPUT
        if (nx < 1 .or. ny < 1) return
        if (self%ready_for(nx,ny)) then
            status = SPATIAL_SUCCESS
            return
        end if

        ! There are twenty-six Nx-by-Ny real equivalents in this pool.  Check
        ! the aggregate count before forming allocation extents so impossible
        ! requests fail deterministically rather than through integer wrap.
        nxy = int(nx,int64)
        field_count = SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT
        if (nxy > huge(nxy)/int(ny,int64)) then
            status = SPATIAL_ALLOCATION_FAILURE
            return
        end if
        nxy = nxy*int(ny,int64)
        if (nxy > huge(nxy)/field_count) then
            status = SPATIAL_ALLOCATION_FAILURE
            return
        end if

        allocate(fresh%candidate(3,nx,ny),fresh%r(3,nx,ny), &
                 fresh%r_shadow(3,nx,ny),fresh%p(3,nx,ny), &
                 fresh%p_hat(3,nx,ny),fresh%v(3,nx,ny), &
                 fresh%t(3,nx,ny),fresh%modal(3,nx,ny), &
                 fresh%field(nx,ny),fresh%diffusion_field(nx,ny), &
                 stat=alloc_status)
        if (alloc_status /= 0) then
            status = SPATIAL_ALLOCATION_FAILURE
            return
        end if

        ! Commit the resize only after the replacement is complete.  Hence a
        ! failed resize leaves an existing, smaller workspace usable.
        call self%clear()
        call move_alloc(fresh%candidate,self%candidate)
        call move_alloc(fresh%r,self%r)
        call move_alloc(fresh%r_shadow,self%r_shadow)
        call move_alloc(fresh%p,self%p)
        call move_alloc(fresh%p_hat,self%p_hat)
        call move_alloc(fresh%v,self%v)
        call move_alloc(fresh%t,self%t)
        call move_alloc(fresh%modal,self%modal)
        call move_alloc(fresh%field,self%field)
        call move_alloc(fresh%diffusion_field,self%diffusion_field)
        self%nx_capacity = nx
        self%ny_capacity = ny
        if (self%allocation_generation < huge(self%allocation_generation)) then
            self%allocation_generation = self%allocation_generation+1
        end if
        status = SPATIAL_SUCCESS
    end subroutine spatial_block_workspace_reserve

    logical function spatial_variable_workspace_ready_for(self,nx,ny) result(ready)
        class(SpatialVariableWorkspace), intent(in) :: self
        integer, intent(in) :: nx, ny
        integer :: cg_nx, cg_ny
        logical :: cg_allocated

        ready = .false.
        if (nx < 1 .or. ny < 1) return
        if (self%nx_capacity /= nx .or. self%ny_capacity /= ny) return
        if (.not. allocated(self%candidate) .or. &
            .not. allocated(self%operator_image) .or. &
            .not. allocated(self%cg_workspace)) return
        if (any(shape(self%candidate) /= [nx,ny]) .or. &
            any(shape(self%operator_image) /= [nx,ny])) return
        call self%cg_workspace%query(nx=cg_nx,ny=cg_ny,is_allocated=cg_allocated)
        ready = cg_allocated .and. cg_nx == nx .and. cg_ny == ny
    end function spatial_variable_workspace_ready_for

    pure subroutine spatial_variable_workspace_get_capacity(self,nx,ny)
        class(SpatialVariableWorkspace), intent(in) :: self
        integer, intent(out) :: nx, ny

        nx = self%nx_capacity
        ny = self%ny_capacity
    end subroutine spatial_variable_workspace_get_capacity

    pure integer function spatial_variable_workspace_generation(self) result(generation)
        class(SpatialVariableWorkspace), intent(in) :: self

        generation = self%allocation_generation
    end function spatial_variable_workspace_generation

    subroutine spatial_variable_workspace_clear(self)
        class(SpatialVariableWorkspace), intent(inout) :: self

        if (allocated(self%candidate)) deallocate(self%candidate)
        if (allocated(self%operator_image)) deallocate(self%operator_image)
        if (allocated(self%cg_workspace)) deallocate(self%cg_workspace)
        self%nx_capacity = 0
        self%ny_capacity = 0
    end subroutine spatial_variable_workspace_clear

    subroutine spatial_variable_workspace_reserve(self,nx,ny,status)
        class(SpatialVariableWorkspace), intent(inout) :: self
        integer, intent(in) :: nx, ny
        integer, intent(out) :: status
        real(dp), allocatable :: fresh_candidate(:,:), fresh_operator(:,:)
        type(VariableCGWorkspace), allocatable :: fresh_cg
        integer(int64) :: nxy, field_count
        integer :: alloc_status, cg_status

        status = SPATIAL_BAD_INPUT
        if (nx < 1 .or. ny < 1) return
        if (self%ready_for(nx,ny)) then
            status = SPATIAL_SUCCESS
            return
        end if
        nxy = int(nx,int64)
        field_count = SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT
        if (nxy > huge(nxy)/int(ny,int64)) then
            status = SPATIAL_ALLOCATION_FAILURE
            return
        end if
        nxy = nxy*int(ny,int64)
        if (nxy > huge(nxy)/field_count) then
            status = SPATIAL_ALLOCATION_FAILURE
            return
        end if

        allocate(fresh_candidate(nx,ny),fresh_operator(nx,ny),fresh_cg, &
                 stat=alloc_status)
        if (alloc_status /= 0) then
            status = SPATIAL_ALLOCATION_FAILURE
            return
        end if
        call fresh_cg%reserve(nx,ny,cg_status)
        if (cg_status /= VCG_SUCCESS) then
            select case (cg_status)
            case (VCG_ENTRY_LIMIT,VCG_ALLOCATION_FAILURE,VCG_SIZE_OVERFLOW)
                status = SPATIAL_ALLOCATION_FAILURE
            case default
                status = SPATIAL_BAD_INPUT
            end select
            return
        end if

        call self%clear()
        call move_alloc(fresh_candidate,self%candidate)
        call move_alloc(fresh_operator,self%operator_image)
        call move_alloc(fresh_cg,self%cg_workspace)
        self%nx_capacity = nx
        self%ny_capacity = ny
        if (self%allocation_generation < huge(self%allocation_generation)) then
            self%allocation_generation = self%allocation_generation+1
        end if
        status = SPATIAL_SUCCESS
    end subroutine spatial_variable_workspace_reserve

    pure logical function finite_2d(a)
        real(dp), intent(in) :: a(:,:)
        finite_2d = all(ieee_is_finite(a))
    end function finite_2d

    pure logical function finite_3d(a)
        real(dp), intent(in) :: a(:,:,:)
        finite_3d = all(ieee_is_finite(a))
    end function finite_3d

    pure real(dp) function safe_norm2(a) result(value)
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
                        ssq = 1.0_dp+ssq*(scale/ax)**2
                        scale = ax
                    else
                        ssq = ssq+(ax/scale)**2
                    end if
                end if
            end do
        end do
        if (scale <= 0.0_dp) then
            value = 0.0_dp
        else
            value = scale*sqrt(ssq)
        end if
    end function safe_norm2

    pure real(dp) function safe_relative_ratio(numerator,denominator) result(value)
        real(dp), intent(in) :: numerator, denominator

        if (numerator <= 0.0_dp) then
            value = 0.0_dp
        else if (denominator <= 0.0_dp .or. &
                 denominator <= numerator/huge(1.0_dp)) then
            value = huge(1.0_dp)
        else
            value = numerator/denominator
        end if
    end function safe_relative_ratio

    pure logical function valid_options(options)
        type(SpatialSolveOptions), intent(in) :: options
        valid_options = finite_options(options) .and. options%rtol >= 0.0_dp .and. &
            options%atol >= 0.0_dp .and. options%max_iterations >= 0 .and. &
            options%max_residual_replacements >= 0 .and. &
            (options%rtol > 0.0_dp .or. options%atol > 0.0_dp)
    end function valid_options

    pure logical function finite_options(options)
        type(SpatialSolveOptions), intent(in) :: options
        finite_options = ieee_is_finite(options%rtol) .and. &
            ieee_is_finite(options%atol)
    end function finite_options

    logical function frac_spatial_structure_valid(solver)
        type(FracPDESolver2D), intent(in) :: solver

        frac_spatial_structure_valid = .false.
        if (solver%Nx < 1 .or. solver%Ny < 1) return
        if (.not. allocated(solver%w_ustar) .or. &
            .not. allocated(solver%w_Au)) return
        if (size(solver%w_ustar,1) /= solver%Nx .or. &
            size(solver%w_ustar,2) /= solver%Ny .or. &
            size(solver%w_Au,1) /= solver%Nx .or. &
            size(solver%w_Au,2) /= solver%Ny) return
        if (grid3d_matches(solver%Nx,solver%Ny)) then
            ! 3D port: the shared 2D plan is the small (Nx x Nx) placeholder
            ! built by solver_init; 3D transforms live in grid3d_backend.
            frac_spatial_structure_valid = solver%dst_plan%nx == solver%Nx .and. &
                solver%dst_plan%ny == solver%Nx .and. solver%dst_plan%valid()
            return
        end if
        if (solver%dst_plan%nx /= solver%Nx .or. &
            solver%dst_plan%ny /= solver%Ny) return
        if (.not. allocated(solver%dst_plan%qx) .or. &
            .not. allocated(solver%dst_plan%qy) .or. &
            .not. allocated(solver%dst_plan%mu) .or. &
            .not. allocated(solver%dst_plan%nu)) return
        if (size(solver%dst_plan%qx,1) /= solver%Nx .or. &
            size(solver%dst_plan%qx,2) /= solver%Nx .or. &
            size(solver%dst_plan%qy,1) /= solver%Ny .or. &
            size(solver%dst_plan%qy,2) /= solver%Ny .or. &
            size(solver%dst_plan%mu) /= solver%Nx .or. &
            size(solver%dst_plan%nu) /= solver%Ny) return
        frac_spatial_structure_valid = .true.
    end function frac_spatial_structure_valid

    logical function frac_spatial_data_finite(solver)
        type(FracPDESolver2D), intent(in) :: solver

        frac_spatial_data_finite = ieee_is_finite(solver%dx) .and. &
            ieee_is_finite(solver%dy) .and. &
            ieee_is_finite(solver%dst_plan%dx) .and. &
            ieee_is_finite(solver%dst_plan%dy) .and. &
            all(ieee_is_finite(solver%dst_plan%qx)) .and. &
            all(ieee_is_finite(solver%dst_plan%qy)) .and. &
            all(ieee_is_finite(solver%dst_plan%mu)) .and. &
            all(ieee_is_finite(solver%dst_plan%nu))
    end function frac_spatial_data_finite

    logical function frac_spatial_parameters_valid(solver)
        type(FracPDESolver2D), intent(in) :: solver

        frac_spatial_parameters_valid = solver%dx > 0.0_dp .and. &
            solver%dy > 0.0_dp .and. &
            abs(solver%dst_plan%dx-solver%dx) <= &
                10.0_dp*epsilon(1.0_dp)*max(solver%dst_plan%dx,solver%dx) .and. &
            abs(solver%dst_plan%dy-solver%dy) <= &
                10.0_dp*epsilon(1.0_dp)*max(solver%dst_plan%dy,solver%dy) .and. &
            all(solver%dst_plan%mu > 0.0_dp) .and. &
            all(solver%dst_plan%nu > 0.0_dp)
    end function frac_spatial_parameters_valid

    logical function general_structure_valid(op)
        type(GeneralOperator2D), intent(in) :: op

        general_structure_valid = .false.
        if (op%Nx < 1 .or. op%Ny < 1) return
        if (.not. allocated(op%a_coef) .or. .not. allocated(op%b_coef) .or. &
            .not. allocated(op%c_coef) .or. .not. allocated(op%d_coef) .or. &
            .not. allocated(op%e_coef) .or. .not. allocated(op%g_coef)) return
        if (size(op%a_coef,1) /= op%Nx .or. size(op%a_coef,2) /= op%Ny .or. &
            size(op%b_coef,1) /= op%Nx .or. size(op%b_coef,2) /= op%Ny .or. &
            size(op%c_coef,1) /= op%Nx .or. size(op%c_coef,2) /= op%Ny .or. &
            size(op%d_coef,1) /= op%Nx .or. size(op%d_coef,2) /= op%Ny .or. &
            size(op%e_coef,1) /= op%Nx .or. size(op%e_coef,2) /= op%Ny .or. &
            size(op%g_coef,1) /= op%Nx .or. size(op%g_coef,2) /= op%Ny) return
        general_structure_valid = .true.
    end function general_structure_valid

    logical function general_data_finite(op)
        type(GeneralOperator2D), intent(in) :: op

        general_data_finite = ieee_is_finite(op%dx) .and. &
            ieee_is_finite(op%dy) .and. ieee_is_finite(op%a_ref) .and. &
            ieee_is_finite(op%c_ref) .and. all(ieee_is_finite(op%a_coef)) .and. &
            all(ieee_is_finite(op%b_coef)) .and. &
            all(ieee_is_finite(op%c_coef)) .and. &
            all(ieee_is_finite(op%d_coef)) .and. &
            all(ieee_is_finite(op%e_coef)) .and. &
            all(ieee_is_finite(op%g_coef))
    end function general_data_finite

    pure logical function general_block_data_finite(op) result(finite_data)
        type(GeneralOperator2D), intent(in) :: op

        finite_data = ieee_is_finite(op%dx) .and. ieee_is_finite(op%dy) .and. &
            all(ieee_is_finite(op%a_coef)) .and. &
            all(ieee_is_finite(op%b_coef)) .and. &
            all(ieee_is_finite(op%c_coef)) .and. &
            all(ieee_is_finite(op%d_coef)) .and. &
            all(ieee_is_finite(op%e_coef)) .and. &
            all(ieee_is_finite(op%g_coef))
    end function general_block_data_finite

    pure logical function general_grid_matches_solver(solver,op) result(matches)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp) :: dx_scale, dy_scale

        matches = .false.
        if (solver%Nx /= op%Nx .or. solver%Ny /= op%Ny) return
        if (solver%dx <= 0.0_dp .or. solver%dy <= 0.0_dp .or. &
            op%dx <= 0.0_dp .or. op%dy <= 0.0_dp) return
        dx_scale = max(abs(solver%dx),abs(op%dx))
        dy_scale = max(abs(solver%dy),abs(op%dy))
        if (abs(solver%dx-op%dx) > 32.0_dp*epsilon(1.0_dp)*dx_scale) return
        if (abs(solver%dy-op%dy) > 32.0_dp*epsilon(1.0_dp)*dy_scale) return
        matches = .true.
    end function general_grid_matches_solver

    pure logical function general_block_operator_admissible(op) result(admissible)
        type(GeneralOperator2D), intent(in) :: op
        real(dp) :: sqrt_a, sqrt_c, cross_ratio
        integer :: i, j

        admissible = .false.
        if (op%dx <= 0.0_dp .or. op%dy <= 0.0_dp) return
        do j = 1, op%Ny
            do i = 1, op%Nx
                if (op%a_coef(i,j) <= 0.0_dp .or. &
                    op%c_coef(i,j) <= 0.0_dp .or. op%g_coef(i,j) > 0.0_dp) return
                ! Positive definiteness of [[a,b],[b,c]] without forming
                ! a*c, which may overflow even for admissible finite data.
                sqrt_a = sqrt(op%a_coef(i,j))
                sqrt_c = sqrt(op%c_coef(i,j))
                cross_ratio = abs(op%b_coef(i,j))/max(sqrt_a,sqrt_c)
                if (.not. ieee_is_finite(cross_ratio) .or. &
                    cross_ratio >= min(sqrt_a,sqrt_c)) return
            end do
        end do
        admissible = .true.
    end function general_block_operator_admissible

    pure subroutine general_reference_means(op,a_mean,c_mean,ok)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(out) :: a_mean, c_mean
        logical, intent(out) :: ok
        real(dp) :: a_scale, c_scale, entry_count, a_sum_scaled, c_sum_scaled
        integer :: i, j

        a_mean = 0.0_dp
        c_mean = 0.0_dp
        ok = .false.
        a_scale = maxval(op%a_coef)
        c_scale = maxval(op%c_coef)
        entry_count = real(size(op%a_coef,kind=int64),dp)
        if (.not. ieee_is_finite(a_scale) .or. .not. ieee_is_finite(c_scale) .or. &
            .not. ieee_is_finite(entry_count) .or. a_scale <= 0.0_dp .or. &
            c_scale <= 0.0_dp .or. entry_count <= 0.0_dp) return
        a_sum_scaled = 0.0_dp
        c_sum_scaled = 0.0_dp
        do j = 1, op%Ny
            do i = 1, op%Nx
                a_sum_scaled = a_sum_scaled+op%a_coef(i,j)/a_scale
                c_sum_scaled = c_sum_scaled+op%c_coef(i,j)/c_scale
            end do
        end do
        a_mean = a_scale*(a_sum_scaled/entry_count)
        c_mean = c_scale*(c_sum_scaled/entry_count)
        ok = ieee_is_finite(a_mean) .and. ieee_is_finite(c_mean) .and. &
            a_mean > 0.0_dp .and. c_mean > 0.0_dp
    end subroutine general_reference_means

    function spatial_backend_name(backend) result(name)
        integer, intent(in) :: backend
        character(len=40) :: name
        select case (backend)
        case (SPATIAL_AUTO); name = 'automatic admissibility-first selector'
        case (SPATIAL_PRODUCT_ADI); name = 'one-product ADI'
        case (SPATIAL_ADI_PCG); name = 'ADI-preconditioned PCG'
        case (SPATIAL_DST); name = 'direct DST'
        case (SPATIAL_VARIABLE_CG); name = 'DST-reference variable-diffusion CG'
        case (SPATIAL_GENERAL_RICHARDSON); name = 'general-operator Richardson'
        case (SPATIAL_GENERAL_BICGSTAB); name = 'general-operator BiCGStab'
        case (SPATIAL_VARIABLE_BLOCK_BICGSTAB)
            name = 'coupled variable-diffusion BiCGStab'
        case (SPATIAL_GENERAL_BLOCK_BICGSTAB)
            name = 'coupled general-operator BiCGStab'
        case default; name = 'unknown spatial backend'
        end select
    end function spatial_backend_name

    function spatial_status_message(status) result(message)
        integer, intent(in) :: status
        character(len=96) :: message
        select case (status)
        case (SPATIAL_SUCCESS); message = 'success with certified original-system residual'
        case (SPATIAL_MAX_ITER); message = 'maximum iteration count reached'
        case (SPATIAL_BREAKDOWN); message = 'iterative solver breakdown'
        case (SPATIAL_NONFINITE); message = 'non-finite input or arithmetic'
        case (SPATIAL_BAD_INPUT); message = 'invalid spatial-solve input'
        case (SPATIAL_RESIDUAL_FAILURE); message = 'candidate failed the original-system residual budget'
        case (SPATIAL_INADMISSIBLE); message = 'requested backend is not admissible for this operator'
        case (SPATIAL_PRECONDITIONER_FAILURE); message = 'spatial preconditioner application failed'
        case (SPATIAL_ALLOCATION_FAILURE); message = 'spatial workspace allocation failed'
        case default; message = 'unknown spatial status'
        end select
    end function spatial_status_message

    subroutine set_residual_inf(b, candidate, operator_image, shift, result, options)
        real(dp), intent(in) :: b(:,:), candidate(:,:), operator_image(:,:), shift
        type(SpatialSolveResult), intent(inout) :: result
        type(SpatialSolveOptions), intent(in) :: options
        real(dp) :: bnorm, threshold
        integer :: previous_status

        previous_status = result%status
        if (.not. finite_2d(b) .or. .not. finite_2d(candidate) .or. &
            .not. finite_2d(operator_image)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        bnorm = maxval(abs(b))
        result%absolute_residual = maxval(abs(b-candidate+shift*operator_image))
        result%relative_residual = safe_relative_ratio(result%absolute_residual,bnorm)
        threshold = options%atol+options%rtol*bnorm
        if (.not. ieee_is_finite(result%absolute_residual) .or. &
            .not. ieee_is_finite(result%relative_residual) .or. &
            .not. ieee_is_finite(threshold)) then
            result%status = SPATIAL_NONFINITE
        else if (result%absolute_residual <= threshold) then
            result%status = SPATIAL_SUCCESS
            result%residual_certified = .true.
        else if (previous_status == SPATIAL_SUCCESS) then
            result%status = SPATIAL_RESIDUAL_FAILURE
        else
            result%status = previous_status
        end if
    end subroutine set_residual_inf

    subroutine map_frac_status(status_in, status_out)
        integer, intent(in) :: status_in
        integer, intent(out) :: status_out
        select case (status_in)
        case (F_SUCCESS); status_out = SPATIAL_SUCCESS
        case (F_MAX_ITER); status_out = SPATIAL_MAX_ITER
        case (F_BREAKDOWN); status_out = SPATIAL_BREAKDOWN
        case (F_NONFINITE); status_out = SPATIAL_NONFINITE
        case (F_ALLOCATION_FAILURE); status_out = SPATIAL_ALLOCATION_FAILURE
        case default; status_out = SPATIAL_BAD_INPUT
        end select
    end subroutine map_frac_status

    pure subroutine scaled_norm_3d(a, scale_a, norm_scaled, ok)
        real(dp), intent(in) :: a(:,:,:)
        real(dp), intent(out) :: scale_a, norm_scaled
        logical, intent(out) :: ok

        scale_a = 0.0_dp
        norm_scaled = 0.0_dp
        ok = .false.
        if (.not. finite_3d(a)) return
        scale_a = maxval(abs(a))
        if (scale_a <= 0.0_dp) then
            ok = .true.
            return
        end if
        norm_scaled = sqrt(sum((a/scale_a)**2))
        ok = ieee_is_finite(norm_scaled)
    end subroutine scaled_norm_3d

    ! Return the dot product after separately scaling each vector by its
    ! max norm.  Keeping the two physical scales outside the sum prevents a
    ! harmless rescaling of the linear system from causing dot-product
    ! underflow or overflow in the BiCGStab breakdown tests.
    pure subroutine scaled_dot_3d(a, b, scale_a, scale_b, value, ok)
        real(dp), intent(in) :: a(:,:,:), b(:,:,:), scale_a, scale_b
        real(dp), intent(out) :: value
        logical, intent(out) :: ok

        value = 0.0_dp
        ok = .false.
        if (.not. finite_3d(a) .or. .not. finite_3d(b) .or. &
            .not. ieee_is_finite(scale_a) .or. &
            .not. ieee_is_finite(scale_b) .or. &
            scale_a < 0.0_dp .or. scale_b < 0.0_dp) return
        if (scale_a <= 0.0_dp .or. scale_b <= 0.0_dp) then
            ok = .true.
            return
        end if
        value = sum((a/scale_a)*(b/scale_b))
        ok = ieee_is_finite(value)
    end subroutine scaled_dot_3d

    pure logical function bicg_scaled_breakdown(product_scaled, norm_a_scaled, &
                                                 norm_b_scaled)
        real(dp), intent(in) :: product_scaled, norm_a_scaled, norm_b_scaled
        real(dp), parameter :: breakdown_factor = 100.0_dp*epsilon(1.0_dp)

        bicg_scaled_breakdown = .true.
        if (.not. ieee_is_finite(product_scaled) .or. &
            .not. ieee_is_finite(norm_a_scaled) .or. &
            .not. ieee_is_finite(norm_b_scaled)) return
        if (norm_a_scaled <= 0.0_dp .or. norm_b_scaled <= 0.0_dp) return
        bicg_scaled_breakdown = abs(product_scaled)/norm_a_scaled <= &
            breakdown_factor*norm_b_scaled
    end function bicg_scaled_breakdown

    pure subroutine safe_nonnegative_product3(a, b, c, value, ok)
        real(dp), intent(in) :: a, b, c
        real(dp), intent(out) :: value
        logical, intent(out) :: ok
        real(dp) :: mantissa, largest_fraction
        integer :: combined_exponent, minimum_subnormal_exponent

        value = 0.0_dp
        ok = .false.
        if (.not. ieee_is_finite(a) .or. .not. ieee_is_finite(b) .or. &
            .not. ieee_is_finite(c) .or. a < 0.0_dp .or. b < 0.0_dp .or. &
            c < 0.0_dp) return
        if (a <= 0.0_dp .or. b <= 0.0_dp .or. c <= 0.0_dp) then
            ok = .true.
            return
        end if

        mantissa = fraction(a)*fraction(b)*fraction(c)
        combined_exponent = exponent(a)+exponent(b)+exponent(c)
        do while (mantissa < 0.5_dp)
            mantissa = 2.0_dp*mantissa
            combined_exponent = combined_exponent-1
        end do
        largest_fraction = fraction(huge(1.0_dp))
        if (combined_exponent > maxexponent(1.0_dp)) return
        if (combined_exponent == maxexponent(1.0_dp) .and. &
            mantissa > largest_fraction) return

        minimum_subnormal_exponent = minexponent(1.0_dp)-digits(1.0_dp)+1
        if (combined_exponent < minimum_subnormal_exponent) then
            value = 0.0_dp
            ok = .true.
            return
        end if
        value = scale(mantissa,combined_exponent)
        ok = ieee_is_finite(value)
    end subroutine safe_nonnegative_product3

    subroutine spatial_set_modal_cache(enabled)
        logical, intent(in) :: enabled
        modal_cache_on = enabled
        modal_cache(1)%valid = .false.
        modal_cache(2)%valid = .false.
    end subroutine spatial_set_modal_cache

    ! Find or build the eliminations of I + factor(i,j)*coupling at every modal point, as SOLVE_DENSE3_PIVOT does
    ! them. SLOT = 0 if a point cannot be factorised that way; the caller then keeps the per-point path.
    ! KIND 1 (general route): factor = theta*p1*mu(i) + theta*p2*nu(j); KIND 2 (variable): theta*p1*(mu(i)+nu(j)).
    subroutine modal_factors(solver,kind,theta,coupling,p1,p2,slot)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: kind
        real(dp), intent(in) :: theta, coupling(3,3), p1, p2
        integer, intent(out) :: slot
        real(dp) :: a(3,3), row_tmp(3), x_factor, y_factor, modal_factor, eigenvalue
        real(dp) :: matrix_scale, pivot_tolerance, multiplier
        integer :: s, i, j, k, r, row, pivot_row, nx, ny, alloc_stat
        logical :: x_ok, y_ok

        slot = 0
        nx = solver%Nx
        ny = solver%Ny
        modal_cache_clock = modal_cache_clock+1
        do s = 1, 2
            if (.not. modal_cache(s)%valid) cycle
            if (modal_cache(s)%kind /= kind .or. modal_cache(s)%nx /= nx .or. &
                modal_cache(s)%ny /= ny) cycle
            if (.not. (modal_cache(s)%theta == theta .and. modal_cache(s)%p1 == p1 .and. &
                       modal_cache(s)%p2 == p2)) cycle
            if (.not. all(modal_cache(s)%coupling == coupling)) cycle
            if (.not. all(modal_cache(s)%mu == solver%dst_plan%mu(1:nx))) cycle
            if (.not. all(modal_cache(s)%nu == solver%dst_plan%nu(1:ny))) cycle
            modal_cache(s)%last_use = modal_cache_clock
            slot = s
            return
        end do
        if (.not. modal_cache(1)%valid) then
            s = 1
        else if (.not. modal_cache(2)%valid) then
            s = 2
        else if (modal_cache(1)%last_use <= modal_cache(2)%last_use) then
            s = 1
        else
            s = 2
        end if
        modal_cache(s)%valid = .false.
        if (allocated(modal_cache(s)%fac)) then
            if (any(shape(modal_cache(s)%fac) /= [9,nx,ny])) then
                deallocate(modal_cache(s)%fac,modal_cache(s)%piv,modal_cache(s)%mu,modal_cache(s)%nu)
            end if
        end if
        if (.not. allocated(modal_cache(s)%fac)) then
            allocate(modal_cache(s)%fac(9,nx,ny),modal_cache(s)%piv(2,nx,ny), &
                     modal_cache(s)%mu(nx),modal_cache(s)%nu(ny),stat=alloc_stat)
            if (alloc_stat /= 0) return
        end if
        do j = 1, ny
            do i = 1, nx
                if (kind == 1) then
                    call safe_nonnegative_product3(theta,p1,solver%dst_plan%mu(i),x_factor,x_ok)
                    call safe_nonnegative_product3(theta,p2,solver%dst_plan%nu(j),y_factor,y_ok)
                    if (.not. x_ok .or. .not. y_ok .or. x_factor > huge(1.0_dp)-y_factor) return
                    modal_factor = x_factor+y_factor
                else
                    eigenvalue = solver%dst_plan%mu(i)+solver%dst_plan%nu(j)
                    call safe_nonnegative_product3(theta,p1,eigenvalue,modal_factor,x_ok)
                    if (.not. x_ok) return
                end if
                a = modal_factor*coupling
                a(1,1) = a(1,1)+1.0_dp
                a(2,2) = a(2,2)+1.0_dp
                a(3,3) = a(3,3)+1.0_dp
                if (.not. all(ieee_is_finite(a))) return
                matrix_scale = maxval(abs(a))
                if (matrix_scale <= 0.0_dp) return
                pivot_tolerance = 100.0_dp*epsilon(1.0_dp)*matrix_scale
                r = 0
                do k = 1, 2
                    pivot_row = k-1+maxloc(abs(a(k:3,k)),dim=1)
                    if (abs(a(pivot_row,k)) <= pivot_tolerance) return
                    if (pivot_row /= k) then
                        row_tmp = a(k,:)
                        a(k,:) = a(pivot_row,:)
                        a(pivot_row,:) = row_tmp
                    end if
                    modal_cache(s)%piv(k,i,j) = pivot_row
                    do row = k+1, 3
                        multiplier = a(row,k)/a(k,k)
                        a(row,k:3) = a(row,k:3)-multiplier*a(k,k:3)
                        r = r+1
                        modal_cache(s)%fac(r,i,j) = multiplier
                    end do
                    if (.not. all(ieee_is_finite(a))) return
                end do
                if (abs(a(3,3)) <= pivot_tolerance .or. abs(a(2,2)) <= pivot_tolerance .or. &
                    abs(a(1,1)) <= pivot_tolerance) return
                modal_cache(s)%fac(4,i,j) = a(1,1)
                modal_cache(s)%fac(5,i,j) = a(1,2)
                modal_cache(s)%fac(6,i,j) = a(1,3)
                modal_cache(s)%fac(7,i,j) = a(2,2)
                modal_cache(s)%fac(8,i,j) = a(2,3)
                modal_cache(s)%fac(9,i,j) = a(3,3)
            end do
        end do
        modal_cache(s)%kind = kind
        modal_cache(s)%nx = nx
        modal_cache(s)%ny = ny
        modal_cache(s)%theta = theta
        modal_cache(s)%p1 = p1
        modal_cache(s)%p2 = p2
        modal_cache(s)%coupling = coupling
        modal_cache(s)%mu = solver%dst_plan%mu(1:nx)
        modal_cache(s)%nu = solver%dst_plan%nu(1:ny)
        modal_cache(s)%last_use = modal_cache_clock
        modal_cache(s)%valid = .true.
        slot = s
    end subroutine modal_factors

    ! The right-hand-side half of SOLVE_DENSE3_PIVOT with cached eliminations, in place; non-finite values
    ! propagate to the caller's final finiteness check.
    subroutine apply_modal_factors(c,nx,ny,modal_values)
        type(ModalFactorCache), intent(in) :: c
        integer, intent(in) :: nx, ny
        real(dp), intent(inout) :: modal_values(3,nx,ny)
        real(dp) :: a(3,3), q(3), solution(3), scalar_tmp
        integer :: i, j, pivot_row

        a = 0.0_dp
        do j = 1, ny
            do i = 1, nx
                q = modal_values(:,i,j)
                pivot_row = c%piv(1,i,j)
                if (pivot_row /= 1) then
                    scalar_tmp = q(1)
                    q(1) = q(pivot_row)
                    q(pivot_row) = scalar_tmp
                end if
                q(2) = q(2)-c%fac(1,i,j)*q(1)
                q(3) = q(3)-c%fac(2,i,j)*q(1)
                pivot_row = c%piv(2,i,j)
                if (pivot_row /= 2) then
                    scalar_tmp = q(2)
                    q(2) = q(pivot_row)
                    q(pivot_row) = scalar_tmp
                end if
                q(3) = q(3)-c%fac(3,i,j)*q(2)
                a(1,1) = c%fac(4,i,j)
                a(1,2) = c%fac(5,i,j)
                a(1,3) = c%fac(6,i,j)
                a(2,2) = c%fac(7,i,j)
                a(2,3) = c%fac(8,i,j)
                a(3,3) = c%fac(9,i,j)
                solution(3) = q(3)/a(3,3)
                solution(2) = (q(2)-sum(a(2,3:3)*solution(3:3)))/a(2,2)
                solution(1) = (q(1)-sum(a(1,2:3)*solution(2:3)))/a(1,1)
                modal_values(:,i,j) = solution
            end do
        end do
    end subroutine apply_modal_factors

    subroutine solve_dense3_pivot(matrix, rhs, solution, status)
        real(dp), intent(in) :: matrix(3,3), rhs(3)
        real(dp), intent(out) :: solution(3)
        integer, intent(out) :: status
        real(dp) :: a(3,3), q(3), row_tmp(3), scalar_tmp
        real(dp) :: matrix_scale, pivot_tolerance, multiplier
        integer :: i, k, pivot_row

        solution = 0.0_dp
        status = SPATIAL_PRECONDITIONER_FAILURE
        if (.not. all(ieee_is_finite(matrix)) .or. &
            .not. all(ieee_is_finite(rhs))) then
            status = SPATIAL_NONFINITE
            return
        end if
        matrix_scale = maxval(abs(matrix))
        if (matrix_scale <= 0.0_dp) return
        pivot_tolerance = 100.0_dp*epsilon(1.0_dp)*matrix_scale
        a = matrix
        q = rhs
        do k = 1, 2
            pivot_row = k-1+maxloc(abs(a(k:3,k)),dim=1)
            if (abs(a(pivot_row,k)) <= pivot_tolerance) return
            if (pivot_row /= k) then
                row_tmp = a(k,:)
                a(k,:) = a(pivot_row,:)
                a(pivot_row,:) = row_tmp
                scalar_tmp = q(k)
                q(k) = q(pivot_row)
                q(pivot_row) = scalar_tmp
            end if
            do i = k+1, 3
                multiplier = a(i,k)/a(k,k)
                a(i,k:3) = a(i,k:3)-multiplier*a(k,k:3)
                q(i) = q(i)-multiplier*q(k)
            end do
            if (.not. all(ieee_is_finite(a)) .or. &
                .not. all(ieee_is_finite(q))) then
                status = SPATIAL_NONFINITE
                return
            end if
        end do
        if (abs(a(3,3)) <= pivot_tolerance) return
        do i = 3, 1, -1
            if (abs(a(i,i)) <= pivot_tolerance) return
            if (i < 3) then
                solution(i) = (q(i)-sum(a(i,i+1:3)*solution(i+1:3)))/a(i,i)
            else
                solution(i) = q(i)/a(i,i)
            end if
        end do
        if (.not. all(ieee_is_finite(solution))) then
            solution = 0.0_dp
            status = SPATIAL_NONFINITE
            return
        end if
        status = SPATIAL_SUCCESS
    end subroutine solve_dense3_pivot

    subroutine apply_coupled_variable_operator(solver, theta, coupling, diffusion, &
                                                x, operator_x, field, &
                                                diffusion_field, status)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: diffusion(solver%Nx,solver%Ny)
        real(dp), intent(in) :: x(3,solver%Nx,solver%Ny)
        real(dp), intent(out) :: operator_x(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: field(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: diffusion_field(solver%Nx,solver%Ny)
        integer, intent(out) :: status
        integer :: a, component

        status = SPATIAL_SUCCESS
        if (theta <= 0.0_dp) then
            operator_x = x
            return
        end if
        if (maxval(abs(x)) <= 0.0_dp) then
            operator_x = 0.0_dp
            return
        end if
        operator_x = x
        do component = 1, 3
            field = x(component,:,:)
            call apply_diffusion_divergence(solver,diffusion,field,diffusion_field)
            if (.not. finite_2d(diffusion_field)) then
                operator_x = 0.0_dp
                status = SPATIAL_NONFINITE
                return
            end if
            do a = 1, 3
                operator_x(a,:,:) = operator_x(a,:,:)- &
                    theta*coupling(a,component)*diffusion_field
            end do
        end do
        if (.not. finite_3d(operator_x)) then
            operator_x = 0.0_dp
            status = SPATIAL_NONFINITE
        end if
    end subroutine apply_coupled_variable_operator

    subroutine apply_coupled_dst_preconditioner(solver, theta, coupling, d_mean, &
                                                  rhs, solution, modal_values, &
                                                  workspace, status)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: theta, coupling(3,3), d_mean
        real(dp), intent(in) :: rhs(3,solver%Nx,solver%Ny)
        real(dp), intent(out) :: solution(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: modal_values(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: workspace(solver%Nx,solver%Ny)
        integer, intent(out) :: status
        real(dp) :: modal_matrix(3,3), modal_rhs(3), modal_solution(3)
        real(dp) :: modal_factor, eigenvalue
        integer :: component, i, j, dst_status, solve_status
        logical :: product_ok
        integer :: cache_slot

        solution = 0.0_dp
        modal_values = 0.0_dp
        status = SPATIAL_PRECONDITIONER_FAILURE
        if (grid3d_matches(solver%Nx,solver%Ny)) then
            ! 3D port: identical modal 3x3 solves with 3D DST and eigenvalues.
            call apply_coupled_dst_preconditioner_3d()
            return
        end if
        do component = 1, 3
            call dst2_real_out_of_place(solver%dst_plan,rhs(component,:,:), &
                modal_values(component,:,:),workspace,dst_status)
            if (dst_status /= DST_SUCCESS) then
                if (dst_status == DST_NONFINITE) status = SPATIAL_NONFINITE
                return
            end if
        end do

        cache_slot = 0
        if (modal_cache_on) call modal_factors(solver,2,theta,coupling,d_mean,0.0_dp,cache_slot)
        if (cache_slot > 0) then
            call apply_modal_factors(modal_cache(cache_slot),solver%Nx,solver%Ny,modal_values)
        else
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                eigenvalue = solver%dst_plan%mu(i)+solver%dst_plan%nu(j)
                call safe_nonnegative_product3(theta,d_mean,eigenvalue, &
                                               modal_factor,product_ok)
                if (.not. product_ok) then
                    status = SPATIAL_NONFINITE
                    return
                end if
                modal_matrix = modal_factor*coupling
                modal_matrix(1,1) = modal_matrix(1,1)+1.0_dp
                modal_matrix(2,2) = modal_matrix(2,2)+1.0_dp
                modal_matrix(3,3) = modal_matrix(3,3)+1.0_dp
                modal_rhs = modal_values(:,i,j)
                call solve_dense3_pivot(modal_matrix,modal_rhs,modal_solution, &
                                        solve_status)
                if (solve_status /= SPATIAL_SUCCESS) then
                    status = solve_status
                    return
                end if
                modal_values(:,i,j) = modal_solution
            end do
        end do
        end if

        do component = 1, 3
            call dst2_real_out_of_place(solver%dst_plan,modal_values(component,:,:), &
                solution(component,:,:),workspace,dst_status)
            if (dst_status /= DST_SUCCESS) then
                solution = 0.0_dp
                if (dst_status == DST_NONFINITE) status = SPATIAL_NONFINITE
                return
            end if
        end do
        if (.not. finite_3d(solution)) then
            solution = 0.0_dp
            status = SPATIAL_NONFINITE
            return
        end if
        status = SPATIAL_SUCCESS
    contains
        ! 3D port: same algorithm as the 2D body above (forward transform of
        ! each component, one pivoted 3x3 solve per sine mode, inverse
        ! transform); only the transform and the eigenvalue differ.
        subroutine apply_coupled_dst_preconditioner_3d()
            do component = 1, 3
                call grid3d_dst(rhs(component,:,:),modal_values(component,:,:),dst_status)
                if (dst_status /= GRID3D_SUCCESS) then
                    if (dst_status == GRID3D_NONFINITE) status = SPATIAL_NONFINITE
                    return
                end if
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    eigenvalue = grid3d_eigenvalue(i,j)
                    call safe_nonnegative_product3(theta,d_mean,eigenvalue, &
                                                   modal_factor,product_ok)
                    if (.not. product_ok) then
                        status = SPATIAL_NONFINITE
                        return
                    end if
                    modal_matrix = modal_factor*coupling
                    modal_matrix(1,1) = modal_matrix(1,1)+1.0_dp
                    modal_matrix(2,2) = modal_matrix(2,2)+1.0_dp
                    modal_matrix(3,3) = modal_matrix(3,3)+1.0_dp
                    modal_rhs = modal_values(:,i,j)
                    call solve_dense3_pivot(modal_matrix,modal_rhs,modal_solution, &
                                            solve_status)
                    if (solve_status /= SPATIAL_SUCCESS) then
                        status = solve_status
                        return
                    end if
                    modal_values(:,i,j) = modal_solution
                end do
            end do
            do component = 1, 3
                call grid3d_dst(modal_values(component,:,:),solution(component,:,:),dst_status)
                if (dst_status /= GRID3D_SUCCESS) then
                    solution = 0.0_dp
                    if (dst_status == GRID3D_NONFINITE) status = SPATIAL_NONFINITE
                    return
                end if
            end do
            if (.not. finite_3d(solution)) then
                solution = 0.0_dp
                status = SPATIAL_NONFINITE
                return
            end if
            status = SPATIAL_SUCCESS
        end subroutine apply_coupled_dst_preconditioner_3d
    end subroutine apply_coupled_dst_preconditioner

    subroutine apply_coupled_general_operator(op,theta,coupling,x,operator_x, &
                                              field,operator_field,status)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: x(3,op%Nx,op%Ny)
        real(dp), intent(out) :: operator_x(3,op%Nx,op%Ny)
        real(dp), intent(inout) :: field(op%Nx,op%Ny)
        real(dp), intent(inout) :: operator_field(op%Nx,op%Ny)
        integer, intent(out) :: status
        integer :: row, component

        status = SPATIAL_SUCCESS
        if (theta <= 0.0_dp) then
            operator_x = x
            return
        end if
        if (maxval(abs(x)) <= 0.0_dp) then
            operator_x = 0.0_dp
            return
        end if
        operator_x = x
        do component = 1, 3
            field = x(component,:,:)
            call gen_op_apply(op,field,operator_field)
            if (.not. finite_2d(operator_field)) then
                operator_x = 0.0_dp
                status = SPATIAL_NONFINITE
                return
            end if
            do row = 1, 3
                operator_x(row,:,:) = operator_x(row,:,:)- &
                    theta*coupling(row,component)*operator_field
            end do
        end do
        if (.not. finite_3d(operator_x)) then
            operator_x = 0.0_dp
            status = SPATIAL_NONFINITE
        end if
    end subroutine apply_coupled_general_operator

    subroutine apply_coupled_general_dst_preconditioner(solver,a_mean,c_mean,theta,coupling, &
                                                         rhs,solution,modal_values, &
                                                         workspace,status)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: a_mean, c_mean, theta, coupling(3,3)
        real(dp), intent(in) :: rhs(3,solver%Nx,solver%Ny)
        real(dp), intent(out) :: solution(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: modal_values(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: workspace(solver%Nx,solver%Ny)
        integer, intent(out) :: status
        real(dp) :: modal_matrix(3,3), modal_rhs(3), modal_solution(3)
        real(dp) :: x_factor, y_factor, modal_factor
        integer :: component, i, j, dst_status, solve_status
        logical :: x_ok, y_ok
        integer :: cache_slot

        if (grid3d_matches(solver%Nx,solver%Ny)) &
            error stop 'apply_coupled_general_dst_preconditioner: 2D-only routine called in 3D mode'
        solution = 0.0_dp
        modal_values = 0.0_dp
        status = SPATIAL_PRECONDITIONER_FAILURE
        do component = 1, 3
            call dst2_real_out_of_place(solver%dst_plan,rhs(component,:,:), &
                modal_values(component,:,:),workspace,dst_status)
            if (dst_status /= DST_SUCCESS) then
                if (dst_status == DST_NONFINITE) status = SPATIAL_NONFINITE
                return
            end if
        end do

        cache_slot = 0
        if (modal_cache_on) call modal_factors(solver,1,theta,coupling,a_mean,c_mean,cache_slot)
        if (cache_slot > 0) then
            call apply_modal_factors(modal_cache(cache_slot),solver%Nx,solver%Ny,modal_values)
        else
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                call safe_nonnegative_product3(theta,a_mean,solver%dst_plan%mu(i), &
                                               x_factor,x_ok)
                call safe_nonnegative_product3(theta,c_mean,solver%dst_plan%nu(j), &
                                               y_factor,y_ok)
                if (.not. x_ok .or. .not. y_ok .or. &
                    x_factor > huge(1.0_dp)-y_factor) then
                    status = SPATIAL_NONFINITE
                    return
                end if
                modal_factor = x_factor+y_factor
                modal_matrix = modal_factor*coupling
                modal_matrix(1,1) = modal_matrix(1,1)+1.0_dp
                modal_matrix(2,2) = modal_matrix(2,2)+1.0_dp
                modal_matrix(3,3) = modal_matrix(3,3)+1.0_dp
                modal_rhs = modal_values(:,i,j)
                call solve_dense3_pivot(modal_matrix,modal_rhs,modal_solution, &
                                        solve_status)
                if (solve_status /= SPATIAL_SUCCESS) then
                    status = solve_status
                    return
                end if
                modal_values(:,i,j) = modal_solution
            end do
        end do
        end if

        do component = 1, 3
            call dst2_real_out_of_place(solver%dst_plan,modal_values(component,:,:), &
                solution(component,:,:),workspace,dst_status)
            if (dst_status /= DST_SUCCESS) then
                solution = 0.0_dp
                if (dst_status == DST_NONFINITE) status = SPATIAL_NONFINITE
                return
            end if
        end do
        if (.not. finite_3d(solution)) then
            solution = 0.0_dp
            status = SPATIAL_NONFINITE
            return
        end if
        status = SPATIAL_SUCCESS
    end subroutine apply_coupled_general_dst_preconditioner

    subroutine certify_coupled_candidate(b, candidate, operator_candidate, options, &
                                         result)
        real(dp), intent(in) :: b(:,:,:), candidate(:,:,:), operator_candidate(:,:,:)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(inout) :: result
        real(dp) :: bnorm, threshold
        integer :: previous_status

        previous_status = result%status
        result%residual_certified = .false.
        if (.not. finite_3d(b) .or. .not. finite_3d(candidate) .or. &
            .not. finite_3d(operator_candidate)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        bnorm = maxval(abs(b))
        result%absolute_residual = maxval(abs(b-operator_candidate))
        result%relative_residual = safe_relative_ratio(result%absolute_residual,bnorm)
        threshold = options%atol+options%rtol*bnorm
        if (.not. ieee_is_finite(result%absolute_residual) .or. &
            .not. ieee_is_finite(result%relative_residual) .or. &
            .not. ieee_is_finite(threshold)) then
            result%status = SPATIAL_NONFINITE
        else if (result%absolute_residual <= threshold) then
            result%status = SPATIAL_SUCCESS
            result%residual_certified = .true.
        else if (previous_status == SPATIAL_SUCCESS) then
            result%status = SPATIAL_RESIDUAL_FAILURE
        else
            result%status = previous_status
        end if
    end subroutine certify_coupled_candidate

    subroutine solve_shifted_laplacian(solver, shift, b, u, options, result)
        type(FracPDESolver2D), intent(inout) :: solver
        real(dp), intent(in) :: shift
        real(dp), intent(in) :: b(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: u(solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result

        real(dp), allocatable :: candidate(:,:), work(:,:), tmp(:,:)
        real(dp) :: ratio, crossover, solver_residual
        integer :: requested, chosen, n_iter, line_info, solver_info

        result = SpatialSolveResult()
        result%backend_requested = options%backend
        if (.not. frac_spatial_structure_valid(solver)) return
        if (.not. frac_spatial_data_finite(solver)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. frac_spatial_parameters_valid(solver)) return
        if (.not. finite_options(options) .or. .not. ieee_is_finite(shift) .or. &
            .not. finite_2d(b) .or. .not. finite_2d(u)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. valid_options(options) .or. shift < 0.0_dp) return
        if (options%backend < SPATIAL_AUTO .or. options%backend > SPATIAL_DST) then
            result%status = SPATIAL_INADMISSIBLE
            return
        end if
        result%admissible = .true.
        allocate(candidate(solver%Nx,solver%Ny),work(solver%Nx,solver%Ny), &
                 tmp(solver%Nx,solver%Ny))
        candidate = u
        requested = options%backend
        chosen = requested
        if (requested == SPATIAL_AUTO) then
            if (compute_spectral_radius(solver,shift) <= options%rtol) then
                chosen = SPATIAL_PRODUCT_ADI
            else
                ratio = max(shift/solver%dx**2,shift/solver%dy**2)
                crossover = max(10.0_dp,log(real(max(solver%Nx,solver%Ny)+1,dp))**2)
                if (ratio <= crossover) then
                    chosen = SPATIAL_ADI_PCG
                else
                    chosen = SPATIAL_DST
                end if
            end if
        end if

        result%backend_used = chosen
        select case (chosen)
        case (SPATIAL_PRODUCT_ADI)
            call solve_implicit_x(solver,shift,b,tmp,line_info)
            if (line_info == F_SUCCESS) &
                call solve_implicit_y(solver,shift,tmp,candidate,line_info)
            result%iterations = 1
            if (line_info == F_SUCCESS) then
                result%status = SPATIAL_SUCCESS
                call apply_laplacian(solver,candidate,work)
                call set_residual_inf(b,candidate,work,shift,result,options)
            else
                call map_frac_status(line_info,result%status)
            end if
        case (SPATIAL_ADI_PCG)
            call solve_adi_pcg(solver,shift,b,candidate,options%rtol, &
                options%max_iterations,n_iter,solver_info,solver_residual,options%atol)
            result%iterations = n_iter
            call map_frac_status(solver_info,result%status)
            if (finite_2d(candidate) .and. result%status /= SPATIAL_NONFINITE .and. &
                result%status /= SPATIAL_BAD_INPUT) then
                call apply_laplacian(solver,candidate,work)
                call set_residual_inf(b,candidate,work,shift,result,options)
            end if
        case (SPATIAL_DST)
            call solve_dst(solver,shift,b,candidate,solver_info,solver_residual)
            result%iterations = 1
            call map_frac_status(solver_info,result%status)
            if (finite_2d(candidate) .and. result%status /= SPATIAL_NONFINITE .and. &
                result%status /= SPATIAL_BAD_INPUT) then
                call apply_laplacian(solver,candidate,work)
                call set_residual_inf(b,candidate,work,shift,result,options)
            end if
        end select

        if (result%status /= SPATIAL_SUCCESS .and. options%allow_fallback .and. &
            chosen /= SPATIAL_DST) then
            result%fallbacks = result%fallbacks+1
            result%backend_used = SPATIAL_DST
            call solve_dst(solver,shift,b,candidate,solver_info,solver_residual)
            result%iterations = result%iterations+1
            call map_frac_status(solver_info,result%status)
            if (finite_2d(candidate) .and. result%status /= SPATIAL_NONFINITE .and. &
                result%status /= SPATIAL_BAD_INPUT) then
                call apply_laplacian(solver,candidate,work)
                call set_residual_inf(b,candidate,work,shift,result,options)
            end if
        end if
        if (result%status == SPATIAL_SUCCESS) u = candidate
        deallocate(candidate,work,tmp)
    end subroutine solve_shifted_laplacian

    subroutine solve_shifted_variable_diffusion(solver, shift, diffusion, b, u, &
                                                 options, result, scalar_workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: shift
        real(dp), intent(in) :: diffusion(solver%Nx,solver%Ny)
        real(dp), intent(in) :: b(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: u(solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialVariableWorkspace), intent(inout), optional :: scalar_workspace
        type(SpatialVariableWorkspace) :: local_workspace

        if (present(scalar_workspace)) then
            call solve_shifted_variable_diffusion_workspace(solver,shift,diffusion,b,u, &
                options,result,scalar_workspace)
        else
            call solve_shifted_variable_diffusion_workspace(solver,shift,diffusion,b,u, &
                options,result,local_workspace)
        end if
    end subroutine solve_shifted_variable_diffusion

    subroutine solve_shifted_variable_diffusion_workspace(solver,shift,diffusion,b,u, &
                                                            options,result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: shift
        real(dp), intent(in) :: diffusion(solver%Nx,solver%Ny)
        real(dp), intent(in) :: b(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: u(solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialVariableWorkspace), intent(inout) :: workspace
        real(dp) :: solver_residual
        real(dp) :: bnorm, stop_abs
        integer :: n_iter, solver_info, workspace_status

        result = SpatialSolveResult()
        result%backend_requested = options%backend
        if (.not. frac_spatial_structure_valid(solver)) return
        if (.not. frac_spatial_data_finite(solver)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. frac_spatial_parameters_valid(solver)) return
        if (.not. finite_options(options) .or. .not. ieee_is_finite(shift) .or. &
            .not. finite_2d(diffusion) .or. .not. finite_2d(b) .or. &
            .not. finite_2d(u)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. valid_options(options) .or. shift < 0.0_dp .or. &
            any(diffusion <= 0.0_dp)) return
        if (options%backend /= SPATIAL_AUTO .and. &
            options%backend /= SPATIAL_VARIABLE_CG) then
            result%status = SPATIAL_INADMISSIBLE
            return
        end if
        result%admissible = .true.
        result%backend_used = SPATIAL_VARIABLE_CG
        bnorm = maxval(abs(b))
        stop_abs = options%atol+options%rtol*bnorm
        if (.not. ieee_is_finite(stop_abs)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (shift <= 0.0_dp .or. bnorm <= 0.0_dp) then
            if (shift <= 0.0_dp) then
                u = b
            else
                u = 0.0_dp
            end if
            result%status = SPATIAL_SUCCESS
            result%iterations = 0
            result%absolute_residual = 0.0_dp
            result%relative_residual = 0.0_dp
            result%residual_certified = .true.
            return
        end if
        call workspace%reserve(solver%Nx,solver%Ny,workspace_status)
        if (workspace_status /= SPATIAL_SUCCESS) then
            result%status = workspace_status
            return
        end if
        workspace%candidate = u
        call solve_dst_precond_cg(solver,shift,diffusion,b,workspace%candidate, &
            options%rtol,options%max_iterations,n_iter,solver_info,solver_residual, &
            options%atol,workspace%cg_workspace)
        result%iterations = n_iter
        call map_frac_status(solver_info,result%status)
        if (finite_2d(workspace%candidate) .and. &
            result%status /= SPATIAL_NONFINITE .and. &
            result%status /= SPATIAL_BAD_INPUT .and. &
            result%status /= SPATIAL_ALLOCATION_FAILURE) then
            call apply_diffusion_divergence(solver,diffusion,workspace%candidate, &
                                            workspace%operator_image)
            call set_residual_inf(b,workspace%candidate,workspace%operator_image, &
                                  shift,result,options)
        end if
        if (result%status == SPATIAL_SUCCESS) u = workspace%candidate
    end subroutine solve_shifted_variable_diffusion_workspace

    ! Solve the three-field system
    !
    !   X_a-theta*sum_b coupling(a,b)*div(D grad X_b) = B_a,
    !
    ! by right-preconditioned BiCGStab.  The fixed preconditioner replaces D
    ! by its arithmetic mean and solves each spatial sine mode through a
    ! pivoted real 3-by-3 system.  X is committed only after a newly evaluated
    ! max-norm residual of the original variable-coefficient block system
    ! satisfies ATOL+RTOL*||B||_inf.
    subroutine solve_coupled_variable_diffusion(solver, theta, coupling, diffusion, &
                                                 b, x, options, result, workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: diffusion(solver%Nx,solver%Ny)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout), optional :: workspace
        type(SpatialBlockWorkspace) :: local_workspace

        if (present(workspace)) then
            call solve_coupled_variable_diffusion_workspace(solver,theta,coupling, &
                diffusion,b,x,options,result,workspace)
        else
            call solve_coupled_variable_diffusion_workspace(solver,theta,coupling, &
                diffusion,b,x,options,result,local_workspace)
        end if
    end subroutine solve_coupled_variable_diffusion

    subroutine solve_coupled_variable_diffusion_workspace(solver,theta,coupling, &
                                                            diffusion,b,x,options, &
                                                            result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: diffusion(solver%Nx,solver%Ny)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace

        real(dp) :: alpha, beta, omega, rho_scaled, rho_old_scaled
        real(dp) :: shadow_v_scaled, t_s_scaled, t_t_scaled, rho_ratio
        real(dp) :: norm_r, norm_r_old, norm_shadow, norm_v, norm_t, norm_s
        real(dp) :: scale_r, scale_r_old, scale_shadow, scale_v, scale_t, scale_s
        real(dp) :: bnorm, stop_abs, d_scale, d_mean
        integer :: iter, operation_status
        logical :: geometry_ok, fresh_direction

        result = SpatialSolveResult()
        result%backend_requested = options%backend
        if (.not. frac_spatial_structure_valid(solver)) return
        if (.not. frac_spatial_data_finite(solver)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. frac_spatial_parameters_valid(solver)) return
        if (.not. finite_options(options) .or. .not. ieee_is_finite(theta) .or. &
            .not. all(ieee_is_finite(coupling)) .or. &
            .not. finite_2d(diffusion) .or. .not. finite_3d(b) .or. &
            .not. finite_3d(x)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. valid_options(options) .or. theta < 0.0_dp .or. &
            any(diffusion <= 0.0_dp)) return
        if (options%backend /= SPATIAL_AUTO .and. &
            options%backend /= SPATIAL_VARIABLE_BLOCK_BICGSTAB) then
            result%status = SPATIAL_INADMISSIBLE
            return
        end if
        result%admissible = .true.
        result%backend_used = SPATIAL_VARIABLE_BLOCK_BICGSTAB

        bnorm = maxval(abs(b))
        stop_abs = options%atol+options%rtol*bnorm
        if (.not. ieee_is_finite(bnorm) .or. .not. ieee_is_finite(stop_abs)) then
            result%status = SPATIAL_NONFINITE
            return
        end if

        ! The identity block and a homogeneous right-hand side have exact
        ! solutions that require no scratch storage.  Preserve these useful
        ! low-memory exits, including the ATOL=0 and MAXIT=0 cases.
        if (theta <= 0.0_dp .or. bnorm <= 0.0_dp) then
            if (theta <= 0.0_dp) then
                x = b
            else
                x = 0.0_dp
            end if
            result%status = SPATIAL_SUCCESS
            result%iterations = 0
            result%absolute_residual = 0.0_dp
            result%relative_residual = 0.0_dp
            result%residual_certified = .true.
            return
        end if

        d_scale = maxval(diffusion)
        d_mean = d_scale*(sum(diffusion/d_scale)/real(size(diffusion),dp))
        if (.not. ieee_is_finite(d_mean) .or. d_mean <= 0.0_dp) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        call workspace%reserve(solver%Nx,solver%Ny,operation_status)
        if (operation_status /= SPATIAL_SUCCESS) then
            result%status = operation_status
            return
        end if
        workspace%candidate = x

        call apply_coupled_variable_operator(solver,theta,coupling,diffusion, &
            workspace%candidate,workspace%t,workspace%field, &
            workspace%diffusion_field,operation_status)
        if (operation_status /= SPATIAL_SUCCESS) then
            result%status = operation_status
            return
        end if
        result%status = SPATIAL_MAX_ITER
        call certify_coupled_candidate(b,workspace%candidate,workspace%t,options,result)
        if (result%status == SPATIAL_SUCCESS) goto 800

        workspace%r = b-workspace%t
        workspace%r_shadow = workspace%r
        workspace%p = 0.0_dp
        workspace%v = 0.0_dp
        alpha = 1.0_dp
        omega = 1.0_dp
        rho_old_scaled = 1.0_dp
        scale_r_old = 1.0_dp
        norm_r_old = 1.0_dp
        fresh_direction = .true.
        result%status = SPATIAL_MAX_ITER

        do iter = 1, options%max_iterations
            result%iterations = iter-1
            call scaled_norm_3d(workspace%r,scale_r,norm_r,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_norm_3d(workspace%r_shadow,scale_shadow,norm_shadow,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_dot_3d(workspace%r_shadow,workspace%r,scale_shadow,scale_r,rho_scaled, &
                               geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(rho_scaled,norm_shadow,norm_r)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if

            if (fresh_direction) then
                workspace%p = workspace%r
                fresh_direction = .false.
            else
                if (bicg_scaled_breakdown(rho_old_scaled,norm_shadow,norm_r_old) .or. &
                    .not. ieee_is_finite(scale_r_old) .or. scale_r_old <= 0.0_dp .or. &
                    .not. ieee_is_finite(omega) .or. .not. (abs(omega) > 0.0_dp)) then
                    result%status = SPATIAL_BREAKDOWN
                    exit
                end if
                rho_ratio = (rho_scaled/rho_old_scaled)*(scale_r/scale_r_old)
                beta = rho_ratio*(alpha/omega)
                if (.not. ieee_is_finite(rho_ratio) .or. &
                    .not. ieee_is_finite(beta)) then
                    result%status = SPATIAL_NONFINITE
                    exit
                end if
                workspace%p = workspace%r+beta*(workspace%p-omega*workspace%v)
                if (.not. finite_3d(workspace%p)) then
                    result%status = SPATIAL_NONFINITE
                    exit
                end if
            end if

            call apply_coupled_dst_preconditioner(solver,theta,coupling,d_mean, &
                workspace%p,workspace%p_hat,workspace%modal,workspace%field, &
                operation_status)
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call apply_coupled_variable_operator(solver,theta,coupling,diffusion, &
                workspace%p_hat,workspace%v,workspace%field, &
                workspace%diffusion_field,operation_status)
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call scaled_norm_3d(workspace%v,scale_v,norm_v,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_dot_3d(workspace%r_shadow,workspace%v,scale_shadow,scale_v, &
                               shadow_v_scaled, &
                               geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(shadow_v_scaled,norm_shadow,norm_v)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if
            alpha = (rho_scaled/shadow_v_scaled)*(scale_r/scale_v)
            if (.not. ieee_is_finite(alpha)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            workspace%r = workspace%r-alpha*workspace%v
            workspace%candidate = workspace%candidate+alpha*workspace%p_hat
            if (.not. finite_3d(workspace%r) .or. &
                .not. finite_3d(workspace%candidate)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if

            if (maxval(abs(workspace%r)) <= stop_abs) then
                result%iterations = iter
                call apply_coupled_variable_operator(solver,theta,coupling,diffusion, &
                    workspace%candidate,workspace%t,workspace%field, &
                    workspace%diffusion_field,operation_status)
                if (operation_status /= SPATIAL_SUCCESS) then
                    result%status = operation_status
                    exit
                end if
                result%status = SPATIAL_MAX_ITER
                call certify_coupled_candidate(b,workspace%candidate,workspace%t, &
                                               options,result)
                if (result%status == SPATIAL_SUCCESS) exit
                workspace%r = b-workspace%t
                workspace%r_shadow = workspace%r
                fresh_direction = .true.
                alpha = 1.0_dp
                omega = 1.0_dp
                rho_old_scaled = 1.0_dp
                scale_r_old = 1.0_dp
                norm_r_old = 1.0_dp
                result%residual_replacements = result%residual_replacements+1
                if (options%max_residual_replacements > 0 .and. &
                    result%residual_replacements >= options%max_residual_replacements) then
                    result%replacement_limit_reached = .true.
                    result%status = SPATIAL_RESIDUAL_FAILURE
                    exit
                end if
                cycle
            end if

            ! P_HAT is no longer needed after its alpha contribution has been
            ! accumulated in the private candidate, so reuse it for M^{-1}s.
            call apply_coupled_dst_preconditioner(solver,theta,coupling,d_mean, &
                workspace%r,workspace%p_hat,workspace%modal,workspace%field, &
                operation_status)
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call apply_coupled_variable_operator(solver,theta,coupling,diffusion, &
                workspace%p_hat,workspace%t,workspace%field, &
                workspace%diffusion_field,operation_status)
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call scaled_norm_3d(workspace%t,scale_t,norm_t,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_norm_3d(workspace%r,scale_s,norm_s,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_dot_3d(workspace%t,workspace%t,scale_t,scale_t,t_t_scaled, &
                               geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(t_t_scaled,norm_t,norm_t)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if
            call scaled_dot_3d(workspace%t,workspace%r,scale_t,scale_s,t_s_scaled, &
                               geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(t_s_scaled,norm_t,norm_s)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if
            omega = (t_s_scaled/t_t_scaled)*(scale_s/scale_t)
            if (.not. ieee_is_finite(omega) .or. .not. (abs(omega) > 0.0_dp)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if

            workspace%candidate = workspace%candidate+omega*workspace%p_hat
            workspace%r = workspace%r-omega*workspace%t
            result%iterations = iter
            if (.not. finite_3d(workspace%candidate) .or. &
                .not. finite_3d(workspace%r)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (maxval(abs(workspace%r)) <= stop_abs) then
                call apply_coupled_variable_operator(solver,theta,coupling,diffusion, &
                    workspace%candidate,workspace%t,workspace%field, &
                    workspace%diffusion_field,operation_status)
                if (operation_status /= SPATIAL_SUCCESS) then
                    result%status = operation_status
                    exit
                end if
                result%status = SPATIAL_MAX_ITER
                call certify_coupled_candidate(b,workspace%candidate,workspace%t, &
                                               options,result)
                if (result%status == SPATIAL_SUCCESS) exit
                workspace%r = b-workspace%t
                workspace%r_shadow = workspace%r
                fresh_direction = .true.
                alpha = 1.0_dp
                omega = 1.0_dp
                rho_old_scaled = 1.0_dp
                scale_r_old = 1.0_dp
                norm_r_old = 1.0_dp
                result%residual_replacements = result%residual_replacements+1
                if (options%max_residual_replacements > 0 .and. &
                    result%residual_replacements >= options%max_residual_replacements) then
                    result%replacement_limit_reached = .true.
                    result%status = SPATIAL_RESIDUAL_FAILURE
                    exit
                end if
                cycle
            end if
            rho_old_scaled = rho_scaled
            scale_r_old = scale_r
            norm_r_old = norm_r
        end do

        ! Independently certify the last candidate even after a recurrence
        ! breakdown or an iteration-limit exit.  A valid candidate is never
        ! rejected solely because the recursive residual lost accuracy.
        if (finite_3d(workspace%candidate)) then
            call apply_coupled_variable_operator(solver,theta,coupling,diffusion, &
                workspace%candidate,workspace%t,workspace%field, &
                workspace%diffusion_field,operation_status)
            if (operation_status == SPATIAL_SUCCESS) then
                call certify_coupled_candidate(b,workspace%candidate,workspace%t, &
                                               options,result)
            else
                result%status = operation_status
            end if
        else
            result%status = SPATIAL_NONFINITE
        end if

800     continue
        if (result%status == SPATIAL_SUCCESS) x = workspace%candidate
    end subroutine solve_coupled_variable_diffusion_workspace

    ! Solve the three-field nonsymmetric stage system
    !
    !   X_a-theta*sum_b coupling(a,b)*L_op(X_b) = B_a.
    !
    ! The right preconditioner replaces L_op by the constant anisotropic
    ! reference operator mean(a)*d_xx+mean(c)*d_yy and therefore requires the
    ! compatible sine plan owned by SOLVER.  The means are recomputed from the
    ! current coefficient arrays; mutable cached metadata is not trusted.  The
    ! original matrix-free block operator is independently reapplied before
    ! any candidate is committed.
    subroutine solve_coupled_general_operator(solver,op,theta,coupling,b,x, &
                                              options,result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout), optional :: workspace
        type(SpatialBlockWorkspace) :: local_workspace

        ! v28: GMRES, direct or BiCGStab with GMRES takeover on request; v27's BiCGStab otherwise.
        if (options%general_solver /= SPATIAL_GENERAL_SOLVER_BICGSTAB) then
            if (present(workspace)) then
                call solve_coupled_general_v28(solver,op,theta,coupling,b,x,options,result,workspace)
            else
                call solve_coupled_general_v28(solver,op,theta,coupling,b,x,options,result,local_workspace)
            end if
            return
        end if
        if (present(workspace)) then
            call solve_coupled_general_operator_workspace(solver,op,theta,coupling, &
                b,x,options,result,workspace)
        else
            call solve_coupled_general_operator_workspace(solver,op,theta,coupling, &
                b,x,options,result,local_workspace)
        end if
    end subroutine solve_coupled_general_operator

    subroutine solve_coupled_general_operator_workspace(solver,op,theta,coupling, &
                                                        b,x,options,result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace

        real(dp) :: alpha, beta, omega, rho_scaled, rho_old_scaled
        real(dp) :: shadow_v_scaled, t_s_scaled, t_t_scaled, rho_ratio
        real(dp) :: norm_r, norm_r_old, norm_shadow, norm_v, norm_t, norm_s
        real(dp) :: scale_r, scale_r_old, scale_shadow, scale_v, scale_t, scale_s
        real(dp) :: bnorm, stop_abs, a_mean, c_mean
        integer :: iter, operation_status
        logical :: geometry_ok, fresh_direction, reference_ok

        result = SpatialSolveResult()
        result%backend_requested = options%backend
        if (.not. frac_spatial_structure_valid(solver) .or. &
            .not. general_structure_valid(op)) return
        if (.not. frac_spatial_data_finite(solver) .or. &
            .not. general_block_data_finite(op)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. frac_spatial_parameters_valid(solver) .or. &
            .not. general_grid_matches_solver(solver,op)) return
        if (.not. finite_options(options) .or. .not. ieee_is_finite(theta) .or. &
            .not. all(ieee_is_finite(coupling)) .or. &
            .not. finite_3d(b) .or. .not. finite_3d(x)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. valid_options(options) .or. theta < 0.0_dp) return
        if (options%backend /= SPATIAL_AUTO .and. &
            options%backend /= SPATIAL_GENERAL_BLOCK_BICGSTAB) then
            result%status = SPATIAL_INADMISSIBLE
            return
        end if
        if (.not. general_block_operator_admissible(op)) then
            result%status = SPATIAL_INADMISSIBLE
            return
        end if
        call general_reference_means(op,a_mean,c_mean,reference_ok)
        if (.not. reference_ok) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        result%admissible = .true.
        result%backend_used = SPATIAL_GENERAL_BLOCK_BICGSTAB

        bnorm = maxval(abs(b))
        stop_abs = options%atol+options%rtol*bnorm
        if (.not. ieee_is_finite(bnorm) .or. .not. ieee_is_finite(stop_abs)) then
            result%status = SPATIAL_NONFINITE
            return
        end if

        if (theta <= 0.0_dp .or. bnorm <= 0.0_dp) then
            if (theta <= 0.0_dp) then
                x = b
            else
                x = 0.0_dp
            end if
            result%status = SPATIAL_SUCCESS
            result%iterations = 0
            result%absolute_residual = 0.0_dp
            result%relative_residual = 0.0_dp
            result%residual_certified = .true.
            return
        end if

        call workspace%reserve(solver%Nx,solver%Ny,operation_status)
        if (operation_status /= SPATIAL_SUCCESS) then
            result%status = operation_status
            return
        end if
        workspace%candidate = x

        call apply_coupled_general_operator(op,theta,coupling,workspace%candidate, &
            workspace%t,workspace%field,workspace%diffusion_field,operation_status)
        if (operation_status /= SPATIAL_SUCCESS) then
            result%status = operation_status
            return
        end if
        result%status = SPATIAL_MAX_ITER
        call certify_coupled_candidate(b,workspace%candidate,workspace%t,options,result)
        if (result%status == SPATIAL_SUCCESS) goto 800

        workspace%r = b-workspace%t
        workspace%r_shadow = workspace%r
        workspace%p = 0.0_dp
        workspace%v = 0.0_dp
        alpha = 1.0_dp
        omega = 1.0_dp
        rho_old_scaled = 1.0_dp
        scale_r_old = 1.0_dp
        norm_r_old = 1.0_dp
        fresh_direction = .true.
        result%status = SPATIAL_MAX_ITER

        do iter = 1, options%max_iterations
            result%iterations = iter-1
            call scaled_norm_3d(workspace%r,scale_r,norm_r,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_norm_3d(workspace%r_shadow,scale_shadow,norm_shadow,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_dot_3d(workspace%r_shadow,workspace%r,scale_shadow,scale_r, &
                               rho_scaled,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(rho_scaled,norm_shadow,norm_r)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if

            if (fresh_direction) then
                workspace%p = workspace%r
                fresh_direction = .false.
            else
                if (bicg_scaled_breakdown(rho_old_scaled,norm_shadow,norm_r_old) .or. &
                    .not. ieee_is_finite(scale_r_old) .or. scale_r_old <= 0.0_dp .or. &
                    .not. ieee_is_finite(omega) .or. .not. (abs(omega) > 0.0_dp)) then
                    result%status = SPATIAL_BREAKDOWN
                    exit
                end if
                rho_ratio = (rho_scaled/rho_old_scaled)*(scale_r/scale_r_old)
                beta = rho_ratio*(alpha/omega)
                if (.not. ieee_is_finite(rho_ratio) .or. &
                    .not. ieee_is_finite(beta)) then
                    result%status = SPATIAL_NONFINITE
                    exit
                end if
                workspace%p = workspace%r+beta*(workspace%p-omega*workspace%v)
                if (.not. finite_3d(workspace%p)) then
                    result%status = SPATIAL_NONFINITE
                    exit
                end if
            end if

            if (options%drift_preconditioner) then
                call drift_precond_apply(workspace%drift,op,theta,coupling,workspace%p, &
                    workspace%p_hat,operation_status)
                if (operation_status /= DRIFT_SUCCESS) &
                    call apply_coupled_general_dst_preconditioner(solver,a_mean,c_mean,theta, &
                        coupling,workspace%p,workspace%p_hat,workspace%modal,workspace%field, &
                        operation_status)
            else
                call apply_coupled_general_dst_preconditioner(solver,a_mean,c_mean,theta,coupling, &
                    workspace%p,workspace%p_hat,workspace%modal,workspace%field, &
                    operation_status)
            end if
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call apply_coupled_general_operator(op,theta,coupling,workspace%p_hat, &
                workspace%v,workspace%field,workspace%diffusion_field,operation_status)
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call scaled_norm_3d(workspace%v,scale_v,norm_v,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_dot_3d(workspace%r_shadow,workspace%v,scale_shadow,scale_v, &
                               shadow_v_scaled,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(shadow_v_scaled,norm_shadow,norm_v)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if
            alpha = (rho_scaled/shadow_v_scaled)*(scale_r/scale_v)
            if (.not. ieee_is_finite(alpha)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            workspace%r = workspace%r-alpha*workspace%v
            workspace%candidate = workspace%candidate+alpha*workspace%p_hat
            if (.not. finite_3d(workspace%r) .or. &
                .not. finite_3d(workspace%candidate)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if

            if (maxval(abs(workspace%r)) <= stop_abs) then
                result%iterations = iter
                call apply_coupled_general_operator(op,theta,coupling, &
                    workspace%candidate,workspace%t,workspace%field, &
                    workspace%diffusion_field,operation_status)
                if (operation_status /= SPATIAL_SUCCESS) then
                    result%status = operation_status
                    exit
                end if
                result%status = SPATIAL_MAX_ITER
                call certify_coupled_candidate(b,workspace%candidate,workspace%t, &
                                               options,result)
                if (result%status == SPATIAL_SUCCESS) exit
                workspace%r = b-workspace%t
                workspace%r_shadow = workspace%r
                fresh_direction = .true.
                alpha = 1.0_dp
                omega = 1.0_dp
                rho_old_scaled = 1.0_dp
                scale_r_old = 1.0_dp
                norm_r_old = 1.0_dp
                result%residual_replacements = result%residual_replacements+1
                if (options%max_residual_replacements > 0 .and. &
                    result%residual_replacements >= options%max_residual_replacements) then
                    result%replacement_limit_reached = .true.
                    result%status = SPATIAL_RESIDUAL_FAILURE
                    exit
                end if
                cycle
            end if

            if (options%drift_preconditioner) then
                call drift_precond_apply(workspace%drift,op,theta,coupling,workspace%r, &
                    workspace%p_hat,operation_status)
                if (operation_status /= DRIFT_SUCCESS) &
                    call apply_coupled_general_dst_preconditioner(solver,a_mean,c_mean,theta, &
                        coupling,workspace%r,workspace%p_hat,workspace%modal,workspace%field, &
                        operation_status)
            else
                call apply_coupled_general_dst_preconditioner(solver,a_mean,c_mean,theta,coupling, &
                    workspace%r,workspace%p_hat,workspace%modal,workspace%field, &
                    operation_status)
            end if
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call apply_coupled_general_operator(op,theta,coupling,workspace%p_hat, &
                workspace%t,workspace%field,workspace%diffusion_field,operation_status)
            if (operation_status /= SPATIAL_SUCCESS) then
                result%status = operation_status
                exit
            end if
            call scaled_norm_3d(workspace%t,scale_t,norm_t,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_norm_3d(workspace%r,scale_s,norm_s,geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            call scaled_dot_3d(workspace%t,workspace%t,scale_t,scale_t,t_t_scaled, &
                               geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(t_t_scaled,norm_t,norm_t)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if
            call scaled_dot_3d(workspace%t,workspace%r,scale_t,scale_s,t_s_scaled, &
                               geometry_ok)
            if (.not. geometry_ok) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (bicg_scaled_breakdown(t_s_scaled,norm_t,norm_s)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if
            omega = (t_s_scaled/t_t_scaled)*(scale_s/scale_t)
            if (.not. ieee_is_finite(omega) .or. .not. (abs(omega) > 0.0_dp)) then
                result%status = SPATIAL_BREAKDOWN
                exit
            end if

            workspace%candidate = workspace%candidate+omega*workspace%p_hat
            workspace%r = workspace%r-omega*workspace%t
            result%iterations = iter
            if (.not. finite_3d(workspace%candidate) .or. &
                .not. finite_3d(workspace%r)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            if (maxval(abs(workspace%r)) <= stop_abs) then
                call apply_coupled_general_operator(op,theta,coupling, &
                    workspace%candidate,workspace%t,workspace%field, &
                    workspace%diffusion_field,operation_status)
                if (operation_status /= SPATIAL_SUCCESS) then
                    result%status = operation_status
                    exit
                end if
                result%status = SPATIAL_MAX_ITER
                call certify_coupled_candidate(b,workspace%candidate,workspace%t, &
                                               options,result)
                if (result%status == SPATIAL_SUCCESS) exit
                workspace%r = b-workspace%t
                workspace%r_shadow = workspace%r
                fresh_direction = .true.
                alpha = 1.0_dp
                omega = 1.0_dp
                rho_old_scaled = 1.0_dp
                scale_r_old = 1.0_dp
                norm_r_old = 1.0_dp
                result%residual_replacements = result%residual_replacements+1
                if (options%max_residual_replacements > 0 .and. &
                    result%residual_replacements >= options%max_residual_replacements) then
                    result%replacement_limit_reached = .true.
                    result%status = SPATIAL_RESIDUAL_FAILURE
                    exit
                end if
                cycle
            end if
            rho_old_scaled = rho_scaled
            scale_r_old = scale_r
            norm_r_old = norm_r
        end do

        if (finite_3d(workspace%candidate)) then
            call apply_coupled_general_operator(op,theta,coupling,workspace%candidate, &
                workspace%t,workspace%field,workspace%diffusion_field,operation_status)
            if (operation_status == SPATIAL_SUCCESS) then
                call certify_coupled_candidate(b,workspace%candidate,workspace%t, &
                                               options,result)
            else
                result%status = operation_status
            end if
        else
            result%status = SPATIAL_NONFINITE
        end if

800     continue
        if (result%status == SPATIAL_SUCCESS) x = workspace%candidate
    end subroutine solve_coupled_general_operator_workspace

    subroutine map_general_status(status_in, status_out)
        integer, intent(in) :: status_in
        integer, intent(out) :: status_out
        select case (status_in)
        case (G_SUCCESS); status_out = SPATIAL_SUCCESS
        case (G_MAX_ITER); status_out = SPATIAL_MAX_ITER
        case (G_BREAKDOWN); status_out = SPATIAL_BREAKDOWN
        case (G_PRECONDITIONER_FAILURE); status_out = SPATIAL_PRECONDITIONER_FAILURE
        case (G_NONFINITE); status_out = SPATIAL_NONFINITE
        case default; status_out = SPATIAL_BAD_INPUT
        end select
    end subroutine map_general_status

    subroutine solve_shifted_general_operator(op, shift, b, u, options, result)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: shift
        real(dp), intent(in) :: b(op%Nx,op%Ny)
        real(dp), intent(inout) :: u(op%Nx,op%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        real(dp), allocatable :: candidate(:,:), Lu(:,:), residual_field(:,:)
        real(dp) :: bnorm, stop_abs, target_relative, solver_residual
        integer :: chosen, solver_info, n_iter

        result = SpatialSolveResult()
        result%backend_requested = options%backend
        if (.not. general_structure_valid(op)) return
        if (.not. general_data_finite(op)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (op%dx <= 0.0_dp .or. op%dy <= 0.0_dp .or. &
            op%a_ref <= 0.0_dp .or. op%c_ref <= 0.0_dp) return
        if (.not. finite_options(options) .or. .not. ieee_is_finite(shift) .or. &
            .not. finite_2d(b) .or. .not. finite_2d(u)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        if (.not. valid_options(options) .or. shift < 0.0_dp) return
        chosen = options%backend
        if (chosen == SPATIAL_AUTO) chosen = SPATIAL_GENERAL_BICGSTAB
        if (chosen /= SPATIAL_GENERAL_RICHARDSON .and. &
            chosen /= SPATIAL_GENERAL_BICGSTAB) then
            result%status = SPATIAL_INADMISSIBLE
            return
        end if
        result%admissible = .true.
        result%backend_used = chosen
        allocate(candidate(op%Nx,op%Ny),Lu(op%Nx,op%Ny), &
                 residual_field(op%Nx,op%Ny))
        candidate = u
        bnorm = safe_norm2(b)
        if (.not. ieee_is_finite(bnorm)) then
            result%status = SPATIAL_NONFINITE
            deallocate(candidate,Lu,residual_field)
            return
        end if
        stop_abs = options%atol+options%rtol*bnorm
        if (.not. ieee_is_finite(stop_abs)) then
            result%status = SPATIAL_NONFINITE
            deallocate(candidate,Lu,residual_field)
            return
        end if

        ! Certify the supplied initial candidate before converting the mixed
        ! absolute/relative budget to the relative-only inner interfaces.  In
        ! particular, this avoids overflowing ATOL/||b|| for tiny right-hand
        ! sides that already satisfy the requested absolute tolerance.
        call gen_op_apply(op,candidate,Lu)
        residual_field = b-candidate+shift*Lu
        if (.not. finite_2d(Lu) .or. .not. finite_2d(residual_field)) then
            result%status = SPATIAL_NONFINITE
            deallocate(candidate,Lu,residual_field)
            return
        end if
        result%absolute_residual = safe_norm2(residual_field)
        result%relative_residual = safe_relative_ratio(result%absolute_residual,bnorm)
        if (result%absolute_residual <= stop_abs) then
            result%status = SPATIAL_SUCCESS
            result%residual_certified = .true.
            u = candidate
            deallocate(candidate,Lu,residual_field)
            return
        end if
        if (bnorm <= 0.0_dp) then
            candidate = 0.0_dp
            call gen_op_apply(op,candidate,Lu)
            residual_field = b-candidate+shift*Lu
            if (.not. finite_2d(Lu) .or. .not. finite_2d(residual_field)) then
                result%status = SPATIAL_NONFINITE
                deallocate(candidate,Lu,residual_field)
                return
            end if
            result%absolute_residual = safe_norm2(residual_field)
            result%relative_residual = 0.0_dp
            if (result%absolute_residual <= options%atol) then
                result%status = SPATIAL_SUCCESS
                result%residual_certified = .true.
                u = candidate
            else
                result%status = SPATIAL_RESIDUAL_FAILURE
            end if
            deallocate(candidate,Lu,residual_field)
            return
        end if
        if (options%atol > 0.0_dp .and. &
            bnorm <= options%atol/(0.25_dp*huge(1.0_dp))) then
            target_relative = 0.25_dp*huge(1.0_dp)
        else
            target_relative = options%rtol+options%atol/bnorm
        end if
        if (.not. ieee_is_finite(target_relative) .or. target_relative <= 0.0_dp) then
            result%status = SPATIAL_BAD_INPUT
            deallocate(candidate,Lu,residual_field)
            return
        end if
        if (chosen == SPATIAL_GENERAL_RICHARDSON) then
            call gen_op_solve_richardson(op,shift,b,candidate,target_relative, &
                options%max_iterations,n_iter,solver_info,solver_residual)
        else
            call gen_op_solve_bicgstab(op,shift,b,candidate,target_relative, &
                options%max_iterations,n_iter,solver_info,solver_residual)
        end if
        result%iterations = n_iter
        call map_general_status(solver_info,result%status)

        ! The public contract is based on a newly recomputed original-system
        ! residual, independently of the inner solver's recurrence.
        if (finite_2d(candidate)) then
            call gen_op_apply(op,candidate,Lu)
            residual_field = b-candidate+shift*Lu
            if (finite_2d(Lu) .and. finite_2d(residual_field)) then
                result%absolute_residual = safe_norm2(residual_field)
                result%relative_residual = &
                    safe_relative_ratio(result%absolute_residual,bnorm)
                if (result%absolute_residual <= options%atol+options%rtol*bnorm) then
                    result%status = SPATIAL_SUCCESS
                    result%residual_certified = .true.
                else if (result%status == SPATIAL_SUCCESS) then
                    result%status = SPATIAL_RESIDUAL_FAILURE
                end if
            else
                result%status = SPATIAL_NONFINITE
            end if
        else
            result%status = SPATIAL_NONFINITE
        end if
        if (result%status == SPATIAL_SUCCESS) u = candidate
        deallocate(candidate,Lu,residual_field)
    end subroutine solve_shifted_general_operator

    ! v28: direct solve of (I - theta C (x) L) x = b by module general_direct,
    ! certified by the true residual.  DONE = .false. leaves the solve to the
    ! iterative path (x then holds the best candidate, or is unchanged if the
    ! direct solve was not attempted).
    subroutine solve_coupled_general_direct(solver,op,theta,coupling,b,x,options,result,workspace,done)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        logical, intent(out) :: done
        real(dp) :: bnorm, stop_abs, rmax
        integer :: status, it

        done = .false.
        result = SpatialSolveResult()
        result%backend_requested = options%backend
        if (.not. ieee_is_finite(theta) .or. theta <= 0.0_dp .or. .not. all(ieee_is_finite(coupling)) .or. &
            .not. finite_3d(b)) return
        call gdirect_prepare(workspace%direct,op,status)
        if (status /= GDIRECT_SUCCESS) return
        if (theta*maxval(sum(abs(coupling),dim=2))*gdirect_norm(workspace%direct) < options%direct_threshold) return
        call workspace%reserve(solver%Nx,solver%Ny,status)
        if (status /= SPATIAL_SUCCESS) return
        bnorm = maxval(abs(b))
        stop_abs = options%atol+options%rtol*bnorm
        result%admissible = .true.
        result%backend_used = SPATIAL_GENERAL_BLOCK_BICGSTAB
        if (bnorm <= 0.0_dp) then
            x = 0.0_dp
            result%status = SPATIAL_SUCCESS
            result%absolute_residual = 0.0_dp
            result%relative_residual = 0.0_dp
            result%residual_certified = .true.
            done = .true.
            return
        end if
        call gdirect_apply_inverse(workspace%direct,theta,coupling,b,workspace%candidate,status)
        if (status /= GDIRECT_SUCCESS) return
        do it = 0, 3
            call apply_coupled_general_operator(op,theta,coupling,workspace%candidate,workspace%t, &
                workspace%field,workspace%diffusion_field,status)
            if (status /= SPATIAL_SUCCESS) return
            workspace%r = b-workspace%t
            rmax = maxval(abs(workspace%r))
            result%absolute_residual = rmax
            result%relative_residual = safe_relative_ratio(rmax,bnorm)
            result%iterations = it+1
            if (rmax <= stop_abs) then
                x = workspace%candidate
                result%status = SPATIAL_SUCCESS
                result%residual_certified = .true.
                done = .true.
                return
            end if
            if (it == 3) exit
            call gdirect_apply_inverse(workspace%direct,theta,coupling,workspace%r,workspace%p,status)
            if (status /= GDIRECT_SUCCESS) exit
            workspace%candidate = workspace%candidate+workspace%p
            result%residual_replacements = result%residual_replacements+1
        end do
        if (finite_3d(workspace%candidate)) x = workspace%candidate
    end subroutine solve_coupled_general_direct

    ! v28: v27's block BiCGStab; after a breakdown, GMRES(m) with the same
    ! preconditioner continues from BiCGStab's last finite iterate (else from
    ! the caller's start).  Iterations and residual replacements are summed.
    subroutine solve_coupled_general_bicgstab_gmres(solver,op,theta,coupling,b,x,options,result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        type(SpatialSolveResult) :: first
        real(dp), allocatable :: start(:,:,:)

        call solve_coupled_general_operator_workspace(solver,op,theta,coupling,b,x,options,first,workspace)
        if (first%status /= SPATIAL_BREAKDOWN) then
            result = first
            return
        end if
        count_gmres_takeovers = count_gmres_takeovers+1
        allocate(start(3,solver%Nx,solver%Ny))
        start = x
        if (allocated(workspace%candidate)) then
            if (all(shape(workspace%candidate) == shape(start))) then
                if (finite_3d(workspace%candidate)) start = workspace%candidate
            end if
        end if
        call solve_coupled_general_gmres(solver,op,theta,coupling,b,start,options,result,workspace)
        result%iterations = result%iterations+first%iterations
        result%residual_replacements = result%residual_replacements+first%residual_replacements
        if (result%status == SPATIAL_SUCCESS) x = start
    end subroutine solve_coupled_general_bicgstab_gmres

    ! v28: number of GMRES takeovers after a BiCGStab breakdown in this process.
    integer(int64) function spatial_gmres_takeovers() result(count)
        count = count_gmres_takeovers
    end function spatial_gmres_takeovers

    ! v28: the modes of SpatialSolveOptions%general_solver for one workspace.
    subroutine solve_coupled_general_v28(solver,op,theta,coupling,b,x,options,result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        logical :: done

        if (options%general_solver == SPATIAL_GENERAL_SOLVER_GMRES) then
            call solve_coupled_general_gmres(solver,op,theta,coupling,b,x,options,result,workspace)
            return
        end if
        if (options%general_solver == SPATIAL_GENERAL_SOLVER_DIRECT) then
            call solve_coupled_general_direct(solver,op,theta,coupling,b,x,options,result,workspace,done)
            if (done) return
        end if
        call solve_coupled_general_bicgstab_gmres(solver,op,theta,coupling,b,x,options,result,workspace)
    end subroutine solve_coupled_general_v28

    ! v28: restarted right-preconditioned GMRES(m) for the coupled
    ! general-operator system, with the BiCGStab path's preconditioner (v27:
    ! drift-aware if requested, else mean-diffusion DST).  Success only after a
    ! recomputed max-norm residual passes.  Budget: 2*max_iterations Arnoldi steps.
    ! Adapted from benchmark_v6_campaign/p2_stage_solver (variant V1) via campaign/p2d_solver.
    subroutine solve_coupled_general_gmres(solver,op,theta,coupling,b,x,options,result,workspace)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: theta, coupling(3,3)
        real(dp), intent(in) :: b(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: x(3,solver%Nx,solver%Ny)
        type(SpatialSolveOptions), intent(in) :: options
        type(SpatialSolveResult), intent(out) :: result
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        real(dp), allocatable :: vb(:,:,:,:), zb(:,:,:,:), cand(:,:,:), res(:,:,:), w(:,:,:), &
            modal(:,:,:), fld(:,:), fld2(:,:)
        real(dp), allocatable :: hm(:,:), cs(:), sn(:), g(:), y(:), u(:)
        real(dp) :: bnorm, stop_abs, a_mean, c_mean, beta, hn, tmp, rnorm_est, nrm_scale, rmax
        integer :: m, j, i, k, total, budget, status
        logical :: ok, converged

        result = SpatialSolveResult()
        result%backend_requested = options%backend
        result%backend_used = SPATIAL_GENERAL_BLOCK_BICGSTAB
        if (.not. ieee_is_finite(theta) .or. .not. finite_3d(b) .or. .not. finite_3d(x)) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        call general_reference_means(op,a_mean,c_mean,ok)
        if (.not. ok) then
            result%status = SPATIAL_NONFINITE
            return
        end if
        result%admissible = .true.
        bnorm = maxval(abs(b))
        stop_abs = options%atol+options%rtol*bnorm
        if (theta <= 0.0_dp .or. bnorm <= 0.0_dp) then
            if (theta <= 0.0_dp) then
                x = b
            else
                x = 0.0_dp
            end if
            result%status = SPATIAL_SUCCESS
            result%absolute_residual = 0.0_dp
            result%relative_residual = 0.0_dp
            result%residual_certified = .true.
            return
        end if
        m = max(2,options%gmres_restart)
        allocate(vb(3,solver%Nx,solver%Ny,m+1),zb(3,solver%Nx,solver%Ny,m), &
            cand(3,solver%Nx,solver%Ny),res(3,solver%Nx,solver%Ny),w(3,solver%Nx,solver%Ny), &
            modal(3,solver%Nx,solver%Ny),fld(solver%Nx,solver%Ny),fld2(solver%Nx,solver%Ny))
        allocate(hm(m+1,m),cs(m),sn(m),g(m+1),y(m),u(m+1))
        budget = 2*options%max_iterations
        nrm_scale = sqrt(real(3*solver%Nx*solver%Ny,dp))
        cand = x
        total = 0
        result%status = SPATIAL_MAX_ITER
        do
            call apply_coupled_general_operator(op,theta,coupling,cand,w,fld,fld2,status)
            if (status /= SPATIAL_SUCCESS) then
                result%status = status
                exit
            end if
            res = b-w
            rmax = maxval(abs(res))
            result%absolute_residual = rmax
            result%relative_residual = safe_relative_ratio(rmax,bnorm)
            if (rmax <= stop_abs) then
                result%status = SPATIAL_SUCCESS
                result%residual_certified = .true.
                exit
            end if
            if (total >= budget) exit
            if (total > 0) result%residual_replacements = result%residual_replacements+1
            beta = sqrt(sum(res*res))
            if (.not. ieee_is_finite(beta) .or. beta <= 0.0_dp) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
            vb(:,:,:,1) = res/beta
            g = 0.0_dp; g(1) = beta; hm = 0.0_dp
            converged = .false.
            j = 0
            do while (j < m .and. total < budget)
                j = j+1
                total = total+1
                status = SPATIAL_PRECONDITIONER_FAILURE
                if (options%drift_preconditioner) &
                    call drift_precond_apply(workspace%drift,op,theta,coupling,vb(:,:,:,j),zb(:,:,:,j),status)
                if (status /= DRIFT_SUCCESS) &
                    call apply_coupled_general_dst_preconditioner(solver,a_mean,c_mean,theta,coupling, &
                        vb(:,:,:,j),zb(:,:,:,j),modal,fld,status)
                if (status /= SPATIAL_SUCCESS) then
                    result%status = status
                    exit
                end if
                call apply_coupled_general_operator(op,theta,coupling,zb(:,:,:,j),w,fld,fld2,status)
                if (status /= SPATIAL_SUCCESS) then
                    result%status = status
                    exit
                end if
                do k = 1, j
                    tmp = sum(vb(:,:,:,k)*w)
                    hm(k,j) = tmp
                    w = w-tmp*vb(:,:,:,k)
                end do
                do k = 1, j
                    tmp = sum(vb(:,:,:,k)*w)
                    hm(k,j) = hm(k,j)+tmp
                    w = w-tmp*vb(:,:,:,k)
                end do
                hn = sqrt(sum(w*w))
                hm(j+1,j) = hn
                do k = 1, j-1
                    tmp = cs(k)*hm(k,j)+sn(k)*hm(k+1,j)
                    hm(k+1,j) = -sn(k)*hm(k,j)+cs(k)*hm(k+1,j)
                    hm(k,j) = tmp
                end do
                tmp = sqrt(hm(j,j)**2+hm(j+1,j)**2)
                if (tmp <= 0.0_dp) then
                    result%status = SPATIAL_BREAKDOWN
                    exit
                end if
                cs(j) = hm(j,j)/tmp; sn(j) = hm(j+1,j)/tmp
                hm(j,j) = tmp; hm(j+1,j) = 0.0_dp
                g(j+1) = -sn(j)*g(j); g(j) = cs(j)*g(j)
                rnorm_est = abs(g(j+1))
                if (hn > 0.0_dp) vb(:,:,:,j+1) = w/hn
                if (rnorm_est <= stop_abs*nrm_scale .or. hn <= 0.0_dp) then
                    u = 0.0_dp; u(j+1) = 1.0_dp
                    do k = j, 1, -1
                        tmp = cs(k)*u(k)-sn(k)*u(k+1)
                        u(k+1) = sn(k)*u(k)+cs(k)*u(k+1)
                        u(k) = tmp
                    end do
                    w = 0.0_dp
                    do k = 1, j+1
                        if (k <= j .or. hn > 0.0_dp) w = w+(g(j+1)*u(k))*vb(:,:,:,k)
                    end do
                    if (maxval(abs(w)) <= 0.5_dp*stop_abs .or. hn <= 0.0_dp) converged = .true.
                end if
                if (converged) exit
            end do
            if (result%status /= SPATIAL_MAX_ITER) exit
            do i = j, 1, -1
                y(i) = (g(i)-dot_product(hm(i,i+1:j),y(i+1:j)))/hm(i,i)
            end do
            do i = 1, j
                cand = cand+y(i)*zb(:,:,:,i)
            end do
            if (.not. finite_3d(cand)) then
                result%status = SPATIAL_NONFINITE
                exit
            end if
        end do
        result%iterations = total
        if (result%status == SPATIAL_SUCCESS) x = cand
    end subroutine solve_coupled_general_gmres

end module spatial_backend
