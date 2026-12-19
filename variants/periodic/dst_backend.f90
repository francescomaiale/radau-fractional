!======================================================================
! BENCHMARK-ONLY drop-in replacement for the dense DST-I reference.
!
! Only REAL transforms use FFTW.  The complex path remains the original
! dense implementation.  QX/QY and all public-plan validation are retained
! for source compatibility, so their storage/setup and validation costs
! remain visible.  This is not a production FFTW backend or a memory study.
!
! A single module-owned shape cache holds the FFTW plan and aligned arrays.
! DstPlan2D contains no raw pointers: intrinsic assignment/copy is safe.
! Destroying any plan releases this cache; a surviving copied plan rebuilds
! it on demand.  Explicit dst_benchmark_cleanup also releases the cache.
! This cache and its counters are SERIAL ONLY and are not thread-safe.
!
! FFTW RODFT00 is 2*sum sin(...), self-inverse up to 2*(n+1).
! Thus the two-dimensional orthonormal scale is
!     1 / (2*sqrt((nx+1)*(ny+1))).
! The modern Fortran C interface requires reversed dimensions (ny,nx).
! Planning uses FFTW_ESTIMATE with owned FFTW-aligned input/output arrays;
! execution uses those same arrays.  Input/output copying is timed work.
! See official FFTW documentation:
! https://www.fftw.org/fftw3_doc/1d-Real_002dodd-DFTs-_0028DSTs_0029.html
! https://www.fftw.org/fftw3_doc/Reversing-array-dimensions.html
!======================================================================
module dst_backend
    use precision_mod
    use boundary_mode, only: periodic_boundary
    use, intrinsic :: iso_c_binding
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    include 'fftw3.f03'

    integer, parameter, public :: DST_SUCCESS = 0
    integer, parameter, public :: DST_BAD_INPUT = 1
    integer, parameter, public :: DST_NONFINITE = 2

    type, public :: DstPlan2D
        integer :: nx = 0
        integer :: ny = 0
        real(dp) :: dx = 0.0_dp
        real(dp) :: dy = 0.0_dp
        real(dp), allocatable :: qx(:,:)
        real(dp), allocatable :: qy(:,:)
        real(dp), allocatable :: mu(:)
        real(dp), allocatable :: nu(:)
    contains
        procedure :: clear => dst_plan_destroy
        procedure :: valid => dst_plan_valid
    end type DstPlan2D

    type(C_PTR), save :: cached_plan = C_NULL_PTR
    type(C_PTR), save :: cached_input_allocation = C_NULL_PTR
    type(C_PTR), save :: cached_output_allocation = C_NULL_PTR
    real(C_DOUBLE), pointer, contiguous, save :: cached_input(:,:) => null()
    real(C_DOUBLE), pointer, contiguous, save :: cached_output(:,:) => null()
    integer, save :: cached_nx = 0, cached_ny = 0
    real(dp), save :: cached_scale = 0.0_dp
    logical, save :: cached_periodic = .false.
    integer(int64), save :: count_real = 0_int64
    integer(int64), save :: count_complex = 0_int64
    integer(int64), save :: count_plan_builds = 0_int64

    public :: dst_plan_init, dst_plan_destroy, dst_plan_valid
    public :: dst2_real_out_of_place, dst2_complex_out_of_place, dst2_real_grid
    public :: dst2_real_inplace, dst2_complex_inplace
    public :: dst_benchmark_cleanup, dst_benchmark_reset_counters
    public :: dst_benchmark_get_counters

contains

    subroutine dst_benchmark_cleanup()
        if (c_associated(cached_plan)) call fftw_destroy_plan(cached_plan)
        cached_plan = C_NULL_PTR
        nullify(cached_input, cached_output)
        if (c_associated(cached_input_allocation)) call fftw_free(cached_input_allocation)
        if (c_associated(cached_output_allocation)) call fftw_free(cached_output_allocation)
        cached_input_allocation = C_NULL_PTR
        cached_output_allocation = C_NULL_PTR
        cached_nx = 0
        cached_ny = 0
        cached_scale = 0.0_dp
        cached_periodic = .false.
    end subroutine dst_benchmark_cleanup

    subroutine dst_benchmark_reset_counters()
        count_real = 0_int64
        count_complex = 0_int64
        count_plan_builds = 0_int64
    end subroutine dst_benchmark_reset_counters

    ! Counts include attempted numerical executions even if their output
    ! overflows, but exclude validation failures.  Reset does not clear the
    ! cached plan.  BUFFER_BYTES counts the two aligned buffers only, not
    ! opaque FFTW plan storage or public dense QX/QY storage.
    subroutine dst_benchmark_get_counters(real_transforms, complex_transforms, plan_builds, buffer_bytes)
        integer(int64), intent(out) :: real_transforms, complex_transforms
        integer(int64), intent(out), optional :: plan_builds, buffer_bytes
        real(C_DOUBLE) :: sample
        real_transforms = count_real
        complex_transforms = count_complex
        if (present(plan_builds)) plan_builds = count_plan_builds
        if (present(buffer_bytes)) buffer_bytes = 2_int64*int(cached_nx,int64)* &
            int(cached_ny,int64)*int(c_sizeof(sample),int64)
    end subroutine dst_benchmark_get_counters

    subroutine ensure_cached_plan(nx, ny, status)
        integer, intent(in) :: nx, ny
        integer, intent(out) :: status
        integer(C_SIZE_T) :: entries, real_bytes
        status = DST_BAD_INPUT
        if (nx < 1 .or. ny < 1 .or. dp /= C_DOUBLE) return
        if (int(nx,int64) > int(huge(0_C_INT),int64) .or. &
            int(ny,int64) > int(huge(0_C_INT),int64)) return
        if (c_associated(cached_plan) .and. cached_nx == nx .and. cached_ny == ny .and. &
            (cached_periodic .eqv. periodic_boundary())) then
            status = DST_SUCCESS
            return
        end if
        call dst_benchmark_cleanup()
        if (int(nx,C_SIZE_T) > huge(entries)/int(ny,C_SIZE_T)) return
        entries = int(nx,C_SIZE_T)*int(ny,C_SIZE_T)
        real_bytes = int(c_sizeof(0.0_C_DOUBLE),C_SIZE_T)
        if (entries > huge(entries)/real_bytes) return
        cached_input_allocation = fftw_alloc_real(entries)
        cached_output_allocation = fftw_alloc_real(entries)
        if (.not. c_associated(cached_input_allocation) .or. &
            .not. c_associated(cached_output_allocation)) then
            call dst_benchmark_cleanup()
            return
        end if
        call c_f_pointer(cached_input_allocation,cached_input,[nx,ny])
        call c_f_pointer(cached_output_allocation,cached_output,[nx,ny])
        cached_input = 0.0_C_DOUBLE
        cached_output = 0.0_C_DOUBLE
        if (periodic_boundary()) then
            cached_plan = fftw_plan_r2r_2d(int(ny,C_INT),int(nx,C_INT), &
                cached_input,cached_output,FFTW_DHT,FFTW_DHT,FFTW_ESTIMATE)
        else
        cached_plan = fftw_plan_r2r_2d(int(ny,C_INT),int(nx,C_INT), &
            cached_input,cached_output,FFTW_RODFT00,FFTW_RODFT00,FFTW_ESTIMATE)
        end if
        if (.not. c_associated(cached_plan)) then
            call dst_benchmark_cleanup()
            return
        end if
        cached_nx = nx
        cached_ny = ny
        if (periodic_boundary()) then
            ! FFTW_DHT is unnormalized and self-inverse up to N per axis.
            cached_scale = 1.0_dp/sqrt(real(nx,dp)*real(ny,dp))
        else
        cached_scale = 0.5_dp/sqrt((real(nx,dp)+1.0_dp)*(real(ny,dp)+1.0_dp))
        end if
        cached_periodic = periodic_boundary()
        if (count_plan_builds < huge(count_plan_builds)) count_plan_builds = count_plan_builds+1_int64
        status = DST_SUCCESS
    end subroutine ensure_cached_plan

    subroutine dst_plan_destroy(plan)
        class(DstPlan2D), intent(inout) :: plan
        if (allocated(plan%qx)) deallocate(plan%qx)
        if (allocated(plan%qy)) deallocate(plan%qy)
        if (allocated(plan%mu)) deallocate(plan%mu)
        if (allocated(plan%nu)) deallocate(plan%nu)
        plan%nx = 0
        plan%ny = 0
        plan%dx = 0.0_dp
        plan%dy = 0.0_dp
        call dst_benchmark_cleanup()
    end subroutine dst_plan_destroy

    pure logical function dst_plan_valid(plan)
        class(DstPlan2D), intent(in) :: plan
        dst_plan_valid = plan%nx > 0 .and. plan%ny > 0 .and. &
            ieee_is_finite(plan%dx) .and. ieee_is_finite(plan%dy) .and. &
            plan%dx > 0.0_dp .and. plan%dy > 0.0_dp .and. &
            allocated(plan%qx) .and. allocated(plan%qy) .and. &
            allocated(plan%mu) .and. allocated(plan%nu)
        if (.not. dst_plan_valid) return
        dst_plan_valid = size(plan%qx,1) == plan%nx .and. &
            size(plan%qx,2) == plan%nx .and. &
            size(plan%qy,1) == plan%ny .and. &
            size(plan%qy,2) == plan%ny .and. &
            size(plan%mu) == plan%nx .and. size(plan%nu) == plan%ny .and. &
            all(ieee_is_finite(plan%qx)) .and. &
            all(ieee_is_finite(plan%qy)) .and. &
            all(ieee_is_finite(plan%mu)) .and. &
            all(ieee_is_finite(plan%nu)) .and. &
            ((all(plan%mu > 0.0_dp) .and. all(plan%nu > 0.0_dp)) .or. &
             (periodic_boundary() .and. all(plan%mu >= 0.0_dp) .and. all(plan%nu >= 0.0_dp)))
    end function dst_plan_valid

    subroutine dst_plan_init(plan, nx, ny, dx, dy, info)
        type(DstPlan2D), intent(inout) :: plan
        integer, intent(in) :: nx, ny
        real(dp), intent(in) :: dx, dy
        integer, intent(out), optional :: info
        real(dp) :: sx, sy
        integer :: i, j, alloc_info, status
        call dst_plan_destroy(plan)
        status = DST_BAD_INPUT
        if (nx < 1 .or. ny < 1 .or. .not. ieee_is_finite(dx) .or. &
            .not. ieee_is_finite(dy) .or. dx <= 0.0_dp .or. dy <= 0.0_dp) goto 900
        allocate(plan%qx(nx,nx), plan%qy(ny,ny), plan%mu(nx), plan%nu(ny), stat=alloc_info)
        if (alloc_info /= 0) then
            call dst_plan_destroy(plan)
            goto 900
        end if
        plan%nx = nx
        plan%ny = ny
        plan%dx = dx
        plan%dy = dy
        if (periodic_boundary()) then
            ! Orthonormal real Hartley basis; symmetric and self-inverse.
            sx = 1.0_dp/sqrt(real(nx,dp))
            sy = 1.0_dp/sqrt(real(ny,dp))
            do j = 1, nx
                do i = 1, nx
                    plan%qx(i,j) = sx*cas_angle(2.0_dp*PI*real(modulo(int((i-1),int64)*int((j-1),int64), &
                        int(nx,int64)),dp)/real(nx,dp))
                end do
                plan%mu(j) = 4.0_dp/dx**2*sin(PI*real(j-1,dp)/real(nx,dp))**2
            end do
            do j = 1, ny
                do i = 1, ny
                    plan%qy(i,j) = sy*cas_angle(2.0_dp*PI*real(modulo(int((i-1),int64)*int((j-1),int64), &
                        int(ny,int64)),dp)/real(ny,dp))
                end do
                plan%nu(j) = 4.0_dp/dy**2*sin(PI*real(j-1,dp)/real(ny,dp))**2
            end do
        else
        sx = sqrt(2.0_dp/real(nx+1,dp))
        sy = sqrt(2.0_dp/real(ny+1,dp))
        do j = 1, nx
            do i = 1, nx
                plan%qx(i,j) = sx*sin(PI*real(i,dp)*real(j,dp)/real(nx+1,dp))
            end do
            plan%mu(j) = 4.0_dp/dx**2*sin(real(j,dp)*PI/real(2*(nx+1),dp))**2
        end do
        do j = 1, ny
            do i = 1, ny
                plan%qy(i,j) = sy*sin(PI*real(i,dp)*real(j,dp)/real(ny+1,dp))
            end do
            plan%nu(j) = 4.0_dp/dy**2*sin(real(j,dp)*PI/real(2*(ny+1),dp))**2
        end do
        end if
        if (.not. dst_plan_valid(plan)) then
            status = DST_NONFINITE
            call dst_plan_destroy(plan)
            goto 900
        end if
        call ensure_cached_plan(nx,ny,status)
        if (status /= DST_SUCCESS) call dst_plan_destroy(plan)
900     continue
        if (present(info)) info = status
    end subroutine dst_plan_init

    ! V, VHAT, WORKSPACE must be distinct and not alias PLAN storage.  The
    ! WORKSPACE shape contract is retained; FFTW uses its owned arrays and
    ! leaves this caller scratch unchanged.  No FFTW_UNALIGNED flag is used.
    subroutine dst2_real_out_of_place(plan, v, vhat, workspace, info)
        type(DstPlan2D), intent(in) :: plan
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(out) :: vhat(:,:)
        real(dp), intent(inout) :: workspace(:,:)
        integer, intent(out), optional :: info
        integer :: status
        if (plan%valid()) then
            call dst2_real_grid(plan%nx,plan%ny,v,vhat,workspace,status)
        else
            vhat = 0.0_dp
            status = DST_BAD_INPUT
        end if
        if (present(info)) info = status
    end subroutine dst2_real_out_of_place

    ! The real FFTW transform depends only on the grid dimensions. For a
    ! Krylov solve the plan is validated once on entry and is immutable
    ! through every application. Each transform still checks its own data.
    subroutine dst2_real_grid(nx, ny, v, vhat, workspace, info)
        integer, intent(in) :: nx,ny
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(out) :: vhat(:,:)
        real(dp), intent(inout) :: workspace(:,:)
        integer, intent(out) :: info
        integer :: status
        status = DST_BAD_INPUT
        if (nx < 1 .or. ny < 1) goto 900
        if (size(v,1) /= nx .or. size(v,2) /= ny .or. &
            size(vhat,1) /= nx .or. size(vhat,2) /= ny .or. &
            size(workspace,1) /= nx .or. size(workspace,2) /= ny) goto 900
        if (.not. all(ieee_is_finite(v))) then
            status = DST_NONFINITE
            goto 900
        end if
        call ensure_cached_plan(nx,ny,status)
        if (status /= DST_SUCCESS) goto 900
        cached_input = v
        call fftw_execute_r2r(cached_plan,cached_input,cached_output)
        if (count_real < huge(count_real)) count_real = count_real+1_int64
        vhat = cached_scale*cached_output
        if (.not. all(ieee_is_finite(vhat))) then
            status = DST_NONFINITE
        end if
900     continue
        if (status /= DST_SUCCESS) vhat = 0.0_dp
        info = status
    end subroutine dst2_real_grid

    ! The complex transform is deliberately the unaccelerated reference.
    subroutine dst2_complex_out_of_place(plan, v, vhat, workspace, info)
        type(DstPlan2D), intent(in) :: plan
        complex(dp), intent(in) :: v(:,:)
        complex(dp), intent(out) :: vhat(:,:)
        complex(dp), intent(inout) :: workspace(:,:)
        integer, intent(out), optional :: info
        integer :: status
        status = DST_BAD_INPUT
        vhat = cmplx(0.0_dp,0.0_dp,dp)
        if (.not. plan%valid()) goto 900
        if (size(v,1) /= plan%nx .or. size(v,2) /= plan%ny .or. &
            size(vhat,1) /= plan%nx .or. size(vhat,2) /= plan%ny .or. &
            size(workspace,1) /= plan%nx .or. size(workspace,2) /= plan%ny) goto 900
        if (.not. all(ieee_is_finite(real(v,dp))) .or. &
            .not. all(ieee_is_finite(aimag(v)))) then
            status = DST_NONFINITE
            goto 900
        end if
        workspace = matmul(plan%qx,v)
        vhat = matmul(workspace,plan%qy)
        if (count_complex < huge(count_complex)) count_complex = count_complex+1_int64
        if (.not. all(ieee_is_finite(real(workspace,dp))) .or. &
            .not. all(ieee_is_finite(aimag(workspace))) .or. &
            .not. all(ieee_is_finite(real(vhat,dp))) .or. &
            .not. all(ieee_is_finite(aimag(vhat)))) then
            status = DST_NONFINITE
            vhat = cmplx(0.0_dp,0.0_dp,dp)
            goto 900
        end if
        status = DST_SUCCESS
900     continue
        if (present(info)) info = status
    end subroutine dst2_complex_out_of_place

    subroutine dst2_real_inplace(plan, v, info)
        type(DstPlan2D), intent(in) :: plan
        real(dp), intent(inout) :: v(:,:)
        integer, intent(out), optional :: info
        real(dp), allocatable :: transformed(:,:), workspace(:,:)
        integer :: allocation_status, status
        status = DST_BAD_INPUT
        allocate(transformed(size(v,1),size(v,2)),workspace(size(v,1),size(v,2)),stat=allocation_status)
        if (allocation_status /= 0) goto 900
        call dst2_real_out_of_place(plan,v,transformed,workspace,status)
        if (status == DST_SUCCESS) v = transformed
900     continue
        if (present(info)) info = status
    end subroutine dst2_real_inplace

    subroutine dst2_complex_inplace(plan, v, info)
        type(DstPlan2D), intent(in) :: plan
        complex(dp), intent(inout) :: v(:,:)
        integer, intent(out), optional :: info
        complex(dp), allocatable :: transformed(:,:), workspace(:,:)
        integer :: allocation_status, status
        status = DST_BAD_INPUT
        allocate(transformed(size(v,1),size(v,2)),workspace(size(v,1),size(v,2)),stat=allocation_status)
        if (allocation_status /= 0) goto 900
        call dst2_complex_out_of_place(plan,v,transformed,workspace,status)
        if (status == DST_SUCCESS) v = transformed
900     continue
        if (present(info)) info = status
    end subroutine dst2_complex_inplace

    pure real(dp) function cas_angle(theta)
        real(dp), intent(in) :: theta
        cas_angle = cos(theta)+sin(theta)
    end function cas_angle

end module dst_backend
