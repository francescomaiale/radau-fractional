!======================================================================
! Accepted-only physical-space witness storage for adaptive Radau runs.
!
! This module intentionally knows nothing about the time integrator or the
! interval checker.  The caller gives APPEND only an already accepted step;
! rejected attempts therefore have no route into the visible record.
! Geometric growth has a strong guarantee: allocation, size, or byte-cap
! failure leaves all previously accepted entries intact.
!======================================================================
module radau_run_witness
    use precision_mod, only: dp
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
        ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private

    integer, parameter, public :: RADAU_WITNESS_SUCCESS = 0
    integer, parameter, public :: RADAU_WITNESS_BAD_INPUT = 1
    integer, parameter, public :: RADAU_WITNESS_ALLOCATION_FAILURE = 2
    integer, parameter, public :: RADAU_WITNESS_BYTE_CAP_EXCEEDED = 3
    integer, parameter, public :: RADAU_WITNESS_SIZE_OVERFLOW = 4
    integer, parameter, public :: RADAU_WITNESS_BAD_STATE = 5

    integer, parameter :: RADAU_STAGES = 3

    type, public :: RadauAcceptedRunWitness2D
        logical :: initialized = .false.
        logical :: finished = .false.
        logical :: complete = .false.
        integer :: integration_status = huge(0)
        integer :: nsteps = 0
        integer :: capacity_steps = 0
        integer :: nx = 0
        integer :: ny = 0
        integer :: nmodes = 0
        integer(int64) :: max_bytes = 0_int64
        real(dp) :: alpha = 0.0_dp
        real(dp) :: initial_time = 0.0_dp
        real(dp) :: requested_final_time = 0.0_dp
        real(dp) :: terminal_time = 0.0_dp
        real(dp) :: dx = 0.0_dp
        real(dp) :: dy = 0.0_dp
        real(dp), allocatable :: x(:)
        real(dp), allocatable :: y(:)
        real(dp), allocatable :: diffusion(:,:)
        real(dp), allocatable :: weights(:)
        real(dp), allocatable :: rates(:)
        real(dp), allocatable :: times(:)
        real(dp), allocatable :: z_endpoint(:,:,:,:)
        real(dp), allocatable :: z_stage(:,:,:,:,:)
        real(dp), allocatable :: u_endpoint(:,:,:)
    contains
        procedure, public :: initialize => witness_initialize
        procedure, private :: ensure_tentative_slot => witness_ensure_tentative_slot
        procedure, public :: append => witness_append
        procedure, public :: finish => witness_finish
        procedure, public :: clear => witness_clear
        procedure, public :: move_from => witness_move_from
        procedure, public :: valid_layout => witness_valid
        procedure, public :: retained_bytes => witness_retained_bytes
    end type RadauAcceptedRunWitness2D

contains

    subroutine witness_initialize(self,alpha,requested_final_time,initial_time, &
            dx,dy,x,y,diffusion,weights,rates,z_entry,u_entry,info,max_bytes)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        real(dp), intent(in) :: alpha, requested_final_time, initial_time, dx, dy
        real(dp), intent(in) :: x(:), y(:), diffusion(:,:), weights(:), rates(:)
        real(dp), intent(in) :: z_entry(:,:,:), u_entry(:,:)
        integer, intent(out) :: info
        integer(int64), intent(in), optional :: max_bytes

        integer(int64) :: byte_limit, metadata_count, record_count, total_count
        integer(int64) :: old_bytes, new_bytes, peak_bytes
        integer :: nx, ny, nmodes, alloc_status, old_info
        logical :: ok, old_valid
        type(RadauAcceptedRunWitness2D) :: fresh

        ! Construct the replacement off to the side.  Invalid input, a byte-cap
        ! refusal, or an allocation failure therefore leaves an existing record
        ! unchanged; MOVE_FROM publishes only a fully initialized replacement.
        ! A positive cap charges the coexistence of a valid old record and the
        ! replacement, while the published replacement retains the full cap for
        ! subsequent geometric growth after the old record has been released.
        info = RADAU_WITNESS_BAD_INPUT
        byte_limit = 0_int64
        if (present(max_bytes)) byte_limit = max_bytes
        nx = size(diffusion,1)
        ny = size(diffusion,2)
        nmodes = size(weights)

        if (nx < 1 .or. ny < 1 .or. nmodes < 1 .or. byte_limit < 0_int64) return
        if (size(x) /= nx .or. size(y) /= ny .or. size(rates) /= nmodes) return
        if (any(shape(z_entry) /= [nmodes,nx,ny]) .or. &
            any(shape(u_entry) /= [nx,ny])) return
        if (.not. ieee_is_finite(alpha) .or. &
            .not. ((alpha > 0.0_dp .and. alpha < 1.0_dp) .or. &
                   (alpha > 1.0_dp .and. alpha < 2.0_dp)) .or. &
            .not. ieee_is_finite(requested_final_time) .or. &
            .not. ieee_is_finite(initial_time) .or. initial_time < 0.0_dp .or. &
            requested_final_time < initial_time .or. &
            .not. ieee_is_finite(dx) .or. dx <= 0.0_dp .or. &
            .not. ieee_is_finite(dy) .or. dy <= 0.0_dp) return
        if (.not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(y)) .or. &
            .not. all(ieee_is_finite(diffusion)) .or. any(diffusion <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(weights)) .or. any(weights <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(rates)) .or. any(rates <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(z_entry)) .or. &
            .not. all(ieee_is_finite(u_entry))) return

        call metadata_entries(nx,ny,nmodes,metadata_count,ok)
        if (.not. ok) then
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        call record_entries(nx,ny,nmodes,0,record_count,ok)
        if (ok) call safe_add_nonnegative(metadata_count,record_count,total_count,ok)
        if (.not. ok) then
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        call entries_to_bytes(total_count,new_bytes,ok)
        if (.not. ok) then
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        old_bytes = 0_int64
        if (byte_limit > 0_int64) then
            if (self%initialized) then
                old_valid = self%valid_layout()
                if (.not. old_valid) then
                    info = RADAU_WITNESS_BAD_STATE
                    return
                end if
                call self%retained_bytes(old_bytes,old_info)
                if (old_info /= RADAU_WITNESS_SUCCESS) then
                    info = old_info
                    return
                end if
            else if (allocated(self%x) .or. allocated(self%y) .or. &
                     allocated(self%diffusion) .or. allocated(self%weights) .or. &
                     allocated(self%rates) .or. allocated(self%times) .or. &
                     allocated(self%z_endpoint) .or. allocated(self%z_stage) .or. &
                     allocated(self%u_endpoint)) then
                ! An uninitialized object should own no payload.  Its actual
                ! footprint cannot be inferred from the scalar layout fields,
                ! so a hard cap must refuse it rather than undercount it.
                info = RADAU_WITNESS_BAD_STATE
                return
            end if
        end if
        call safe_add_nonnegative(old_bytes,new_bytes,peak_bytes,ok)
        if (.not. ok) then
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        if (byte_limit > 0_int64 .and. peak_bytes > byte_limit) then
            info = RADAU_WITNESS_BYTE_CAP_EXCEEDED
            return
        end if

        allocate(fresh%x(nx),fresh%y(ny),fresh%diffusion(nx,ny), &
                 fresh%weights(nmodes),fresh%rates(nmodes),fresh%times(1), &
                 fresh%z_endpoint(nmodes,nx,ny,1), &
                 fresh%z_stage(RADAU_STAGES,nmodes,nx,ny,0), &
                 fresh%u_endpoint(nx,ny,1),stat=alloc_status)
        if (alloc_status /= 0) then
            info = RADAU_WITNESS_ALLOCATION_FAILURE
            return
        end if

        fresh%nx = nx
        fresh%ny = ny
        fresh%nmodes = nmodes
        fresh%max_bytes = byte_limit
        fresh%alpha = alpha
        fresh%initial_time = initial_time
        fresh%requested_final_time = requested_final_time
        fresh%terminal_time = initial_time
        fresh%dx = dx
        fresh%dy = dy
        fresh%x = x
        fresh%y = y
        fresh%diffusion = diffusion
        fresh%weights = weights
        fresh%rates = rates
        fresh%times(1) = initial_time
        fresh%z_endpoint(:,:,:,1) = z_entry
        fresh%u_endpoint(:,:,1) = u_entry
        fresh%nsteps = 0
        fresh%capacity_steps = 0
        fresh%integration_status = huge(0)
        fresh%finished = .false.
        fresh%complete = .false.
        fresh%initialized = .true.
        if (.not. fresh%valid_layout()) then
            info = RADAU_WITNESS_BAD_STATE
            return
        end if
        call self%move_from(fresh)
        info = RADAU_WITNESS_SUCCESS
    end subroutine witness_initialize


    subroutine witness_ensure_tentative_slot(self,info)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        integer, intent(out) :: info
        integer :: needed_capacity

        info = RADAU_WITNESS_BAD_STATE
        if (.not. witness_structure_valid(self) .or. self%finished) return
        if (self%nsteps >= huge(0)-1) then
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        needed_capacity = self%nsteps+1
        if (needed_capacity > self%capacity_steps) then
            call grow_record(self,needed_capacity,info)
            if (info /= RADAU_WITNESS_SUCCESS) return
        end if
        call poison_tentative_slot(self)
        info = RADAU_WITNESS_SUCCESS
    end subroutine witness_ensure_tentative_slot


    subroutine witness_append(self,tnew,stage,znew,u_new,info)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        real(dp), intent(in) :: tnew
        real(dp), intent(in) :: stage(:,:,:,:), znew(:,:,:), u_new(:,:)
        integer, intent(out) :: info
        integer :: slot

        info = RADAU_WITNESS_BAD_STATE
        if (.not. witness_structure_valid(self) .or. self%finished) return
        if (.not. ieee_is_finite(tnew) .or. tnew <= self%terminal_time .or. &
            tnew > self%requested_final_time) then
            info = RADAU_WITNESS_BAD_INPUT
            return
        end if
        if (any(shape(stage) /= [RADAU_STAGES,self%nmodes,self%nx,self%ny]) .or. &
            any(shape(znew) /= [self%nmodes,self%nx,self%ny]) .or. &
            any(shape(u_new) /= [self%nx,self%ny])) then
            info = RADAU_WITNESS_BAD_INPUT
            return
        end if
        if (.not. all(ieee_is_finite(stage)) .or. &
            .not. all(ieee_is_finite(znew)) .or. &
            .not. all(ieee_is_finite(u_new))) then
            info = RADAU_WITNESS_BAD_INPUT
            return
        end if
        call self%ensure_tentative_slot(info)
        if (info /= RADAU_WITNESS_SUCCESS) return

        slot = self%nsteps+1
        self%z_stage(:,:,:,:,slot) = stage
        self%times(slot+1) = tnew
        self%z_endpoint(:,:,:,slot+1) = znew
        self%u_endpoint(:,:,slot+1) = u_new
        self%nsteps = slot
        self%terminal_time = tnew
        info = RADAU_WITNESS_SUCCESS
    end subroutine witness_append


    subroutine witness_finish(self,integration_status,info)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        integer, intent(in) :: integration_status
        integer, intent(out) :: info

        info = RADAU_WITNESS_BAD_STATE
        if (.not. self%valid_layout() .or. self%finished) return
        self%integration_status = integration_status
        self%finished = .true.
        self%complete = .false.
        if (.not. self%valid_layout()) return
        ! COMPLETE describes the frozen trajectory, not the producer's
        ! diagnostic status.  In particular, a run that reaches the requested
        ! endpoint may still be refused by the legacy rounded certificate and
        ! must remain available to the independent interval checker.
        self%complete = real_equal_exact(self%terminal_time, &
                                         self%requested_final_time)
        if (.not. self%valid_layout()) then
            self%complete = .false.
            return
        end if
        info = RADAU_WITNESS_SUCCESS
    end subroutine witness_finish


    subroutine witness_clear(self)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self

        if (allocated(self%x)) deallocate(self%x)
        if (allocated(self%y)) deallocate(self%y)
        if (allocated(self%diffusion)) deallocate(self%diffusion)
        if (allocated(self%weights)) deallocate(self%weights)
        if (allocated(self%rates)) deallocate(self%rates)
        if (allocated(self%times)) deallocate(self%times)
        if (allocated(self%z_endpoint)) deallocate(self%z_endpoint)
        if (allocated(self%z_stage)) deallocate(self%z_stage)
        if (allocated(self%u_endpoint)) deallocate(self%u_endpoint)
        self%initialized = .false.
        self%finished = .false.
        self%complete = .false.
        self%integration_status = huge(0)
        self%nsteps = 0
        self%capacity_steps = 0
        self%nx = 0
        self%ny = 0
        self%nmodes = 0
        self%max_bytes = 0_int64
        self%alpha = 0.0_dp
        self%initial_time = 0.0_dp
        self%requested_final_time = 0.0_dp
        self%terminal_time = 0.0_dp
        self%dx = 0.0_dp
        self%dy = 0.0_dp
    end subroutine witness_clear


    subroutine witness_move_from(self,source)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        type(RadauAcceptedRunWitness2D), intent(inout) :: source

        ! MOVE_ALLOC makes publication allocation-free.  The caller must pass
        ! distinct objects, as required by the conflicting Fortran intents.
        call self%clear()
        self%initialized = source%initialized
        self%finished = source%finished
        self%complete = source%complete
        self%integration_status = source%integration_status
        self%nsteps = source%nsteps
        self%capacity_steps = source%capacity_steps
        self%nx = source%nx
        self%ny = source%ny
        self%nmodes = source%nmodes
        self%max_bytes = source%max_bytes
        self%alpha = source%alpha
        self%requested_final_time = source%requested_final_time
        self%initial_time = source%initial_time
        self%terminal_time = source%terminal_time
        self%dx = source%dx
        self%dy = source%dy
        call move_alloc(source%x,self%x)
        call move_alloc(source%y,self%y)
        call move_alloc(source%diffusion,self%diffusion)
        call move_alloc(source%weights,self%weights)
        call move_alloc(source%rates,self%rates)
        call move_alloc(source%times,self%times)
        call move_alloc(source%z_endpoint,self%z_endpoint)
        call move_alloc(source%z_stage,self%z_stage)
        call move_alloc(source%u_endpoint,self%u_endpoint)
        call source%clear()
    end subroutine witness_move_from


    ! Constant-time invariant used only while the producer owns a live record.
    ! It checks allocation, shapes, scalar state, and the visible prefix bounds,
    ! but deliberately does not rescan prior payloads.  The public VALID_LAYOUT
    ! and FINISH retain the full finite-data and monotone-time validation.
    logical function witness_structure_valid(self) result(valid)
        class(RadauAcceptedRunWitness2D), intent(in) :: self

        valid = .false.
        if (.not. self%initialized) return
        if (self%nx < 1 .or. self%ny < 1 .or. self%nmodes < 1 .or. &
            self%nsteps < 0 .or. self%capacity_steps < self%nsteps .or. &
            self%capacity_steps >= huge(0) .or. self%max_bytes < 0_int64) return
        if (.not. ieee_is_finite(self%alpha) .or. &
            .not. ((self%alpha > 0.0_dp .and. self%alpha < 1.0_dp) .or. &
                   (self%alpha > 1.0_dp .and. self%alpha < 2.0_dp)) .or. &
            .not. ieee_is_finite(self%initial_time) .or. self%initial_time < 0.0_dp .or. &
            .not. ieee_is_finite(self%requested_final_time) .or. &
            .not. ieee_is_finite(self%terminal_time) .or. &
            .not. ieee_is_finite(self%dx) .or. self%dx <= 0.0_dp .or. &
            .not. ieee_is_finite(self%dy) .or. self%dy <= 0.0_dp) return
        if (.not. allocated(self%x) .or. .not. allocated(self%y) .or. &
            .not. allocated(self%diffusion) .or. .not. allocated(self%weights) .or. &
            .not. allocated(self%rates) .or. .not. allocated(self%times) .or. &
            .not. allocated(self%z_endpoint) .or. .not. allocated(self%z_stage) .or. &
            .not. allocated(self%u_endpoint)) return
        if (size(self%x) /= self%nx .or. size(self%y) /= self%ny .or. &
            any(shape(self%diffusion) /= [self%nx,self%ny]) .or. &
            size(self%weights) /= self%nmodes .or. size(self%rates) /= self%nmodes .or. &
            size(self%times) /= self%capacity_steps+1 .or. &
            any(shape(self%z_endpoint) /= &
                [self%nmodes,self%nx,self%ny,self%capacity_steps+1]) .or. &
            any(shape(self%z_stage) /= &
                [RADAU_STAGES,self%nmodes,self%nx,self%ny,self%capacity_steps]) .or. &
            any(shape(self%u_endpoint) /= &
                [self%nx,self%ny,self%capacity_steps+1])) return
        if (.not. real_equal_exact(self%initial_time,self%times(1)) .or. &
            self%requested_final_time < self%initial_time .or. &
            .not. real_equal_exact(self%terminal_time, &
                                  self%times(self%nsteps+1)) .or. &
            self%terminal_time > self%requested_final_time) return
        if (.not. self%finished .and. self%integration_status /= huge(0)) return
        if (self%complete) then
            if (.not. self%finished .or. &
                .not. real_equal_exact(self%terminal_time, &
                                      self%requested_final_time)) return
        end if
        valid = .true.
    end function witness_structure_valid


    logical function witness_valid(self) result(valid)
        class(RadauAcceptedRunWitness2D), intent(in) :: self
        integer :: n

        valid = .false.
        if (.not. witness_structure_valid(self)) return
        if (.not. all(ieee_is_finite(self%x)) .or. &
            .not. all(ieee_is_finite(self%y)) .or. &
            .not. all(ieee_is_finite(self%diffusion)) .or. &
            any(self%diffusion <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(self%weights)) .or. any(self%weights <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(self%rates)) .or. any(self%rates <= 0.0_dp)) return
        if (.not. all(ieee_is_finite(self%times(1:self%nsteps+1))) .or. &
            .not. all(ieee_is_finite( &
                self%z_endpoint(:,:,:,1:self%nsteps+1))) .or. &
            .not. all(ieee_is_finite( &
                self%u_endpoint(:,:,1:self%nsteps+1)))) return
        if (self%nsteps > 0) then
            if (.not. all(ieee_is_finite( &
                    self%z_stage(:,:,:,:,1:self%nsteps)))) return
            do n=1,self%nsteps
                if (self%times(n+1) <= self%times(n)) return
            end do
        end if
        valid = .true.
    end function witness_valid


    subroutine witness_retained_bytes(self,bytes,info)
        class(RadauAcceptedRunWitness2D), intent(in) :: self
        integer(int64), intent(out) :: bytes
        integer, intent(out) :: info
        integer(int64) :: metadata_count, record_count, total_count
        logical :: ok

        bytes = 0_int64
        info = RADAU_WITNESS_BAD_STATE
        if (.not. self%initialized) return
        call metadata_entries(self%nx,self%ny,self%nmodes,metadata_count,ok)
        if (ok) call record_entries(self%nx,self%ny,self%nmodes, &
                                    self%capacity_steps,record_count,ok)
        if (ok) call safe_add_nonnegative(metadata_count,record_count,total_count,ok)
        if (ok) call entries_to_bytes(total_count,bytes,ok)
        if (.not. ok) then
            bytes = huge(0_int64)
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        info = RADAU_WITNESS_SUCCESS
    end subroutine witness_retained_bytes


    subroutine grow_record(self,needed_capacity,info)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        integer, intent(in) :: needed_capacity
        integer, intent(out) :: info
        real(dp), allocatable :: new_times(:)
        real(dp), allocatable :: new_z_endpoint(:,:,:,:)
        real(dp), allocatable :: new_z_stage(:,:,:,:,:)
        real(dp), allocatable :: new_u_endpoint(:,:,:)
        integer(int64) :: metadata_count, old_count, new_count, peak_count, sum_count
        real(dp) :: nan_value
        integer :: new_capacity, alloc_status
        logical :: ok

        info = RADAU_WITNESS_BAD_STATE
        if (.not. witness_structure_valid(self) .or. self%finished .or. &
            needed_capacity <= self%capacity_steps .or. needed_capacity <= 0 .or. &
            needed_capacity >= huge(0)) return
        if (self%capacity_steps == 0) then
            new_capacity = 1
        else if (self%capacity_steps > (huge(0)-1)/2) then
            new_capacity = huge(0)-1
        else
            new_capacity = 2*self%capacity_steps
        end if
        new_capacity = max(new_capacity,needed_capacity)

        call metadata_entries(self%nx,self%ny,self%nmodes,metadata_count,ok)
        if (ok) call record_entries(self%nx,self%ny,self%nmodes, &
                                    self%capacity_steps,old_count,ok)
        if (ok) call record_entries(self%nx,self%ny,self%nmodes, &
                                    new_capacity,new_count,ok)
        if (ok) call safe_add_nonnegative(metadata_count,old_count,peak_count,ok)
        if (ok) call safe_add_nonnegative(peak_count,new_count,sum_count,ok)
        if (ok) peak_count = sum_count
        if (.not. ok) then
            info = RADAU_WITNESS_SIZE_OVERFLOW
            return
        end if
        if (.not. entries_fit_byte_limit(peak_count,self%max_bytes,ok)) then
            info = merge(RADAU_WITNESS_BYTE_CAP_EXCEEDED, &
                         RADAU_WITNESS_SIZE_OVERFLOW,ok)
            return
        end if

        allocate(new_times(new_capacity+1), &
                 new_z_endpoint(self%nmodes,self%nx,self%ny,new_capacity+1), &
                 new_z_stage(RADAU_STAGES,self%nmodes,self%nx,self%ny,new_capacity), &
                 new_u_endpoint(self%nx,self%ny,new_capacity+1),stat=alloc_status)
        if (alloc_status /= 0) then
            info = RADAU_WITNESS_ALLOCATION_FAILURE
            return
        end if
        nan_value = ieee_value(0.0_dp,ieee_quiet_nan)
        new_times = nan_value
        new_z_endpoint = nan_value
        new_z_stage = nan_value
        new_u_endpoint = nan_value
        new_times(1:self%nsteps+1) = self%times(1:self%nsteps+1)
        new_z_endpoint(:,:,:,1:self%nsteps+1) = &
            self%z_endpoint(:,:,:,1:self%nsteps+1)
        new_u_endpoint(:,:,1:self%nsteps+1) = &
            self%u_endpoint(:,:,1:self%nsteps+1)
        if (self%nsteps > 0) then
            new_z_stage(:,:,:,:,1:self%nsteps) = &
                self%z_stage(:,:,:,:,1:self%nsteps)
        end if

        call move_alloc(new_times,self%times)
        call move_alloc(new_z_endpoint,self%z_endpoint)
        call move_alloc(new_z_stage,self%z_stage)
        call move_alloc(new_u_endpoint,self%u_endpoint)
        self%capacity_steps = new_capacity
        info = RADAU_WITNESS_SUCCESS
    end subroutine grow_record


    subroutine poison_tentative_slot(self)
        class(RadauAcceptedRunWitness2D), intent(inout) :: self
        real(dp) :: nan_value
        integer :: slot

        slot = self%nsteps+1
        nan_value = ieee_value(0.0_dp,ieee_quiet_nan)
        self%times(slot+1) = nan_value
        self%z_endpoint(:,:,:,slot+1) = nan_value
        self%z_stage(:,:,:,:,slot) = nan_value
        self%u_endpoint(:,:,slot+1) = nan_value
    end subroutine poison_tentative_slot


    subroutine metadata_entries(nx,ny,nmodes,entries,ok)
        integer, intent(in) :: nx, ny, nmodes
        integer(int64), intent(out) :: entries
        logical, intent(out) :: ok
        integer(int64) :: nxy, twice_modes, sum_count

        entries = 0_int64
        ok = nx > 0 .and. ny > 0 .and. nmodes > 0
        if (.not. ok) return
        call safe_multiply_nonnegative(int(nx,int64),int(ny,int64),nxy,ok)
        if (ok) call safe_multiply_nonnegative(2_int64,int(nmodes,int64),twice_modes,ok)
        if (ok) call safe_add_nonnegative(int(nx,int64),int(ny,int64),entries,ok)
        if (ok) call safe_add_nonnegative(entries,nxy,sum_count,ok)
        if (ok) entries = sum_count
        if (ok) call safe_add_nonnegative(entries,twice_modes,sum_count,ok)
        if (ok) entries = sum_count
    end subroutine metadata_entries


    subroutine record_entries(nx,ny,nmodes,capacity,entries,ok)
        integer, intent(in) :: nx, ny, nmodes, capacity
        integer(int64), intent(out) :: entries
        logical, intent(out) :: ok
        integer(int64) :: nxy, endpoint_fields, stage_fields
        integer(int64) :: endpoint_count, stage_count, capacity64, temporary

        entries = 0_int64
        ok = nx > 0 .and. ny > 0 .and. nmodes > 0 .and. capacity >= 0 .and. &
             capacity < huge(0)
        if (.not. ok) return
        capacity64 = int(capacity,int64)
        call safe_multiply_nonnegative(int(nx,int64),int(ny,int64),nxy,ok)
        if (ok) call safe_multiply_nonnegative(nxy,int(nmodes,int64),endpoint_fields,ok)
        if (ok) call safe_add_nonnegative(endpoint_fields,nxy,temporary,ok)
        if (ok) endpoint_fields = temporary
        if (ok) call safe_add_nonnegative(endpoint_fields,1_int64,temporary,ok)
        if (ok) endpoint_fields = temporary
        if (ok) call safe_multiply_nonnegative(3_int64, &
                                               int(nmodes,int64),stage_fields,ok)
        if (ok) call safe_multiply_nonnegative(stage_fields,nxy,temporary,ok)
        if (ok) stage_fields = temporary
        if (ok) call safe_multiply_nonnegative(endpoint_fields, &
                                               capacity64+1_int64,endpoint_count,ok)
        if (ok) call safe_multiply_nonnegative(stage_fields,capacity64,stage_count,ok)
        if (ok) call safe_add_nonnegative(endpoint_count,stage_count,entries,ok)
    end subroutine record_entries


    subroutine safe_add_nonnegative(left,right,total,ok)
        integer(int64), intent(in) :: left, right
        integer(int64), intent(out) :: total
        logical, intent(inout) :: ok

        total = 0_int64
        if (.not. ok) return
        if (left < 0_int64 .or. right < 0_int64 .or. &
            left > huge(0_int64)-right) then
            ok = .false.
            return
        end if
        total = left+right
    end subroutine safe_add_nonnegative


    subroutine safe_multiply_nonnegative(left,right,product,ok)
        integer(int64), intent(in) :: left, right
        integer(int64), intent(out) :: product
        logical, intent(inout) :: ok

        product = 0_int64
        if (.not. ok) return
        if (left < 0_int64 .or. right < 0_int64) then
            ok = .false.
            return
        end if
        if (left == 0_int64 .or. right == 0_int64) return
        if (left > huge(0_int64)/right) then
            ok = .false.
            return
        end if
        product = left*right
    end subroutine safe_multiply_nonnegative


    logical function entries_fit_byte_limit(entries,byte_limit,ok) result(fits)
        integer(int64), intent(in) :: entries, byte_limit
        logical, intent(out) :: ok
        integer(int64) :: bytes

        call entries_to_bytes(entries,bytes,ok)
        fits = ok
        if (.not. ok) return
        if (byte_limit > 0_int64) fits = bytes <= byte_limit
    end function entries_fit_byte_limit


    subroutine entries_to_bytes(entries,bytes,ok)
        integer(int64), intent(in) :: entries
        integer(int64), intent(out) :: bytes
        logical, intent(out) :: ok
        integer(int64) :: bytes_per_real
        integer :: bits_per_real

        bytes = 0_int64
        bits_per_real = storage_size(0.0_dp)
        ok = entries >= 0_int64 .and. bits_per_real > 0 .and. &
             modulo(bits_per_real,8) == 0
        if (.not. ok) return
        bytes_per_real = int(bits_per_real/8,int64)
        call safe_multiply_nonnegative(entries,bytes_per_real,bytes,ok)
    end subroutine entries_to_bytes


    pure logical function real_equal_exact(left,right) result(equal)
        real(dp), intent(in) :: left, right

        equal = left <= right .and. left >= right
    end function real_equal_exact

end module radau_run_witness

! Compile these reductions separately from the step routine to preserve
! the two explicit-shape calls without compiler-dependent directives.
! Keeping the certificate code in this file also preserves the build order.
module radau_certificate_kernels
    use precision_mod, only: dp
    implicit none
    private
    public :: certificate_squares, certificate_add_square, r3_pass1, r3_pass2

    ! Certificate reductions keep extreme squares in separately scaled binary64 bins.
    type :: certificate_squares
        real(dp) :: small = 0.0_dp, ordinary = 0.0_dp, large = 0.0_dp
    end type certificate_squares

contains

    ! For any nonzero binary64 x, the selected power-of-two rescaling is
    ! exact and its square is normal. Even 2^63 inputs cannot overflow a bin:
    ! the largest possible individual square in any bin is at most 2^900.
    pure elemental subroutine certificate_add_square(q,x)
        type(certificate_squares), intent(inout) :: q
        real(dp), intent(in) :: x
        real(dp) :: scaled
        if (abs(x) < 2.0_dp**(-500)) then
            scaled = x*2.0_dp**600
            q%small = q%small+scaled*scaled
        else if (abs(x) >= 2.0_dp**450) then
            scaled = x*2.0_dp**(-600)
            q%large = q%large+scaled*scaled
        else
            q%ordinary = q%ordinary+x*x
        end if
    end subroutine certificate_add_square

    ! Isolate both memory loops. The contiguous arrays are disjoint workspace slices.
    ! Keep the mode order, two-level reduction and protected sums of squares.
    subroutine r3_pass1(nx,ny,r3_m,r3_b,zold,r3_p,r3_s,r3_om,cc,luold,fstage,u0,uold, &
                        r3_pm,r3_k0,r3_u,r3_g1,r3_gmb,r3_tiny,stage_a,r3_store,qfield, &
                        r3_z_sq,r3_delta_sq,r3_k0_sq)
        integer, intent(in) :: nx,ny,r3_m,r3_b
        real(dp), intent(in) :: zold(r3_m,nx,ny),r3_p(3,r3_m),r3_s(3,r3_m),r3_om(r3_m),cc(r3_m)
        real(dp), intent(in) :: luold(nx,ny),fstage(4,nx,ny),u0(nx,ny),uold(nx,ny)
        real(dp), intent(in) :: r3_pm(3,3),r3_k0(3,3),r3_u,r3_g1,r3_gmb,r3_tiny
        real(dp), intent(out) :: stage_a(3,nx,ny),r3_store(4,nx,ny),qfield(nx,ny)
        type(certificate_squares), intent(inout) :: r3_z_sq(r3_m),r3_delta_sq,r3_k0_sq(3)
        integer :: i,j,l,r3_l0,r3_l1
        real(dp) :: r3_w(3),r3_v(3),r3_zl,r3_uc,r3_dhat,r3_aq,r3_ab
        real(dp) :: r3_a1,r3_a2,r3_a3,r3_s1a,r3_s2a,r3_s3a,r3_ac
        real(dp) :: r3_pd1,r3_pd2,r3_pd3,r3_ps1,r3_ps2,r3_ps3,r3_pc
        do j = 1, ny
            do i = 1, nx
                r3_a1 = 0.0_dp
                r3_a2 = 0.0_dp
                r3_a3 = 0.0_dp
                r3_s1a = 0.0_dp
                r3_s2a = 0.0_dp
                r3_s3a = 0.0_dp
                r3_aq = 0.0_dp
                r3_ac = 0.0_dp
                r3_ab = 0.0_dp
                do r3_l0 = 1, r3_m, r3_b
                    r3_l1 = min(r3_l0+r3_b-1,r3_m)
                    r3_pd1 = 0.0_dp
                    r3_pd2 = 0.0_dp
                    r3_pd3 = 0.0_dp
                    r3_ps1 = 0.0_dp
                    r3_ps2 = 0.0_dp
                    r3_ps3 = 0.0_dp
                    r3_pc = 0.0_dp
                    do l = r3_l0, r3_l1
                        r3_zl = zold(l,i,j)
                        r3_pd1 = r3_pd1+r3_p(1,l)*r3_zl
                        r3_pd2 = r3_pd2+r3_p(2,l)*r3_zl
                        r3_pd3 = r3_pd3+r3_p(3,l)*r3_zl
                        r3_ps1 = r3_ps1+r3_s(1,l)*r3_zl
                        r3_ps2 = r3_ps2+r3_s(2,l)*r3_zl
                        r3_ps3 = r3_ps3+r3_s(3,l)*r3_zl
                        r3_pc = r3_pc+cc(l)*r3_zl
                        r3_aq = r3_aq+r3_om(l)*r3_zl
                        r3_ab = r3_ab+cc(l)*abs(r3_zl)
                        call certificate_add_square(r3_z_sq(l),r3_zl)
                    end do
                    r3_a1 = r3_a1+r3_pd1
                    r3_a2 = r3_a2+r3_pd2
                    r3_a3 = r3_a3+r3_pd3
                    r3_s1a = r3_s1a+r3_ps1
                    r3_s2a = r3_s2a+r3_ps2
                    r3_s3a = r3_s3a+r3_ps3
                    r3_ac = r3_ac+r3_pc
                end do
                r3_w = luold(i,j)+fstage(2:4,i,j)
                stage_a(1,i,j) = (r3_pm(1,1)*r3_w(1)+r3_pm(1,2)*r3_w(2)+r3_pm(1,3)*r3_w(3))-r3_a1
                stage_a(2,i,j) = (r3_pm(2,1)*r3_w(1)+r3_pm(2,2)*r3_w(2)+r3_pm(2,3)*r3_w(3))-r3_a2
                stage_a(3,i,j) = (r3_pm(3,1)*r3_w(1)+r3_pm(3,2)*r3_w(2)+r3_pm(3,3)*r3_w(3))-r3_a3
                r3_store(1,i,j) = r3_s1a
                r3_store(2,i,j) = r3_s2a
                r3_store(3,i,j) = r3_s3a
                r3_store(4,i,j) = r3_ab
                qfield(i,j) = r3_aq
                r3_uc = r3_ac+u0(i,j)
                r3_dhat = r3_uc-uold(i,j)
                call certificate_add_square(r3_delta_sq,abs(r3_dhat)/(1.0_dp-r3_u)+r3_g1*abs(r3_uc)+ &
                    r3_gmb*r3_ab+r3_tiny)
                r3_v = matmul(r3_k0,abs(r3_w))+r3_tiny
                call certificate_add_square(r3_k0_sq,r3_v)
            end do
        end do
    end subroutine r3_pass1

    subroutine r3_pass2(nx,ny,r3_m,h,zold,znew,r3_rho,r3_beta,luold,fstage,stage_a,r3_store,u0, &
                        r3_g,sigma_err,r3_theta,r3_g1,r3_g2,r3_gb3,r3_ks,r3_kes,r3_eg,r3_tiny, &
                        stage_b,unew,qfield,r3_e_sq,r3_eta_sq)
        integer, intent(in) :: nx,ny,r3_m
        real(dp), intent(in) :: h,zold(r3_m,nx,ny),r3_rho(r3_m),r3_beta(r3_m,3)
        real(dp), intent(in) :: luold(nx,ny),fstage(4,nx,ny),stage_a(3,nx,ny),r3_store(4,nx,ny),u0(nx,ny)
        real(dp), intent(in) :: r3_g(3,3),sigma_err,r3_theta(3),r3_g1,r3_g2,r3_gb3,r3_ks(3),r3_kes(3),r3_eg(3,3),r3_tiny
        real(dp), intent(out) :: znew(r3_m,nx,ny),stage_b(3,nx,ny),unew(nx,ny)
        real(dp), intent(inout) :: qfield(nx,ny)
        type(certificate_squares), intent(inout) :: r3_e_sq(3),r3_eta_sq(3)
        real(dp) :: r3_w(3),r3_gw(3),r3_uh(3),r3_v(3),r3_s1
        integer :: i,j,l,a
        do j = 1, ny
            do i = 1, nx
                r3_w = luold(i,j)+fstage(2:4,i,j)+h*stage_a(:,i,j)
                do l = 1, r3_m
                    znew(l,i,j) = r3_rho(l)*zold(l,i,j)+(r3_beta(l,1)*r3_w(1)+r3_beta(l,2)*r3_w(2)+ &
                        r3_beta(l,3)*r3_w(3))
                end do
                do a = 1, 3
                    r3_gw(a) = r3_g(a,1)*r3_w(1)+r3_g(a,2)*r3_w(2)+r3_g(a,3)*r3_w(3)
                    r3_uh(a) = (r3_store(a,i,j)+r3_gw(a))+u0(i,j)
                end do
                stage_b(:,i,j) = r3_uh
                unew(i,j) = r3_uh(3)
                qfield(i,j) = qfield(i,j)+sigma_err*(luold(i,j)+fstage(1,i,j))+ &
                    (r3_theta(1)*r3_w(1)+r3_theta(2)*r3_w(2)+r3_theta(3)*r3_w(3))
                do a = 1, 3
                    r3_v(a) = r3_g2*(abs(luold(i,j))+abs(fstage(1+a,i,j))+h*abs(stage_a(a,i,j)))+r3_tiny
                end do
                call certificate_add_square(r3_e_sq,r3_v)
                r3_s1 = r3_store(4,i,j)
                do a = 1, 3
                    r3_v(a) = r3_g1*abs(r3_uh(a))+(r3_gb3*r3_ks(a)+r3_kes(a))*r3_s1+ &
                        (r3_gb3*abs(r3_g(a,1))+r3_eg(a,1))*abs(r3_w(1))+ &
                        (r3_gb3*abs(r3_g(a,2))+r3_eg(a,2))*abs(r3_w(2))+ &
                        (r3_gb3*abs(r3_g(a,3))+r3_eg(a,3))*abs(r3_w(3))+r3_tiny
                end do
                call certificate_add_square(r3_eta_sq,r3_v)
            end do
        end do
    end subroutine r3_pass2

end module radau_certificate_kernels
