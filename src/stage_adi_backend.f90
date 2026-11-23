! Fixed-depth real ADI and restarted weighted right-GMRES for symmetric
! variable-diffusion subdiffusive Radau stages.  No cross-step factor reuse.
! All public solves are transactional and certify the ORIGINAL max-norm
! residual.  The allocated workspace entry count excludes fixed-size local
! scalars/matrices and includes every retained allocatable real array.
module stage_adi_backend
    use precision_mod
    use frac_pde_2d, only: FracPDESolver2D, apply_diffusion_divergence
    use spatial_backend, only: SpatialSolveOptions, SpatialSolveResult, SPATIAL_AUTO, &
        SPATIAL_SUCCESS, SPATIAL_MAX_ITER, SPATIAL_BREAKDOWN, SPATIAL_NONFINITE, &
        SPATIAL_BAD_INPUT, SPATIAL_INADMISSIBLE, SPATIAL_PRECONDITIONER_FAILURE, &
        SPATIAL_ALLOCATION_FAILURE
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    integer, parameter, public :: STAGE_ADI_GMRES=9, STAGE_ADI_DEFAULT_RESTART=30
    integer, parameter :: FB=1, FX=2, FBASE=3, FTRIAL=4, FR=5, FW=6, FPW=7, FTMP=8
    real(dp), parameter :: RT(3,3)=reshape([ &
        0.091232394870892616_dp,0.24171793270710651_dp,0.96604818261509295_dp, &
       -0.12845806217830094_dp,0.18563595103095737_dp,0.90940351764686178_dp, &
        0.027308654751321184_dp,-0.34824890439657447_dp,-1.1136981070195728e-16_dp],[3,3])
    real(dp), parameter :: RI(3,3)=reshape([ &
        4.325579890063164_dp,-4.59501036719608_dp,0.5529697490581461_dp, &
        0.3391992518158075_dp,-0.36032719733585394_dp,-2.828147131551276_dp, &
        0.5417705399358762_dp,0.5241056860367577_dp,0.6554177471960022_dp],[3,3])
    real(dp), parameter :: REAL_LAMBDA=0.27488882959567723_dp
    real(dp), parameter :: PAIR_REAL=0.16255558520216146_dp, PAIR_IMAG=0.184949324407141_dp

    type, public :: StageADIDiagnostics
        integer(int64) :: preconditioner_applications=0_int64, adi_cycles=0_int64
        integer(int64) :: line_solves=0_int64, operator_applications=0_int64
        integer :: iterations=0, restarts=0, scalar_cycles=0, pair_cycles=0
        integer :: scalar_shifts=0, pair_shifts=0
        real(dp) :: achieved_inverse_bound=0.0_dp, weighted_residual=huge(1.0_dp)
        real(dp) :: reference_diffusion=0.0_dp
    end type StageADIDiagnostics

    type, public :: StageADIWorkspace
        private
        integer :: nx=0, ny=0, restart=0, allocation_generation=0
        integer(int64) :: entries=0_int64
        real(dp), allocatable :: f(:,:,:,:), v(:,:,:,:), pv(:,:,:,:)
        real(dp), allocatable :: h(:,:), cs(:), sn(:), g(:), y(:)
        real(dp), allocatable :: adi_u(:,:), adi_half(:,:), field(:,:), image(:,:)
        real(dp), allocatable :: pinv(:,:,:), cp(:,:,:), line(:)
    contains
        procedure :: reserve => workspace_reserve
        procedure :: clear => workspace_clear
        procedure :: ready_for => workspace_ready
        procedure :: get_capacity => workspace_capacity
        procedure :: generation => workspace_generation
        procedure :: reserved_entries => workspace_entries
    end type StageADIWorkspace

    ! A compact, deterministic schedule. SHIFTS counts distinct shifts in one
    ! pass; CYCLES=SHIFTS*REPEATS. No grid-sized or shift-sized allocation.
    type, public :: StageADIShiftPlan
        real(dp) :: lower=0.0_dp, upper=0.0_dp, log_step=0.0_dp
        real(dp) :: constant_shift=0.0_dp, bound=0.0_dp
        integer :: shifts=0, repeats=0, cycles=0
    end type StageADIShiftPlan

    type :: ADIParameters
        real(dp) :: diagonal(2,2)=0.0_dp, off(2,2)=0.0_dp
        type(StageADIShiftPlan) :: plan(2)
    end type ADIParameters

    public :: stage_adi_required_entries, solve_stage_adi_variable, solve_scalar_adi_variable
    public :: stage_adi_build_shift_plan, stage_adi_shift_at
contains
    subroutine stage_adi_required_entries(nx,ny,restart,entries,status)
        integer, intent(in) :: nx,ny,restart
        integer(int64), intent(out) :: entries
        integer, intent(out) :: status
        integer(int64) :: cells,r,factor,small
        entries=0_int64
        status=SPATIAL_BAD_INPUT
        if (nx<1 .or. ny<1 .or. restart<1 .or. restart>=huge(0)-1) return
        status=SPATIAL_ALLOCATION_FAILURE
        cells=int(nx,int64)
        if (cells>huge(cells)/int(ny,int64)) return
        cells=cells*int(ny,int64)
        r=int(restart,int64)
        factor=6_int64*r+31_int64
        small=r*(r+1_int64)+4_int64*r+1_int64+9_int64*int(max(nx,ny),int64)
        if (cells>(huge(cells)-small)/factor) return
        entries=factor*cells+small
        status=SPATIAL_SUCCESS
    end subroutine

    pure logical function workspace_ready(self,nx,ny,restart) result(ready)
        class(StageADIWorkspace), intent(in) :: self
        integer, intent(in) :: nx,ny,restart
        ready=.false.
        if (nx<1 .or. ny<1 .or. restart<1) return
        if (self%nx/=nx .or. self%ny/=ny .or. self%restart/=restart) return
        if (.not.allocated(self%f) .or. .not.allocated(self%v) .or. .not.allocated(self%pv)) return
        if (.not.allocated(self%h) .or. .not.allocated(self%cs) .or. .not.allocated(self%sn)) return
        if (.not.allocated(self%g) .or. .not.allocated(self%y)) return
        if (.not.allocated(self%adi_u) .or. .not.allocated(self%adi_half)) return
        if (.not.allocated(self%field) .or. .not.allocated(self%image)) return
        if (.not.allocated(self%pinv) .or. .not.allocated(self%cp) .or. .not.allocated(self%line)) return
        ready=.true.
    end function

    pure subroutine workspace_capacity(self,nx,ny,restart)
        class(StageADIWorkspace), intent(in) :: self
        integer, intent(out) :: nx,ny,restart
        nx=self%nx; ny=self%ny; restart=self%restart
    end subroutine

    pure integer function workspace_generation(self) result(generation)
        class(StageADIWorkspace), intent(in) :: self
        generation=self%allocation_generation
    end function

    pure integer(int64) function workspace_entries(self) result(entries)
        class(StageADIWorkspace), intent(in) :: self
        entries=self%entries
    end function

    subroutine workspace_clear(self)
        class(StageADIWorkspace), intent(inout) :: self
        if (allocated(self%f)) deallocate(self%f)
        if (allocated(self%v)) deallocate(self%v)
        if (allocated(self%pv)) deallocate(self%pv)
        if (allocated(self%h)) deallocate(self%h)
        if (allocated(self%cs)) deallocate(self%cs)
        if (allocated(self%sn)) deallocate(self%sn)
        if (allocated(self%g)) deallocate(self%g)
        if (allocated(self%y)) deallocate(self%y)
        if (allocated(self%adi_u)) deallocate(self%adi_u)
        if (allocated(self%adi_half)) deallocate(self%adi_half)
        if (allocated(self%field)) deallocate(self%field)
        if (allocated(self%image)) deallocate(self%image)
        if (allocated(self%pinv)) deallocate(self%pinv)
        if (allocated(self%cp)) deallocate(self%cp)
        if (allocated(self%line)) deallocate(self%line)
        self%nx=0; self%ny=0; self%restart=0; self%entries=0_int64
    end subroutine

    subroutine workspace_reserve(self,nx,ny,restart,status,max_entries)
        class(StageADIWorkspace), intent(inout) :: self
        integer, intent(in) :: nx,ny,restart
        integer, intent(out) :: status
        integer(int64), intent(in), optional :: max_entries
        type(StageADIWorkspace) :: fresh
        integer(int64) :: required,cap
        integer :: allocation_status,nmax
        call stage_adi_required_entries(nx,ny,restart,required,status)
        if (status/=SPATIAL_SUCCESS) return
        cap=huge(0_int64)
        if (present(max_entries)) then
            if (max_entries<0_int64) then
                status=SPATIAL_BAD_INPUT
                return
            end if
            cap=max_entries
        end if
        status=SPATIAL_ALLOCATION_FAILURE
        if (self%ready_for(nx,ny,restart)) then
            if (self%entries<=cap) status=SPATIAL_SUCCESS
            return
        end if
        if (self%entries>cap .or. required>cap-self%entries) return
        nmax=max(nx,ny)
        allocate(fresh%f(3,nx,ny,8),fresh%v(3,nx,ny,restart+1),fresh%pv(3,nx,ny,restart), &
                 fresh%h(restart+1,restart),fresh%cs(restart),fresh%sn(restart), &
                 fresh%g(restart+1),fresh%y(restart),fresh%adi_u(nx,ny),fresh%adi_half(nx,ny), &
                 fresh%field(nx,ny),fresh%image(nx,ny),fresh%pinv(nmax,2,2), &
                 fresh%cp(nmax,2,2),fresh%line(nmax),stat=allocation_status)
        if (allocation_status/=0) return
        call self%clear()
        call move_alloc(fresh%f,self%f); call move_alloc(fresh%v,self%v); call move_alloc(fresh%pv,self%pv)
        call move_alloc(fresh%h,self%h); call move_alloc(fresh%cs,self%cs); call move_alloc(fresh%sn,self%sn)
        call move_alloc(fresh%g,self%g); call move_alloc(fresh%y,self%y)
        call move_alloc(fresh%adi_u,self%adi_u); call move_alloc(fresh%adi_half,self%adi_half)
        call move_alloc(fresh%field,self%field); call move_alloc(fresh%image,self%image)
        call move_alloc(fresh%pinv,self%pinv); call move_alloc(fresh%cp,self%cp); call move_alloc(fresh%line,self%line)
        self%nx=nx; self%ny=ny; self%restart=restart; self%entries=required
        if (self%allocation_generation<huge(0)) self%allocation_generation=self%allocation_generation+1
        status=SPATIAL_SUCCESS
    end subroutine

    logical function common_valid(solver,diffusion,options,delta_target,max_cycles,result) result(valid)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),delta_target
        type(SpatialSolveOptions), intent(in) :: options
        integer, intent(in) :: max_cycles
        type(SpatialSolveResult), intent(inout) :: result
        valid=.false.
        if (solver%Nx<1 .or. solver%Ny<1) return
        if (any(shape(diffusion)/=[solver%Nx,solver%Ny])) return
        if (.not.ieee_is_finite(solver%dx) .or. .not.ieee_is_finite(solver%dy) .or. &
            .not.ieee_is_finite(solver%alpha_val) .or. .not.ieee_is_finite(options%rtol) .or. &
            .not.ieee_is_finite(options%atol) .or. .not.ieee_is_finite(delta_target) .or. &
            .not.all(ieee_is_finite(diffusion))) then
            result%status=SPATIAL_NONFINITE
            return
        end if
        if (solver%dx<=0.0_dp .or. solver%dy<=0.0_dp .or. any(diffusion<=0.0_dp)) return
        if (options%rtol<0.0_dp .or. options%atol<0.0_dp .or. options%max_iterations<0) return
        if (options%rtol<=0.0_dp .and. options%atol<=0.0_dp) return
        if (delta_target<=0.0_dp .or. delta_target>=1.0_dp .or. max_cycles<1) return
        if (solver%alpha_val<=0.0_dp .or. solver%alpha_val>=1.0_dp .or. &
            (options%backend/=SPATIAL_AUTO .and. options%backend/=STAGE_ADI_GMRES)) then
            result%status=SPATIAL_INADMISSIBLE
            return
        end if
        result%admissible=.true.
        result%backend_used=STAGE_ADI_GMRES
        valid=.true.
    end function

    subroutine solve_stage_adi_variable(solver,diffusion,z,b,x,options,delta_target,max_cycles,workspace,result,diagnostics)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),z(3,3),b(:,:,:),delta_target
        real(dp), intent(inout) :: x(:,:,:)
        type(SpatialSolveOptions), intent(in) :: options
        integer, intent(in) :: max_cycles
        type(StageADIWorkspace), intent(inout) :: workspace
        type(SpatialSolveResult), intent(out) :: result
        type(StageADIDiagnostics), intent(out) :: diagnostics
        real(dp) :: transformed(3,3),target(3,3),rho(2),scale,tolerance,imaginary
        integer :: restart,status
        result=SpatialSolveResult(); diagnostics=StageADIDiagnostics()
        result%backend_requested=options%backend
        if (.not.common_valid(solver,diffusion,options,delta_target,max_cycles,result)) return
        if (any(shape(b)/=[3,solver%Nx,solver%Ny]) .or. any(shape(x)/=shape(b))) return
        if (.not.all(ieee_is_finite(z)) .or. .not.all(ieee_is_finite(b)) .or. .not.all(ieee_is_finite(x))) then
            result%status=SPATIAL_NONFINITE
            return
        end if
        if (.not.radau_basis_valid()) then
            result%status=SPATIAL_INADMISSIBLE
            return
        end if
        transformed=matmul(RI,matmul(z,RT))
        scale=maxval(abs(transformed))
        if (.not.all(ieee_is_finite(transformed)) .or. .not.ieee_is_finite(scale)) then
            result%status=SPATIAL_NONFINITE
            return
        end if
        if (maxval(abs(z))<=0.0_dp) then
            x=b; result%status=SPATIAL_SUCCESS; result%absolute_residual=0.0_dp
            result%relative_residual=0.0_dp; result%residual_certified=.true.; diagnostics%weighted_residual=0.0_dp
            return
        end if
        if (scale<=0.0_dp) then
            result%status=SPATIAL_INADMISSIBLE
            return
        end if
        imaginary=0.5_dp*(transformed(3,2)-transformed(2,3))
        target=0.0_dp
        target(1,1)=transformed(1,1)
        target(2,2)=0.5_dp*(transformed(2,2)+transformed(3,3)); target(3,3)=target(2,2)
        target(3,2)=imaginary; target(2,3)=-imaginary
        tolerance=2048.0_dp*epsilon(1.0_dp)*scale
        if (maxval(abs(transformed-target))>tolerance .or. target(1,1)<=0.0_dp .or. target(2,2)<=0.0_dp .or. &
            imaginary< -tolerance) then
            result%status=SPATIAL_INADMISSIBLE
            return
        end if
        if (abs(imaginary)/target(2,2)>PAIR_IMAG/PAIR_REAL+4096.0_dp*epsilon(1.0_dp)) then
            result%status=SPATIAL_INADMISSIBLE
            return
        end if
        rho(1)=target(1,1)
        rho(2)=safe_hypot(target(2,2),imaginary)
        if (.not.all(ieee_is_finite(rho))) then
            result%status=SPATIAL_NONFINITE
            return
        end if
        restart=workspace%restart
        if (restart<1) restart=STAGE_ADI_DEFAULT_RESTART
        call workspace%reserve(solver%Nx,solver%Ny,restart,status)
        if (status/=SPATIAL_SUCCESS) then
            result%status=status
            return
        end if
        workspace%f(:,:,:,FB)=b; workspace%f(:,:,:,FX)=x
        call gmres_core(solver,diffusion,z,transformed,RT,RI,rho,options,delta_target,max_cycles,workspace,result,diagnostics)
        if (result%status==SPATIAL_SUCCESS) x=workspace%f(:,:,:,FX)
    end subroutine

    subroutine solve_scalar_adi_variable(solver,diffusion,sigma,b,x,options,delta_target,max_cycles,workspace,result,diagnostics)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),sigma,b(:,:),delta_target
        real(dp), intent(inout) :: x(:,:)
        type(SpatialSolveOptions), intent(in) :: options
        integer, intent(in) :: max_cycles
        type(StageADIWorkspace), intent(inout) :: workspace
        type(SpatialSolveResult), intent(out) :: result
        type(StageADIDiagnostics), intent(out) :: diagnostics
        real(dp) :: identity(3,3),z(3,3),rho(2)
        integer :: restart,status,k
        result=SpatialSolveResult(); diagnostics=StageADIDiagnostics()
        result%backend_requested=options%backend
        if (.not.common_valid(solver,diffusion,options,delta_target,max_cycles,result)) return
        if (any(shape(b)/=[solver%Nx,solver%Ny]) .or. any(shape(x)/=shape(b))) return
        if (.not.ieee_is_finite(sigma) .or. .not.all(ieee_is_finite(b)) .or. .not.all(ieee_is_finite(x))) then
            result%status=SPATIAL_NONFINITE
            return
        end if
        if (sigma<0.0_dp) return
        if (sigma<=0.0_dp) then
            x=b; result%status=SPATIAL_SUCCESS; result%absolute_residual=0.0_dp
            result%relative_residual=0.0_dp; result%residual_certified=.true.; diagnostics%weighted_residual=0.0_dp
            return
        end if
        identity=0.0_dp
        do k=1,3
            identity(k,k)=1.0_dp
        end do
        z=sigma*identity; rho=sigma
        restart=workspace%restart
        if (restart<1) restart=STAGE_ADI_DEFAULT_RESTART
        call workspace%reserve(solver%Nx,solver%Ny,restart,status)
        if (status/=SPATIAL_SUCCESS) then
            result%status=status
            return
        end if
        ! Copy into private storage BEFORE entering the core: no dummy argument
        ! aliases the workspace object or a caller-owned solver component.
        workspace%f(:,:,:,FB)=0.0_dp; workspace%f(:,:,:,FX)=0.0_dp
        workspace%f(1,:,:,FB)=b; workspace%f(1,:,:,FX)=x
        call gmres_core(solver,diffusion,z,z,identity,identity,rho,options,delta_target,max_cycles,workspace,result,diagnostics)
        if (result%status==SPATIAL_SUCCESS) x=workspace%f(1,:,:,FX)
    end subroutine

    logical function radau_basis_valid() result(valid)
        real(dp) :: a(3,3),block(3,3),identity(3,3),sq6
        integer :: k
        sq6=sqrt(6.0_dp)
        a=transpose(reshape([ &
            (88.0_dp-7.0_dp*sq6)/360.0_dp,(296.0_dp-169.0_dp*sq6)/1800.0_dp,(-2.0_dp+3.0_dp*sq6)/225.0_dp, &
            (296.0_dp+169.0_dp*sq6)/1800.0_dp,(88.0_dp+7.0_dp*sq6)/360.0_dp,(-2.0_dp-3.0_dp*sq6)/225.0_dp, &
            (16.0_dp-sq6)/36.0_dp,(16.0_dp+sq6)/36.0_dp,1.0_dp/9.0_dp],[3,3]))
        block=0.0_dp; identity=0.0_dp
        block(1,1)=REAL_LAMBDA; block(2,2)=PAIR_REAL; block(3,3)=PAIR_REAL
        block(2,3)=-PAIR_IMAG; block(3,2)=PAIR_IMAG
        do k=1,3
            identity(k,k)=1.0_dp
        end do
        valid=maxval(abs(matmul(a,RT)-matmul(RT,block)))<2.0e-14_dp .and. &
              maxval(abs(matmul(RI,RT)-identity))<2.0e-14_dp
    end function

    real(dp) function safe_hypot(a,b) result(value)
        real(dp), intent(in) :: a,b
        real(dp) :: scale
        scale=max(abs(a),abs(b))
        value=0.0_dp
        if (scale>0.0_dp) value=scale*sqrt((a/scale)**2+(b/scale)**2)
    end function

    pure real(dp) function safe_relative(numerator,denominator) result(value)
        real(dp), intent(in) :: numerator,denominator
        if (numerator<=0.0_dp) then
            value=0.0_dp
        else if (denominator<=0.0_dp .or. denominator<=numerator/huge(1.0_dp)) then
            value=huge(1.0_dp)
        else
            value=numerator/denominator
        end if
    end function

    pure real(dp) function stage_adi_shift_at(plan,cycle) result(shift)
        type(StageADIShiftPlan), intent(in) :: plan
        integer, intent(in) :: cycle
        integer :: index
        real(dp) :: log_lower,log_upper,log_value
        shift=0.0_dp
        if (cycle<1 .or. cycle>plan%cycles .or. plan%shifts<1) return
        if (plan%shifts==1) then
            shift=plan%constant_shift
            return
        end if
        index=modulo(cycle-1,plan%shifts)
        if (index==0) then
            shift=plan%lower
        else if (index==plan%shifts-1) then
            shift=plan%upper
        else
            log_lower=log(plan%lower); log_upper=log(plan%upper)
            log_value=log_lower+real(index,dp)*plan%log_step
            if (log_value<=log_lower) then
                shift=plan%lower
            else if (log_value>=log_upper) then
                shift=plan%upper
            else
                shift=exp(log_value)
                shift=min(plan%upper,max(plan%lower,shift))
            end if
        end if
    end function

    pure real(dp) function cayley_factor(value,shift) result(factor)
        real(dp), intent(in) :: value,shift
        real(dp) :: scale,a,b
        scale=max(value,shift)
        a=value/scale; b=shift/scale
        ! Positive operands cannot overflow this subtraction. Subtract before
        ! dividing to retain relative accuracy for nearly equal endpoints.
        factor=(abs(value-shift)/scale)/(a+b)
    end function

    pure subroutine choose_repeats(single_bound,delta,unit_cost,max_cycles,repeats,bound)
        real(dp), intent(in) :: single_bound,delta
        integer, intent(in) :: unit_cost,max_cycles
        integer, intent(out) :: repeats
        real(dp), intent(out) :: bound
        real(dp) :: requested,log_single,log_target,log_bound
        integer :: limit,count
        repeats=0; bound=huge(1.0_dp)
        if (unit_cost<1 .or. unit_cost>max_cycles .or. single_bound>=1.0_dp) return
        limit=max_cycles/unit_cost
        if (single_bound<=0.0_dp) then
            repeats=1; bound=0.0_dp
            return
        end if
        log_single=log(single_bound); log_target=log(delta)
        requested=log_target/log_single
        if (.not.ieee_is_finite(requested) .or. requested>real(limit,dp)) return
        count=max(1,ceiling(requested))
        do
            log_bound=real(count,dp)*log_single
            ! Keep a positive upper surrogate when the power underflows. An
            ! exact zero bound is reserved for an exactly zero Cayley factor.
            bound=max(nearest(0.0_dp,1.0_dp),single_bound**count)
            if (log_bound<=log_target .and. bound<=delta) exit
            if (count>=limit) return
            count=count+1
        end do
        repeats=count
    end subroutine

    pure subroutine stage_adi_build_shift_plan(axis_bounds,delta,max_cycles,plan,status)
        real(dp), intent(in) :: axis_bounds(2,2),delta
        integer, intent(in) :: max_cycles
        type(StageADIShiftPlan), intent(out) :: plan
        integer, intent(out) :: status
        type(StageADIShiftPlan) :: constant,ladder
        real(dp) :: lower,upper,shift,factor(2),single_bound,span,previous,current,ratio,gap_bound
        integer :: axis,intervals,index,repeats
        plan=StageADIShiftPlan()
        status=SPATIAL_NONFINITE
        if (.not.all(ieee_is_finite(axis_bounds)) .or. .not.ieee_is_finite(delta)) return
        status=SPATIAL_BAD_INPUT
        if (any(axis_bounds<=0.0_dp) .or. any(axis_bounds(2,:)<axis_bounds(1,:)) .or. &
            delta<=0.0_dp .or. delta>=1.0_dp .or. max_cycles<1) return
        lower=minval(axis_bounds); upper=maxval(axis_bounds)
        constant%lower=lower; constant%upper=upper
        shift=upper*(sqrt(lower)/sqrt(upper))
        shift=min(upper,max(lower,shift))
        constant%constant_shift=shift; constant%shifts=1
        do axis=1,2
            factor(axis)=max(cayley_factor(axis_bounds(1,axis),shift),cayley_factor(axis_bounds(2,axis),shift))
        end do
        single_bound=min(1.0_dp,product(factor)*(1.0_dp+32.0_dp*epsilon(1.0_dp)))
        call choose_repeats(single_bound,delta,1,max_cycles,constant%repeats,constant%bound)
        constant%cycles=constant%repeats
        ! A rounded constant factor of one or a constant depth over the cap
        ! must not prevent selection of a viable logarithmic ladder.
        if (constant%cycles>0) plan=constant
        if (upper>lower) then
            span=log(upper)-log(lower)
            intervals=max(1,ceiling(span/log(3.0_dp)))
            ladder%lower=lower; ladder%upper=upper
            ladder%shifts=intervals+1; ladder%cycles=ladder%shifts
            ladder%log_step=span/real(intervals,dp)
            gap_bound=0.0_dp; previous=lower
            do index=2,ladder%shifts
                current=stage_adi_shift_at(ladder,index)
                if (.not.ieee_is_finite(current) .or. current<previous .or. current<=0.0_dp) then
                    status=SPATIAL_PRECONDITIONER_FAILURE
                    return
                end if
                ! Certify the realized rounded shifts, not their ideal log
                ! spacing. For lambda between adjacent shifts, its nearest
                ! Cayley factor is <= (sqrt(s_next)-sqrt(s_prev))/their sum.
                ratio=sqrt(previous)/sqrt(current)
                gap_bound=max(gap_bound,(1.0_dp-ratio)/(1.0_dp+ratio))
                previous=current
            end do
            gap_bound=min(1.0_dp,gap_bound+64.0_dp*epsilon(1.0_dp))
            ! Every other positive-shift factor is <=1. One complete pass
            ! therefore contracts each direction by gap_bound, and their
            ! tensor product by its square. This is an analytic bound
            ! evaluated with conservative padding, not interval arithmetic.
            single_bound=gap_bound**2
            call choose_repeats(single_bound,delta,ladder%shifts,max_cycles,repeats,ladder%bound)
            if (repeats>0) then
                ladder%repeats=repeats
                ladder%cycles=ladder%shifts*repeats ! guarded by max_cycles/unit_cost
                if (plan%cycles==0) then
                    plan=ladder
                else if (ladder%cycles<plan%cycles) then
                    plan=ladder
                end if
            end if
        end if
        status=SPATIAL_PRECONDITIONER_FAILURE
        if (plan%cycles>0) status=SPATIAL_SUCCESS
    end subroutine

    subroutine factor_adi_shift(nx,ny,diagonal,off,shift,pinv,cp,status)
        integer, intent(in) :: nx,ny
        real(dp), intent(in) :: diagonal(2),off(2),shift
        real(dp), intent(inout) :: pinv(:,:),cp(:,:)
        integer, intent(out) :: status
        integer :: axis,n,i
        real(dp) :: pivot
        status=SPATIAL_PRECONDITIONER_FAILURE
        do axis=1,2
            n=nx
            if (axis==2) n=ny
            if (shift>huge(1.0_dp)-diagonal(axis)) return
            pivot=diagonal(axis)+shift
            if (.not.ieee_is_finite(pivot) .or. pivot<=tiny(1.0_dp)) return
            pinv(1,axis)=1.0_dp/pivot; cp(1,axis)=off(axis)/pivot
            do i=2,n
                pivot=diagonal(axis)+shift-off(axis)*cp(i-1,axis)
                if (.not.ieee_is_finite(pivot) .or. pivot<=tiny(1.0_dp)) return
                pinv(i,axis)=1.0_dp/pivot
                cp(i,axis)=off(axis)/pivot
            end do
        end do
        status=SPATIAL_SUCCESS
    end subroutine

    subroutine configure_adi(solver,diffusion,rho,delta_target,max_cycles,ws,parameters,diagnostics,status)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),rho(2),delta_target
        integer, intent(in) :: max_cycles
        type(StageADIWorkspace), intent(inout) :: ws
        type(ADIParameters), intent(out) :: parameters
        type(StageADIDiagnostics), intent(inout) :: diagnostics
        integer, intent(out) :: status
        real(dp) :: mean,scale,spacing,coefficient,axis_bounds(2,2),shift
        integer :: group,axis,n,index
        parameters=ADIParameters()
        status=SPATIAL_NONFINITE
        scale=maxval(diffusion)
        mean=scale*(sum(diffusion/scale)/(real(solver%Nx,dp)*real(solver%Ny,dp)))
        if (.not.ieee_is_finite(mean) .or. mean<=0.0_dp) return
        diagnostics%reference_diffusion=mean
        do group=1,2
            coefficient=rho(group)*mean
            if (.not.ieee_is_finite(coefficient) .or. coefficient<=0.0_dp) return
            do axis=1,2
                n=solver%Nx; spacing=solver%dx
                if (axis==2) then
                    n=solver%Ny; spacing=solver%dy
                end if
                parameters%off(axis,group)=-coefficient/spacing**2
                parameters%diagonal(axis,group)=0.5_dp-2.0_dp*parameters%off(axis,group)
                axis_bounds(1,axis)=0.5_dp+4.0_dp*coefficient/spacing**2*sin(PI/(2.0_dp*real(n+1,dp)))**2
                axis_bounds(2,axis)=0.5_dp+4.0_dp*coefficient/spacing**2*sin(PI*real(n,dp)/(2.0_dp*real(n+1,dp)))**2
            end do
            if (.not.all(ieee_is_finite(axis_bounds)) .or. .not.all(ieee_is_finite(parameters%diagonal(:,group)))) return
            call stage_adi_build_shift_plan(axis_bounds,delta_target,max_cycles,parameters%plan(group),status)
            if (status/=SPATIAL_SUCCESS) return
            ! Check every distinct factor before any solve candidate can be
            ! accepted. Constant schedules retain their factors; multi-shift
            ! schedules refactor in these same buffers when applied.
            do index=1,parameters%plan(group)%shifts
                shift=stage_adi_shift_at(parameters%plan(group),index)
                call factor_adi_shift(solver%Nx,solver%Ny,parameters%diagonal(:,group),parameters%off(:,group), &
                                      shift,ws%pinv(:,:,group),ws%cp(:,:,group),status)
                if (status/=SPATIAL_SUCCESS) return
            end do
            status=SPATIAL_NONFINITE
        end do
        diagnostics%achieved_inverse_bound=max(parameters%plan(1)%bound,parameters%plan(2)%bound)
        diagnostics%scalar_cycles=parameters%plan(1)%cycles; diagnostics%pair_cycles=parameters%plan(2)%cycles
        diagnostics%scalar_shifts=parameters%plan(1)%shifts; diagnostics%pair_shifts=parameters%plan(2)%shifts
        status=SPATIAL_SUCCESS
    end subroutine

    subroutine apply_preconditioner(input,output,parameters,pinv,cp,line,u,half,diagnostics,status)
        real(dp), intent(in) :: input(:,:,:)
        real(dp), intent(inout) :: pinv(:,:,:),cp(:,:,:)
        real(dp), intent(out) :: output(:,:,:)
        type(ADIParameters), intent(in) :: parameters
        real(dp), intent(inout) :: line(:),u(:,:),half(:,:)
        type(StageADIDiagnostics), intent(inout) :: diagnostics
        integer, intent(out) :: status
        integer :: k,group,cycle,i,j,nx,ny
        real(dp) :: offx,offy,dx,dy,shift
        nx=size(input,2); ny=size(input,3)
        status=SPATIAL_NONFINITE
        if (.not.all(ieee_is_finite(input))) return
        diagnostics%preconditioner_applications=diagnostics%preconditioner_applications+1_int64
        do k=1,3
            ! Q_k*0 is exactly zero. This is the same fixed linear ADI map,
            ! not a residual-dependent depth or an approximate zero test.
            ! In particular, do not sweep the two inactive scalar-ESTRAD
            ! planes. Count the block application, but only executed cycles.
            if (maxval(abs(input(k,:,:)))<=0.0_dp) then
                output(k,:,:)=0.0_dp
                cycle
            end if
            group=min(k,2)
            offx=parameters%off(1,group); offy=parameters%off(2,group)
            u=0.0_dp
            do cycle=1,parameters%plan(group)%cycles
                shift=stage_adi_shift_at(parameters%plan(group),cycle)
                if (parameters%plan(group)%shifts>1) then
                    call factor_adi_shift(nx,ny,parameters%diagonal(:,group),parameters%off(:,group), &
                                          shift,pinv(:,:,group),cp(:,:,group),status)
                    if (status/=SPATIAL_SUCCESS) return
                end if
                status=SPATIAL_NONFINITE
                dx=parameters%diagonal(1,group)-shift
                dy=parameters%diagonal(2,group)-shift
                do j=1,ny
                    line(:nx)=input(k,:,j)-dy*u(:,j)
                    if (j==1 .and. ny>1) then
                        line(:nx)=line(:nx)-offy*u(:,2)
                    else if (j==ny .and. ny>1) then
                        line(:nx)=line(:nx)-offy*u(:,ny-1)
                    else if (j>1 .and. j<ny) then
                        line(:nx)=line(:nx)-offy*(u(:,j-1)+u(:,j+1))
                    end if
                    call factored_line(nx,offx,pinv(:,1,group),cp(:,1,group),line)
                    half(:,j)=line(:nx)
                end do
                do i=1,nx
                    line(:ny)=input(k,i,:)-dx*half(i,:)
                    if (i==1 .and. nx>1) then
                        line(:ny)=line(:ny)-offx*half(2,:)
                    else if (i==nx .and. nx>1) then
                        line(:ny)=line(:ny)-offx*half(nx-1,:)
                    else if (i>1 .and. i<nx) then
                        line(:ny)=line(:ny)-offx*(half(i-1,:)+half(i+1,:))
                    end if
                    call factored_line(ny,offy,pinv(:,2,group),cp(:,2,group),line)
                    u(i,:)=line(:ny)
                end do
                diagnostics%adi_cycles=diagnostics%adi_cycles+1_int64
                diagnostics%line_solves=diagnostics%line_solves+int(nx,int64)+int(ny,int64)
                if (.not.all(ieee_is_finite(u)) .or. .not.all(ieee_is_finite(half))) return
            end do
            output(k,:,:)=u
        end do
        status=SPATIAL_SUCCESS
    end subroutine

    subroutine factored_line(n,off,pinv,cp,line)
        integer, intent(in) :: n
        real(dp), intent(in) :: off,pinv(:),cp(:)
        real(dp), intent(inout) :: line(:)
        integer :: i
        line(1)=line(1)*pinv(1)
        do i=2,n
            line(i)=(line(i)-off*line(i-1))*pinv(i)
        end do
        do i=n-1,1,-1
            line(i)=line(i)-cp(i)*line(i+1)
        end do
    end subroutine

    subroutine transform_field(matrix,input,output)
        real(dp), intent(in) :: matrix(3,3),input(:,:,:)
        real(dp), intent(out) :: output(:,:,:)
        integer :: i,j,k
        do j=1,size(input,3)
            do i=1,size(input,2)
                do k=1,3
                    output(k,i,j)=sum(matrix(k,:)*input(:,i,j))
                end do
            end do
        end do
    end subroutine

    subroutine apply_operator(solver,diffusion,z,input,output,field,image,diagnostics,status)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),z(3,3),input(:,:,:)
        real(dp), intent(out) :: output(:,:,:)
        real(dp), intent(inout) :: field(:,:),image(:,:)
        type(StageADIDiagnostics), intent(inout) :: diagnostics
        integer, intent(out) :: status
        integer :: k,a
        status=SPATIAL_NONFINITE
        if (.not.all(ieee_is_finite(input))) return
        output=input
        diagnostics%operator_applications=diagnostics%operator_applications+1_int64
        do k=1,3
            ! A zero input plane contributes no diffusion term to any row.
            ! The original-system certificate still evaluates every nonzero
            ! plane and retains its full componentwise max-norm test.
            if (maxval(abs(input(k,:,:)))<=0.0_dp) cycle
            field=input(k,:,:)
            call apply_diffusion_divergence(solver,diffusion,field,image)
            if (.not.all(ieee_is_finite(image))) return
            do a=1,3
                output(a,:,:)=output(a,:,:)-z(a,k)*image
            end do
        end do
        if (.not.all(ieee_is_finite(output))) return
        status=SPATIAL_SUCCESS
    end subroutine

    subroutine certify(solver,diffusion,z,inverse,parameters,ws,result,diagnostics,options,status)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),z(3,3),inverse(3,3)
        type(ADIParameters), intent(in) :: parameters
        type(StageADIWorkspace), intent(inout) :: ws
        type(SpatialSolveResult), intent(inout) :: result
        type(StageADIDiagnostics), intent(inout) :: diagnostics
        type(SpatialSolveOptions), intent(in) :: options
        integer, intent(out) :: status
        real(dp) :: bnorm,stop_absolute,norm_squared
        call apply_operator(solver,diffusion,z,ws%f(:,:,:,FX),ws%f(:,:,:,FTMP),ws%field,ws%image,diagnostics,status)
        if (status/=SPATIAL_SUCCESS) return
        ws%f(:,:,:,FW)=ws%f(:,:,:,FB)-ws%f(:,:,:,FTMP)
        bnorm=maxval(abs(ws%f(:,:,:,FB)))
        result%absolute_residual=maxval(abs(ws%f(:,:,:,FW)))
        result%relative_residual=safe_relative(result%absolute_residual,bnorm)
        stop_absolute=options%atol+options%rtol*bnorm
        if (.not.ieee_is_finite(stop_absolute) .or. .not.ieee_is_finite(result%absolute_residual) .or. &
            .not.ieee_is_finite(result%relative_residual)) then
            status=SPATIAL_NONFINITE
            return
        end if
        call transform_field(inverse,ws%f(:,:,:,FW),ws%f(:,:,:,FR))
        call apply_preconditioner(ws%f(:,:,:,FR),ws%f(:,:,:,FPW),parameters,ws%pinv,ws%cp,ws%line, &
                                  ws%adi_u,ws%adi_half,diagnostics,status)
        if (status/=SPATIAL_SUCCESS) return
        norm_squared=sum(ws%f(:,:,:,FR)*ws%f(:,:,:,FPW))
        if (.not.ieee_is_finite(norm_squared) .or. norm_squared<0.0_dp) then
            status=SPATIAL_NONFINITE
            return
        end if
        diagnostics%weighted_residual=sqrt(norm_squared)
        result%residual_certified=result%absolute_residual<=stop_absolute
        if (result%residual_certified) result%status=SPATIAL_SUCCESS
    end subroutine

    subroutine gmres_core(solver,diffusion,z,zbar,transform,inverse,rho,options,delta_target,max_cycles,ws,result,diagnostics)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: diffusion(:,:),z(3,3),zbar(3,3),transform(3,3),inverse(3,3),rho(2),delta_target
        type(SpatialSolveOptions), intent(in) :: options
        integer, intent(in) :: max_cycles
        type(StageADIWorkspace), intent(inout) :: ws
        type(SpatialSolveResult), intent(inout) :: result
        type(StageADIDiagnostics), intent(inout) :: diagnostics
        type(ADIParameters) :: parameters
        integer :: status,iteration,j,i,k,pass,length
        real(dp) :: beta,value,next_norm,norm_squared,rotation,temporary,pivot_scale
        logical :: breakdown
        call configure_adi(solver,diffusion,rho,delta_target,max_cycles,ws,parameters,diagnostics,status)
        if (status/=SPATIAL_SUCCESS) then
            result%status=status
            return
        end if
        result%status=SPATIAL_MAX_ITER
        ! A homogeneous system has the exact zero solution regardless of its
        ! warm start. Still configure the admissible fixed ADI map and freshly
        ! evaluate the original operator before certifying this candidate.
        if (maxval(abs(ws%f(:,:,:,FB)))<=0.0_dp) ws%f(:,:,:,FX)=0.0_dp
        call certify(solver,diffusion,z,inverse,parameters,ws,result,diagnostics,options,status)
        if (status/=SPATIAL_SUCCESS) then
            result%status=status
            return
        end if
        if (result%residual_certified) return
        iteration=0
        do while (iteration<options%max_iterations)
            beta=diagnostics%weighted_residual
            if (.not.ieee_is_finite(beta) .or. beta<=tiny(1.0_dp)) then
                result%status=SPATIAL_BREAKDOWN
                return
            end if
            call transform_field(inverse,ws%f(:,:,:,FX),ws%f(:,:,:,FBASE))
            ws%v(:,:,:,1)=ws%f(:,:,:,FR)/beta
            ws%h=0.0_dp; ws%g=0.0_dp; ws%cs=0.0_dp; ws%sn=0.0_dp
            ws%g(1)=beta
            length=min(ws%restart,options%max_iterations-iteration)
            diagnostics%restarts=diagnostics%restarts+1
            do j=1,length
                call apply_preconditioner(ws%v(:,:,:,j),ws%pv(:,:,:,j),parameters,ws%pinv,ws%cp,ws%line, &
                                          ws%adi_u,ws%adi_half,diagnostics,status)
                if (status/=SPATIAL_SUCCESS) exit
                call apply_operator(solver,diffusion,zbar,ws%pv(:,:,:,j),ws%f(:,:,:,FW), &
                                    ws%field,ws%image,diagnostics,status)
                if (status/=SPATIAL_SUCCESS) exit
                do pass=1,2
                    call apply_preconditioner(ws%f(:,:,:,FW),ws%f(:,:,:,FPW),parameters,ws%pinv,ws%cp,ws%line, &
                                              ws%adi_u,ws%adi_half,diagnostics,status)
                    if (status/=SPATIAL_SUCCESS) exit
                    do i=1,j
                        value=sum(ws%v(:,:,:,i)*ws%f(:,:,:,FPW))
                        ws%h(i,j)=ws%h(i,j)+value
                        ws%f(:,:,:,FW)=ws%f(:,:,:,FW)-value*ws%v(:,:,:,i)
                        ws%f(:,:,:,FPW)=ws%f(:,:,:,FPW)-value*ws%pv(:,:,:,i)
                    end do
                end do
                if (status/=SPATIAL_SUCCESS) exit
                call apply_preconditioner(ws%f(:,:,:,FW),ws%f(:,:,:,FPW),parameters,ws%pinv,ws%cp,ws%line, &
                                          ws%adi_u,ws%adi_half,diagnostics,status)
                if (status/=SPATIAL_SUCCESS) exit
                norm_squared=sum(ws%f(:,:,:,FW)*ws%f(:,:,:,FPW))
                if (.not.ieee_is_finite(norm_squared) .or. norm_squared<0.0_dp .or. &
                    .not.all(ieee_is_finite(ws%h(:,j)))) then
                    status=SPATIAL_NONFINITE
                    exit
                end if
                next_norm=sqrt(norm_squared)
                ws%h(j+1,j)=next_norm
                if (next_norm>tiny(1.0_dp)) ws%v(:,:,:,j+1)=ws%f(:,:,:,FW)/next_norm
                do i=1,j-1
                    temporary=ws%cs(i)*ws%h(i,j)+ws%sn(i)*ws%h(i+1,j)
                    ws%h(i+1,j)=-ws%sn(i)*ws%h(i,j)+ws%cs(i)*ws%h(i+1,j)
                    ws%h(i,j)=temporary
                end do
                rotation=safe_hypot(ws%h(j,j),ws%h(j+1,j))
                if (.not.ieee_is_finite(rotation) .or. rotation<=tiny(1.0_dp)) then
                    status=SPATIAL_BREAKDOWN
                    exit
                end if
                ws%cs(j)=ws%h(j,j)/rotation; ws%sn(j)=ws%h(j+1,j)/rotation
                ws%h(j,j)=rotation; ws%h(j+1,j)=0.0_dp
                ws%g(j+1)=-ws%sn(j)*ws%g(j); ws%g(j)=ws%cs(j)*ws%g(j)
                breakdown=.false.
                do i=j,1,-1
                    pivot_scale=max(tiny(1.0_dp),maxval(abs(ws%h(i,i:j))))
                    if (abs(ws%h(i,i))<=64.0_dp*epsilon(1.0_dp)*pivot_scale) then
                        breakdown=.true.
                        exit
                    end if
                    value=ws%g(i)
                    do k=i+1,j
                        value=value-ws%h(i,k)*ws%y(k)
                    end do
                    ws%y(i)=value/ws%h(i,i)
                end do
                if (breakdown .or. .not.all(ieee_is_finite(ws%y(:j)))) then
                    status=SPATIAL_BREAKDOWN
                    exit
                end if
                ws%f(:,:,:,FTRIAL)=ws%f(:,:,:,FBASE)
                do i=1,j
                    ws%f(:,:,:,FTRIAL)=ws%f(:,:,:,FTRIAL)+ws%y(i)*ws%pv(:,:,:,i)
                end do
                call transform_field(transform,ws%f(:,:,:,FTRIAL),ws%f(:,:,:,FX))
                iteration=iteration+1; result%iterations=iteration; diagnostics%iterations=iteration
                call certify(solver,diffusion,z,inverse,parameters,ws,result,diagnostics,options,status)
                if (status/=SPATIAL_SUCCESS) exit
                if (result%residual_certified) return
                if (next_norm<=epsilon(1.0_dp)*max(1.0_dp,rotation)) then
                    status=SPATIAL_BREAKDOWN
                    exit
                end if
            end do
            if (status/=SPATIAL_SUCCESS) then
                result%status=status
                return
            end if
            ! FR is always the freshly recomputed original residual transformed
            ! with RI. Restart from the last private candidate, never a recurrence.
        end do
        result%status=SPATIAL_MAX_ITER
    end subroutine
end module stage_adi_backend
