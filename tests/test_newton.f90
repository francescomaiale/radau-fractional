! At fractional order 1/2, manufacture a solution of the *discrete* cubic
! diffusion equation. The source includes the exact discrete eigenvalue.
module cubic_problem
    use precision_mod, only: dp, pi
    use nonlinear_reaction_2d, only: NonlinearReaction2D
    implicit none
    integer, parameter :: n = 7
    real(dp), parameter :: lambda = 8.0_dp*((n+1)*sin(pi/(2*(n+1))))**2
    type, extends(NonlinearReaction2D) :: cubic_sink
    contains
        procedure :: evaluate
        procedure :: diagonal_jacobian
    end type
contains
    pure real(dp) function amplitude(t)
        real(dp), intent(in) :: t
        amplitude = 1.0_dp + t*(6.0_dp+10.0_dp*t)
    end function
    function source(x,y,t) result(value)
        real(dp), intent(in) :: x,y,t
        real(dp) :: value, mode, u, derivative
        mode = sin(pi*x)*sin(pi*y)
        u = amplitude(t)*mode
        derivative = 2.0_dp*sqrt(t/pi)*(6.0_dp + 40.0_dp*t/3.0_dp)
        value = derivative*mode + lambda*u + 2.0_dp*u**3
    end function
    subroutine evaluate(self,u,x,y,t,value,status)
        class(cubic_sink), intent(inout) :: self
        real(dp), intent(in) :: u(:,:),x(:),y(:),t
        real(dp), intent(inout) :: value(:,:)
        integer, intent(inout) :: status
        value = -2.0_dp*u**3
        status = 0
    end subroutine
    subroutine diagonal_jacobian(self,u,x,y,t,diagonal,status)
        class(cubic_sink), intent(inout) :: self
        real(dp), intent(in) :: u(:,:),x(:),y(:),t
        real(dp), intent(inout) :: diagonal(:,:)
        integer, intent(inout) :: status
        diagonal = -6.0_dp*u**2
        status = 0
    end subroutine
end module

program test_newton
    use cubic_problem
    use diffusion_problem, only: alpha, kernel_target, final_time, adaptive_options
    use frac_pde_2d, only: FracPDESolver2D, solver_init, solver_set_ic, solver_finalize
    use general_operator, only: GeneralOperator2D, gen_op_init, gen_op_finalize
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats, RadauNonlinearOptions, &
        radau5_2d_integrate_general_nonlinear, RADAU_SUCCESS
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    type(FracPDESolver2D) :: solver
    type(GeneralOperator2D) :: laplacian
    type(cubic_sink) :: reaction
    type(Radau2DOptions) :: options
    type(RadauNonlinearOptions) :: nonlinear
    type(Radau2DStats) :: stats
    real(dp) :: initial(n,n), diffusion(n,n), err, exact_mean
    integer :: i, j, policy, info

    do policy = 0, 1
        call solver_init(solver, n, n, alpha, kernel_target, final_time)
        do j = 1, n
            do i = 1, n
                initial(i,j) = sin(pi*solver%x_grid(i))*sin(pi*solver%y_grid(j))
            end do
        end do
        call solver_set_ic(solver, initial)
        diffusion = 1.0_dp
        call gen_op_init(laplacian, n, n, solver%dx, solver%dy, a=diffusion, c=diffusion)
        ! Start at the full horizon to exercise rejected trials and retries.
        options = adaptive_options()
        options%h_init = final_time
        options%h_max = final_time
        options%rtol = 1.0e-8_dp
        options%use_energy_guard = .false.
        options%stage_residual_tol = 1.0e-10_dp
        options%linear_rtol = 1.0e-11_dp
        options%linear_atol = 0.0_dp
        nonlinear = RadauNonlinearOptions()
        nonlinear%newton_predictor = policy
        nonlinear%newton_linear_policy = policy
        nonlinear%newton_rtol = 1.0e-11_dp
        nonlinear%newton_atol = 1.0e-13_dp
        nonlinear%newton_max_iterations = 20
        nonlinear%forcing_min = 1.0e-8_dp
        nonlinear%forcing_max = 1.0e-2_dp
        call radau5_2d_integrate_general_nonlinear(solver, laplacian, reaction, source, options, nonlinear, stats, info, &
            observation_weights=initial/sum(initial**2))
        if (info /= RADAU_SUCCESS) then
            print *, 'status', info
            error stop 'integration'
        end if
        if (abs(solver%t_current-final_time) > spacing(final_time)) error stop 'time'
        if (stats%newton_iterations < 1 .or. stats%accepted_steps < 2) error stop 'Newton not exercised'
        if (stats%rejected_steps < 1) error stop 'retry path not exercised'
        if (.not. all(ieee_is_finite(solver%u_current_arr))) error stop 'nonfinite field'
        exact_mean = 1.0_dp+3.0_dp*final_time+10.0_dp*final_time**2/3.0_dp
        if (.not. stats%stage_integral_valid .or. stats%observed_steps /= stats%accepted_steps .or. &
            abs(stats%stage_duration-final_time) > 1.0e-15_dp .or. &
            abs(stats%stage_mean-exact_mean) > 1.0e-8_dp) error stop 'cubic observation'
        err = maxval(abs(solver%u_current_arr-amplitude(final_time)*initial))
        write(*,'(a,4i8,es22.12)') 'policy, accepted, rejected, Newton iterations, error ', &
            policy, stats%accepted_steps, stats%rejected_steps, stats%newton_iterations, err
        write(*,'(8z16.16)') solver%u_current_arr
        if (err > 1.0e-8_dp) error stop 'manufactured solution'
        call gen_op_finalize(laplacian)
        call solver_finalize(solver)
    end do
end program test_newton
