! Compare plain and observed calls on one accepted grid, then check a
! continuation separately. Force a rejected trial and a truncated history.
program test_observation
    use precision_mod, only: dp, pi
    use diffusion_problem, only: alpha, kernel_target, final_time, adaptive_options, zero_source
    use frac_pde_2d, only: FracPDESolver2D, solver_init, solver_set_ic, solver_finalize
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats, Radau2DWorkspace, &
        radau5_2d_integrate, radau5_2d_integrate_variable, RADAU_SUCCESS, RADAU_BAD_INPUT, RADAU_MAX_STEPS
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    integer, parameter :: n = 5
    type(FracPDESolver2D) :: solver
    type(Radau2DOptions) :: options
    type(Radau2DStats) :: stats, plain
    type(Radau2DWorkspace) :: work
    integer :: i, j, info, route, nh
    real(dp) :: w(2*n,n), initial(n,n), diffusion(n,n), lambda, reference, first, elapsed, sign
    real(dp) :: ht(1), hh(1), he(1), field(n,n)
    real(dp), allocatable :: memory(:,:,:)

    call solver_init(solver,n,n,alpha,kernel_target,final_time)
    do j = 1,n
        do i = 1,n
            initial(i,j) = sin(pi*solver%x_grid(i))*sin(pi*solver%y_grid(j))
        end do
    end do
    diffusion = 1.0_dp
    lambda = 8.0_dp*(sin(pi/(2*(n+1)))/solver%dx)**2
    reference = (erfc_scaled(lambda*sqrt(final_time))-1.0_dp+ &
                 2*lambda*sqrt(final_time/pi))/lambda**2
    w = ieee_value(0.0_dp,ieee_quiet_nan)
    w(1::2,:) = initial/sum(initial**2)
    call solver_set_ic(solver,initial)
    options = adaptive_options()
    call radau5_2d_integrate(solver,zero_source,options,stats,info,observation_weights=w(1:n-1,:))
    if (info /= RADAU_BAD_INPUT .or. stats%stage_integral_valid) error stop 'shape'
    call radau5_2d_integrate(solver,zero_source,options,stats,info,observation_weights=w(2::2,:))
    if (info /= RADAU_BAD_INPUT .or. stats%stage_integral_valid) error stop 'nonfinite weight'
    if (solver%t_current /= 0 .or. any(solver%u_current_arr /= initial)) error stop 'invalid input state'
    do route = 0,2
        call solver_set_ic(solver,initial)
        options = adaptive_options()
        options%use_stage_accuracy_control = route == 2
        options%h_init = options%h_max
        options%max_steps = 1
        call run(stats,w(1::2,:))
        if (info /= RADAU_MAX_STEPS .or. stats%rejected_steps /= 1 .or. stats%observed_steps /= 0 .or. &
            stats%stage_integral_valid .or. solver%t_current /= 0) error stop 'rejected prefix'
        options%max_steps = 10000
        options%h_init = 1.0e-9_dp
        call run(plain)
        if (info /= RADAU_SUCCESS .or. plain%stage_integral_valid .or. plain%observed_steps /= 0) &
            error stop 'plain call'
        field = solver%u_current_arr
        memory = solver%z_arr
        call solver_set_ic(solver,initial)
        call run(stats,w(1::2,:))
        if (info /= RADAU_SUCCESS .or. nh /= 1 .or. stats%accepted_steps <= nh) error stop 'history'
        if (stats%accepted_steps /= plain%accepted_steps .or. stats%rejected_steps /= plain%rejected_steps) &
            error stop 'step counts changed'
        if (any(field /= solver%u_current_arr) .or. any(memory /= solver%z_arr)) error stop 'state changed'
        call check_observation(final_time)
        if (abs(stats%stage_integral-reference) > 2.0e-9_dp) error stop 'eigenmode integral'
        write(*,'(a,i0,2i6,es15.5)') 'route, steps, rejections, error ',route,stats%accepted_steps, &
            stats%rejected_steps,abs(stats%stage_integral-reference)
        call run(stats,w(1::2,:))
        if (info /= RADAU_SUCCESS .or. stats%stage_integral_valid .or. stats%observed_steps /= 0) &
            error stop 'empty call'
        call solver_set_ic(solver,initial)
        options%max_steps = plain%attempted_steps/2
        call run(stats,w(1::2,:))
        elapsed = solver%t_current
        if (info /= RADAU_MAX_STEPS .or. elapsed <= 0.0_dp .or. elapsed >= final_time) error stop 'prefix'
        call check_observation(elapsed)
        first = stats%stage_integral
        options%max_steps = 10000
        sign = -1.0_dp
        call run(stats,sign*w(1::2,:))
        if (info /= RADAU_SUCCESS) error stop 'continuation'
        call check_observation(final_time-elapsed)
        if (abs(first-stats%stage_integral-reference) > 2.0e-9_dp) error stop 'sum of calls'
        call solver_set_ic(solver,initial)
        call run(stats,0.0_dp*initial)
        if (info /= RADAU_SUCCESS .or. stats%stage_integral /= 0) error stop 'zero weights'
        call check_observation(final_time)
    end do
    call solver_finalize(solver)
    call solver_init(solver,n,n,1.5_dp,kernel_target,final_time)
    call solver_set_ic(solver,initial,initial)
    options = adaptive_options()
    call radau5_2d_integrate(solver,zero_source,options,stats,info,observation_weights=initial)
    if (info /= RADAU_BAD_INPUT .or. stats%stage_integral_valid) error stop 'unsupported order'
    call solver_finalize(solver)
contains
    subroutine run(result,weights)
        type(Radau2DStats), intent(out) :: result
        real(dp), optional, intent(in) :: weights(:,:)
        if (route == 0) then
            call radau5_2d_integrate(solver,zero_source,options,result,info,ht,hh,he,nh, &
                workspace=work,observation_weights=weights)
        else
            call radau5_2d_integrate_variable(solver,diffusion,zero_source,options,result,info,ht,hh,he,nh, &
                workspace=work,observation_weights=weights)
        end if
    end subroutine
    subroutine check_observation(duration)
        real(dp), intent(in) :: duration
        if (.not. stats%stage_integral_valid .or. stats%observed_steps /= stats%accepted_steps .or. &
            stats%observed_steps < 1 .or. .not. ieee_is_finite(stats%stage_mean) .or. &
            abs(stats%stage_duration-duration) > 1.0e-15_dp .or. &
            abs(stats%stage_mean*duration-stats%stage_integral) > 1.0e-15_dp) error stop 'readout'
    end subroutine
end program test_observation
