program dirichlet_diffusion
    use precision_mod, only: dp, pi
    use frac_pde_2d, only: FracPDESolver2D, solver_init, solver_set_ic, solver_finalize
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats, RadauValidatedBound, radau5_2d_integrate_variable
    use diffusion_problem, only: alpha, kernel_target, final_time, adaptive_options, zero_source, check_solution
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, parameter :: n = 9
    type(FracPDESolver2D) :: solver
    type(Radau2DOptions) :: options
    type(Radau2DStats) :: stats
    type(RadauValidatedBound) :: bound
    real(dp) :: initial(n,n), diffusion(n,n), lambda
    integer :: i, j, info

    call solver_init(solver, n, n, alpha, kernel_target, final_time)
    do j = 1, n
        do i = 1, n
            initial(i,j) = sin(pi * solver%x_grid(i)) * sin(pi * solver%y_grid(j))
        end do
    end do
    diffusion = 1.0_dp
    call solver_set_ic(solver, initial)
    options = adaptive_options()
    options%use_bound_acceptance = .true.
    options%bound_rank3 = .true.
    options%bound_tau_l = 3
    options%validated_trajectory_bound = .true.
    call radau5_2d_integrate_variable(solver, diffusion, zero_source, options, stats, info, validated=bound, &
        observation_weights=initial/sum(initial**2))
    if (.not. stats%stage_integral_valid) error stop 'no observation'
    write(*,'(a,es16.8)') 'Integral of the modal amplitude: ', stats%stage_integral

    lambda = 8.0_dp * (sin(pi / (2*(n+1))) / solver%dx)**2
    call check_solution(solver, initial, lambda, stats, info)
    if (bound%steps /= stats%accepted_steps) error stop 'incomplete algebraic bound'
    if (.not. ieee_is_finite(bound%bound) .or. bound%bound < 0.0_dp) error stop 'invalid algebraic bound'
    write(*,'(a,es12.4)') 'Algebraic bound on this time grid: ', bound%bound
    call solver_finalize(solver)
end program
