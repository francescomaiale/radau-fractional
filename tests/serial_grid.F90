! Each command-line argument selects one case. Compare the complete result
! stream of a sequence with the concatenated results of fresh processes.
program serial_grid
    use precision_mod, only: dp, pi
    use frac_pde_2d, only: FracPDESolver2D, solver_init, solver_set_ic, solver_finalize
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats
    use diffusion_problem, only: alpha, kernel_target, final_time, adaptive_options, zero_source, check_solution
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef TEST_PERIODIC
    use boundary_mode, only: set_periodic_boundary
    use general_operator, only: GeneralOperator2D, gen_op_init
    use radau_iia5_2d, only: radau5_2d_integrate_general
#elif defined(TEST_CUBE3D)
    use grid3d_backend, only: grid3d_init, grid3d_finalize, GRID3D_SUCCESS
    use radau_iia5_2d, only: radau5_2d_integrate_variable
#else
    use radau_iia5_2d, only: RadauValidatedBound, radau5_2d_integrate_variable
#endif
    implicit none
#ifdef TEST_PERIODIC
    integer, parameter :: sizes(5) = [10, 10, 12, 8, 8]
#elif defined(TEST_CUBE3D)
    integer, parameter :: sizes(5) = [5, 5, 7, 4, 4]
#else
    integer, parameter :: sizes(5) = [9, 9, 13, 7, 7]
#endif
    integer, parameter :: lengths(5) = [1, 2, 1, 1, 2]
    integer :: arg, id
    character(8) :: item

    if (command_argument_count() == 0) error stop 'expected grid cases'
    do arg = 1, command_argument_count()
        call get_command_argument(arg, item)
        read(item, *) id
        if (id < 1 .or. id > size(sizes)) error stop 'unknown grid case'
        call integrate(sizes(id), real(lengths(id),dp))
    end do
contains
    subroutine integrate(n, length)
        integer, intent(in) :: n
        real(dp), intent(in) :: length
        type(FracPDESolver2D) :: solver
        type(Radau2DOptions) :: options
        type(Radau2DStats) :: stats
        integer :: i, j, info
        real(dp) :: lambda, exact_integral
        real(dp), allocatable :: initial(:,:), diffusion(:,:)
#ifdef TEST_PERIODIC
        type(GeneralOperator2D) :: laplacian
#elif defined(TEST_CUBE3D)
        integer :: k
        real(dp) :: h
#else
        type(RadauValidatedBound) :: bound
#endif

#ifdef TEST_CUBE3D
        h = length / (n+1)
        call grid3d_init(n, h, info)
        if (info /= GRID3D_SUCCESS) error stop 'cubic grid'
        call solver_init(solver, n, n*n, alpha, kernel_target, final_time, Lx_in=length, Ly_in=(n*n+1)*h)
        allocate(initial(n,n*n))
        do k = 1, n
            do j = 1, n
                do i = 1, n
                    initial(i,j+n*(k-1)) = sin(pi*i*h/length)*sin(pi*j*h/length)*sin(pi*k*h/length)
                end do
            end do
        end do
        lambda = 12.0_dp * (sin(pi/(2*(n+1)))/h)**2
#else
#ifdef TEST_PERIODIC
        call set_periodic_boundary(.true.)
#endif
        call solver_init(solver, n, n, alpha, kernel_target, final_time, Lx_in=length, Ly_in=length)
        allocate(initial(n,n))
        do j = 1, n
            do i = 1, n
#ifdef TEST_PERIODIC
                initial(i,j) = cos(2*pi*solver%x_grid(i)/length) * cos(2*pi*solver%y_grid(j)/length)
#else
                initial(i,j) = sin(pi*solver%x_grid(i)/length) * sin(pi*solver%y_grid(j)/length)
#endif
            end do
        end do
#ifdef TEST_PERIODIC
        lambda = 8.0_dp * (sin(pi/n)/solver%dx)**2
#else
        lambda = 8.0_dp * (sin(pi/(2*(n+1)))/solver%dx)**2
#endif
#endif
        allocate(diffusion, mold=initial)
        diffusion = 1.0_dp
        call solver_set_ic(solver, initial)
        options = adaptive_options()
#ifdef TEST_PERIODIC
        call gen_op_init(laplacian, n, n, solver%dx, solver%dy, a=diffusion, c=diffusion)
        call radau5_2d_integrate_general(solver, laplacian, zero_source, options, stats, info, &
            observation_weights=initial/sum(initial**2))
#elif defined(TEST_CUBE3D)
        call radau5_2d_integrate_variable(solver, diffusion, zero_source, options, stats, info, &
            observation_weights=initial/sum(initial**2))
#else
        options%use_bound_acceptance = .true.
        options%bound_rank3 = .true.
        options%bound_tau_l = 3
        options%validated_trajectory_bound = .true.
        call radau5_2d_integrate_variable(solver, diffusion, zero_source, options, stats, info, validated=bound, &
            observation_weights=initial/sum(initial**2))
        if (info /= 0 .or. bound%steps /= stats%accepted_steps) error stop 'incomplete bound'
        if (.not. ieee_is_finite(bound%bound) .or. bound%bound < 0.0_dp) error stop 'invalid bound'
        write(*,'(i0,1x,z16.16)') bound%steps, bound%bound
#endif
        call check_solution(solver, initial, lambda, stats, info)
        exact_integral = (erfc_scaled(lambda*sqrt(final_time))-1.0_dp+ &
            2*lambda*sqrt(final_time/pi))/lambda**2
        if (.not. stats%stage_integral_valid .or. stats%observed_steps /= stats%accepted_steps .or. &
            abs(stats%stage_duration-final_time) > 1.0e-15_dp .or. &
            abs(stats%stage_integral-exact_integral) > 2.0e-9_dp) error stop 'stage integral'
        write(*,'(z16.16)') stats%stage_integral
        write(*,'(8z16.16)') solver%u_current_arr
        call solver_finalize(solver)
#ifdef TEST_PERIODIC
        call set_periodic_boundary(.false.)
#elif defined(TEST_CUBE3D)
        call grid3d_finalize()
#endif
    end subroutine integrate
end program serial_grid
