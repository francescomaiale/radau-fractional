program periodic_diffusion
    use precision_mod, only: dp, pi
    use boundary_mode, only: set_periodic_boundary
    use frac_pde_2d, only: FracPDESolver2D, solver_init, solver_set_ic, solver_finalize
    use general_operator, only: GeneralOperator2D, gen_op_init
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats, radau5_2d_integrate_general
    use diffusion_problem, only: alpha, kernel_target, final_time, adaptive_options, zero_source, check_solution
    implicit none
    integer, parameter :: n = 10
    type(FracPDESolver2D) :: solver
    type(GeneralOperator2D) :: laplacian
    type(Radau2DOptions) :: options
    type(Radau2DStats) :: stats
    real(dp) :: initial(n,n), diffusion(n,n), lambda
    integer :: i, j, info

    call set_periodic_boundary(.true.)
    call solver_init(solver, n, n, alpha, kernel_target, final_time)
    do j = 1, n
        do i = 1, n
            initial(i,j) = cos(2*pi * solver%x_grid(i)) * cos(2*pi * solver%y_grid(j))
        end do
    end do
    diffusion = 1.0_dp
    call solver_set_ic(solver, initial)
    call gen_op_init(laplacian, n, n, solver%dx, solver%dy, a=diffusion, c=diffusion)
    options = adaptive_options()
    call radau5_2d_integrate_general(solver, laplacian, zero_source, options, stats, info)
    lambda = 8.0_dp * (sin(pi / n) / solver%dx)**2
    call check_solution(solver, initial, lambda, stats, info)
    call solver_finalize(solver)
    call set_periodic_boundary(.false.)
end program
