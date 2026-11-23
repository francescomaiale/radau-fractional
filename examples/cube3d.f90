program cube_diffusion
    use precision_mod, only: dp, pi
    use frac_pde_2d, only: FracPDESolver2D, solver_init, solver_set_ic, solver_finalize
    use grid3d_backend, only: grid3d_init, grid3d_finalize, GRID3D_SUCCESS
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats, radau5_2d_integrate_variable
    use diffusion_problem, only: alpha, kernel_target, final_time, adaptive_options, zero_source, check_solution
    implicit none
    integer, parameter :: n = 5
    real(dp), parameter :: h = 1.0_dp / (n+1)
    type(FracPDESolver2D) :: solver
    type(Radau2DOptions) :: options
    type(Radau2DStats) :: stats
    real(dp) :: initial(n,n*n), diffusion(n,n*n), lambda
    integer :: i, j, k, info

    call grid3d_init(n, h, info)
    if (info /= GRID3D_SUCCESS) error stop 'cannot initialize cubic grid'
    ! Arrays use (i, j+n*(k-1)); both integrator spacings must equal h.
    call solver_init(solver, n, n*n, alpha, kernel_target, final_time, Lx_in=1.0_dp, Ly_in=(n*n+1)*h)
    do k = 1, n
        do j = 1, n
            do i = 1, n
                initial(i,j+n*(k-1)) = sin(pi*i*h) * sin(pi*j*h) * sin(pi*k*h)
            end do
        end do
    end do
    diffusion = 1.0_dp
    call solver_set_ic(solver, initial)
    options = adaptive_options()
    call radau5_2d_integrate_variable(solver, diffusion, zero_source, options, stats, info)
    lambda = 12.0_dp * (sin(pi / (2*(n+1))) / h)**2
    call check_solution(solver, initial, lambda, stats, info)
    call solver_finalize(solver)
    call grid3d_finalize()
end program
