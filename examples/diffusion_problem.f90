module diffusion_problem
    use precision_mod, only: dp
    use frac_pde_2d, only: FracPDESolver2D
    use radau_iia5_2d, only: Radau2DOptions, Radau2DStats, RADAU_SUCCESS
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(dp), parameter :: alpha = 0.5_dp, kernel_target = 1.0e-9_dp, final_time = 0.01_dp

contains

    function zero_source(x, y, t) result(value)
        real(dp), intent(in) :: x, y, t
        real(dp) :: value
        value = 0.0_dp
    end function

    function adaptive_options() result(options)
        type(Radau2DOptions) :: options
        options%rtol = 1.0e-6_dp
        options%atol_u = 1.0e-9_dp
        options%atol_m = 1.0e-9_dp
        options%h_init = 1.0e-10_dp
        options%h_min = 1.0e-16_dp
        options%h_max = final_time / 5
    end function

    subroutine check_solution(solver, initial, lambda, stats, info)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: initial(:,:), lambda
        type(Radau2DStats), intent(in) :: stats
        integer, intent(in) :: info
        real(dp) :: amplitude, max_error
        if (info /= RADAU_SUCCESS) then
            write(*,'(a,i0)') 'Radau status: ', info
            error stop 'integration failed'
        end if
        if (abs(solver%t_current - final_time) > spacing(final_time)) error stop 'final time missed'

        ! For order 1/2, the discrete Laplacian eigenmode decays by E_(1/2)(-lambda*sqrt(t)).
        amplitude = erfc_scaled(lambda * sqrt(final_time))
        max_error = maxval(abs(solver%u_current_arr - amplitude * initial))
        write(*,'(a,i0)') 'Accepted steps: ', stats%accepted_steps
        write(*,'(a,es12.4)') 'Maximum error against the semidiscrete eigenmode: ', max_error
        if (.not. all(ieee_is_finite(solver%u_current_arr)) .or. max_error > 1.0e-7_dp) &
            error stop 'eigenmode reference check failed'
    end subroutine
end module
