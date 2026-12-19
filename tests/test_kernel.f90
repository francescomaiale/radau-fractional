! In one process: compressed -> uncompressed -> compressed.
program test_kernel
    use precision_mod, only: dp
    use kernel_approx, only: compute_kernel_params, kernel_modes_uncompressed, kernel_compression_maxrel
    implicit none
    integer :: low, high, count, pass
    real(dp), parameter :: orders(3) = [0.7_dp, 0.3_dp, 0.7_dp]
    real(dp), parameter :: targets(3) = [1.0e-9_dp, 0.1_dp, 1.0e-9_dp]
    real(dp) :: delta, spacing
    real(dp), allocatable :: weights(:), rates(:)

    do pass = 1, 3
        call compute_kernel_params(orders(pass), targets(pass), 1.0_dp, delta, spacing, &
                                   low, high, count, weights, rates)
        if (.not. all(weights > 0) .or. .not. all(rates > 0)) error stop 'invalid kernel'
        if (pass == 2) then
            if (count /= high-low) error stop 'expected an uncompressed kernel'
            if (kernel_modes_uncompressed /= 0 .or. kernel_compression_maxrel /= 0.0_dp) &
                error stop 'stale compression diagnostics'
        else
            if (count >= high-low .or. kernel_modes_uncompressed /= high-low) error stop 'raw mode count'
            if (.not. (kernel_compression_maxrel >= 0.0_dp .and. kernel_compression_maxrel <= 1.0e-12_dp)) &
                error stop 'invalid compression diagnostic'
        end if
    end do
end program test_kernel
