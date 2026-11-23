!======================================================================
! Tridiagonal Solver Module
!======================================================================
module tridiag_solver
    use precision_mod
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    
contains

    !------------------------------------------------------------------
    ! Solve tridiagonal system using Thomas algorithm
    !------------------------------------------------------------------
    subroutine solve_tridiag(n, a, b, c, d, x, info)
        integer, intent(in) :: n
        real(dp), intent(in) :: a(n), b(n), c(n), d(n)
        real(dp), intent(out) :: x(n)
        integer, intent(out), optional :: info

        real(dp) :: cp(n), dp_arr(n), m, local_scale, pivot_tol
        real(dp), parameter :: PIVOT_FACTOR = 64.0_dp
        integer :: i

        if (present(info)) info = 0
        x = 0.0_dp

        if (n < 1) then
            if (present(info)) info = -1
            return
        end if
        if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b)) .or. &
            .not. all(ieee_is_finite(c)) .or. .not. all(ieee_is_finite(d))) then
            if (present(info)) info = -2
            if (.not. present(info)) write(*,'(A)') &
                'ERROR: solve_tridiag: non-finite matrix or right-hand side'
            return
        end if

        local_scale = max(tiny(1.0_dp), abs(b(1)), abs(c(1)))
        pivot_tol = PIVOT_FACTOR * epsilon(1.0_dp) * local_scale
        if (abs(b(1)) <= pivot_tol) then
            if (present(info)) info = 1
            if (.not. present(info)) write(*,'(A)') &
                'ERROR: solve_tridiag: singular or near-singular pivot at i=1'
            x = 0.0d0
            return
        end if
        cp(1) = c(1) / b(1)
        dp_arr(1) = d(1) / b(1)

        do i = 2, n
            m = b(i) - a(i) * cp(i-1)
            local_scale = max(tiny(1.0_dp), abs(b(i)), abs(a(i) * cp(i-1)), abs(c(i)))
            pivot_tol = PIVOT_FACTOR * epsilon(1.0_dp) * local_scale
            if (.not. ieee_is_finite(m) .or. abs(m) <= pivot_tol) then
                if (present(info)) info = i
                if (.not. present(info)) write(*,'(A,I6)') &
                    'ERROR: solve_tridiag: singular or near-singular pivot at i=', i
                x = 0.0d0
                return
            end if
            cp(i) = c(i) / m
            dp_arr(i) = (d(i) - a(i) * dp_arr(i-1)) / m
        end do

        x(n) = dp_arr(n)
        do i = n-1, 1, -1
            x(i) = dp_arr(i) - cp(i) * x(i+1)
        end do

        if (.not. all(ieee_is_finite(x))) then
            x = 0.0_dp
            if (present(info)) info = -3
            if (.not. present(info)) write(*,'(A)') &
                'ERROR: solve_tridiag: non-finite solution'
        end if

    end subroutine solve_tridiag
    
    !------------------------------------------------------------------
    ! Solve (I - coeff * T) x = rhs where T is tridiagonal Laplacian
    !------------------------------------------------------------------
    subroutine solve_implicit_1d(n, dx, coeff, rhs, x, info)
        integer, intent(in) :: n
        real(dp), intent(in) :: dx, coeff
        real(dp), intent(in) :: rhs(n)
        real(dp), intent(out) :: x(n)
        integer, intent(out), optional :: info
        
        real(dp) :: a(n), b(n), c_arr(n)
        real(dp) :: ax, diag, off_diag
        
        ax = 1.0d0 / (dx * dx)
        diag = 1.0d0 + 2.0d0 * coeff * ax
        off_diag = -coeff * ax
        
        a(:) = off_diag
        b(:) = diag
        c_arr(:) = off_diag
        
        call solve_tridiag(n, a, b, c_arr, rhs, x, info)
        
    end subroutine solve_implicit_1d

    !------------------------------------------------------------------
    ! Solve (shift*I - coeff * T) x = rhs
    ! Generalised version with arbitrary diagonal shift
    !------------------------------------------------------------------
    subroutine solve_implicit_1d_shifted(n, dx, coeff, shift, rhs, x, info)
        integer, intent(in) :: n
        real(dp), intent(in) :: dx, coeff, shift
        real(dp), intent(in) :: rhs(n)
        real(dp), intent(out) :: x(n)
        integer, intent(out), optional :: info

        real(dp) :: a(n), b(n), c_arr(n)
        real(dp) :: ax, diag, off_diag

        ax = 1.0d0 / (dx * dx)
        diag = shift + 2.0d0 * coeff * ax
        off_diag = -coeff * ax

        a(:) = off_diag
        b(:) = diag
        c_arr(:) = off_diag

        call solve_tridiag(n, a, b, c_arr, rhs, x, info)

    end subroutine solve_implicit_1d_shifted

end module tridiag_solver
