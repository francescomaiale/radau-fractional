!======================================================================
! Boundary mode for the v6 benchmark campaign (new file, 10 Oct 2026).
!
! Default: homogeneous Dirichlet. Every archived behaviour is unchanged
! while PERIODIC_BOUNDARY() is false.
!
! Periodic mode: a unit-cell grid x_i = (i-1)*dx with dx = L/N, wraparound
! stencils, and a reference inverse diagonalized by the real Hartley
! transform (FFTW_DHT), which diagonalizes every symmetric circulant
! second-difference operator in real arithmetic. The orthonormal 1D basis
! is cas(2*pi*(i-1)*(k-1)/N)/sqrt(N), with eigenvalues
! (4/dx^2)*sin^2(pi*(k-1)/N), k = 1..N; k = 1 is the constant mode (zero).
!
! Only the general-operator route with the transform preconditioner
! supports periodic mode; radau5_2d_integrate rejects every other route.
! Set the mode before SOLVER_INIT and do not change it during a run.
!======================================================================
module boundary_mode
    implicit none
    private
    logical, save :: periodic_flag = .false.
    public :: set_periodic_boundary, periodic_boundary
contains
    subroutine set_periodic_boundary(flag)
        logical, intent(in) :: flag
        periodic_flag = flag
    end subroutine set_periodic_boundary

    pure logical function periodic_boundary()
        periodic_boundary = periodic_flag
    end function periodic_boundary
end module boundary_mode
