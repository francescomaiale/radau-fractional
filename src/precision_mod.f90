!======================================================================
! Precision Module - defines common precision for all modules
!======================================================================
module precision_mod
    implicit none
    integer, parameter :: dp = selected_real_kind(15, 300)
    real(dp), parameter :: PI = 3.14159265358979323846d0
end module precision_mod
