!======================================================================
! Abstract contract for the integrated semilinear Radau branch.
!
! A concrete model supplies a smooth pointwise reaction G(t,u) and its
! diagonal derivative dG/du on the full spatial grid.  The callbacks receive
! the complete field so a model may retain user context in its extended type,
! but the Jacobian contract represented here is deliberately diagonal.  For
! EVALUATE, a positive status requests rejection and a smaller step, while a
! negative status is fatal.  DIAGONAL_JACOBIAN is evaluated at the unchanged
! accepted state, so every nonzero status from it is fatal.  VALUE/DIAGONAL and
! STATUS are INOUT so the driver can seed sentinels before the call and detect
! a callback that returns success without defining every required output.
!======================================================================
module nonlinear_reaction_2d
    use precision_mod, only: dp
    implicit none
    private

    integer, parameter, public :: NONLINEAR_CALLBACK_SUCCESS = 0
    integer, parameter, public :: NONLINEAR_CALLBACK_RETRYABLE = 1
    integer, parameter, public :: NONLINEAR_CALLBACK_FATAL = -1

    type, abstract, public :: NonlinearReaction2D
    contains
        procedure(nonlinear_value_interface), deferred :: evaluate
        procedure(nonlinear_jacobian_interface), deferred :: diagonal_jacobian
    end type NonlinearReaction2D

    abstract interface
        subroutine nonlinear_value_interface(self,u,x,y,t,value,status)
            import :: dp, NonlinearReaction2D
            class(NonlinearReaction2D), intent(inout) :: self
            real(dp), intent(in) :: u(:,:), x(:), y(:), t
            real(dp), intent(inout) :: value(:,:)
            integer, intent(inout) :: status
        end subroutine nonlinear_value_interface

        subroutine nonlinear_jacobian_interface(self,u,x,y,t,diagonal,status)
            import :: dp, NonlinearReaction2D
            class(NonlinearReaction2D), intent(inout) :: self
            real(dp), intent(in) :: u(:,:), x(:), y(:), t
            real(dp), intent(inout) :: diagonal(:,:)
            integer, intent(inout) :: status
        end subroutine nonlinear_jacobian_interface
    end interface

end module nonlinear_reaction_2d
