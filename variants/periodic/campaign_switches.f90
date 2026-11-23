!======================================================================
! Campaign-only switches (new file, 10 Oct 2026). All default to the
! archived behaviour.
!
! ALLOW_NONDISSIPATIVE_REACTION: the semilinear route normally rejects a
! frozen reaction Jacobian with a positive entry (status
! RADAU_NONLINEAR_INADMISSIBLE), because the analysed operator class requires
! a nonpositive reaction. Allen-Cahn (G' = 1 - 3 phi^2) lies outside that
! class. When this switch is on, that single check is skipped; every result
! obtained with it is outside the analysed class and must be reported so.
!======================================================================
module campaign_switches
    implicit none
    private
    logical, save :: nondissipative_flag = .false.
    public :: set_allow_nondissipative_reaction, allow_nondissipative_reaction
contains
    subroutine set_allow_nondissipative_reaction(flag)
        logical, intent(in) :: flag
        nondissipative_flag = flag
    end subroutine set_allow_nondissipative_reaction

    pure logical function allow_nondissipative_reaction()
        allow_nondissipative_reaction = nondissipative_flag
    end function allow_nondissipative_reaction
end module campaign_switches
