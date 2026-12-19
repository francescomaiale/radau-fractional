!======================================================================
! Fully coupled adaptive three-stage, fifth-order Radau IIA integrator
! for the compressed 2D fractional diffusion equations.
!
! Supported reference problems:
!   * homogeneous-Dirichlet five-point Laplacian on a rectangle;
!   * time-independent positive scalar diffusion in conservative flux form;
!   * time-independent uniformly elliptic, possibly nonsymmetric operators
!     with cross derivatives, advection, and nonpositive reaction;
!   * prescribed source f(x,y,t), independent of the solution;
!   * an optional smooth pointwise reaction G(t,u) with a supplied diagonal
!     Jacobian whose sum with the affine reaction remains nonpositive;
!   * 0 < alpha < 1 and 1 < alpha < 2 (derivative formulation).
!
! For the constant Laplacian, the spatial DST and diagonal-plus-rank-one
! memory structure reduce every linear Radau stage system to independent
! pivoted 3x3 solves.  For positive variable diffusion, the same three-stage
! reduction is solved in physical space by a residual-certified block Krylov
! method.  General nonsymmetric operators use the analogous DST-reference
! block BiCGStab backend.  Affine branches require one coupled stage solve,
! exact up to its stated algebraic tolerance.  The bounded semilinear branch
! instead uses damped simplified Newton with a derivative frozen at the
! accepted step-entry state and evaluates the full reaction at Radau stages.
! A Hairer-Wanner ESTRAD defect estimate, block error norm, predictive
! controller, rejection rollback, and stage-residual safeguards are used.
!======================================================================
module radau_iia5_2d
    use precision_mod
    use radau_run_witness, only: RadauAcceptedRunWitness2D, &
        RADAU_WITNESS_SUCCESS, RADAU_WITNESS_BAD_INPUT, &
        RADAU_WITNESS_ALLOCATION_FAILURE, RADAU_WITNESS_BYTE_CAP_EXCEEDED, &
        RADAU_WITNESS_SIZE_OVERFLOW, RADAU_WITNESS_BAD_STATE
    use frac_pde_2d, only: FracPDESolver2D, apply_diffusion_divergence, &
        diffusion_divergence_running_bound, diffusion_divergence_abs_apply, diffusion_divergence_abs_norm
    use general_operator, only: GeneralOperator2D, gen_op_apply, gen_op_apply_ordered, &
        gen_op_running_bound, gen_op_abs_apply, gen_op_abs_norm
    use dissipativity_check, only: DissipativityResult, check_general_dissipative, &
        dissipativity_status_name
    use nonlinear_reaction_2d, only: NonlinearReaction2D, &
        NONLINEAR_CALLBACK_SUCCESS, NONLINEAR_CALLBACK_FATAL
    use dst_backend, only: dst2_real_out_of_place, DST_SUCCESS
    use boundary_mode, only: periodic_boundary
    use campaign_switches, only: allow_nondissipative_reaction
    use spatial_backend, only: SpatialSolveOptions, SpatialSolveResult, &
        SpatialBlockWorkspace, SpatialVariableWorkspace, &
        solve_shifted_variable_diffusion, &
        solve_coupled_variable_diffusion, &
        solve_coupled_general_operator, &
        SPATIAL_VARIABLE_CG, SPATIAL_VARIABLE_BLOCK_BICGSTAB, SPATIAL_SUCCESS, &
        SPATIAL_GENERAL_BLOCK_BICGSTAB, &
        SPATIAL_ALLOCATION_FAILURE, SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT, &
        SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT
    use fast_stage, only: fast_coupled_variable, fast_coupled_general, fast_shifted_variable
    use stage_adi_backend, only: StageADIWorkspace, StageADIDiagnostics, &
        stage_adi_required_entries, solve_stage_adi_variable, &
        solve_scalar_adi_variable, STAGE_ADI_GMRES
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_next_after, ieee_positive_inf
    use, intrinsic :: iso_fortran_env, only: int64, error_unit
    implicit none
    private

    integer, parameter, public :: RADAU_SUCCESS = 0
    integer, parameter, public :: RADAU_MAX_STEPS = 1
    integer, parameter, public :: RADAU_STEP_UNDERFLOW = 2
    integer, parameter, public :: RADAU_STAGE_FAILURE = 3
    integer, parameter, public :: RADAU_BAD_INPUT = 4
    integer, parameter, public :: RADAU_ALLOCATION_FAILURE = 5
    integer, parameter, public :: RADAU_CALLBACK_FAILURE = 6
    integer, parameter, public :: RADAU_NONLINEAR_FAILURE = 7
    integer, parameter, public :: RADAU_NONLINEAR_INADMISSIBLE = 8
    integer, parameter, public :: RADAU_CERTIFICATE_FAILURE = 9
    integer, parameter, public :: RADAU_WITNESS_FAILURE = 10
    ! v25: general-route bound acceptance requested for an operator the setup check
    ! does not show dissipative (Radau2DStats%dissipativity holds the evidence).
    integer, parameter, public :: RADAU_NOT_DISSIPATIVE = 11

    integer, parameter :: RADAU_OPERATOR_MODAL = 0
    integer, parameter :: RADAU_OPERATOR_VARIABLE = 1
    integer, parameter :: RADAU_OPERATOR_GENERAL = 2

    real(dp), parameter :: sq6 = 2.449489742783178098197284074706_dp
    real(dp), parameter :: cR(3) = [ (4.0_dp-sq6)/10.0_dp, &
                                      (4.0_dp+sq6)/10.0_dp, 1.0_dp ]
    real(dp), parameter :: bR(3) = [ (16.0_dp-sq6)/36.0_dp, &
                                      (16.0_dp+sq6)/36.0_dp, 1.0_dp/9.0_dp ]
    real(dp), parameter :: AR(3,3) = transpose(reshape([ &
        (88.0_dp-7.0_dp*sq6)/360.0_dp, (296.0_dp-169.0_dp*sq6)/1800.0_dp, (-2.0_dp+3.0_dp*sq6)/225.0_dp, &
        (296.0_dp+169.0_dp*sq6)/1800.0_dp, (88.0_dp+7.0_dp*sq6)/360.0_dp, (-2.0_dp-3.0_dp*sq6)/225.0_dp, &
        (16.0_dp-sq6)/36.0_dp, (16.0_dp+sq6)/36.0_dp, 1.0_dp/9.0_dp ], [3,3]))

    ! Constants used by the original RADAU5 ESTRAD estimator.
    real(dp), parameter :: U1 = 3.6378342527444957322_dp
    ! ||diag(b)^(1/2) A diag(b)^(-1/2)||_2 for three-stage Radau IIA.
    real(dp), parameter :: A_PI_RADAU = 0.637421059524953_dp
    ! v25: sharp endpoint multiplier for dissipative L (Proposition 4.3): C_*^2 is the larger real root of
    ! 39204c^4-59049c^3+401328c^2-1352800c+970000.
    real(dp), parameter, public :: C_STAR_DISSIPATIVE = 1.4028363748363382_dp
    ! Conservative constants for exact discrete errors (positive kernels,
    ! dissipative stage differences). These do not estimate a computed defect.
    ! One step, including the distinction between recovered and trial stages.
    real(dp), parameter, public :: C_MONOTONE_ENDPOINT = 1.44576496319_dp
    real(dp), parameter, public :: C_MONOTONE_RECOVERED = 1.11895702045_dp
    real(dp), parameter, public :: C_MONOTONE_TRIAL = 1.28989794856_dp
    ! A prescribed run, time mean and full stage RMS respectively.
    real(dp), parameter, public :: C_MONOTONE_MEAN = 1.66238380367_dp
    real(dp), parameter, public :: C_MONOTONE_STAGES = 2.32215053453_dp
    real(dp), parameter :: DD(3) = [ -(13.0_dp+7.0_dp*sq6)/3.0_dp, &
                                     (-13.0_dp+7.0_dp*sq6)/3.0_dp, &
                                     -1.0_dp/3.0_dp ]

    ! Certificate reductions keep extreme squares in separately scaled binary64 bins.
    type :: certificate_squares
        real(dp) :: small = 0.0_dp, ordinary = 0.0_dp, large = 0.0_dp
    end type certificate_squares

    type, public :: Radau2DOptions
        real(dp) :: rtol = 1.0e-6_dp
        real(dp) :: atol_u = 1.0e-9_dp
        real(dp) :: atol_m = 1.0e-9_dp
        real(dp) :: rtol_energy = 1.0e-6_dp
        real(dp) :: atol_energy = 1.0e-9_dp
        real(dp) :: h_init = 1.0e-3_dp
        real(dp) :: h_min = 1.0e-12_dp
        real(dp) :: h_max = 1.0_dp
        real(dp) :: safety = 0.9_dp
        real(dp) :: fac_min = 0.2_dp
        real(dp) :: fac_max = 8.0_dp
        real(dp) :: stage_residual_tol = 1.0e-9_dp
        real(dp) :: linear_rtol = 1.0e-11_dp
        real(dp) :: linear_atol = 0.0_dp
        integer :: linear_max_iterations = 300
        ! Optional work safeguard for physical subdiffusion block stages.
        ! Zero preserves the legacy iteration policy. A positive limit stops
        ! after this many failed fresh certificates; it never relaxes a budget.
        integer :: stage_max_residual_replacements = 0
        ! Stage-only caps are independent of ESTRAD. Zero RTOL and negative
        ! ATOL inherit the legacy caps and leave the default path unchanged.
        real(dp) :: stage_linear_rtol = 0.0_dp
        real(dp) :: stage_linear_atol = -1.0_dp
        ! Initial absolute stage budget: min(legacy/stage-only budget,
        ! 0.1*stage_residual_tol/(h*||A_R||inf*Lambda_inf)). One optional
        ! same-step retry reduces that norm-based allocation by ten.
        logical :: use_stage_accuracy_control = .false.
        ! Alternative to the a priori norm allocation: start at the stage
        ! caps above and use a failed, scaled original derivative defect to
        ! choose at most one tighter same-step solve. The predictor is
        ! heuristic; the unchanged original gate remains decisive.
        logical :: use_stage_defect_feedback = .false.
        integer :: stage_accuracy_max_retries = 1
        integer :: max_steps = 100000
        integer :: max_consecutive_rejects = 25
        logical :: use_energy_guard = .false.
        logical :: predictive_controller = .true.
        logical :: verbose = .false.
        ! Opt-in binary64 successful-run diagnostic for the corrected,
        ! zero-data, self-adjoint subdiffusive problem.  In manual mode the
        ! caller supplies CERTIFICATE_H_MAX.  In derived mode the module uses
        ! the explicit H^(4+alpha) theorem, the finite SOE modes, and
        ! caller-certified mass-norm bounds on F^(5) and F^(6).  A positive
        ! manual cap remains an optional additional clamp in derived mode.
        ! The source callback cannot establish C^6 regularity or flat startup,
        ! so the latter remains an explicit caller assertion.  The algebraic
        ! budget is in physical-output units.  Before a candidate commits,
        ! the accepted sums plus that candidate must fit its t_candidate/T
        ! share of the budget.  The bound uses the absolute original
        ! stage-value residual, mass-scaled grid norm, c_l memory weights,
        ! stiff-accuracy endpoint mismatch, and maximum physical-observation
        ! mismatch.
        logical :: use_successful_run_certificate = .false.
        real(dp) :: certificate_h_max = 0.0_dp
        real(dp) :: certificate_algebraic_budget = 0.0_dp
        logical :: derive_certificate_h_max = .false.
        logical :: certificate_flat_forcing_asserted = .false.
        real(dp) :: certificate_temporal_budget = 0.0_dp
        real(dp) :: certificate_forcing_d5_mass_bound = 0.0_dp
        real(dp) :: certificate_forcing_d6_mass_bound = 0.0_dp
        ! Zero means no user-imposed cap.  A positive value limits the peak
        ! retained workspace ownership during a reserve or resize operation.
        integer(int64) :: max_workspace_bytes = 0_int64
        ! Optional accepted-run witnesses own a separate, dynamically growing
        ! record plus one tentative three-stage slab.  Zero means no
        ! user-imposed cap; a positive value bounds their peak joint ownership.
        integer(int64) :: max_witness_bytes = 0_int64
        ! Opt-in only for the fixed symmetric variable-diffusion subdiffusive
        ! branch. Both stages and ESTRAD use this backend; the default retains
        ! the existing DST-reference solvers. No automatic fallback or
        ! cross-step numerical-preconditioner reuse is implied.
        logical :: use_stage_adi = .false.
        real(dp) :: adi_delta = 0.1_dp
        integer :: adi_max_cycles = 10000
        integer :: adi_gmres_restart = 30
        ! Opt-in bound-based algebraic acceptance for the symmetric variable-
        ! diffusion subdiffusive route.  When true, the original-stage
        ! residual is still evaluated and reported, but a candidate passes the
        ! algebraic test when the endpoint form of the physical-recovery bound,
        ! h(||r||_H+2||a_c||_H)+3(B_delta+B_e+B_zeta+B_eta)
        ! plus ||u_endpoint-U_3||_2, with Euclidean
        ! spatial norms, is at most BOUND_ACCEPTANCE_FRACTION times the
        ! temporal scale atol_u*sqrt(N)+rtol*max(||u_old||_2,||u_new||_2).
        ! The defect terms are binary64 rounding indicators, not enclosures.
        ! The default leaves every existing path unchanged.
        logical :: use_bound_acceptance = .false.
        real(dp) :: bound_acceptance_fraction = 0.1_dp
        ! v24 (opt1): in bound mode the original-stage residual is a diagnostic only and is not formed,
        ! and the block error reuses e_u. .true. restores the v23 path (residual, exceedance counts).
        ! v26: USE_ENERGY_GUARD also selects the v23 path, because the guard reads the per-mode
        ! estimator memory e_z, which the lean path does not form.
        logical :: bound_diagnostics = .false.
        ! v25: with USE_BOUND_ACCEPTANCE, bound-based acceptance on the linear general-operator
        ! subdiffusive route, for operators dissipative in the Euclidean inner product the route
        ! uses (Proposition 4.3). The residual terms carry C_*h instead of h; a setup check
        ! (module dissipativity_check) refuses other operators with RADAU_NOT_DISSIPATIVE.
        ! DISSIPATIVITY_MARGIN is the check's tier-2 margin, relative to ||(L+L^T)/2||.
        logical :: general_bound_acceptance = .false.
        real(dp) :: dissipativity_margin = 1.0e-7_dp
        ! v27, linear general-operator subdiffusive route only (refused elsewhere):
        ! GENERAL_DRIFT_PRECONDITIONER preconditions the coupled stage and estimator
        ! solves with the drift-aware separable solve (module drift_preconditioner)
        ! instead of the mean-diffusion DST solve. GENERAL_STAGE_LINEAR_RTOL > 0 solves
        ! the stage system to min(linear target, this value); the estimator solve keeps
        ! the linear target. Defaults leave the v26 path unchanged.
        logical :: general_drift_preconditioner = .false.
        real(dp) :: general_stage_linear_rtol = 0.0_dp
        ! v28, same route: GENERAL_LINEAR_SOLVER 0 BiCGStab (default, v27), 1 GMRES(60),
        ! 2 banded direct LU above GENERAL_DIRECT_THRESHOLD (theta*||C||*||L||), mode 3
        ! below it, 3 BiCGStab with GMRES taking over after a breakdown;
        ! GENERAL_STEP_LADDER > 1 rounds every new step size down to a power of it.
        integer :: general_linear_solver = 0
        real(dp) :: general_direct_threshold = 10.0_dp
        real(dp) :: general_step_ladder = 0.0_dp
        ! rank3_bound (campaign prototype; campaign/rank3_bound/LEMMA.md): with USE_BOUND_ACCEPTANCE on the
        ! lean path, the subdiffusive physical attempt forms its mode algebra in rank-3 form (weighted sums of
        ! z over the modes plus 3x3 maps of one 3-vector per point), returns the third recovered stage as the
        ! endpoint, and replaces the measured rounding witnesses (parts 2-6, endpoint mismatch) by a priori
        ! bounds in Higham's gamma_n form. Part 1 (the condensed residual) is unchanged.
        logical :: bound_rank3 = .false.
        ! tau_L prototype (campaign/rank3_tauL): the rounding of the rank-3 attempt's operator applications.
        ! 0 off; 1 computed and recorded, not used; 2 added to the bound-based indicator; 3 added, screened: an
        ! a priori bound from the norms of u^n and x first, the running bound only when that bound does not
        ! decide the attempt (fused into the applications after an attempt that needed it). Needs BOUND_RANK3.
        integer :: bound_tau_l = 0
        ! tau_L prototype: 1 forms the general operator's second differences from neighbour differences in
        ! the rank-3 attempt's own applications (L u^n, L x, L(A_s x)); 0 keeps gen_op_apply's order.
        integer :: rank3_operator_order = 0
        ! v31 (review item B1, arm S of cluster package 19): with BOUND_RANK3 on the lean bound path, keep the
        ! rank-3 mode algebra and every decision of bound mode except the indicator's. The attempt forms neither
        ! the condensed residual (and its three operator applications), nor the a priori terms of the two passes
        ! over the memory, nor the tau_L screen and its norms, nor the endpoint norm, and the algebraic test passes
        ! whenever the attempt succeeds: standard practice (the condensed check and the temporal test) on the
        ! certified path. Only the O(m) coefficient bounds of LEMMA.md 4(a)-(b), with their resolvent check, are
        ! still formed. Default .false.: every existing path is unchanged.
        logical :: bound_skip_indicator = .false.
        ! v33 prototype (campaign/validated_trajectory/solver_option): in certified mode (BOUND_RANK3 with BOUND_TAU_L
        ! 2 or 3, symmetric route, linear problem) every attempt also forms Xi_n, an a priori bound on the rounding of
        ! its memory update (THEORY.md §5, Supp. Lemma res:xi), and the integrator keeps the run's validated
        ! trajectory bound B(k) = sum_{n<=k} A_n + sum_{n<k} Xi_n over the accepted steps (Prop. 4.7) in the
        ! caller's RadauValidatedBound. No decision changes. Default .false.: every existing path is unchanged.
        logical :: validated_trajectory_bound = .false.
    end type Radau2DOptions

    ! Arithmetic returned by the explicit subdiffusive theorem-cap
    ! constructor.  CONSTRUCTED reports successful binary64 evaluation; it
    ! does not claim interval enclosure of gamma, powers, or elementary
    ! functions.
    type, public :: RadauCertificateCapResult
        logical :: constructed = .false.
        real(dp) :: h_max = 0.0_dp
        real(dp) :: measure_constant = 0.0_dp
        real(dp) :: d5_coefficient = 0.0_dp
        real(dp) :: d6_coefficient = 0.0_dp
        real(dp) :: temporal_prefactor = 0.0_dp
        real(dp) :: bound_at_h_max = 0.0_dp
    end type RadauCertificateCapResult

    ! Simplified-Newton and globalization controls used only by the bounded
    ! semilinear GeneralOperator2D branch.  The effective forcing tolerance is
    ! also capped by the shared spatial and temporal tolerances.
    type, public :: RadauNonlinearOptions
        real(dp) :: newton_rtol = 1.0e-8_dp
        real(dp) :: newton_atol = 0.0_dp
        integer :: newton_max_iterations = 8
        real(dp) :: forcing_min = 1.0e-4_dp
        real(dp) :: forcing_max = 1.0e-1_dp
        real(dp) :: damping_min = 1.0_dp/64.0_dp
        real(dp) :: armijo = 1.0e-4_dp
        integer :: max_backtracks = 8
        real(dp) :: divergence_factor = 1.0e4_dp
        ! v29 (opt-in): 1 starts Newton from the last converged stage derivatives, extrapolated on their
        ! collocation polynomial, when that residual is below the zero start's.
        integer :: newton_predictor = 0
        ! v29 (opt-in): 1 solves each correction to 0.5*forcing relative with an absolute target tied to the
        ! Newton target and the stage-value check.
        integer :: newton_linear_policy = 0
        ! v29 (opt-in): > 0 is the estimator solve's relative tolerance on this route.
        real(dp) :: estimator_rtol = 0.0_dp
        ! v29 (default on; 0 restores v28): the divergence guard scales the correction like the residual,
        ! by max(1, |iterate|, |base|), instead of max(1, |iterate|).
        integer :: newton_divergence_scale = 1
        ! v32 (opt-in): the original-stage check of this route screened from per-point ranges gathered in the recovery
        ! pass, with the exact check only where the screen cannot decide (decisions equal to the original test's).
        ! 0: off (v31); 1: screened; 2: screened and exact everywhere, for verification (statistics below).
        integer :: stage_check_screen = 0
    end type RadauNonlinearOptions

    type, public :: Radau2DStats
        integer :: attempted_steps = 0
        integer :: accepted_steps = 0
        integer :: rejected_steps = 0
        integer :: stage_failures = 0
        integer :: rhs_evaluations = 0
        ! Legacy field name: affine branches count one coupled stage-solve
        ! attempt; the semilinear branch mirrors NONLINEAR_ITERATIONS.
        integer :: newton_iterations = 0
        integer :: transformed_stage_solves = 0
        integer :: coupled_stage_solves = 0
        integer :: coupled_stage_iterations = 0
        integer :: estimator_spatial_solves = 0
        integer :: estimator_spatial_iterations = 0
        ! These observations count all controlled inner trials, including
        ! those discarded before the outer temporal decision. A recovered
        ! attempt has passed its stage gate; ESTRAD may still reject it.
        integer :: stage_accuracy_trials = 0
        integer :: stage_accuracy_retries = 0
        integer :: stage_accuracy_gate_failures = 0
        integer :: stage_accuracy_block_failures = 0
        integer :: stage_accuracy_recovered_attempts = 0
        integer :: stage_accuracy_exhausted_attempts = 0
        integer :: stage_accuracy_additional_operator_applications = 0
        real(dp) :: stage_accuracy_min_rtol = huge(1.0_dp)
        real(dp) :: stage_accuracy_max_rtol = 0.0_dp
        real(dp) :: stage_accuracy_last_rtol = 0.0_dp
        real(dp) :: stage_accuracy_min_budget = huge(1.0_dp)
        real(dp) :: stage_accuracy_max_budget = 0.0_dp
        real(dp) :: stage_accuracy_last_budget = 0.0_dp
        real(dp) :: stage_accuracy_max_transfer = 0.0_dp
        real(dp) :: stage_accuracy_operator_bound = 0.0_dp
        ! Requested reduction factors for scheduled defect-feedback retries.
        ! Their absolute cap also excludes the previous certified candidate.
        real(dp) :: stage_feedback_min_factor = huge(1.0_dp)
        real(dp) :: stage_feedback_max_factor = 0.0_dp
        real(dp) :: stage_feedback_last_factor = 0.0_dp
        integer :: stage_feedback_zero_residual_skips = 0
        integer :: stage_feedback_invalid_budget_skips = 0
        integer :: energy_guard_evaluations = 0
        ! Candidates for which err_out <= 1 but err_energy > 1.
        integer :: energy_guard_rejections = 0
        real(dp) :: h_min_accepted = huge(1.0_dp)
        real(dp) :: h_max_accepted = 0.0_dp
        real(dp) :: h_mean_accepted = 0.0_dp
        real(dp) :: last_error = 0.0_dp
        real(dp) :: last_error_output = 0.0_dp
        real(dp) :: last_error_u = 0.0_dp
        real(dp) :: last_error_m = 0.0_dp
        real(dp) :: last_error_energy = 0.0_dp
        real(dp) :: last_error_guarded = 0.0_dp
        real(dp) :: max_error_energy = 0.0_dp
        real(dp) :: max_stage_residual = 0.0_dp
        logical :: certificate_requested = .false.
        logical :: certificate_binary64_passed = .false.
        logical :: certificate_rounded_tableau_residual = .false.
        logical :: certificate_exact_tableau_enclosed = .false.
        ! Number of candidate residuals actually evaluated.  A zero-horizon
        ! run may pass vacuously with this field zero and the rounded-tableau
        ! residual flag false.
        integer :: certificate_residual_evaluations = 0
        ! Gate failures; a candidate may also fail ESTRAD or the energy guard.
        integer :: certificate_rejections = 0
        real(dp) :: certificate_effective_h_max = 0.0_dp
        real(dp) :: certificate_observation_factor = 0.0_dp
        logical :: certificate_h_max_derived = .false.
        real(dp) :: certificate_theorem_h_max = 0.0_dp
        real(dp) :: certificate_measure_constant = 0.0_dp
        real(dp) :: certificate_temporal_d5_coefficient = 0.0_dp
        real(dp) :: certificate_temporal_d6_coefficient = 0.0_dp
        real(dp) :: certificate_temporal_prefactor = 0.0_dp
        real(dp) :: certificate_temporal_budget = 0.0_dp
        real(dp) :: certificate_forcing_d5_mass_bound = 0.0_dp
        real(dp) :: certificate_forcing_d6_mass_bound = 0.0_dp
        real(dp) :: certificate_physical_temporal_bound = 0.0_dp
        real(dp) :: certificate_physical_time_algebraic_bound = 0.0_dp
        ! Last measured candidate ratio, whether accepted or rejected.
        real(dp) :: certificate_last_candidate_ratio = 0.0_dp
        ! The following extrema and sums include accepted steps only.
        real(dp) :: certificate_max_stage_value_residual = 0.0_dp
        real(dp) :: certificate_max_endpoint_mismatch = 0.0_dp
        real(dp) :: certificate_max_observation_mismatch = 0.0_dp
        real(dp) :: certificate_stage_value_residual_sum = 0.0_dp
        real(dp) :: certificate_endpoint_mismatch_sum = 0.0_dp
        real(dp) :: certificate_physical_algebraic_bound = 0.0_dp
        real(dp) :: certificate_accepted_step_weight_sum = 0.0_dp
        real(dp) :: certificate_terminal_time = 0.0_dp
        integer :: nonlinear_stage_solves = 0
        integer :: nonlinear_iterations = 0
        integer :: nonlinear_function_evaluations = 0
        integer :: nonlinear_jacobian_evaluations = 0
        integer :: nonlinear_linear_solves = 0
        integer :: nonlinear_linear_iterations = 0
        integer :: nonlinear_backtracks = 0
        integer :: nonlinear_failures = 0
        integer :: nonlinear_predictor_starts = 0
        integer :: nonlinear_callback_failures = 0
        integer :: nonlinear_inadmissible_failures = 0
        real(dp) :: last_nonlinear_residual = 0.0_dp
        real(dp) :: max_nonlinear_residual = 0.0_dp
        integer :: adi_stage_solves = 0
        integer :: adi_estimator_solves = 0
        integer(int64) :: adi_preconditioner_applications = 0_int64
        integer(int64) :: adi_line_solves = 0_int64
        integer(int64) :: adi_cycles = 0_int64
        integer(int64) :: adi_operator_applications = 0_int64
        real(dp) :: adi_max_inverse_bound = 0.0_dp
        ! Bound-based acceptance (opt-in).  Parts are h||r||_H, 2h||a_c||_H,
        ! B_delta, B_e, B_zeta and B_eta of the last evaluated attempt.
        integer :: bound_evaluations = 0
        integer :: bound_rejections = 0
        integer :: bound_original_stage_exceedances = 0
        real(dp) :: max_bound_ratio = 0.0_dp
        real(dp) :: last_bound_ratio = 0.0_dp
        real(dp) :: last_bound_parts(6) = 0.0_dp
        ! Separately rounded endpoint discrepancy, in the spatial l2 norm.
        ! This scalar enters the endpoint indicator without the stage factor 3.
        real(dp) :: last_bound_endpoint_mismatch = 0.0_dp
        real(dp) :: max_bound_endpoint_mismatch = 0.0_dp
        ! rank3_bound: the largest value of each part over the evaluated attempts.
        real(dp) :: max_bound_parts(6) = 0.0_dp
        ! tau_L prototype: [tau_1, tau_4] of the last and the largest evaluation, tau = tau_1 + 3 tau_4 of the
        ! last, its largest share tau/indicator, the largest (indicator + tau)/tolerance (mode 1; mode 2: the
        ! indicator's ratio), and the attempts accepted by the indicator that indicator + tau would reject.
        real(dp) :: last_tau_parts(2) = 0.0_dp
        real(dp) :: max_tau_parts(2) = 0.0_dp
        real(dp) :: last_tau_value = 0.0_dp
        real(dp) :: max_tau_over_bound = 0.0_dp
        real(dp) :: max_tau_ratio = 0.0_dp
        integer :: tau_extra_rejections = 0
        ! tau_L prototype, mode 3: attempts with the running bound evaluated (fused or in a second pass), of
        ! which in a second pass; whether the next attempt fuses it; the screen's bound of ||abs(L)||_2.
        integer :: tau_full_passes = 0
        integer :: tau_second_passes = 0
        logical :: tau_fuse_next = .false.
        real(dp) :: tau_lambda = 0.0_dp
        real(dp) :: last_bound_value = 0.0_dp
        ! v25: setup check of the general route's bound acceptance (status 0: not run). On
        ! that route the first two bound parts are C_*h||r||_H and 2C_*h||a_c||_H.
        type(DissipativityResult) :: dissipativity
        ! v32 (stage_check_screen): points passed by the screen, points checked exactly, and in mode 2 the points
        ! whose exact value exceeds the bound and the largest exact/bound ratio.
        integer :: stage_screen_points_passed = 0
        integer :: stage_screen_points_exact = 0
        integer :: stage_screen_violations = 0
        real(dp) :: stage_screen_max_ratio = 0.0_dp
        ! v33 prototype (validated_trajectory_bound): Xi_n of the last attempt; over this call's accepted steps the
        ! largest Xi_n/A_n; attempts whose memory-update coefficients had a subnormal entry (extra term added); the
        ! run's accepted steps and validated bound after this call (as in the caller's RadauValidatedBound).
        real(dp) :: last_validated_xi = 0.0_dp
        real(dp) :: validated_max_xi_over_indicator = 0.0_dp
        integer :: validated_subnormal_attempts = 0
        integer :: validated_steps = 0
        real(dp) :: validated_bound = 0.0_dp
        ! Optional integral of a linear spatial observation on the committed
        ! prefix of this call. No history capacity or solver state is used.
        integer :: observed_steps = 0
        real(dp) :: stage_duration = 0.0_dp
        real(dp) :: stage_integral = 0.0_dp
        real(dp) :: stage_mean = 0.0_dp
        logical :: stage_integral_valid = .false.
    end type Radau2DStats

    ! A local pointer borrows the caller's weights or a transformed work
    ! field only during integration. Never saved in a persistent workspace.
    type :: StageObservation
        real(dp), pointer :: weights(:,:) => null()
        real(dp) :: trial(3) = 0.0_dp, trial_low(3) = 0.0_dp
        real(dp) :: integral = 0.0_dp, integral_low = 0.0_dp
        real(dp) :: duration = 0.0_dp, duration_low = 0.0_dp
    end type StageObservation

    ! v33 prototype (validated_trajectory_bound): the running validated trajectory bound of one certified run, owned
    ! by the caller and passed to every integrator call of the run; RadauValidatedBound() starts a run. After the
    ! run's accepted step k (k = STEPS), with A_n the certified indicator and Xi_n the memory-update bound of
    ! accepted step n:
    !   BOUND = (SUM_INDICATOR+SUM_XI)(1+gamma_{2k+4}) >= sum_{n<=k} A_n + sum_{n<k} Xi_n,
    ! which bounds ||u^k - u*^k||_2, u*^k the exact compressed run on the same steps from the run's initial memories
    ! (campaign/validated_trajectory THEORY.md §6). PENDING_XI = Xi_k enters at step k+1. A call updates it where it
    ! commits the solver state.
    type, public :: RadauValidatedBound
        integer :: steps = 0
        real(dp) :: sum_indicator = 0.0_dp
        real(dp) :: sum_xi = 0.0_dp
        real(dp) :: pending_xi = 0.0_dp
        real(dp) :: bound = 0.0_dp
        real(dp) :: max_xi_over_indicator = 0.0_dp
    end type RadauValidatedBound

    ! Internal observation of one controlled physical trial. It does not
    ! replace the original derivative gate or alter the estimator tolerance.
    type :: StageAccuracyTrial
        logical :: block_attempted = .false.
        logical :: estimator_attempted = .false.
        logical :: transfer_evaluated = .false.
        real(dp) :: stage_rtol = 0.0_dp, stage_atol = 0.0_dp
        real(dp) :: stage_rhs_norm = 0.0_dp, stage_budget = 0.0_dp
        real(dp) :: estimator_rhs_norm = 0.0_dp
        real(dp) :: estimator_rtol = 0.0_dp, estimator_atol = 0.0_dp
        real(dp) :: transfer_inf = 0.0_dp, condensed_residual_inf = 0.0_dp
        type(SpatialSolveResult) :: block_result, estimator_result
    end type StageAccuracyTrial

    ! Reusable storage for both the modal constant-Laplacian and physical-space
    ! variable/general-operator branches.  Components are private so accepted and
    ! candidate slots cannot alias caller-owned state; the active branch owns
    ! either modal scratch or the two nested Krylov pools.  RESERVE has the
    ! strong guarantee: on failure an existing workspace remains usable.
    type, public :: Radau2DWorkspace
        private
        integer :: nx_capacity = 0
        integer :: ny_capacity = 0
        integer :: modes_capacity = 0
        logical :: diffwave_capacity = .false.
        logical :: variable_capacity = .true.
        logical :: semilinear_capacity = .false.
        integer :: adi_restart_capacity = 0
        integer(int64) :: allocation_generation = 0_int64
        real(dp), allocatable :: zbank(:,:,:,:)
        real(dp), allocatable :: fieldbank(:,:,:)
        real(dp), allocatable :: fstage(:,:,:)
        real(dp), allocatable :: stagebank(:,:,:,:)
        real(dp), allocatable :: scalarbank(:,:,:)
        real(dp), allocatable :: rmem(:,:,:), ramem(:,:,:)
        real(dp), allocatable :: modal_stagebank(:,:,:)
        real(dp), allocatable :: modal_scalarbank(:,:)
        type(SpatialBlockWorkspace), allocatable :: block_workspace
        type(SpatialVariableWorkspace), allocatable :: scalar_workspace
        type(StageADIWorkspace), allocatable :: adi_workspace
        type(GeneralOperator2D), allocatable :: effective_operator
        ! v29: stage derivatives of the last converged semilinear attempt (Newton predictor).
        real(dp), allocatable :: nl_kprev(:,:,:)
        real(dp) :: nl_tprev = 0.0_dp
        real(dp) :: nl_hprev = 0.0_dp
        logical :: nl_have_prev = .false.
    contains
        procedure, public :: reserve => radau_workspace_reserve
        procedure, public :: clear => radau_workspace_clear
        procedure, public :: ready_for => radau_workspace_ready_for
        procedure, public :: query => radau_workspace_query
        procedure, public :: generation => radau_workspace_generation
    end type Radau2DWorkspace

    abstract interface
        function source_2d(x, y, t) result(value)
            import :: dp
            real(dp), intent(in) :: x, y, t
            real(dp) :: value
        end function source_2d
    end interface

    ! campaign/stage_levers: off unless the environment sets them.
    logical, save :: lever_ready = .false.
    real(dp), save :: lever_est = 0.0_dp, lever_t = 0.0_dp
    integer, save :: lever_warm = 0, lever_last_its = 2
    public :: radau5_2d_integrate
    public :: radau5_2d_integrate_variable
    public :: radau5_2d_integrate_general
    public :: radau5_2d_integrate_general_nonlinear
    public :: radau5_subdiffusive_certificate_cap
    public :: radau5_stage_operator_bound
    public :: radau5_stage_feedback_budget
    public :: radau_status_message
    public :: RadauAcceptedRunWitness2D

contains

    pure integer function radau_status_from_witness(witness_info) result(status)
        integer, intent(in) :: witness_info

        select case (witness_info)
        case (RADAU_WITNESS_SUCCESS)
            status = RADAU_SUCCESS
        case (RADAU_WITNESS_BAD_INPUT)
            status = RADAU_BAD_INPUT
        case (RADAU_WITNESS_ALLOCATION_FAILURE, &
              RADAU_WITNESS_BYTE_CAP_EXCEEDED, &
              RADAU_WITNESS_SIZE_OVERFLOW)
            status = RADAU_ALLOCATION_FAILURE
        case default
            status = RADAU_WITNESS_FAILURE
        end select
    end function radau_status_from_witness

    subroutine existing_witness_bytes(record,bytes,witness_info)
        type(RadauAcceptedRunWitness2D), intent(in) :: record
        integer(int64), intent(out) :: bytes
        integer, intent(out) :: witness_info

        bytes = 0_int64
        witness_info = RADAU_WITNESS_BAD_STATE
        if (.not. record%initialized) then
            if (allocated(record%x) .or. allocated(record%y) .or. &
                allocated(record%diffusion) .or. allocated(record%weights) .or. &
                allocated(record%rates) .or. allocated(record%times) .or. &
                allocated(record%z_endpoint) .or. allocated(record%z_stage) .or. &
                allocated(record%u_endpoint)) return
            witness_info = RADAU_WITNESS_SUCCESS
            return
        end if
        if (.not. record%valid_layout()) return
        call record%retained_bytes(bytes,witness_info)
    end subroutine existing_witness_bytes

    function radau_status_message(info) result(message)
        integer, intent(in) :: info
        character(len=96) :: message
        select case (info)
        case (RADAU_SUCCESS)
            message = 'success'
        case (RADAU_MAX_STEPS)
            message = 'maximum number of attempted steps exceeded'
        case (RADAU_STEP_UNDERFLOW)
            message = 'step-size floor reached without an acceptable step'
        case (RADAU_STAGE_FAILURE)
            message = 'source/stage failure at the rejection limit or step-size floor'
        case (RADAU_ALLOCATION_FAILURE)
            message = 'adaptive workspace allocation or configured memory budget failed'
        case (RADAU_CALLBACK_FAILURE)
            message = 'fatal nonlinear reaction callback failure'
        case (RADAU_NONLINEAR_FAILURE)
            message = 'nonlinear stage solve failed at the rejection limit or step-size floor'
        case (RADAU_NONLINEAR_INADMISSIBLE)
            message = 'frozen nonlinear Jacobian is outside the certified operator class'
        case (RADAU_CERTIFICATE_FAILURE)
            message = 'binary64 successful-run gate or accumulated algebraic budget failed'
        case (RADAU_WITNESS_FAILURE)
            message = 'accepted-run witness capture or finalization failed'
        case (RADAU_NOT_DISSIPATIVE)
            message = 'general-route bound acceptance refused: operator not shown dissipative'
        case default
            message = 'invalid Radau input or unsupported configuration'
        end select
    end function radau_status_message

    logical function radau_workspace_ready_for(self,nx,ny,n_modes,diffwave, &
                                                variable_diffusion,semilinear,adi_restart) result(ready)
        class(Radau2DWorkspace), intent(in) :: self
        integer, intent(in) :: nx, ny, n_modes
        logical, intent(in) :: diffwave
        logical, intent(in), optional :: variable_diffusion
        logical, intent(in), optional :: semilinear
        integer, intent(in), optional :: adi_restart
        integer :: nstage, nscalar, want_adi
        logical :: want_variable, want_semilinear

        ready = .false.
        want_variable = .true.
        if (present(variable_diffusion)) want_variable = variable_diffusion
        want_semilinear = .false.
        if (present(semilinear)) want_semilinear = semilinear
        want_adi = 0
        if (present(adi_restart)) want_adi = adi_restart
        if (want_adi < 0) return
        if (want_adi > 0 .and. (.not. want_variable .or. diffwave .or. want_semilinear)) return
        if (want_semilinear .and. .not. want_variable) return
        if (nx < 1 .or. ny < 1 .or. n_modes < 1) return
        if (self%nx_capacity /= nx .or. self%ny_capacity /= ny .or. &
            self%modes_capacity /= n_modes .or. &
            (self%diffwave_capacity .neqv. diffwave) .or. &
            (self%variable_capacity .neqv. want_variable) .or. &
            (self%semilinear_capacity .neqv. want_semilinear) .or. &
            self%adi_restart_capacity /= want_adi) return
        if (.not. allocated(self%zbank) .or. .not. allocated(self%fieldbank) .or. &
            .not. allocated(self%fstage) .or. .not. allocated(self%scalarbank) .or. &
            .not. allocated(self%rmem) .or. &
            .not. allocated(self%ramem)) return
        if (any(shape(self%zbank) /= [n_modes,nx,ny,3]) .or. &
            any(shape(self%fieldbank) /= [nx,ny,5]) .or. &
            any(shape(self%fstage) /= [4,nx,ny]) .or. &
            any(shape(self%rmem) /= [3,3,n_modes]) .or. &
            any(shape(self%ramem) /= [3,3,n_modes])) return
        if (want_variable) then
            nstage = merge(5,3,want_semilinear)
            nscalar = merge(5,4,diffwave)
            if (.not. allocated(self%stagebank)) return
            if (any(shape(self%stagebank) /= [3,nx,ny,nstage]) .or. &
                any(shape(self%scalarbank) /= [nx,ny,nscalar])) return
            if (want_adi > 0) then
                if (.not. allocated(self%adi_workspace)) return
                if (.not. self%adi_workspace%ready_for(nx,ny,want_adi)) return
            else
                if (.not. allocated(self%block_workspace) .or. &
                    .not. allocated(self%scalar_workspace)) return
                if (.not. self%block_workspace%ready_for(nx,ny)) return
                if (.not. self%scalar_workspace%ready_for(nx,ny)) return
            end if
            if (want_semilinear) then
                if (.not. allocated(self%effective_operator)) return
                if (self%effective_operator%Nx /= nx .or. &
                    self%effective_operator%Ny /= ny) return
                if (.not. allocated(self%effective_operator%a_coef) .or. &
                    .not. allocated(self%effective_operator%b_coef) .or. &
                    .not. allocated(self%effective_operator%c_coef) .or. &
                    .not. allocated(self%effective_operator%d_coef) .or. &
                    .not. allocated(self%effective_operator%e_coef) .or. &
                    .not. allocated(self%effective_operator%g_coef)) return
                if (any(shape(self%effective_operator%a_coef) /= [nx,ny]) .or. &
                    any(shape(self%effective_operator%b_coef) /= [nx,ny]) .or. &
                    any(shape(self%effective_operator%c_coef) /= [nx,ny]) .or. &
                    any(shape(self%effective_operator%d_coef) /= [nx,ny]) .or. &
                    any(shape(self%effective_operator%e_coef) /= [nx,ny]) .or. &
                    any(shape(self%effective_operator%g_coef) /= [nx,ny])) return
            end if
        else
            if (.not. allocated(self%modal_stagebank) .or. &
                .not. allocated(self%modal_scalarbank)) return
            if (any(shape(self%scalarbank) /= [nx,ny,3]) .or. &
                any(shape(self%modal_stagebank) /= [3,n_modes,2]) .or. &
                any(shape(self%modal_scalarbank) /= [n_modes,2])) return
        end if
        ready = .true.
    end function radau_workspace_ready_for

    pure integer(int64) function radau_workspace_generation(self) result(generation)
        class(Radau2DWorkspace), intent(in) :: self
        generation = self%allocation_generation
    end function radau_workspace_generation

    subroutine radau_workspace_query(self,nx,ny,n_modes,diffwave,reserved_entries, &
                                           generation,is_allocated,variable_diffusion, &
                                           semilinear,adi_restart,adi_entries)
        class(Radau2DWorkspace), intent(in) :: self
        integer, intent(out), optional :: nx, ny, n_modes
        logical, intent(out), optional :: diffwave, is_allocated, variable_diffusion
        logical, intent(out), optional :: semilinear
        integer(int64), intent(out), optional :: reserved_entries, generation
        integer, intent(out), optional :: adi_restart
        integer(int64), intent(out), optional :: adi_entries
        integer(int64) :: nxy, grid_fields, mode_fields
        integer(int64) :: extra_adi

        if (present(nx)) nx = self%nx_capacity
        if (present(ny)) ny = self%ny_capacity
        if (present(n_modes)) n_modes = self%modes_capacity
        if (present(diffwave)) diffwave = self%diffwave_capacity
        if (present(variable_diffusion)) variable_diffusion = self%variable_capacity
        if (present(semilinear)) semilinear = self%semilinear_capacity
        if (present(adi_restart)) adi_restart = self%adi_restart_capacity
        extra_adi = 0_int64
        if (allocated(self%adi_workspace)) extra_adi = self%adi_workspace%reserved_entries()
        if (present(adi_entries)) adi_entries = extra_adi
        if (present(generation)) generation = self%allocation_generation
        if (present(is_allocated)) is_allocated = self%ready_for(self%nx_capacity, &
            self%ny_capacity,self%modes_capacity,self%diffwave_capacity, &
            self%variable_capacity,self%semilinear_capacity,self%adi_restart_capacity)
        if (present(reserved_entries)) then
            if (self%nx_capacity < 1 .or. self%ny_capacity < 1 .or. &
                self%modes_capacity < 1) then
                reserved_entries = 0_int64
            else
                nxy = int(self%nx_capacity,int64)*int(self%ny_capacity,int64)
                if (self%variable_capacity) then
                    if (self%semilinear_capacity) then
                        grid_fields = 3_int64*int(self%modes_capacity,int64)+ &
                            5_int64+4_int64+15_int64+ &
                            merge(5_int64,4_int64,self%diffwave_capacity)+ &
                            SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT+ &
                            SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT+6_int64
                    else
                        grid_fields = 3_int64*int(self%modes_capacity,int64)+ &
                            5_int64+4_int64+ &
                            9_int64+ &
                            merge(5_int64,4_int64,self%diffwave_capacity)
                        if (self%adi_restart_capacity == 0) grid_fields = grid_fields+ &
                            SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT+SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT
                    end if
                    mode_fields = 18_int64
                else
                    grid_fields = 3_int64*int(self%modes_capacity,int64)+12_int64
                    mode_fields = 26_int64
                end if
                reserved_entries = grid_fields*nxy+mode_fields* &
                    int(self%modes_capacity,int64)+extra_adi
            end if
        end if
    end subroutine radau_workspace_query

    subroutine radau_workspace_clear(self)
        class(Radau2DWorkspace), intent(inout) :: self

        if (allocated(self%zbank)) deallocate(self%zbank)
        if (allocated(self%fieldbank)) deallocate(self%fieldbank)
        if (allocated(self%fstage)) deallocate(self%fstage)
        if (allocated(self%stagebank)) deallocate(self%stagebank)
        if (allocated(self%scalarbank)) deallocate(self%scalarbank)
        if (allocated(self%rmem)) deallocate(self%rmem)
        if (allocated(self%ramem)) deallocate(self%ramem)
        if (allocated(self%modal_stagebank)) deallocate(self%modal_stagebank)
        if (allocated(self%modal_scalarbank)) deallocate(self%modal_scalarbank)
        if (allocated(self%block_workspace)) then
            call self%block_workspace%clear()
            deallocate(self%block_workspace)
        end if
        if (allocated(self%scalar_workspace)) then
            call self%scalar_workspace%clear()
            deallocate(self%scalar_workspace)
        end if
        if (allocated(self%adi_workspace)) then
            call self%adi_workspace%clear()
            deallocate(self%adi_workspace)
        end if
        if (allocated(self%effective_operator)) deallocate(self%effective_operator)
        if (allocated(self%nl_kprev)) deallocate(self%nl_kprev)
        self%nl_have_prev = .false.
        self%nx_capacity = 0
        self%ny_capacity = 0
        self%modes_capacity = 0
        self%diffwave_capacity = .false.
        self%variable_capacity = .true.
        self%semilinear_capacity = .false.
        self%adi_restart_capacity = 0
    end subroutine radau_workspace_clear

    subroutine radau_workspace_reserve(self,nx,ny,n_modes,diffwave,status,max_bytes, &
                                       variable_diffusion,semilinear,adi_restart)
        class(Radau2DWorkspace), intent(inout) :: self
        integer, intent(in) :: nx, ny, n_modes
        logical, intent(in) :: diffwave
        integer, intent(out) :: status
        integer(int64), intent(in), optional :: max_bytes
        logical, intent(in), optional :: variable_diffusion
        logical, intent(in), optional :: semilinear
        integer, intent(in), optional :: adi_restart
        type(Radau2DWorkspace) :: fresh
        integer(int64) :: nxy, grid_fields, mode_fields, entries, peak_entries, old_entries
        integer(int64) :: bytes_per_real, byte_limit
        integer(int64) :: extra_adi
        integer :: alloc_status, spatial_status, nstage, nscalar, want_adi
        logical :: want_variable, want_semilinear

        status = RADAU_ALLOCATION_FAILURE
        if (nx < 1 .or. ny < 1 .or. n_modes < 1) then
            status = RADAU_BAD_INPUT
            return
        end if
        byte_limit = 0_int64
        if (present(max_bytes)) byte_limit = max_bytes
        want_variable = .true.
        if (present(variable_diffusion)) want_variable = variable_diffusion
        want_semilinear = .false.
        if (present(semilinear)) want_semilinear = semilinear
        want_adi = 0
        if (present(adi_restart)) want_adi = adi_restart
        if (want_adi < 0 .or. &
            (want_adi > 0 .and. (.not. want_variable .or. diffwave .or. want_semilinear))) then
            status = RADAU_BAD_INPUT
            return
        end if
        if (want_semilinear .and. .not. want_variable) then
            status = RADAU_BAD_INPUT
            return
        end if
        if (byte_limit < 0_int64) then
            status = RADAU_BAD_INPUT
            return
        end if
        if (int(nx,int64) > huge(nxy)/int(ny,int64)) return
        nxy = int(nx,int64)*int(ny,int64)
        if (want_variable) then
            if (want_semilinear) then
                grid_fields = 3_int64*int(n_modes,int64)+5_int64+4_int64+15_int64+ &
                    merge(5_int64,4_int64,diffwave)+ &
                    SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT+ &
                    SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT+6_int64
            else
                grid_fields = 3_int64*int(n_modes,int64)+5_int64+4_int64+ &
                    9_int64+merge(5_int64,4_int64,diffwave)
                if (want_adi == 0) grid_fields = grid_fields+ &
                    SPATIAL_BLOCK_WORKSPACE_FIELD_COUNT+SPATIAL_VARIABLE_WORKSPACE_FIELD_COUNT
            end if
            mode_fields = 18_int64
        else
            grid_fields = 3_int64*int(n_modes,int64)+12_int64
            mode_fields = 26_int64
        end if
        if (grid_fields > huge(entries)/nxy) return
        entries = grid_fields*nxy
        if (int(n_modes,int64) > (huge(entries)-entries)/mode_fields) return
        entries = entries+mode_fields*int(n_modes,int64)
        extra_adi = 0_int64
        if (want_adi > 0) then
            call stage_adi_required_entries(nx,ny,want_adi,extra_adi,spatial_status)
            if (spatial_status /= SPATIAL_SUCCESS) return
            if (extra_adi > huge(entries)-entries) return
            entries = entries+extra_adi
        end if
        bytes_per_real = int(storage_size(0.0_dp)/8,int64)
        if (bytes_per_real < 1_int64) return
        if (self%ready_for(nx,ny,n_modes,diffwave,want_variable,want_semilinear,want_adi)) then
            ! A smaller cap supplied on a later call remains authoritative:
            ! reusing storage allocates nothing, but the already-retained
            ! workspace must itself fit the current ownership budget.
            if (byte_limit > 0_int64) then
                if (entries > byte_limit/bytes_per_real) return
            end if
            status = RADAU_SUCCESS
            return
        end if
        call self%query(reserved_entries=old_entries)
        if (old_entries > huge(peak_entries)-entries) return
        peak_entries = old_entries+entries
        if (byte_limit > 0_int64) then
            if (peak_entries > byte_limit/bytes_per_real) return
        end if

        if (want_variable) then
            nstage = merge(5,3,want_semilinear)
            nscalar = merge(5,4,diffwave)
            allocate(fresh%zbank(n_modes,nx,ny,3),fresh%fieldbank(nx,ny,5), &
                     fresh%fstage(4,nx,ny),fresh%stagebank(3,nx,ny,nstage), &
                     fresh%scalarbank(nx,ny,nscalar),fresh%rmem(3,3,n_modes), &
                     fresh%ramem(3,3,n_modes),stat=alloc_status)
            if (alloc_status /= 0) return
            if (want_adi > 0) then
                allocate(fresh%adi_workspace,stat=alloc_status)
                if (alloc_status /= 0) return
                call fresh%adi_workspace%reserve(nx,ny,want_adi,spatial_status, &
                                                 max_entries=extra_adi)
                if (spatial_status /= SPATIAL_SUCCESS) return
            else
                allocate(fresh%block_workspace,fresh%scalar_workspace,stat=alloc_status)
                if (alloc_status /= 0) return
                call fresh%block_workspace%reserve(nx,ny,spatial_status)
                if (spatial_status /= SPATIAL_SUCCESS) return
                call fresh%scalar_workspace%reserve(nx,ny,spatial_status)
                if (spatial_status /= SPATIAL_SUCCESS) return
            end if
            if (want_semilinear) then
                allocate(fresh%effective_operator,stat=alloc_status)
                if (alloc_status /= 0) return
                allocate(fresh%effective_operator%a_coef(nx,ny), &
                         fresh%effective_operator%b_coef(nx,ny), &
                         fresh%effective_operator%c_coef(nx,ny), &
                         fresh%effective_operator%d_coef(nx,ny), &
                         fresh%effective_operator%e_coef(nx,ny), &
                         fresh%effective_operator%g_coef(nx,ny),stat=alloc_status)
                if (alloc_status /= 0) return
                fresh%effective_operator%Nx = nx
                fresh%effective_operator%Ny = ny
            end if
        else
            allocate(fresh%zbank(n_modes,nx,ny,3),fresh%fieldbank(nx,ny,5), &
                     fresh%fstage(4,nx,ny),fresh%scalarbank(nx,ny,3), &
                     fresh%rmem(3,3,n_modes),fresh%ramem(3,3,n_modes), &
                     fresh%modal_stagebank(3,n_modes,2), &
                     fresh%modal_scalarbank(n_modes,2),stat=alloc_status)
            if (alloc_status /= 0) return
        end if

        if (allocated(self%zbank)) deallocate(self%zbank)
        if (allocated(self%fieldbank)) deallocate(self%fieldbank)
        if (allocated(self%fstage)) deallocate(self%fstage)
        if (allocated(self%stagebank)) deallocate(self%stagebank)
        if (allocated(self%scalarbank)) deallocate(self%scalarbank)
        if (allocated(self%rmem)) deallocate(self%rmem)
        if (allocated(self%ramem)) deallocate(self%ramem)
        if (allocated(self%modal_stagebank)) deallocate(self%modal_stagebank)
        if (allocated(self%modal_scalarbank)) deallocate(self%modal_scalarbank)
        if (allocated(self%block_workspace)) deallocate(self%block_workspace)
        if (allocated(self%scalar_workspace)) deallocate(self%scalar_workspace)
        if (allocated(self%adi_workspace)) deallocate(self%adi_workspace)
        if (allocated(self%effective_operator)) deallocate(self%effective_operator)
        call move_alloc(fresh%zbank,self%zbank)
        call move_alloc(fresh%fieldbank,self%fieldbank)
        call move_alloc(fresh%fstage,self%fstage)
        call move_alloc(fresh%stagebank,self%stagebank)
        call move_alloc(fresh%scalarbank,self%scalarbank)
        call move_alloc(fresh%rmem,self%rmem)
        call move_alloc(fresh%ramem,self%ramem)
        call move_alloc(fresh%modal_stagebank,self%modal_stagebank)
        call move_alloc(fresh%modal_scalarbank,self%modal_scalarbank)
        call move_alloc(fresh%block_workspace,self%block_workspace)
        call move_alloc(fresh%scalar_workspace,self%scalar_workspace)
        call move_alloc(fresh%adi_workspace,self%adi_workspace)
        call move_alloc(fresh%effective_operator,self%effective_operator)
        self%nx_capacity = nx
        self%ny_capacity = ny
        self%modes_capacity = n_modes
        self%diffwave_capacity = diffwave
        self%variable_capacity = want_variable
        self%semilinear_capacity = want_semilinear
        self%adi_restart_capacity = want_adi
        if (self%allocation_generation < huge(self%allocation_generation)) &
            self%allocation_generation = self%allocation_generation+1_int64
        status = RADAU_SUCCESS
    end subroutine radau_workspace_reserve

    subroutine accumulate_adi_work(stats,diagnostics)
        type(Radau2DStats), intent(inout) :: stats
        type(StageADIDiagnostics), intent(in) :: diagnostics

        ! These counters include failed solves and rejected attempts. Saturate
        ! diagnostic counters rather than allowing a long run to overflow.
        stats%adi_preconditioner_applications = stats%adi_preconditioner_applications+ &
            min(max(0_int64,diagnostics%preconditioner_applications), &
                huge(0_int64)-stats%adi_preconditioner_applications)
        stats%adi_line_solves = stats%adi_line_solves+ &
            min(max(0_int64,diagnostics%line_solves),huge(0_int64)-stats%adi_line_solves)
        stats%adi_cycles = stats%adi_cycles+ &
            min(max(0_int64,diagnostics%adi_cycles),huge(0_int64)-stats%adi_cycles)
        stats%adi_operator_applications = stats%adi_operator_applications+ &
            min(max(0_int64,diagnostics%operator_applications), &
                huge(0_int64)-stats%adi_operator_applications)
        if (ieee_is_finite(diagnostics%achieved_inverse_bound)) then
            if (diagnostics%achieved_inverse_bound >= 0.0_dp .and. &
                diagnostics%achieved_inverse_bound < 1.0_dp) &
                stats%adi_max_inverse_bound = max(stats%adi_max_inverse_bound, &
                                                diagnostics%achieved_inverse_bound)
        end if
    end subroutine accumulate_adi_work

    subroutine evaluate_source(solver, source, t, f)
        type(FracPDESolver2D), intent(in) :: solver
        procedure(source_2d) :: source
        real(dp), intent(in) :: t
        real(dp), intent(out) :: f(solver%Nx,solver%Ny)
        integer :: i, j
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                f(i,j) = source(solver%x_grid(i), solver%y_grid(j), t)
            end do
        end do
    end subroutine evaluate_source

    logical function valid_nonlinear_options(options) result(valid)
        type(RadauNonlinearOptions), intent(in) :: options

        valid = ieee_is_finite(options%newton_rtol) .and. &
            ieee_is_finite(options%newton_atol) .and. &
            ieee_is_finite(options%forcing_min) .and. &
            ieee_is_finite(options%forcing_max) .and. &
            ieee_is_finite(options%damping_min) .and. &
            ieee_is_finite(options%armijo) .and. &
            ieee_is_finite(options%divergence_factor) .and. &
            options%newton_rtol > 0.0_dp .and. options%newton_atol >= 0.0_dp .and. &
            options%newton_max_iterations >= 1 .and. &
            options%forcing_min > 0.0_dp .and. &
            options%forcing_max >= options%forcing_min .and. &
            options%forcing_max < 1.0_dp .and. &
            options%damping_min > 0.0_dp .and. options%damping_min <= 1.0_dp .and. &
            options%armijo > 0.0_dp .and. options%armijo < 1.0_dp .and. &
            options%max_backtracks >= 0 .and. options%divergence_factor > 1.0_dp .and. &
            options%newton_predictor >= 0 .and. options%newton_predictor <= 1 .and. &
            options%newton_linear_policy >= 0 .and. options%newton_linear_policy <= 1 .and. &
            ieee_is_finite(options%estimator_rtol) .and. options%estimator_rtol >= 0.0_dp .and. &
            options%estimator_rtol < 1.0_dp .and. &
            options%newton_divergence_scale >= 0 .and. options%newton_divergence_scale <= 1
    end function valid_nonlinear_options

    subroutine refresh_effective_operator(base,effective,info)
        type(GeneralOperator2D), intent(in) :: base
        type(GeneralOperator2D), intent(inout) :: effective
        integer, intent(out) :: info

        info = 1
        if (base%Nx < 1 .or. base%Ny < 1) return
        if (effective%Nx /= base%Nx .or. effective%Ny /= base%Ny) return
        if (.not. allocated(effective%a_coef) .or. &
            .not. allocated(effective%b_coef) .or. &
            .not. allocated(effective%c_coef) .or. &
            .not. allocated(effective%d_coef) .or. &
            .not. allocated(effective%e_coef) .or. &
            .not. allocated(effective%g_coef)) return
        effective%dx = base%dx
        effective%dy = base%dy
        effective%a_ref = base%a_ref
        effective%c_ref = base%c_ref
        effective%has_cross_deriv = base%has_cross_deriv
        effective%has_advection = base%has_advection
        effective%has_reaction = base%has_reaction
        effective%is_symmetric = base%is_symmetric
        effective%a_coef = base%a_coef
        effective%b_coef = base%b_coef
        effective%c_coef = base%c_coef
        effective%d_coef = base%d_coef
        effective%e_coef = base%e_coef
        effective%g_coef = base%g_coef
        if (.not. all(ieee_is_finite(effective%a_coef)) .or. &
            .not. all(ieee_is_finite(effective%b_coef)) .or. &
            .not. all(ieee_is_finite(effective%c_coef)) .or. &
            .not. all(ieee_is_finite(effective%d_coef)) .or. &
            .not. all(ieee_is_finite(effective%e_coef)) .or. &
            .not. all(ieee_is_finite(effective%g_coef))) return
        info = 0
    end subroutine refresh_effective_operator

    subroutine evaluate_reaction(reaction,solver,u,t,value,info)
        class(NonlinearReaction2D), intent(inout) :: reaction
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: u(solver%Nx,solver%Ny), t
        real(dp), intent(out) :: value(solver%Nx,solver%Ny)
        integer, intent(out) :: info
        integer :: callback_status

        value = ieee_value(0.0_dp,ieee_quiet_nan)
        callback_status = NONLINEAR_CALLBACK_FATAL
        call reaction%evaluate(u,solver%x_grid,solver%y_grid,t,value,callback_status)
        if (callback_status == NONLINEAR_CALLBACK_SUCCESS) then
            if (all(ieee_is_finite(value))) then
                info = 0
            else
                ! A successful callback that returned NaN/Inf violated the
                ! callback contract and is not made retryable by reducing h.
                info = 5
            end if
        else if (callback_status > NONLINEAR_CALLBACK_SUCCESS) then
            info = 3
        else
            info = 5
        end if
    end subroutine evaluate_reaction

    subroutine freeze_reaction_jacobian(reaction,solver,base,u,t,effective,info)
        class(NonlinearReaction2D), intent(inout) :: reaction
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: base
        real(dp), intent(in) :: u(solver%Nx,solver%Ny), t
        type(GeneralOperator2D), intent(inout) :: effective
        integer, intent(out) :: info
        integer :: callback_status

        effective%g_coef = ieee_value(0.0_dp,ieee_quiet_nan)
        callback_status = NONLINEAR_CALLBACK_FATAL
        call reaction%diagonal_jacobian(u,solver%x_grid,solver%y_grid,t, &
                                        effective%g_coef,callback_status)
        if (callback_status /= NONLINEAR_CALLBACK_SUCCESS) then
            info = 5
            return
        end if
        if (.not. all(ieee_is_finite(effective%g_coef))) then
            info = 5
            return
        end if
        effective%g_coef = base%g_coef+effective%g_coef
        if (.not. all(ieee_is_finite(effective%g_coef))) then
            info = 5
            return
        end if
        if (any(effective%g_coef > 0.0_dp) .and. .not. allow_nondissipative_reaction()) then
            info = 6
            return
        end if
        effective%has_reaction = any(abs(effective%g_coef) > 0.0_dp)
        info = 0
    end subroutine freeze_reaction_jacobian

    subroutine weighted_sum_p(ccoef,rmem,pmat,info)
        real(dp), intent(in) :: ccoef(:)
        real(dp), intent(in) :: rmem(3,3,size(ccoef))
        real(dp), intent(out) :: pmat(3,3)
        integer, intent(out) :: info
        real(dp) :: term(3,3)
        integer :: l

        pmat = 0.0_dp
        info = 0
        if (.not. all(ieee_is_finite(ccoef)) .or. &
            .not. all(ieee_is_finite(rmem))) then
            info = 1
            return
        end if
        do l = 1, size(ccoef)
            term = ccoef(l)*rmem(:,:,l)
            if (.not. all(ieee_is_finite(term))) then
                info = 1
                pmat = 0.0_dp
                return
            end if
            pmat = pmat+term
            if (.not. all(ieee_is_finite(pmat))) then
                info = 1
                pmat = 0.0_dp
                return
            end if
        end do
    end subroutine weighted_sum_p

    ! Private to solve_semilinear_reduced_newton. A successful call to
    ! form_semilinear_reduced_residual checks residual, iterate and base
    ! for finiteness. Reuse the two maxima until the next trial replaces them.
    subroutine scaled_nonlinear_residual(residual,iterate,scale_base,value,raw,scale_iterate,info)
        real(dp), intent(in) :: residual(:,:,:), iterate(:,:,:), scale_base
        real(dp), intent(out) :: value, raw, scale_iterate
        integer, intent(out) :: info
        info = 1
        raw = maxval(abs(residual))
        scale_iterate = max(1.0_dp,maxval(abs(iterate)))
        value = raw/max(scale_iterate,scale_base)
        if (.not. ieee_is_finite(value)) return
        info = 0
    end subroutine scaled_nonlinear_residual

    subroutine form_semilinear_reduced_residual(solver,base_op,reaction,t,h, &
            theta_linear,coupling_linear,theta_reaction,coupling_reaction, &
            uold,base,iterate,gstage,residual,work,lwork,stats,info)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: base_op
        class(NonlinearReaction2D), intent(inout) :: reaction
        real(dp), intent(in) :: t, h, theta_linear, coupling_linear(3,3)
        real(dp), intent(in) :: theta_reaction, coupling_reaction(3,3)
        real(dp), intent(in) :: uold(solver%Nx,solver%Ny)
        real(dp), intent(in) :: base(3,solver%Nx,solver%Ny)
        real(dp), intent(in) :: iterate(3,solver%Nx,solver%Ny)
        real(dp), intent(out) :: gstage(3,solver%Nx,solver%Ny)
        real(dp), intent(out) :: residual(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: work(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: lwork(solver%Nx,solver%Ny)
        type(Radau2DStats), intent(inout) :: stats
        integer, intent(out) :: info
        integer :: a, b, i, j, reaction_info
        real(dp) :: stage_value

        info = 0
        if (.not. ieee_is_finite(t) .or. .not. ieee_is_finite(h) .or. h <= 0.0_dp .or. &
            .not. ieee_is_finite(theta_linear) .or. &
            .not. ieee_is_finite(theta_reaction) .or. &
            .not. all(ieee_is_finite(coupling_linear)) .or. &
            .not. all(ieee_is_finite(coupling_reaction)) .or. &
            .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(base)) .or. &
            .not. all(ieee_is_finite(iterate))) then
            info = 3
            return
        end if

        ! Evaluate the actual nonlinear reaction at all three Radau states.
        ! The scalar work arrays are contiguous; a fixed first-index slice of
        ! the stage bank is not and is therefore never passed to user code.
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_value = uold(i,j)
                    do b = 1, 3
                        stage_value = stage_value+h*AR(a,b)*iterate(b,i,j)
                    end do
                    work(i,j) = stage_value
                end do
            end do
            call evaluate_reaction(reaction,solver,work,t+cR(a)*h,lwork,reaction_info)
            stats%nonlinear_function_evaluations = &
                stats%nonlinear_function_evaluations+1
            if (reaction_info /= 0) then
                stats%nonlinear_callback_failures = &
                    stats%nonlinear_callback_failures+1
                info = reaction_info
                return
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    gstage(a,i,j) = lwork(i,j)
                end do
            end do
        end do

        ! Keep each subtraction in increasing column order. Each grid point
        ! holds its three stages contiguously, so update them together.
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do a = 1, 3
                    residual(a,i,j) = (((iterate(a,i,j)-base(a,i,j)) &
                        - (theta_reaction*coupling_reaction(a,1))*gstage(1,i,j)) &
                        - (theta_reaction*coupling_reaction(a,2))*gstage(2,i,j)) &
                        - (theta_reaction*coupling_reaction(a,3))*gstage(3,i,j)
                end do
            end do
        end do

        do b = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = iterate(b,i,j)
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                return
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    do a = 1, 3
                        residual(a,i,j) = residual(a,i,j)- &
                            theta_linear*coupling_linear(a,b)*lwork(i,j)
                    end do
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(gstage)) .or. &
            .not. all(ieee_is_finite(residual))) info = 3
    end subroutine form_semilinear_reduced_residual

    subroutine solve_semilinear_reduced_newton(solver,base_op,effective_op,reaction, &
            options,nl_options,t,h,theta_linear,coupling_linear,theta_reaction, &
            coupling_reaction,uold,base,iterate,gstage,residual,correction,work, &
            lwork,stats,info,workspace,start_from_iterate)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: base_op, effective_op
        class(NonlinearReaction2D), intent(inout) :: reaction
        type(Radau2DOptions), intent(in) :: options
        type(RadauNonlinearOptions), intent(in) :: nl_options
        real(dp), intent(in) :: t, h, theta_linear, coupling_linear(3,3)
        real(dp), intent(in) :: theta_reaction, coupling_reaction(3,3)
        real(dp), intent(in) :: uold(solver%Nx,solver%Ny)
        real(dp), intent(in) :: base(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: iterate(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: gstage(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: residual(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: correction(3,solver%Nx,solver%Ny)
        real(dp), intent(inout) :: work(solver%Nx,solver%Ny)
        real(dp), intent(inout) :: lwork(solver%Nx,solver%Ny)
        type(Radau2DStats), intent(inout) :: stats
        integer, intent(out) :: info
        type(SpatialBlockWorkspace), intent(inout) :: workspace
        logical, intent(in), optional :: start_from_iterate

        type(SpatialSolveOptions) :: linear_options
        type(SpatialSolveResult) :: linear_result
        real(dp) :: raw_zero, raw_start, divergence_norm
        logical :: use_start
        real(dp) :: residual_norm, previous_norm, initial_norm, target
        real(dp) :: forcing, ratio, rhs_norm, damping, trial_norm
        real(dp) :: correction_norm, previous_correction_norm, contraction
        real(dp) :: remaining_correction, scale_iterate, scale_base, raw_correction, scale_old
        integer :: k, backtrack, ierr
        logical :: accepted_trial, correction_small

        info = 3
        use_start = .false.
        if (present(start_from_iterate)) use_start = start_from_iterate
        if (use_start) then
            ! CORRECTION keeps the predictor while the zero start is evaluated.
            correction = iterate
            use_start = all(ieee_is_finite(correction))
        end if
        iterate = 0.0_dp
        gstage = 0.0_dp
        residual = 0.0_dp
        if (.not. use_start) correction = 0.0_dp
        call form_semilinear_reduced_residual(solver,base_op,reaction,t,h, &
            theta_linear,coupling_linear,theta_reaction,coupling_reaction, &
            uold,base,iterate,gstage,residual,work,lwork,stats,ierr)
        if (ierr /= 0) then
            info = ierr
            return
        end if
        ! Base and incoming field are immutable throughout this solve.
        scale_base = maxval(abs(base))
        scale_old = 1.0_dp
        if (nl_options%newton_linear_policy == 1) scale_old = max(1.0_dp,maxval(abs(uold)))
        call scaled_nonlinear_residual(residual,iterate,scale_base,residual_norm,rhs_norm,scale_iterate,ierr)
        if (ierr /= 0) return
        target = max(nl_options%newton_atol,min(nl_options%newton_rtol, &
            0.1_dp*options%stage_residual_tol,0.1_dp*options%rtol))
        if (.not. ieee_is_finite(target) .or. target <= 0.0_dp) return
        if (use_start) then
            ! Keep the predictor only if its residual is below the zero start's (max norm, unscaled).
            raw_zero = rhs_norm
            iterate = correction
            call form_semilinear_reduced_residual(solver,base_op,reaction,t,h, &
                theta_linear,coupling_linear,theta_reaction,coupling_reaction, &
                uold,base,iterate,gstage,residual,work,lwork,stats,ierr)
            if (ierr == 5) then
                info = 5
                return
            end if
            raw_start = huge(1.0_dp)
            if (ierr == 0) raw_start = maxval(abs(residual))
            if (raw_start < raw_zero) then
                call scaled_nonlinear_residual(residual,iterate,scale_base,residual_norm,rhs_norm,scale_iterate,ierr)
                if (ierr /= 0) return
                stats%nonlinear_predictor_starts = stats%nonlinear_predictor_starts+1
            else
                iterate = 0.0_dp
                call form_semilinear_reduced_residual(solver,base_op,reaction,t,h, &
                    theta_linear,coupling_linear,theta_reaction,coupling_reaction, &
                    uold,base,iterate,gstage,residual,work,lwork,stats,ierr)
                if (ierr /= 0) then
                    info = ierr
                    return
                end if
                call scaled_nonlinear_residual(residual,iterate,scale_base,residual_norm,rhs_norm,scale_iterate,ierr)
                if (ierr /= 0) return
            end if
            correction = 0.0_dp
        end if
        stats%last_nonlinear_residual = residual_norm
        stats%max_nonlinear_residual = max(stats%max_nonlinear_residual,residual_norm)
        if (residual_norm <= target) then
            info = 0
            return
        end if

        initial_norm = residual_norm
        previous_norm = residual_norm
        previous_correction_norm = huge(1.0_dp)
        do k = 1, nl_options%newton_max_iterations
            if (k == 1) then
                forcing = nl_options%forcing_max
            else
                ratio = residual_norm/max(previous_norm,tiny(1.0_dp))
                forcing = 0.9_dp*ratio**1.5_dp
                forcing = max(nl_options%forcing_min, &
                              min(nl_options%forcing_max,forcing))
            end if
            if (.not. ieee_is_finite(forcing)) return

            residual = -residual
            ! Negation leaves the raw maximum norm unchanged.
            if (.not. ieee_is_finite(rhs_norm)) return
            correction = 0.0_dp
            linear_options = SpatialSolveOptions()
            linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
            linear_options%rtol = min(options%linear_rtol,0.5_dp*forcing, &
                0.1_dp*options%stage_residual_tol,0.1_dp*options%rtol)
            linear_options%atol = min(options%linear_atol,0.5_dp*forcing*rhs_norm)
            if (nl_options%newton_linear_policy == 1) then
                ! Inexact Newton: the forcing term sets the relative target. The absolute target is a tenth of
                ! the smaller of the Newton target (residual scale) and the stage-value check's budget: the
                ! stages rebuilt from the memory differ from Newton's by h*A_R*r, and the check allows
                ! 0.1*stage_residual_tol*max(1,|u|) of it.
                linear_options%rtol = 0.5_dp*forcing
                linear_options%atol = 0.1_dp*min(target*max(scale_iterate,scale_base), &
                    0.1_dp*options%stage_residual_tol*scale_old/ &
                    (h*maxval(sum(abs(AR),dim=2))))
            end if
            linear_options%max_iterations = options%linear_max_iterations
            linear_options%allow_fallback = .false.
            call fast_coupled_general(solver,effective_op,theta_linear, &
                coupling_linear,residual,correction,linear_options,linear_result,workspace)
            stats%nonlinear_linear_solves = stats%nonlinear_linear_solves+1
            stats%coupled_stage_solves = stats%coupled_stage_solves+1
            stats%nonlinear_linear_iterations = stats%nonlinear_linear_iterations+ &
                linear_result%iterations
            stats%coupled_stage_iterations = stats%coupled_stage_iterations+ &
                linear_result%iterations
            if (linear_result%status == SPATIAL_ALLOCATION_FAILURE) then
                info = 4
                return
            end if
            if (linear_result%status /= SPATIAL_SUCCESS .or. &
                .not. linear_result%residual_certified) then
                info = 2
                return
            end if
            if (.not. all(ieee_is_finite(correction))) return

            raw_correction = maxval(abs(correction))
            correction_norm = raw_correction/scale_iterate
            if (.not. ieee_is_finite(correction_norm)) return
            ! A wildly amplified frozen-Jacobian correction is a useful
            ! divergence signal even though the subsequent Armijo test makes
            ! accepted residual norms nonincreasing.
            divergence_norm = correction_norm
            if (nl_options%newton_divergence_scale == 1) then
                ! Scale the correction like the residual, so that a large but ordinary first correction
                ! from the zero start (singular data at t = 0) is not taken for divergence.
                divergence_norm = raw_correction/max(scale_iterate,scale_base)
            end if
            if (divergence_norm > nl_options%divergence_factor* &
                max(target,initial_norm)) then
                info = 3
                return
            end if
            previous_norm = residual_norm
            damping = 1.0_dp
            accepted_trial = .false.
            do backtrack = 0, nl_options%max_backtracks
                iterate = iterate+damping*correction
                call form_semilinear_reduced_residual(solver,base_op,reaction,t,h, &
                    theta_linear,coupling_linear,theta_reaction,coupling_reaction, &
                    uold,base,iterate,gstage,residual,work,lwork,stats,ierr)
                if (ierr == 5) then
                    info = 5
                    return
                else if (ierr == 3) then
                    iterate = iterate-damping*correction
                    if (backtrack >= nl_options%max_backtracks .or. &
                        0.5_dp*damping < nl_options%damping_min) then
                        info = 3
                        return
                    end if
                    damping = 0.5_dp*damping
                    stats%nonlinear_backtracks = stats%nonlinear_backtracks+1
                    cycle
                else if (ierr /= 0) then
                    info = ierr
                    return
                end if
                ! Trial maxima are consumed only on acceptance. Every retry
                ! evaluates the residual and both maxima again.
                call scaled_nonlinear_residual(residual,iterate,scale_base,trial_norm,rhs_norm,scale_iterate,ierr)
                if (ierr /= 0) then
                    iterate = iterate-damping*correction
                else if (trial_norm <= target .or. &
                    trial_norm <= (1.0_dp-nl_options%armijo*damping)*previous_norm) then
                    residual_norm = trial_norm
                    accepted_trial = .true.
                    exit
                else
                    iterate = iterate-damping*correction
                end if
                if (backtrack >= nl_options%max_backtracks .or. &
                    0.5_dp*damping < nl_options%damping_min) exit
                damping = 0.5_dp*damping
                stats%nonlinear_backtracks = stats%nonlinear_backtracks+1
            end do
            if (.not. accepted_trial) then
                info = 3
                return
            end if

            stats%nonlinear_iterations = stats%nonlinear_iterations+1
            stats%last_nonlinear_residual = residual_norm
            stats%max_nonlinear_residual = &
                max(stats%max_nonlinear_residual,residual_norm)
            if (residual_norm > nl_options%divergence_factor*initial_norm) then
                info = 3
                return
            end if

            correction_small = .false.
            if (k == 1) then
                correction_small = correction_norm <= target .or. residual_norm <= target
            else if (previous_correction_norm > 0.0_dp .and. &
                     ieee_is_finite(previous_correction_norm)) then
                contraction = damping*correction_norm/previous_correction_norm
                if (contraction >= 0.0_dp .and. contraction < 1.0_dp) then
                    remaining_correction = contraction/(1.0_dp-contraction)* &
                        damping*correction_norm
                    correction_small = ieee_is_finite(remaining_correction) .and. &
                        remaining_correction <= target
                end if
            end if
            if (residual_norm <= target .and. correction_small) then
                info = 0
                return
            end if
            previous_correction_norm = max(damping*correction_norm,tiny(1.0_dp))
        end do
        info = 3
    end subroutine solve_semilinear_reduced_newton

    logical function general_operator_valid_for_solver(solver, op) result(valid)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: op
        real(dp) :: sqrt_a, sqrt_c, cross_ratio, dx_tolerance, dy_tolerance
        integer :: i, j

        valid = .false.
        if (op%Nx /= solver%Nx .or. op%Ny /= solver%Ny) return
        if (.not. ieee_is_finite(op%dx) .or. .not. ieee_is_finite(op%dy)) return
        if (op%dx <= 0.0_dp .or. op%dy <= 0.0_dp) return
        ! Match the spatial backend exactly so a deterministic grid mismatch
        ! is rejected at adaptive entry rather than after repeated stage solves.
        dx_tolerance = 32.0_dp*epsilon(1.0_dp)*max(abs(op%dx),abs(solver%dx))
        dy_tolerance = 32.0_dp*epsilon(1.0_dp)*max(abs(op%dy),abs(solver%dy))
        if (abs(op%dx-solver%dx) > dx_tolerance .or. &
            abs(op%dy-solver%dy) > dy_tolerance) return
        if (.not. allocated(op%a_coef) .or. .not. allocated(op%b_coef) .or. &
            .not. allocated(op%c_coef) .or. .not. allocated(op%d_coef) .or. &
            .not. allocated(op%e_coef) .or. .not. allocated(op%g_coef)) return
        if (size(op%a_coef,1) /= solver%Nx .or. size(op%a_coef,2) /= solver%Ny .or. &
            size(op%b_coef,1) /= solver%Nx .or. size(op%b_coef,2) /= solver%Ny .or. &
            size(op%c_coef,1) /= solver%Nx .or. size(op%c_coef,2) /= solver%Ny .or. &
            size(op%d_coef,1) /= solver%Nx .or. size(op%d_coef,2) /= solver%Ny .or. &
            size(op%e_coef,1) /= solver%Nx .or. size(op%e_coef,2) /= solver%Ny .or. &
            size(op%g_coef,1) /= solver%Nx .or. size(op%g_coef,2) /= solver%Ny) return
        if (.not. all(ieee_is_finite(op%a_coef)) .or. &
            .not. all(ieee_is_finite(op%b_coef)) .or. &
            .not. all(ieee_is_finite(op%c_coef)) .or. &
            .not. all(ieee_is_finite(op%d_coef)) .or. &
            .not. all(ieee_is_finite(op%e_coef)) .or. &
            .not. all(ieee_is_finite(op%g_coef))) return
        if (any(op%a_coef <= 0.0_dp) .or. any(op%c_coef <= 0.0_dp) .or. &
            any(op%g_coef > 0.0_dp)) return

        ! Enforce positive definiteness of [[a,b],[b,c]] without forming a*c.
        ! The square-root ratio remains reliable when a and c have very
        ! different finite magnitudes, where max-scaling can underflow.
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                sqrt_a = sqrt(op%a_coef(i,j))
                sqrt_c = sqrt(op%c_coef(i,j))
                cross_ratio = abs(op%b_coef(i,j))/max(sqrt_a,sqrt_c)
                if (.not. ieee_is_finite(cross_ratio) .or. &
                    cross_ratio >= min(sqrt_a,sqrt_c)) return
            end do
        end do
        valid = .true.
    end function general_operator_valid_for_solver

    subroutine apply_selected_physical_operator(solver, operator_kind, u, lu, info, &
                                                 diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind
        real(dp), intent(in) :: u(solver%Nx,solver%Ny)
        real(dp), intent(out) :: lu(solver%Nx,solver%Ny)
        integer, intent(out) :: info
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        info = 0
        select case (operator_kind)
        case (RADAU_OPERATOR_VARIABLE)
            if (.not. present(diffusion)) then
                info = 1
                return
            end if
            call apply_diffusion_divergence(solver,diffusion,u,lu)
        case (RADAU_OPERATOR_GENERAL)
            if (.not. present(general_op)) then
                info = 1
                return
            end if
            call gen_op_apply(general_op,u,lu)
        case default
            info = 1
        end select
        if (info == 0 .and. .not. all(ieee_is_finite(lu))) info = 1
    end subroutine apply_selected_physical_operator

    subroutine solve3(a, b, x, info)
        real(dp), intent(in) :: a(3,3), b(3)
        real(dp), intent(out) :: x(3)
        integer, intent(out) :: info
        real(dp) :: aug(3,4), row(4), factor, pivot_scale
        integer :: i, j, k, p

        x = 0.0_dp
        info = 0
        if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b))) then
            info = 1
            return
        end if
        aug(:,1:3) = a
        aug(:,4) = b
        pivot_scale = max(1.0_dp, maxval(abs(a)))
        if (.not. ieee_is_finite(pivot_scale)) then
            info = 1
            return
        end if
        do k = 1, 3
            p = k
            do i = k+1, 3
                if (abs(aug(i,k)) > abs(aug(p,k))) p = i
            end do
            if (abs(aug(p,k)) <= 100.0_dp*spacing(1.0_dp)*pivot_scale) then
                info = 1
                x = 0.0_dp
                return
            end if
            if (p /= k) then
                row = aug(k,:)
                aug(k,:) = aug(p,:)
                aug(p,:) = row
            end if
            do i = k+1, 3
                factor = aug(i,k)/aug(k,k)
                if (.not. ieee_is_finite(factor)) then
                    info = 1
                    return
                end if
                aug(i,k:4) = aug(i,k:4) - factor*aug(k,k:4)
                if (.not. all(ieee_is_finite(aug(i,k:4)))) then
                    info = 1
                    return
                end if
            end do
        end do
        do i = 3, 1, -1
            if (.not. ieee_is_finite(aug(i,i)) .or. &
                abs(aug(i,i)) <= 100.0_dp*spacing(1.0_dp)*pivot_scale) then
                info = 1
                x = 0.0_dp
                return
            end if
            x(i) = aug(i,4)
            do j = i+1, 3
                x(i) = x(i) - aug(i,j)*x(j)
            end do
            x(i) = x(i)/aug(i,i)
            if (.not. ieee_is_finite(x(i))) then
                info = 1
                x = 0.0_dp
                return
            end if
        end do
    end subroutine solve3

    subroutine inverse3(a, ainv, info)
        real(dp), intent(in) :: a(3,3)
        real(dp), intent(out) :: ainv(3,3)
        integer, intent(out) :: info
        real(dp) :: e(3), x(3)
        integer :: j, ierr
        info = 0
        do j = 1, 3
            e = 0.0_dp
            e(j) = 1.0_dp
            call solve3(a, e, x, ierr)
            if (ierr /= 0) then
                info = ierr
                ainv = 0.0_dp
                return
            end if
            ainv(:,j) = x
        end do
        if (.not. all(ieee_is_finite(ainv))) then
            info = 1
            ainv = 0.0_dp
        end if
    end subroutine inverse3

    subroutine prepare_resolvents(gamma, h, rmem, ramem, qmat, info)
        real(dp), intent(in) :: gamma(:), h
        real(dp), intent(out) :: rmem(3,3,size(gamma))
        real(dp), intent(out) :: ramem(3,3,size(gamma))
        real(dp), intent(out) :: qmat(3,3)
        integer, intent(out) :: info
        real(dp) :: m(3,3)
        integer :: l, ierr

        qmat = 0.0_dp
        info = 0
        if (.not. ieee_is_finite(h) .or. h <= 0.0_dp .or. &
            .not. all(ieee_is_finite(gamma)) .or. any(gamma <= 0.0_dp)) then
            info = 1
            return
        end if
        do l = 1, size(gamma)
            m = h*gamma(l)*AR
            if (.not. all(ieee_is_finite(m))) then
                info = 1
                return
            end if
            m(1,1) = m(1,1) + 1.0_dp
            m(2,2) = m(2,2) + 1.0_dp
            m(3,3) = m(3,3) + 1.0_dp
            call inverse3(m, rmem(:,:,l), ierr)
            if (ierr /= 0) then
                info = ierr
                return
            end if
            ramem(:,:,l) = matmul(rmem(:,:,l), AR)
            if (.not. all(ieee_is_finite(ramem(:,:,l)))) then
                info = 1
                return
            end if
        end do
    end subroutine prepare_resolvents

    subroutine weighted_sum_q(ccoef, ramem, qmat, info)
        real(dp), intent(in) :: ccoef(:)
        real(dp), intent(in) :: ramem(3,3,size(ccoef))
        real(dp), intent(out) :: qmat(3,3)
        integer, intent(out) :: info
        real(dp) :: term(3,3)
        integer :: l

        qmat = 0.0_dp
        info = 0
        if (.not. all(ieee_is_finite(ccoef)) .or. &
            .not. all(ieee_is_finite(ramem))) then
            info = 1
            return
        end if
        do l = 1, size(ccoef)
            term = ccoef(l)*ramem(:,:,l)
            if (.not. all(ieee_is_finite(term))) then
                info = 1
                qmat = 0.0_dp
                return
            end if
            qmat = qmat + term
            if (.not. all(ieee_is_finite(qmat))) then
                info = 1
                qmat = 0.0_dp
                return
            end if
        end do
    end subroutine weighted_sum_q

    function logaddexp_binary64(logx, logy) result(value)
        real(dp), intent(in) :: logx, logy
        real(dp) :: value, upper, lower

        if (logx <= -0.5_dp*huge(1.0_dp)) then
            value = logy
            return
        end if
        if (logy <= -0.5_dp*huge(1.0_dp)) then
            value = logx
            return
        end if
        upper = max(logx,logy)
        lower = min(logx,logy)
        value = upper+log(1.0_dp+exp(lower-upper))
    end function logaddexp_binary64

    subroutine subdiffusive_temporal_bound(prefactor, h, alpha, value, info)
        real(dp), intent(in) :: prefactor, h, alpha
        real(dp), intent(out) :: value
        integer, intent(out) :: info
        real(dp) :: log_value, log_tiny, log_huge

        value = 0.0_dp
        info = 0
        if (.not. ieee_is_finite(prefactor) .or. prefactor < 0.0_dp .or. &
            .not. ieee_is_finite(h) .or. h < 0.0_dp .or. &
            .not. ieee_is_finite(alpha) .or. alpha <= 0.0_dp .or. alpha >= 1.0_dp) then
            info = 1
            return
        end if
        if (prefactor <= 0.0_dp .or. h <= 0.0_dp) return
        log_tiny = log(tiny(1.0_dp))
        log_huge = log(huge(1.0_dp))
        log_value = log(prefactor)+(4.0_dp+alpha)*log(h)
        if (.not. ieee_is_finite(log_value) .or. log_value > log_huge) then
            info = 1
            value = huge(1.0_dp)
        else if (log_value < log_tiny) then
            ! A smallest-normal return is a conservative binary64 readout for
            ! every positive subnormal exact value.
            value = tiny(1.0_dp)
        else
            value = exp(log_value)
            if (.not. ieee_is_finite(value) .or. value <= 0.0_dp) then
                info = 1
                value = huge(1.0_dp)
            else
                value = nearest(value,1.0_dp)
                if (.not. ieee_is_finite(value)) then
                    info = 1
                    value = huge(1.0_dp)
                end if
            end if
        end if
    end subroutine subdiffusive_temporal_bound

    subroutine radau5_subdiffusive_certificate_cap(alpha, horizon, weights, rates, &
        forcing_d5_mass_bound, forcing_d6_mass_bound, temporal_budget, result, info)
        real(dp), intent(in) :: alpha, horizon
        real(dp), intent(in) :: weights(:), rates(:)
        real(dp), intent(in) :: forcing_d5_mass_bound, forcing_d6_mass_bound
        real(dp), intent(in) :: temporal_budget
        type(RadauCertificateCapResult), intent(out) :: result
        integer, intent(out) :: info
        real(dp), parameter :: theta_r = 854117.0_dp/270000000.0_dp+ &
            89.0_dp*sq6/360000.0_dp
        real(dp) :: log_prefix, log_tail, log_term, log_candidate
        real(dp) :: log_measure, log_weighted_forcing, log_prefactor
        real(dp) :: log_huge, log_tiny, gamma_value, coefficient5, coefficient6
        real(dp) :: trial_cap, trial_bound
        logical :: have_prefix, have_tail, have_forcing
        integer :: j, l, bound_info, shrink_count

        result = RadauCertificateCapResult()
        info = RADAU_BAD_INPUT
        if (.not. ieee_is_finite(alpha) .or. alpha <= 0.0_dp .or. alpha >= 1.0_dp .or. &
            .not. ieee_is_finite(horizon) .or. horizon < 0.0_dp .or. &
            .not. ieee_is_finite(forcing_d5_mass_bound) .or. &
            forcing_d5_mass_bound < 0.0_dp .or. &
            .not. ieee_is_finite(forcing_d6_mass_bound) .or. &
            forcing_d6_mass_bound < 0.0_dp .or. &
            .not. ieee_is_finite(temporal_budget) .or. &
            temporal_budget < tiny(1.0_dp) .or. &
            size(weights) < 1 .or. size(rates) /= size(weights)) return
        if (.not. all(ieee_is_finite(weights)) .or. any(weights <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(rates)) .or. any(rates <= 0.0_dp)) return

        ! The breakpoint formula is the smallest constant for this fixed
        ! finite SOE.  Log-sum-exp avoids overflow in c_l/gamma_l and in rate
        ! powers; duplicate and unsorted rates need no special treatment.
        log_measure = -huge(1.0_dp)
        do j = 1, size(weights)
            log_prefix = -huge(1.0_dp)
            log_tail = -huge(1.0_dp)
            have_prefix = .false.
            have_tail = .false.
            do l = 1, size(weights)
                if (rates(l) <= rates(j)) then
                    log_term = log(weights(l))
                    if (have_prefix) then
                        log_prefix = logaddexp_binary64(log_prefix,log_term)
                    else
                        log_prefix = log_term
                        have_prefix = .true.
                    end if
                end if
                if (rates(l) >= rates(j)) then
                    log_term = log(weights(l))-log(rates(l))
                    if (have_tail) then
                        log_tail = logaddexp_binary64(log_tail,log_term)
                    else
                        log_tail = log_term
                        have_tail = .true.
                    end if
                end if
            end do
            if (.not. have_prefix .or. .not. have_tail) return
            log_candidate = (alpha-1.0_dp)*log(rates(j))+log_prefix
            log_measure = max(log_measure,log_candidate)
            log_candidate = alpha*log(rates(j))+log_tail
            log_measure = max(log_measure,log_candidate)
        end do
        log_huge = log(huge(1.0_dp))
        log_tiny = log(tiny(1.0_dp))
        if (.not. ieee_is_finite(log_measure) .or. log_measure > log_huge) return
        if (log_measure < log_tiny) then
            result%measure_constant = tiny(1.0_dp)
        else
            result%measure_constant = exp(log_measure)
            if (.not. ieee_is_finite(result%measure_constant) .or. &
                result%measure_constant <= 0.0_dp) return
            result%measure_constant = nearest(result%measure_constant,1.0_dp)
            if (.not. ieee_is_finite(result%measure_constant)) return
        end if

        gamma_value = gamma(2.0_dp-alpha)
        if (.not. ieee_is_finite(gamma_value) .or. gamma_value <= 0.0_dp) return
        coefficient5 = 11.0_dp/1200.0_dp+ &
            7.0_dp*gamma_value/(2250.0_dp*alpha)+ &
            7.0_dp*exp((4.0_dp-alpha)*log(2.0_dp))*gamma_value/ &
                (36000.0_dp*exp(1.0_dp)*(1.0_dp-alpha))
        coefficient6 = 4.0_dp*gamma_value*theta_r/alpha
        if (.not. ieee_is_finite(coefficient5) .or. coefficient5 <= 0.0_dp .or. &
            .not. ieee_is_finite(coefficient6) .or. coefficient6 <= 0.0_dp) return
        result%d5_coefficient = nearest(coefficient5,1.0_dp)
        result%d6_coefficient = nearest(coefficient6,1.0_dp)
        if (.not. ieee_is_finite(result%d5_coefficient) .or. &
            .not. ieee_is_finite(result%d6_coefficient)) return

        if (horizon <= 0.0_dp) then
            result%constructed = .true.
            info = RADAU_SUCCESS
            return
        end if

        log_weighted_forcing = -huge(1.0_dp)
        have_forcing = .false.
        if (forcing_d5_mass_bound > 0.0_dp) then
            log_term = log(result%d5_coefficient)+log(horizon)+ &
                log(forcing_d5_mass_bound)
            log_weighted_forcing = log_term
            have_forcing = .true.
        end if
        if (forcing_d6_mass_bound > 0.0_dp) then
            log_term = log(result%d6_coefficient)+2.0_dp*log(horizon)+ &
                log(forcing_d6_mass_bound)
            if (have_forcing) then
                log_weighted_forcing = &
                    logaddexp_binary64(log_weighted_forcing,log_term)
            else
                log_weighted_forcing = log_term
                have_forcing = .true.
            end if
        end if
        if (.not. have_forcing) then
            result%h_max = horizon
            result%constructed = .true.
            info = RADAU_SUCCESS
            return
        end if

        log_prefactor = log(result%measure_constant)+log_weighted_forcing
        if (.not. ieee_is_finite(log_prefactor) .or. log_prefactor > log_huge) return
        if (log_prefactor < log_tiny) then
            result%temporal_prefactor = tiny(1.0_dp)
        else
            result%temporal_prefactor = exp(log_prefactor)
            if (.not. ieee_is_finite(result%temporal_prefactor) .or. &
                result%temporal_prefactor <= 0.0_dp) return
            result%temporal_prefactor = nearest(result%temporal_prefactor,1.0_dp)
            if (.not. ieee_is_finite(result%temporal_prefactor)) return
        end if

        call subdiffusive_temporal_bound(result%temporal_prefactor,horizon,alpha, &
            trial_bound,bound_info)
        if (bound_info /= 0) return
        if (trial_bound <= temporal_budget) then
            trial_cap = horizon
        else
            log_prefactor = (log(temporal_budget)- &
                log(result%temporal_prefactor))/(4.0_dp+alpha)
            if (.not. ieee_is_finite(log_prefactor) .or. log_prefactor < log_tiny) return
            trial_cap = exp(log_prefactor)
            if (.not. ieee_is_finite(trial_cap) .or. trial_cap <= 0.0_dp) return
            trial_cap = nearest(min(horizon,trial_cap),-1.0_dp)
            if (.not. ieee_is_finite(trial_cap) .or. trial_cap <= 0.0_dp) return
            call subdiffusive_temporal_bound(result%temporal_prefactor,trial_cap,alpha, &
                trial_bound,bound_info)
            if (bound_info /= 0) return
        end if
        shrink_count = 0
        do while (trial_bound > temporal_budget .and. shrink_count < 64)
            trial_cap = nearest(trial_cap,-1.0_dp)
            if (trial_cap <= 0.0_dp) return
            call subdiffusive_temporal_bound(result%temporal_prefactor,trial_cap,alpha, &
                trial_bound,bound_info)
            if (bound_info /= 0) return
            shrink_count = shrink_count+1
        end do
        if (trial_bound > temporal_budget) return

        result%h_max = trial_cap
        result%bound_at_h_max = trial_bound
        result%constructed = .true.
        info = RADAU_SUCCESS
    end subroutine radau5_subdiffusive_certificate_cap

    subroutine safe_norm2(a, value, info)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: value
        integer, intent(out) :: info
        real(dp) :: scale, ssq, ax
        integer :: i, j

        value = 0.0_dp
        info = 0
        scale = 0.0_dp
        ssq = 1.0_dp
        do j = 1, size(a,2)
            do i = 1, size(a,1)
                if (.not. ieee_is_finite(a(i,j))) then
                    info = 1
                    return
                end if
                ax = abs(a(i,j))
                if (ax > 0.0_dp) then
                    if (scale < ax) then
                        ssq = 1.0_dp + ssq*(scale/ax)**2
                        scale = ax
                    else
                        ssq = ssq + (ax/scale)**2
                    end if
                    if (.not. ieee_is_finite(ssq)) then
                        info = 1
                        return
                    end if
                end if
            end do
        end do
        if (scale > 0.0_dp) value = scale*sqrt(ssq)
        if (.not. ieee_is_finite(value)) then
            info = 1
            value = huge(1.0_dp)
        end if
    end subroutine safe_norm2

    subroutine weighted_lassq_update(x, weight, scale, ssq, info)
        real(dp), intent(in) :: x, weight
        real(dp), intent(inout) :: scale, ssq
        integer, intent(inout) :: info
        real(dp) :: ax

        if (info /= 0) return
        if (.not. ieee_is_finite(x) .or. .not. ieee_is_finite(weight) .or. &
            weight <= 0.0_dp) then
            info = 1
            return
        end if
        ax = sqrt(weight)*abs(x)
        if (.not. ieee_is_finite(ax)) then
            info = 1
            return
        end if
        if (ax <= 0.0_dp) return
        if (scale < ax) then
            ssq = 1.0_dp + ssq*(scale/ax)**2
            scale = ax
        else
            ssq = ssq + (ax/scale)**2
        end if
        if (.not. ieee_is_finite(ssq)) info = 1
    end subroutine weighted_lassq_update

    subroutine memory_observation_factor(weights, value, info)
        real(dp), intent(in) :: weights(:)
        real(dp), intent(out) :: value
        integer, intent(out) :: info
        real(dp) :: scale, ssq
        integer :: l

        value = huge(1.0_dp)
        info = 0
        scale = 0.0_dp
        ssq = 1.0_dp
        do l = 1, size(weights)
            call weighted_lassq_update(1.0_dp,weights(l),scale,ssq,info)
            if (info /= 0) return
        end do
        if (scale > 0.0_dp) then
            value = scale*sqrt(ssq)
        else
            value = 0.0_dp
        end if
        if (.not. ieee_is_finite(value) .or. value <= 0.0_dp) then
            info = 1
            value = huge(1.0_dp)
        end if
    end subroutine memory_observation_factor

    subroutine augmented_energy_norm(solver, u, z, include_u, value, info, diffusion)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: u(solver%Nx,solver%Ny)
        real(dp), intent(in) :: z(solver%n_exp,solver%Nx,solver%Ny)
        logical, intent(in) :: include_u
        real(dp), intent(out) :: value
        integer, intent(out) :: info
        real(dp), intent(in), optional :: diffusion(solver%Nx,solver%Ny)
        real(dp) :: scale, ssq, mu, nu, beta, face_weight
        integer :: i, j, l

        value = huge(1.0_dp)
        info = 0
        scale = 0.0_dp
        ssq = 1.0_dp
        if (.not. all(ieee_is_finite(z)) .or. &
            .not. all(ieee_is_finite(solver%c_coef)) .or. &
            any(solver%c_coef <= 0.0_dp)) then
            info = 1
            return
        end if
        if (include_u) then
            if (.not. all(ieee_is_finite(u))) then
                info = 1
                return
            end if
            if (present(diffusion)) then
                if (.not. all(ieee_is_finite(diffusion)) .or. &
                    any(diffusion <= 0.0_dp)) then
                    info = 1
                    return
                end if
                ! Positive face-flux form of -<u,L_D u>.  This is the same
                ! conservative discretisation used by apply_diffusion_divergence,
                ! but avoids cancellation in the energy evaluation.
                do j = 1, solver%Ny
                    call weighted_lassq_update(u(1,j),diffusion(1,j)/solver%dx**2, &
                                               scale,ssq,info)
                    if (info /= 0) return
                    do i = 1, solver%Nx-1
                        face_weight = (0.5_dp*diffusion(i,j)+ &
                                       0.5_dp*diffusion(i+1,j))/solver%dx**2
                        call weighted_lassq_update(u(i+1,j)-u(i,j),face_weight, &
                                                   scale,ssq,info)
                        if (info /= 0) return
                    end do
                    call weighted_lassq_update(u(solver%Nx,j), &
                                               diffusion(solver%Nx,j)/solver%dx**2, &
                                               scale,ssq,info)
                    if (info /= 0) return
                end do
                do i = 1, solver%Nx
                    call weighted_lassq_update(u(i,1),diffusion(i,1)/solver%dy**2, &
                                               scale,ssq,info)
                    if (info /= 0) return
                    do j = 1, solver%Ny-1
                        face_weight = (0.5_dp*diffusion(i,j)+ &
                                       0.5_dp*diffusion(i,j+1))/solver%dy**2
                        call weighted_lassq_update(u(i,j+1)-u(i,j),face_weight, &
                                                   scale,ssq,info)
                        if (info /= 0) return
                    end do
                    call weighted_lassq_update(u(i,solver%Ny), &
                                               diffusion(i,solver%Ny)/solver%dy**2, &
                                               scale,ssq,info)
                    if (info /= 0) return
                end do
            else
                do j = 1, solver%Ny
                    nu = 4.0_dp/solver%dy**2 * &
                         sin(real(j,dp)*PI/real(2*(solver%Ny+1),dp))**2
                    do i = 1, solver%Nx
                        mu = 4.0_dp/solver%dx**2 * &
                             sin(real(i,dp)*PI/real(2*(solver%Nx+1),dp))**2
                        beta = mu+nu
                        call weighted_lassq_update(u(i,j),beta,scale,ssq,info)
                        if (info /= 0) return
                    end do
                end do
            end if
        end if
        do l = 1, solver%n_exp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    call weighted_lassq_update(z(l,i,j),solver%c_coef(l), &
                                               scale,ssq,info)
                    if (info /= 0) return
                end do
            end do
        end do
        if (scale <= 0.0_dp) then
            value = 0.0_dp
        else
            value = scale*sqrt(ssq)
        end if
        if (.not. ieee_is_finite(value)) then
            info = 1
            value = huge(1.0_dp)
        end if
    end subroutine augmented_energy_norm

    subroutine augmented_energy_error(solver, options, uold, unew, eu, &
                                      zold, znew, ez, err_energy, info, diffusion)
        type(FracPDESolver2D), intent(in) :: solver
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: uold(solver%Nx,solver%Ny)
        real(dp), intent(in) :: unew(solver%Nx,solver%Ny)
        real(dp), intent(in) :: eu(solver%Nx,solver%Ny)
        real(dp), intent(in) :: zold(solver%n_exp,solver%Nx,solver%Ny)
        real(dp), intent(in) :: znew(solver%n_exp,solver%Nx,solver%Ny)
        real(dp), intent(in) :: ez(solver%n_exp,solver%Nx,solver%Ny)
        real(dp), intent(out) :: err_energy
        integer, intent(out) :: info
        real(dp), intent(in), optional :: diffusion(solver%Nx,solver%Ny)
        real(dp) :: norm_old, norm_new, norm_error, energy_scale
        logical :: include_u
        integer :: ierr

        err_energy = huge(1.0_dp)
        info = 0
        include_u = solver%alpha_val > 1.0_dp
        call augmented_energy_norm(solver,uold,zold,include_u,norm_old,ierr,diffusion)
        if (ierr /= 0) then
            info = ierr
            return
        end if
        call augmented_energy_norm(solver,unew,znew,include_u,norm_new,ierr,diffusion)
        if (ierr /= 0) then
            info = ierr
            return
        end if
        call augmented_energy_norm(solver,eu,ez,include_u,norm_error,ierr,diffusion)
        if (ierr /= 0) then
            info = ierr
            return
        end if
        energy_scale = options%atol_energy + &
                       options%rtol_energy*max(norm_old,norm_new)
        if (.not. ieee_is_finite(energy_scale) .or. energy_scale <= 0.0_dp) then
            info = 1
            return
        end if
        err_energy = norm_error/energy_scale
        if (.not. ieee_is_finite(err_energy)) then
            info = 1
            err_energy = huge(1.0_dp)
        end if
    end subroutine augmented_energy_error

    subroutine rejected_step_proposal(h, remaining, h_min, proposal, &
                                      consecutive_rejects, max_rejects, h_next, retry)
        real(dp), intent(in) :: h, remaining, h_min, proposal
        integer, intent(in) :: consecutive_rejects, max_rejects
        real(dp), intent(out) :: h_next
        logical, intent(out) :: retry
        real(dp) :: floor_h, roundoff_guard

        floor_h = min(h_min,remaining)
        roundoff_guard = 10.0_dp*spacing(h)
        retry = .false.
        h_next = h
        if (.not. ieee_is_finite(h) .or. .not. ieee_is_finite(proposal)) return
        if (floor_h <= 0.0_dp .or. .not. ieee_is_finite(floor_h)) return
        if (consecutive_rejects >= max_rejects) return
        if (h <= floor_h + roundoff_guard) return
        h_next = max(floor_h,min(proposal,h))
        if (h_next >= h-roundoff_guard) return
        retry = .true.
    end subroutine rejected_step_proposal

    subroutine attempt_subdiff(obs,solver, h, stage_residual, info, workspace, &
                               measure_certificate, stage_value_residual, &
                               endpoint_mismatch)
        type(StageObservation), intent(inout) :: obs
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: h
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        logical, intent(in) :: measure_certificate
        real(dp), intent(out) :: stage_value_residual, endpoint_mismatch

        real(dp), pointer, contiguous :: u0hat(:,:), uold(:,:), unew(:,:), eu(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fhat(:,:,:), rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: kz(:,:), zinc(:,:), rhs_err(:), denom_err(:)
        real(dp) :: qmat(3,3), gmat(3,3), dvec(3), svec(3), base(3), &
                    fs(3), one(3), ktmp(3), asvec(3), expected, ystage
        real(dp) :: ustage_vector(3), expected_vector(3), stage_value_vector(3)
        real(dp) :: mu, nu, lambda, us, sigma_err, sum_err, serr, aerr
        real(dp) :: res_scale, local_res, term_scalar, coupling_denom
        real(dp) :: certificate_scale, certificate_ssq, mismatch_scale, mismatch_ssq
        real(dp) :: mass_scale, mismatch_value
        integer :: i, j, l, s, ierr, norm_info

        info = 0
        stage_residual = huge(1.0_dp)
        stage_value_residual = 0.0_dp
        endpoint_mismatch = 0.0_dp
        obs%trial = 0.0_dp
        obs%trial_low = 0.0_dp
        if (.not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.false., &
                                      .false.)) then
            info = 4
            return
        end if
        u0hat => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        fhat => workspace%fstage
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        rmem => workspace%rmem
        ramem => workspace%ramem
        kz => workspace%modal_stagebank(:,:,1)
        zinc => workspace%modal_stagebank(:,:,2)
        rhs_err => workspace%modal_scalarbank(:,1)
        denom_err => workspace%modal_scalarbank(:,2)
        if (.not. all(ieee_is_finite(u0hat)) .or. &
            .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fhat))) then
            info = 3
            goto 900
        end if
        call prepare_resolvents(solver%gam_coef, h, rmem, ramem, qmat, ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        call weighted_sum_q(solver%c_coef, ramem, qmat, ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        aerr = U1/h
        denom_err = aerr + solver%gam_coef
        if (.not. ieee_is_finite(aerr) .or. &
            .not. all(ieee_is_finite(denom_err)) .or. any(denom_err <= 0.0_dp)) then
            info = 3
            goto 900
        end if
        sigma_err = sum(solver%c_coef/denom_err)
        if (.not. ieee_is_finite(sigma_err)) then
            info = 3
            goto 900
        end if
        one = 1.0_dp
        stage_residual = 0.0_dp
        certificate_scale = 0.0_dp
        certificate_ssq = 1.0_dp
        mismatch_scale = 0.0_dp
        mismatch_ssq = 1.0_dp
        mass_scale = sqrt(solver%dx)*sqrt(solver%dy)
        norm_info = 0
        if (measure_certificate .and. &
            (.not. ieee_is_finite(mass_scale) .or. mass_scale <= 0.0_dp)) then
            info = 3
            goto 900
        end if

        do j = 1, solver%Ny
            nu = 4.0_dp/solver%dy**2 * &
                 sin(real(j,dp)*PI/real(2*(solver%Ny+1),dp))**2
            if (.not. ieee_is_finite(nu)) then
                info = 3
                goto 900
            end if
            do i = 1, solver%Nx
                mu = 4.0_dp/solver%dx**2 * &
                     sin(real(i,dp)*PI/real(2*(solver%Nx+1),dp))**2
                lambda = -(mu+nu)
                fs = fhat(2:4,i,j)
                us = u0hat(i,j) + dot_product(solver%c_coef,zold(:,i,j))
                if (.not. ieee_is_finite(mu) .or. .not. ieee_is_finite(lambda) .or. &
                    .not. all(ieee_is_finite(fs)) .or. .not. ieee_is_finite(us)) then
                    info = 3
                    goto 900
                end if
                dvec = 0.0_dp
                do l = 1, solver%n_exp
                    base = (-solver%gam_coef(l)*zold(l,i,j) + lambda*us)*one + fs
                    kz(:,l) = matmul(rmem(:,:,l),base)
                    if (.not. all(ieee_is_finite(base)) .or. &
                        .not. all(ieee_is_finite(kz(:,l)))) then
                        info = 3
                        goto 900
                    end if
                    ktmp = solver%c_coef(l)*kz(:,l)
                    if (.not. all(ieee_is_finite(ktmp))) then
                        info = 3
                        goto 900
                    end if
                    dvec = dvec + ktmp
                    if (.not. all(ieee_is_finite(dvec))) then
                        info = 3
                        goto 900
                    end if
                end do
                gmat = -h*lambda*qmat
                if (.not. all(ieee_is_finite(gmat))) then
                    info = 3
                    goto 900
                end if
                gmat(1,1)=gmat(1,1)+1.0_dp
                gmat(2,2)=gmat(2,2)+1.0_dp
                gmat(3,3)=gmat(3,3)+1.0_dp
                call solve3(gmat,dvec,svec,ierr)
                if (ierr /= 0) then
                    info = 2
                    goto 900
                end if
                asvec = matmul(AR,svec)
                if (.not. all(ieee_is_finite(asvec))) then
                    info = 3
                    goto 900
                end if
                do l = 1, solver%n_exp
                    base = (-solver%gam_coef(l)*zold(l,i,j) + lambda*us)*one + fs &
                           + h*lambda*asvec
                    ktmp = matmul(rmem(:,:,l),base)
                    kz(:,l) = ktmp
                    zinc(:,l) = h*matmul(AR,ktmp)
                    if (.not. all(ieee_is_finite(base)) .or. &
                        .not. all(ieee_is_finite(ktmp)) .or. &
                        .not. all(ieee_is_finite(zinc(:,l)))) then
                        info = 3
                        goto 900
                    end if
                    znew(l,i,j) = zold(l,i,j) + h*dot_product(bR,kz(:,l))
                    rhs_err(l) = -solver%gam_coef(l)*zold(l,i,j) + lambda*us + fhat(1,i,j) &
                               + dot_product(DD,zinc(:,l))/h
                    if (.not. ieee_is_finite(znew(l,i,j)) .or. &
                        .not. ieee_is_finite(rhs_err(l))) then
                        info = 3
                        goto 900
                    end if
                end do
                unew(i,j) = u0hat(i,j) + dot_product(solver%c_coef,znew(:,i,j))
                if (.not. ieee_is_finite(unew(i,j))) then
                    info = 3
                    goto 900
                end if
                sum_err = 0.0_dp
                do l = 1, solver%n_exp
                    term_scalar = solver%c_coef(l)*rhs_err(l)/denom_err(l)
                    sum_err = sum_err + term_scalar
                    if (.not. ieee_is_finite(term_scalar) .or. &
                        .not. ieee_is_finite(sum_err)) then
                        info = 3
                        goto 900
                    end if
                end do
                coupling_denom = 1.0_dp-lambda*sigma_err
                if (.not. ieee_is_finite(coupling_denom) .or. &
                    abs(coupling_denom) <= tiny(1.0_dp)) then
                    info = 3
                    goto 900
                end if
                serr = sum_err/coupling_denom
                eu(i,j) = serr
                do l = 1, solver%n_exp
                    ez(l,i,j) = (rhs_err(l)+lambda*serr)/denom_err(l)
                end do
                if (.not. ieee_is_finite(serr) .or. &
                    .not. all(ieee_is_finite(ez(:,i,j)))) then
                    info = 3
                    goto 900
                end if

                ustage_vector = u0hat(i,j)
                do s = 1, 3
                    do l = 1, solver%n_exp
                        ustage_vector(s) = ustage_vector(s)+ &
                            solver%c_coef(l)*(zold(l,i,j)+zinc(s,l))
                        if (.not. ieee_is_finite(ustage_vector(s))) then
                            info = 3
                            goto 900
                        end if
                    end do
                end do
                if (associated(obs%weights)) &
                    call observation_add(obs%trial,obs%trial_low,obs%weights(i,j)*ustage_vector)
                do l = 1, solver%n_exp
                    expected_vector = 0.0_dp
                    do s = 1, 3
                        ystage = zold(l,i,j)+zinc(s,l)
                        expected = -solver%gam_coef(l)*ystage + &
                                   lambda*ustage_vector(s) + fs(s)
                        expected_vector(s) = expected
                        if (.not. ieee_is_finite(ystage) .or. &
                            .not. ieee_is_finite(expected)) then
                            info = 3
                            goto 900
                        end if
                        res_scale = max(1.0_dp,abs(kz(s,l)),abs(expected))
                        local_res = abs(kz(s,l)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                    if (measure_certificate) then
                        ! Evaluate the original stage-value equation directly:
                        ! R = (Z_stage-Z_old)-h*A*F(Z_stage).  Reconstruct and
                        ! subtract each rounded stage explicitly so that this
                        ! includes both reconstruction and subtraction roundoff.
                        do s = 1, 3
                            ystage = zold(l,i,j)+zinc(s,l)
                            stage_value_vector(s) = (ystage-zold(l,i,j))- &
                                h*dot_product(AR(s,:),expected_vector)
                        end do
                        do s = 1, 3
                            call weighted_lassq_update(mass_scale*stage_value_vector(s), &
                                solver%c_coef(l),certificate_scale, &
                                certificate_ssq,norm_info)
                        end do
                        mismatch_value = znew(l,i,j)-(zold(l,i,j)+zinc(3,l))
                        call weighted_lassq_update(mass_scale*mismatch_value, &
                            solver%c_coef(l),mismatch_scale, &
                            mismatch_ssq,norm_info)
                        if (norm_info /= 0) then
                            info = 3
                            goto 900
                        end if
                    end if
                end do
            end do
        end do
        if (measure_certificate) then
            if (certificate_scale > 0.0_dp) &
                stage_value_residual = certificate_scale*sqrt(certificate_ssq)
            if (mismatch_scale > 0.0_dp) &
                endpoint_mismatch = mismatch_scale*sqrt(mismatch_ssq)
            if (.not. ieee_is_finite(stage_value_residual) .or. &
                .not. ieee_is_finite(endpoint_mismatch)) then
                info = 3
                goto 900
            end if
        end if
        info = 0
900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
            if (measure_certificate) then
                stage_value_residual = huge(1.0_dp)
                endpoint_mismatch = huge(1.0_dp)
            end if
        end if
    end subroutine attempt_subdiff

    subroutine attempt_diffwave(solver, h, stage_residual, info, workspace)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(in) :: h
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace

        real(dp), pointer, contiguous :: u1hat(:,:), uold(:,:), unew(:,:), eu(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fhat(:,:,:), rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: kz(:,:), zinc(:,:), rhs_err(:), denom_err(:)
        real(dp) :: qmat(3,3), gmat(3,3), dvec(3), ku(3), zuinc(3), &
                    base(3), fs(3), one(3), ktmp(3), aku(3), stage_rhs(3), &
                    rhsu, expected, ystage, ustage, vstage
        real(dp) :: mu, nu, lambda, vn, sigma_err, sum_err, aerr
        real(dp) :: res_scale, local_res, term_scalar, coupling_denom
        integer :: i, j, l, s, ierr

        info = 0
        stage_residual = huge(1.0_dp)
        if (.not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.true., &
                                      .false.)) then
            info = 4
            return
        end if
        u1hat => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        fhat => workspace%fstage
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        rmem => workspace%rmem
        ramem => workspace%ramem
        kz => workspace%modal_stagebank(:,:,1)
        zinc => workspace%modal_stagebank(:,:,2)
        rhs_err => workspace%modal_scalarbank(:,1)
        denom_err => workspace%modal_scalarbank(:,2)
        if (.not. all(ieee_is_finite(u1hat)) .or. &
            .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fhat))) then
            info = 3
            goto 900
        end if
        call prepare_resolvents(solver%gam_coef,h,rmem,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        call weighted_sum_q(solver%c_coef,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        aerr = U1/h
        denom_err = aerr + solver%gam_coef
        if (.not. ieee_is_finite(aerr) .or. &
            .not. all(ieee_is_finite(denom_err)) .or. any(denom_err <= 0.0_dp)) then
            info = 3
            goto 900
        end if
        sigma_err = sum(solver%c_coef/denom_err)
        if (.not. ieee_is_finite(sigma_err)) then
            info = 3
            goto 900
        end if
        one = 1.0_dp
        stage_residual = 0.0_dp

        do j = 1, solver%Ny
            nu = 4.0_dp/solver%dy**2 * &
                 sin(real(j,dp)*PI/real(2*(solver%Ny+1),dp))**2
            if (.not. ieee_is_finite(nu)) then
                info = 3
                goto 900
            end if
            do i = 1, solver%Nx
                mu = 4.0_dp/solver%dx**2 * &
                     sin(real(i,dp)*PI/real(2*(solver%Nx+1),dp))**2
                lambda = -(mu+nu)
                fs = fhat(2:4,i,j)
                vn = u1hat(i,j) + dot_product(solver%c_coef,zold(:,i,j))
                if (.not. ieee_is_finite(mu) .or. .not. ieee_is_finite(lambda) .or. &
                    .not. all(ieee_is_finite(fs)) .or. .not. ieee_is_finite(vn)) then
                    info = 3
                    goto 900
                end if
                dvec = 0.0_dp
                do l = 1, solver%n_exp
                    base = (-solver%gam_coef(l)*zold(l,i,j)+lambda*uold(i,j))*one + fs
                    kz(:,l) = matmul(rmem(:,:,l),base)
                    if (.not. all(ieee_is_finite(base)) .or. &
                        .not. all(ieee_is_finite(kz(:,l)))) then
                        info = 3
                        goto 900
                    end if
                    ktmp = solver%c_coef(l)*kz(:,l)
                    if (.not. all(ieee_is_finite(ktmp))) then
                        info = 3
                        goto 900
                    end if
                    dvec = dvec + ktmp
                    if (.not. all(ieee_is_finite(dvec))) then
                        info = 3
                        goto 900
                    end if
                end do
                gmat = -h*h*lambda*matmul(AR,qmat)
                if (.not. all(ieee_is_finite(gmat))) then
                    info = 3
                    goto 900
                end if
                gmat(1,1)=gmat(1,1)+1.0_dp
                gmat(2,2)=gmat(2,2)+1.0_dp
                gmat(3,3)=gmat(3,3)+1.0_dp
                stage_rhs = vn*one+h*matmul(AR,dvec)
                if (.not. all(ieee_is_finite(stage_rhs))) then
                    info = 3
                    goto 900
                end if
                call solve3(gmat,stage_rhs,ku,ierr)
                if (ierr /= 0) then
                    info = 2
                    goto 900
                end if
                aku = matmul(AR,ku)
                zuinc = h*aku
                if (.not. all(ieee_is_finite(aku)) .or. &
                    .not. all(ieee_is_finite(zuinc))) then
                    info = 3
                    goto 900
                end if
                do l = 1, solver%n_exp
                    base = (-solver%gam_coef(l)*zold(l,i,j)+lambda*uold(i,j))*one + fs &
                           + h*lambda*aku
                    ktmp = matmul(rmem(:,:,l),base)
                    kz(:,l) = ktmp
                    zinc(:,l) = h*matmul(AR,ktmp)
                    if (.not. all(ieee_is_finite(base)) .or. &
                        .not. all(ieee_is_finite(ktmp)) .or. &
                        .not. all(ieee_is_finite(zinc(:,l)))) then
                        info = 3
                        goto 900
                    end if
                    znew(l,i,j) = zold(l,i,j)+h*dot_product(bR,kz(:,l))
                    rhs_err(l) = -solver%gam_coef(l)*zold(l,i,j)+lambda*uold(i,j)+fhat(1,i,j) &
                               + dot_product(DD,zinc(:,l))/h
                    if (.not. ieee_is_finite(znew(l,i,j)) .or. &
                        .not. ieee_is_finite(rhs_err(l))) then
                        info = 3
                        goto 900
                    end if
                end do
                unew(i,j) = uold(i,j)+h*dot_product(bR,ku)
                rhsu = vn + dot_product(DD,zuinc)/h
                if (.not. ieee_is_finite(unew(i,j)) .or. .not. ieee_is_finite(rhsu)) then
                    info = 3
                    goto 900
                end if
                sum_err = 0.0_dp
                do l = 1, solver%n_exp
                    term_scalar = solver%c_coef(l)*rhs_err(l)/denom_err(l)
                    sum_err = sum_err + term_scalar
                    if (.not. ieee_is_finite(term_scalar) .or. &
                        .not. ieee_is_finite(sum_err)) then
                        info = 3
                        goto 900
                    end if
                end do
                coupling_denom = aerr-lambda*sigma_err
                if (.not. ieee_is_finite(coupling_denom) .or. &
                    abs(coupling_denom) <= tiny(1.0_dp)) then
                    info = 3
                    goto 900
                end if
                eu(i,j) = (rhsu+sum_err)/coupling_denom
                do l = 1, solver%n_exp
                    ez(l,i,j) = (rhs_err(l)+lambda*eu(i,j))/denom_err(l)
                end do
                if (.not. ieee_is_finite(eu(i,j)) .or. &
                    .not. all(ieee_is_finite(ez(:,i,j)))) then
                    info = 3
                    goto 900
                end if

                do s = 1, 3
                    ustage = uold(i,j)+zuinc(s)
                    vstage = u1hat(i,j)
                    if (.not. ieee_is_finite(ustage)) then
                        info = 3
                        goto 900
                    end if
                    do l = 1, solver%n_exp
                        vstage = vstage + solver%c_coef(l)*(zold(l,i,j)+zinc(s,l))
                        if (.not. ieee_is_finite(vstage)) then
                            info = 3
                            goto 900
                        end if
                    end do
                    res_scale = max(1.0_dp,abs(ku(s)),abs(vstage))
                    local_res = abs(ku(s)-vstage)/res_scale
                    if (.not. ieee_is_finite(local_res)) then
                        info = 3
                        goto 900
                    end if
                    stage_residual = max(stage_residual,local_res)
                    do l = 1, solver%n_exp
                        ystage = zold(l,i,j)+zinc(s,l)
                        expected = -solver%gam_coef(l)*ystage+lambda*ustage+fs(s)
                        if (.not. ieee_is_finite(ystage) .or. &
                            .not. ieee_is_finite(expected)) then
                            info = 3
                            goto 900
                        end if
                        res_scale = max(1.0_dp,abs(kz(s,l)),abs(expected))
                        local_res = abs(kz(s,l)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                end do
            end do
        end do
        info = 0
900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
        end if
    end subroutine attempt_diffwave

    subroutine radau5_stage_operator_bound(solver, bound, info, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        real(dp), intent(out) :: bound
        integer, intent(out) :: info
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op
        real(dp) :: idx, idy

        bound = 0.0_dp
        info = RADAU_BAD_INPUT
        if (present(diffusion) .eqv. present(general_op)) return
        if (solver%Nx < 1 .or. solver%Ny < 1) return
        if (.not. ieee_is_finite(solver%dx) .or. .not. ieee_is_finite(solver%dy)) return
        if (solver%dx <= 0.0_dp .or. solver%dy <= 0.0_dp) return
        idx = 1.0_dp/solver%dx
        idy = 1.0_dp/solver%dy
        if (present(diffusion)) then
            if (any(shape(diffusion) /= [solver%Nx,solver%Ny])) return
            if (.not. all(ieee_is_finite(diffusion))) return
            if (minval(diffusion) <= 0.0_dp) return
            ! Every arithmetic face mean is <= Dmax, including nearest-value
            ! boundary faces. Missing Dirichlet neighbors only reduce row sums.
            bound = 4.0_dp*maxval(diffusion)*(idx*idx+idy*idy)
        else
            if (general_op%Nx /= solver%Nx .or. general_op%Ny /= solver%Ny) return
            if (general_op%dx /= solver%dx .or. general_op%dy /= solver%dy) return
            if (.not. allocated(general_op%a_coef) .or. .not. allocated(general_op%b_coef) .or. &
                .not. allocated(general_op%c_coef) .or. .not. allocated(general_op%d_coef) .or. &
                .not. allocated(general_op%e_coef) .or. .not. allocated(general_op%g_coef)) return
            if (any(shape(general_op%a_coef) /= [solver%Nx,solver%Ny]) .or. &
                any(shape(general_op%b_coef) /= [solver%Nx,solver%Ny]) .or. &
                any(shape(general_op%c_coef) /= [solver%Nx,solver%Ny]) .or. &
                any(shape(general_op%d_coef) /= [solver%Nx,solver%Ny]) .or. &
                any(shape(general_op%e_coef) /= [solver%Nx,solver%Ny]) .or. &
                any(shape(general_op%g_coef) /= [solver%Nx,solver%Ny])) return
            if (.not. all(ieee_is_finite(general_op%a_coef)) .or. &
                .not. all(ieee_is_finite(general_op%b_coef)) .or. &
                .not. all(ieee_is_finite(general_op%c_coef)) .or. &
                .not. all(ieee_is_finite(general_op%d_coef)) .or. &
                .not. all(ieee_is_finite(general_op%e_coef)) .or. &
                .not. all(ieee_is_finite(general_op%g_coef))) return
            ! GEN_OP_APPLY uses centered second/mixed differences and upwind
            ! first differences. The latter have absolute row sum 2|d|/dx
            ! and 2|e|/dy, rather than the centered-difference coefficient.
            bound = maxval(4.0_dp*abs(general_op%a_coef)*idx*idx+ &
                4.0_dp*abs(general_op%c_coef)*idy*idy+ &
                2.0_dp*abs(general_op%b_coef)*idx*idy+ &
                2.0_dp*abs(general_op%d_coef)*idx+ &
                2.0_dp*abs(general_op%e_coef)*idy+abs(general_op%g_coef))
        end if
        if (.not. ieee_is_finite(bound) .or. bound <= 0.0_dp) then
            bound = 0.0_dp
            return
        end if
        info = RADAU_SUCCESS
    end subroutine radau5_stage_operator_bound

    pure subroutine radau5_stage_feedback_budget(threshold, defect, previous_budget, &
            certified_residual, factor, next_budget, info)
        real(dp), intent(in) :: threshold, defect, previous_budget, certified_residual
        real(dp), intent(out) :: factor, next_budget
        integer, intent(out) :: info
        factor = 0.0_dp
        next_budget = 0.0_dp
        info = RADAU_BAD_INPUT
        if (.not. ieee_is_finite(threshold) .or. .not. ieee_is_finite(defect) .or. &
            .not. ieee_is_finite(previous_budget) .or. .not. ieee_is_finite(certified_residual)) return
        if (threshold <= 0.0_dp .or. defect <= threshold .or. previous_budget <= 0.0_dp .or. &
            certified_residual <= 0.0_dp) return
        factor = max(0.2_dp,min(0.5_dp,0.5_dp*(threshold/defect)))
        next_budget = factor*min(previous_budget,certified_residual)
        if (.not. ieee_is_finite(next_budget) .or. next_budget <= 0.0_dp .or. &
            next_budget >= previous_budget .or. next_budget >= certified_residual) return
        info = RADAU_SUCCESS
    end subroutine radau5_stage_feedback_budget

    subroutine attempt_subdiff_physical_controlled(obs,solver, operator_kind, options, h, &
            block_iterations, estimator_iterations, stage_residual, info, workspace, stats, &
            stage_value_residual, endpoint_mismatch, diffusion, general_op)
        type(StageObservation), intent(inout) :: obs
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: h
        integer, intent(out) :: block_iterations, estimator_iterations, info
        real(dp), intent(out) :: stage_residual, stage_value_residual, endpoint_mismatch
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        type(Radau2DStats), intent(inout) :: stats
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op
        type(StageAccuracyTrial) :: trial_result
        real(dp) :: operator_bound, gain, norm_budget, next_budget
        real(dp) :: feedback_factor, feedback_anchor, achieved_residual
        integer :: trial, allowed_retries, block_work, estimator_work, bound_info, feedback_info
        logical :: gate_failed

        info = 0
        block_iterations = -1
        estimator_iterations = -1
        stage_residual = huge(1.0_dp)
        stage_value_residual = 0.0_dp
        endpoint_mismatch = 0.0_dp
        call radau5_stage_operator_bound(solver,operator_bound,bound_info,diffusion,general_op)
        if (bound_info /= RADAU_SUCCESS) then
            info = 3
            return
        end if
        stats%stage_accuracy_operator_bound = operator_bound
        norm_budget = huge(1.0_dp)
        allowed_retries = 0
        gain = h*maxval(sum(abs(AR),dim=2))*operator_bound
        if (.not. ieee_is_finite(gain) .or. gain <= 0.0_dp) then
            info = 3
            return
        end if
        if (options%use_stage_accuracy_control) then
            norm_budget = 0.1_dp*options%stage_residual_tol/gain
            if (.not. ieee_is_finite(norm_budget) .or. norm_budget <= 0.0_dp) then
                info = 3
                return
            end if
            allowed_retries = options%stage_accuracy_max_retries
        else if (options%use_stage_defect_feedback) then
            ! No norm cap is applied to the first feedback trial. In
            ! particular, feedback with zero retries is the fixed stage-cap
            ! path, including its estimator tolerances and arithmetic.
            allowed_retries = options%stage_accuracy_max_retries
        end if
        do trial = 0, allowed_retries
            stats%stage_accuracy_trials = stats%stage_accuracy_trials+1
            if (trial > 0) stats%stage_accuracy_retries = stats%stage_accuracy_retries+1
            ! STAGE_ACCURACY_TRIAL_BEGIN: accepted u/z and h are unchanged.
            call attempt_subdiff_physical(obs,solver,operator_kind,options,h, &
                block_work,estimator_work,stage_residual,info,workspace,stats,.false., &
                stage_value_residual,endpoint_mismatch,diffusion,general_op, &
                stage_budget_cap=norm_budget,accuracy=trial_result)
            ! STAGE_ACCURACY_TRIAL_END: original derivative gate is decisive.
            if (block_work >= 0) then
                block_iterations = max(block_iterations,0)+block_work
                stats%coupled_stage_solves = stats%coupled_stage_solves+1
                stats%coupled_stage_iterations = stats%coupled_stage_iterations+block_work
                if (trial > 0) stats%newton_iterations = stats%newton_iterations+1
            end if
            if (estimator_work >= 0) then
                estimator_iterations = max(estimator_iterations,0)+estimator_work
                stats%estimator_spatial_solves = stats%estimator_spatial_solves+1
                stats%estimator_spatial_iterations = stats%estimator_spatial_iterations+estimator_work
            end if
            stats%max_stage_residual = max(stats%max_stage_residual,stage_residual)
            if (trial_result%block_attempted) then
                stats%stage_accuracy_min_rtol = min(stats%stage_accuracy_min_rtol,trial_result%stage_rtol)
                stats%stage_accuracy_max_rtol = max(stats%stage_accuracy_max_rtol,trial_result%stage_rtol)
                stats%stage_accuracy_last_rtol = trial_result%stage_rtol
                stats%stage_accuracy_min_budget = min(stats%stage_accuracy_min_budget,trial_result%stage_budget)
                stats%stage_accuracy_max_budget = max(stats%stage_accuracy_max_budget,trial_result%stage_budget)
                stats%stage_accuracy_last_budget = trial_result%stage_budget
                if (trial_result%block_result%status /= SPATIAL_SUCCESS .or. &
                    .not. trial_result%block_result%residual_certified) &
                    stats%stage_accuracy_block_failures = stats%stage_accuracy_block_failures+1
            end if
            if (trial_result%transfer_evaluated) &
                stats%stage_accuracy_max_transfer = max(stats%stage_accuracy_max_transfer,trial_result%transfer_inf)
            gate_failed = info == 0 .and. stage_residual > options%stage_residual_tol
            if (.not. gate_failed) then
                if (info == 0 .and. trial > 0) &
                    stats%stage_accuracy_recovered_attempts = stats%stage_accuracy_recovered_attempts+1
                return
            end if
            stats%stage_accuracy_gate_failures = stats%stage_accuracy_gate_failures+1
            if (trial == allowed_retries) exit
            if (options%use_stage_defect_feedback) then
                achieved_residual = trial_result%block_result%absolute_residual
                if (achieved_residual == 0.0_dp) then
                    ! A failed recovered equation with a zero certified
                    ! condensed residual supplies no linear-residual target.
                    stats%stage_feedback_zero_residual_skips = &
                        stats%stage_feedback_zero_residual_skips+1
                    exit
                end if
                feedback_anchor = min(trial_result%stage_budget,achieved_residual)
                call radau5_stage_feedback_budget(options%stage_residual_tol,stage_residual, &
                    trial_result%stage_budget,achieved_residual,feedback_factor,next_budget,feedback_info)
                ! STAGE_DEFECT_FEEDBACK_DECISION: rho predicts a modest
                ! reduction; the achieved certified residual excludes the
                ! old failed candidate. Neither implies contraction of rho.
                if (feedback_info /= RADAU_SUCCESS) then
                    stats%stage_feedback_invalid_budget_skips = &
                        stats%stage_feedback_invalid_budget_skips+1
                    exit
                end if
                stats%stage_feedback_min_factor = min(stats%stage_feedback_min_factor,feedback_factor)
                stats%stage_feedback_max_factor = max(stats%stage_feedback_max_factor,feedback_factor)
                stats%stage_feedback_last_factor = feedback_factor
            else
                next_budget = 0.1_dp*min(norm_budget,trial_result%stage_budget)
                ! Never loosen an allocation to an arithmetic floor. A zero
                ! or nondecreasing rounded budget cannot authorize a retry.
                if (next_budget <= 0.0_dp .or. next_budget >= norm_budget .or. &
                    next_budget >= trial_result%stage_budget) exit
            end if
            norm_budget = next_budget
        end do
        stats%stage_accuracy_exhausted_attempts = stats%stage_accuracy_exhausted_attempts+1
    end subroutine attempt_subdiff_physical_controlled

    pure subroutine split_binary64(a, hi, lo)
        real(dp), intent(in) :: a
        real(dp), intent(out) :: hi, lo
        real(dp), parameter :: splitter = 134217729.0_dp
        real(dp) :: c
        c = splitter*a
        hi = c-(c-a)
        lo = a-hi
    end subroutine split_binary64

    pure subroutine two_sum_binary64(a, b, s, e)
        real(dp), intent(in) :: a, b
        real(dp), intent(out) :: s, e
        real(dp) :: bv
        s = a+b
        bv = s-a
        e = (a-(s-bv))+(b-bv)
    end subroutine two_sum_binary64

    pure elemental subroutine observation_add(total,low,term)
        real(dp), intent(inout) :: total,low
        real(dp), intent(in) :: term
        real(dp) :: next,error
        call two_sum_binary64(total,term,next,error)
        total = next
        low = low+error
    end subroutine observation_add

    subroutine observe_stages(obs,stages)
        ! All three recovered fields are still live. Each accuracy retry
        ! replaces the previous trial, including its rounding correction.
        type(StageObservation), intent(inout) :: obs
        real(dp), intent(in) :: stages(:,:,:)
        integer :: i,j
        obs%trial = 0.0_dp
        obs%trial_low = 0.0_dp
        do j = 1, size(stages,3)
            do i = 1, size(stages,2)
                if (obs%weights(i,j) == 0.0_dp) cycle
                call observation_add(obs%trial,obs%trial_low,obs%weights(i,j)*stages(:,i,j))
            end do
        end do
    end subroutine observe_stages

    subroutine accept_observation(obs,h)
        type(StageObservation), intent(inout) :: obs
        real(dp), intent(in) :: h
        integer :: s
        do s = 1, 3
            call observation_add(obs%integral,obs%integral_low,h*bR(s)*(obs%trial(s)+obs%trial_low(s)))
        end do
        call observation_add(obs%duration,obs%duration_low,h)
    end subroutine accept_observation

    subroutine report_observation(obs,stats)
        type(StageObservation), intent(in) :: obs
        type(Radau2DStats), intent(inout) :: stats
        real(dp) :: integral,duration,average
        integral = obs%integral+obs%integral_low
        duration = obs%duration+obs%duration_low
        if (.not. ieee_is_finite(integral) .or. .not. ieee_is_finite(duration)) return
        if (duration <= 0.0_dp) return
        average = integral/duration
        if (.not. ieee_is_finite(average)) return
        stats%observed_steps = stats%accepted_steps
        stats%stage_duration = duration
        stats%stage_integral = integral
        stats%stage_mean = average
        stats%stage_integral_valid = .true.
    end subroutine report_observation

    pure subroutine dd_add_product(hi, lo, a, b)
        ! (hi,lo) <- (hi,lo)+a*b in double-double arithmetic.
        real(dp), intent(inout) :: hi, lo
        real(dp), intent(in) :: a, b
        real(dp) :: p, pe, ahi, alo, bhi, blo, s, se
        p = a*b
        call split_binary64(a,ahi,alo)
        call split_binary64(b,bhi,blo)
        pe = ((ahi*bhi-p)+ahi*blo+alo*bhi)+alo*blo
        call two_sum_binary64(hi,p,s,se)
        se = se+(lo+pe)
        call two_sum_binary64(s,se,hi,lo)
    end subroutine dd_add_product

    subroutine lever_init()
        character(len=64) :: v
        integer :: n, st, ios
        if (lever_ready) return
        lever_ready = .true.
        call get_environment_variable('LEVER_EST', v, n, st)
        if (st == 0 .and. n > 0) read(v, *, iostat=ios) lever_est
        call get_environment_variable('LEVER_WARM', v, n, st)
        if (st == 0 .and. n > 0) read(v, *, iostat=ios) lever_warm
    end subroutine lever_init

    subroutine attempt_subdiff_physical(obs,solver, operator_kind, options, h, &
                                         block_iterations, estimator_iterations, &
                                         stage_residual, info, workspace, stats, &
                                         measure_certificate, stage_value_residual, &
                                         endpoint_mismatch, diffusion, general_op, &
                                         witness_stage, stage_budget_cap, accuracy, &
                                         acceptance_bound, acceptance_parts, &
                                         acceptance_endpoint_mismatch)
        type(StageObservation), intent(inout) :: obs
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: h
        integer, intent(out) :: block_iterations, estimator_iterations
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        type(Radau2DStats), intent(inout) :: stats
        logical, intent(in) :: measure_certificate
        real(dp), intent(out) :: stage_value_residual, endpoint_mismatch
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op
        real(dp), intent(out), optional, contiguous :: witness_stage(:,:,:,:)
        real(dp), intent(in), optional :: stage_budget_cap
        type(StageAccuracyTrial), intent(out), optional :: accuracy
        real(dp), intent(out), optional :: acceptance_bound
        real(dp), intent(out), optional :: acceptance_parts(6)
        real(dp), intent(out), optional :: acceptance_endpoint_mismatch

        logical :: bound_active, lean, skip_ind
        real(dp) :: resid_coef
        real(dp) :: lever_lag(3,3), lever_s, lever_res, lever_dn
        integer :: lever_a, lever_b, lever_c, lever_i, lever_j, lever_info, lever_alloc
        real(dp) :: qrev(3,3), drev(3), rvec(3), acvec(3), evec(3), zst
        real(dp) :: bound_r_ssq, bound_ac_ssq, bound_delta_ssq, bound_eta_ssq
        real(dp) :: old_hi, old_lo, st_hi(3), st_lo(3), bound_parts(6), bound_mult
        real(dp) :: bound_endpoint_mismatch
        real(dp), allocatable :: bound_e_ssq(:), bound_zeta_ssq(:)
        ! rank3_bound (LEMMA.md): coefficient vectors per mode, per-point sums, a priori bound sums.
        logical :: rank3
        integer :: r3_m
        real(dp), allocatable :: r3_p(:,:), r3_s(:,:), r3_rho(:), r3_beta(:,:), r3_om(:)
        real(dp), allocatable :: r3_pi(:,:), r3_z_norm(:), r3_store(:,:,:)
        type(certificate_squares), allocatable :: r3_z_sq(:)
        real(dp) :: r3_pm(3,3), r3_epm(3,3), r3_eq(3,3), r3_g(3,3), r3_eg(3,3), r3_k0(3,3)
        real(dp) :: r3_sabsr(3,3), r3_sabsras(3,3), r3_scoefq(3,3), r3_ones(3,3)
        real(dp) :: r3_mh(3,3), r3_eh(3,3), r3_th(3,3), r3_absr(3,3), r3_dm(3,3)
        real(dp) :: r3_theta(3), r3_sig(3), r3_esig(3), r3_epv(3), r3_cvec(3), r3_ks(3), r3_kes(3)
        real(dp) :: r3_w(3), r3_gw(3), r3_uh(3), r3_v(3), r3_b2(3)
        type(certificate_squares) :: r3_ac_sq(3), r3_k0_sq(3), r3_res_sq(3)
        real(dp) :: r3_rhol, r3_crho, r3_hg, r3_cl, r3_den, r3_emult, r3_zl, r3_uc, r3_dhat, r3_s1
        real(dp) :: r3_a1, r3_a2, r3_a3, r3_s1a, r3_s2a, r3_s3a, r3_aq, r3_ac, r3_ab
        real(dp) :: r3_u, r3_g1, r3_g2, r3_g3, r3_g4, r3_g5, r3_gmb, r3_gb3, r3_phi, r3_tiny
        real(dp) :: r3_pblk(3,3), r3_qblk(3,3)
        real(dp) :: r3_pd1, r3_pd2, r3_pd3, r3_ps1, r3_ps2, r3_ps3, r3_pc
        integer :: r3_b, r3_mb, r3_l0, r3_l1
        type(certificate_squares) :: r3_delta_sq, r3_e_sq(3), r3_eta_sq(3)
        ! v33 prototype (validated_trajectory_bound): a_l per mode, sum_l w_l b_lk, ||w^_k||^2 and norms, |A_s|'s column
        ! sums, the weight of the modes with a subnormal coefficient, and Xi_n.
        logical :: vt_on
        real(dp), allocatable :: vt_a(:)
        real(dp) :: vt_b(3), vt_wn(3), vt_ra(3), vt_cs(3), vt_wsub, vt_xi
        type(certificate_squares) :: vt_w_sq(3)
        ! tau_L prototype
        logical :: r3_tau, r3_dumping
        integer :: r3_ord, r3_dump_unit, r3_dump_len, r3_dump_stat
        integer, save :: r3_tau_count = 0
        character(len=1024) :: r3_dump_dir, r3_dump_file
        real(dp), allocatable :: r3_trho(:,:), r3_wa(:,:), r3_lw(:,:), r3_dump(:,:,:)
        type(certificate_squares) :: r3_tx_sq(3), r3_ty_sq(3), r3_x_sq(3)
        real(dp) :: r3_tu_norm, r3_tx_norm, r3_ty_norm, r3_tau1, r3_tau4, r3_pnorm, r3_p1(3)
        logical :: r3_scr, r3_full
        integer :: r3_ninfo, r3_envlen, r3_envstat
        integer, save :: r3_screen_test = -1
        character(len=8) :: r3_env
        real(dp), allocatable, save :: r3_xs(:,:,:)
        real(dp), allocatable :: r3_vs(:,:)
        real(dp) :: r3_nu, r3_nx(3), r3_un, r3_bu, r3_bx, r3_by(3), r3_bt1, r3_bt4, r3_btau, r3_tol, &
            r3_n1, r3_n2
        real(dp), pointer, contiguous :: u0(:,:), uold(:,:), unew(:,:), eu(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fstage(:,:,:)
        real(dp), pointer, contiguous :: rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: stage_a(:,:,:), stage_b(:,:,:), stage_l(:,:,:)
        real(dp), pointer, contiguous :: luold(:,:), qfield(:,:), work(:,:), lwork(:,:)
        real(dp) :: qmat(3,3), estimator_coupling(3,3)
        real(dp) :: base_vector(3), k_vector(3), zinc_vector(3)
        real(dp) :: physical_sum, physical_comp, physical_y, physical_tmp
        real(dp) :: stage_sum(3), stage_comp(3), stage_y(3), stage_tmp(3)
        real(dp) :: expected_vector(3), stage_value_vector(3)
        real(dp) :: denom, sigma_err, aerr, expected, rhs_value, ystage
        real(dp) :: res_scale, local_res, linear_rtol
        real(dp) :: certificate_scale, certificate_ssq, mismatch_scale, mismatch_ssq
        real(dp) :: mass_scale, mismatch_value
        real(dp) :: stage_rhs_norm, stage_budget, budget_factor
        real(dp), pointer, contiguous :: accuracy_residual(:,:,:)
        integer :: i, j, l, a, component, ierr, operator_info, norm_info, budget_adjustment
        type(SpatialSolveOptions) :: linear_options
        type(SpatialSolveResult) :: linear_result
        type(StageADIDiagnostics) :: adi_diagnostics

        info = 0
        stage_residual = huge(1.0_dp)
        stage_value_residual = 0.0_dp
        endpoint_mismatch = 0.0_dp
        block_iterations = -1
        estimator_iterations = -1
        if (present(accuracy)) accuracy = StageAccuracyTrial()
        bound_active = present(acceptance_bound)
        lean = bound_active .and. bound_lean_path(options)
        rank3 = lean .and. options%bound_rank3
        ! v31: BOUND_SKIP_INDICATOR (arm S) keeps the rank-3 algebra and forms no indicator.
        skip_ind = rank3 .and. options%bound_skip_indicator
        r3_scr = rank3 .and. options%bound_tau_l == 3 .and. .not. skip_ind
        vt_on = rank3 .and. .not. skip_ind .and. options%validated_trajectory_bound
        if (vt_on) stats%last_validated_xi = huge(1.0_dp)
        if (r3_scr .and. r3_screen_test < 0) then
            ! Test instrumentation: RADAU_TAU_SCREEN_TEST=1 forces the second pass at every attempt and adds
            ! the running bound, so that mode 3 must reproduce mode 2 bit for bit (tests/run_tau.py t3x).
            call get_environment_variable('RADAU_TAU_SCREEN_TEST',r3_env,r3_envlen,r3_envstat)
            r3_screen_test = 0
            if (r3_envstat == 0 .and. r3_envlen > 0) r3_screen_test = merge(1,0,trim(r3_env) == '1')
        end if
        r3_tau = rank3 .and. .not. skip_ind .and. (options%bound_tau_l == 1 .or. options%bound_tau_l == 2 .or. &
            (r3_scr .and. stats%tau_fuse_next .and. r3_screen_test /= 1))
        r3_ord = 0
        if (rank3) r3_ord = options%rank3_operator_order
        r3_dumping = .false.
        r3_tau1 = 0.0_dp; r3_tau4 = 0.0_dp
        if (bound_active) acceptance_bound = huge(1.0_dp)
        if (present(acceptance_parts)) acceptance_parts = huge(1.0_dp)
        if (present(acceptance_endpoint_mismatch)) acceptance_endpoint_mismatch = huge(1.0_dp)
        if (bound_active .and. (present(accuracy) .or. present(witness_stage) .or. &
            .not. (operator_kind == RADAU_OPERATOR_VARIABLE .or. &
                   (operator_kind == RADAU_OPERATOR_GENERAL .and. &
                    options%general_bound_acceptance)))) then
            info = 3
            return
        end if
        if (present(witness_stage)) then
            if (any(shape(witness_stage) /= &
                    [3,solver%n_exp,solver%Nx,solver%Ny])) then
                info = 3
                return
            end if
            witness_stage = ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        if (.not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if ((operator_kind == RADAU_OPERATOR_VARIABLE .and. .not. present(diffusion)) .or. &
            (operator_kind == RADAU_OPERATOR_GENERAL .and. .not. present(general_op)) .or. &
            (operator_kind /= RADAU_OPERATOR_VARIABLE .and. &
             operator_kind /= RADAU_OPERATOR_GENERAL)) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.false., &
                adi_restart=merge(options%adi_gmres_restart,0,options%use_stage_adi))) then
            info = 4
            return
        end if
        u0 => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        fstage => workspace%fstage
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        rmem => workspace%rmem
        ramem => workspace%ramem
        stage_a => workspace%stagebank(:,:,:,1)
        stage_b => workspace%stagebank(:,:,:,2)
        stage_l => workspace%stagebank(:,:,:,3)
        luold => workspace%scalarbank(:,:,1)
        qfield => workspace%scalarbank(:,:,2)
        work => workspace%scalarbank(:,:,3)
        lwork => workspace%scalarbank(:,:,4)
        if (.not. lean) then
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    znew(l,i,j) = zold(l,i,j)
                end do
            end do
        end do
        end if
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                unew(i,j) = uold(i,j)
            end do
        end do
        eu = 0.0_dp
        if (.not. lean) ez = 0.0_dp
        if (lean) then
            ! v24 (opt1): zold is the accepted memory, already checked finite (entry validation or the
            ! previous attempt's post-stream check); znew is fully overwritten and ez is unused.
            if (.not. all(ieee_is_finite(u0)) .or. .not. all(ieee_is_finite(uold)) .or. &
                .not. all(ieee_is_finite(fstage))) then
                info = 3
                return
            end if
        else if (.not. all(ieee_is_finite(u0)) .or. .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fstage))) then
            info = 3
            return
        end if

        call prepare_resolvents(solver%gam_coef,h,rmem,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        call weighted_sum_q(solver%c_coef,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        aerr = U1/h
        if (.not. ieee_is_finite(aerr)) then
            info = 3
            goto 900
        end if
        sigma_err = 0.0_dp
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            if (.not. ieee_is_finite(denom) .or. denom <= 0.0_dp) then
                info = 3
                goto 900
            end if
            sigma_err = sigma_err+solver%c_coef(l)/denom
        end do
        if (.not. ieee_is_finite(sigma_err) .or. sigma_err < 0.0_dp) then
            info = 3
            goto 900
        end if

        if (r3_tau) then
            ! tau_L: rho_u for L u^n, computed in the same pass as L u^n.
            allocate(r3_trho(solver%Nx,solver%Ny),r3_wa(solver%Nx,solver%Ny),r3_lw(solver%Nx,solver%Ny), &
                     stat=ierr)
            if (ierr /= 0) then
                info = 4
                goto 900
            end if
            r3_tau_count = r3_tau_count+1
            call get_environment_variable('RADAU_TAU_DUMP',r3_dump_dir,r3_dump_len,r3_dump_stat)
            r3_dumping = r3_dump_stat == 0 .and. r3_dump_len > 0 .and. &
                iand(r3_tau_count,r3_tau_count-1) == 0
            if (r3_dumping) allocate(r3_dump(13,solver%Nx,solver%Ny))
            call r3_apply_bound(solver,operator_kind,r3_ord,uold,luold,r3_trho,operator_info, &
                diffusion,general_op)
        else if (rank3) then
            call r3_apply(solver,operator_kind,r3_ord,uold,luold,operator_info,diffusion,general_op)
        else
        call apply_selected_physical_operator(solver,operator_kind,uold,luold, &
                                              operator_info,diffusion,general_op)
        end if
        if (operator_info /= 0) then
            info = 3
            goto 900
        end if
        if (r3_tau) then
            r3_tu_norm = certificate_norm(certificate_field_squares(r3_trho))
            if (r3_dumping) r3_dump(1,:,:) = r3_trho
        end if
        if (rank3) then
            ! rank3_bound, LEMMA.md 2 and 4(a)-(b): per-mode coefficients and their a priori errors.
            r3_m = solver%n_exp
            allocate(r3_p(3,r3_m),r3_s(3,r3_m),r3_rho(r3_m),r3_beta(r3_m,3),r3_om(r3_m), &
                     r3_pi(3,r3_m),r3_z_norm(r3_m),r3_z_sq(r3_m),r3_store(4,solver%Nx,solver%Ny),stat=ierr)
            if (ierr /= 0) then
                info = 4
                goto 900
            end if
            if (vt_on) then
                allocate(vt_a(r3_m),stat=ierr)
                if (ierr /= 0) then
                    info = 4
                    goto 900
                end if
                vt_b = 0.0_dp
                vt_wsub = 0.0_dp
                vt_cs = sum(abs(AR),dim=1)
            end if
            r3_u = 0.5_dp*epsilon(1.0_dp)
            r3_g1 = r3_gamma(1)
            r3_g2 = r3_gamma(2)
            r3_g3 = r3_gamma(3)
            r3_g4 = r3_gamma(4)
            r3_g5 = r3_gamma(5)
            ! Every sum over the modes that the bound covers (P and the coupling Q per attempt; d, the
            ! stages and u_c in pass 1) is formed in blocks of b = ceil(sqrt(m)) modes, so that each term
            ! carries at most m_b = b+ceil(m/b)-1 additions instead of m-1 (LEMMA.md 4(b)-(f)).
            r3_b = max(1,ceiling(sqrt(real(r3_m,dp))))
            r3_mb = r3_b+(r3_m+r3_b-1)/r3_b-1
            r3_gmb = r3_gamma(r3_mb)
            r3_gb3 = r3_gamma(r3_mb+3)
            ! Gradual underflow: at most 2^-1074 per operation of an inner product (LEMMA.md 6).
            r3_tiny = real(2*r3_m+16,dp)*tiny(1.0_dp)*epsilon(1.0_dp)
            r3_ones = 1.0_dp
            r3_pm = 0.0_dp
            r3_sabsr = 0.0_dp
            r3_sabsras = 0.0_dp
            r3_scoefq = 0.0_dp
            r3_crho = 0.0_dp
            r3_theta = 0.0_dp
            r3_ks = 0.0_dp
            r3_kes = 0.0_dp
            r3_emult = 0.0_dp
            do l = 1, r3_m
                r3_cl = solver%c_coef(l)
                r3_hg = h*solver%gam_coef(l)
                ! (a) Theta_l >= |I - M_l Rhat_l| with exact M_l = I + h gamma_l A; then
                ! |R_l - Rhat_l| <= rho_l = ||Rhat_l||_inf theta_l/(1-theta_l) entrywise, theta_l = ||Theta_l||_inf.
                r3_mh = h*solver%gam_coef(l)*AR
                do a = 1, 3
                    r3_mh(a,a) = r3_mh(a,a)+1.0_dp
                end do
                r3_absr = abs(rmem(:,:,l))
                do component = 1, 3
                    do a = 1, 3
                        r3_eh(a,component) = -(r3_mh(a,1)*rmem(1,component,l)+ &
                            r3_mh(a,2)*rmem(2,component,l)+r3_mh(a,3)*rmem(3,component,l))
                    end do
                    r3_eh(component,component) = r3_eh(component,component)+1.0_dp
                end do
                ! Delta M_l = gamma_3 (I + h gamma_l |A_s|) + h gamma_l |A - A_s|, |A - A_s| <= 2u |A_s|.
                r3_dm = (r3_g3*r3_hg+2.0_dp*r3_u*r3_hg)*abs(AR)
                do a = 1, 3
                    r3_dm(a,a) = r3_dm(a,a)+r3_g3
                end do
                r3_th = abs(r3_eh)+r3_g4*matmul(abs(r3_mh),r3_absr)+matmul(r3_dm,r3_absr)
                do a = 1, 3
                    r3_th(a,a) = r3_th(a,a)+r3_g4
                end do
                r3_rhol = maxval(sum(r3_th,dim=2))
                if (.not. (r3_rhol < 0.5_dp)) then
                    info = 3
                    goto 900
                end if
                r3_rhol = maxval(sum(r3_absr,dim=2))*(r3_rhol/(1.0_dp-r3_rhol))
                ! (b) sigma_l = R_l 1, p_l = c_l gamma_l sigma_l, s_l = c_l sigma_l; memory update
                ! rho_l = e_3^T sigma_l, beta_l = h (R_l A)^T e_3.
                do a = 1, 3
                    r3_sig(a) = rmem(a,1,l)+rmem(a,2,l)+rmem(a,3,l)
                    r3_esig(a) = r3_g2*(r3_absr(a,1)+r3_absr(a,2)+r3_absr(a,3))+3.0_dp*r3_rhol
                end do
                r3_p(:,l) = (r3_cl*solver%gam_coef(l))*r3_sig
                r3_epv = (r3_cl*solver%gam_coef(l))*(r3_g2*abs(r3_sig)+r3_esig)
                r3_pi(:,l) = r3_gb3*abs(r3_p(:,l))+r3_epv
                r3_s(:,l) = r3_cl*r3_sig
                r3_rho(l) = r3_sig(3)
                r3_beta(l,:) = h*ramem(3,:,l)
                if (vt_on) then
                    ! v33 prototype (THEORY.md §5, Lemma 3): z_new = fl(rho^_l z_l + fl(beta^_l.w^)) has
                    ! |xi_l| <= a_l|z_l| + sum_k b_lk|w^_k| pointwise, a_l = gamma_4|rho^_l| + r3_esig(3) and
                    ! b_lk = (gamma_4+gamma_1)|beta^_lk| + h[gamma_3(|R^_l||A_s|)_3k + varrho_l(1^T|A_s|)_k
                    ! + 2u((|R^_l|+varrho_l 1 1^T)|A_s|)_3k]; only sum_l w_l b_lk is needed.
                    vt_a(l) = r3_g4*abs(r3_sig(3))+r3_esig(3)
                    vt_ra = matmul(r3_absr(3,:),abs(AR))
                    vt_b = vt_b+r3_cl*((r3_g4+r3_g1)*abs(r3_beta(l,:))+h*(r3_g3*vt_ra+r3_rhol*vt_cs+ &
                        2.0_dp*r3_u*(vt_ra+r3_rhol*vt_cs)))
                    ! A subnormal coefficient times a large w^_k escapes the underflow allowance (review F3).
                    if (any(rmem(:,:,l) /= 0.0_dp .and. abs(rmem(:,:,l)) < tiny(1.0_dp)) .or. &
                        any(ramem(:,:,l) /= 0.0_dp .and. abs(ramem(:,:,l)) < tiny(1.0_dp)) .or. &
                        (r3_sig(3) /= 0.0_dp .and. abs(r3_sig(3)) < tiny(1.0_dp)) .or. &
                        any(r3_beta(l,:) /= 0.0_dp .and. abs(r3_beta(l,:)) < tiny(1.0_dp))) vt_wsub = vt_wsub+r3_cl
                end if
                r3_ks = max(r3_ks,abs(r3_sig))
                r3_kes = max(r3_kes,r3_u*abs(r3_sig)+r3_esig)
                r3_sabsr = r3_sabsr+r3_cl*r3_absr
                r3_crho = r3_crho+r3_cl*r3_rhol
                r3_sabsras = r3_sabsras+r3_cl*matmul(r3_absr,abs(AR))
                r3_scoefq = r3_scoefq+r3_cl*(r3_rhol*matmul(r3_ones,abs(AR))+ &
                    2.0_dp*r3_u*matmul(r3_absr+r3_rhol,abs(AR)))
                ! ESTRAD weights (the formulas of profile_ours' diagnostic opt3; q needs no bound).
                r3_den = aerr+solver%gam_coef(l)
                r3_cvec = matmul(AR,r3_sig)
                r3_om(l) = (r3_cl/r3_den)*(-solver%gam_coef(l)-solver%gam_coef(l)*dot_product(DD,r3_cvec))
                r3_theta = r3_theta+(r3_cl/r3_den)*matmul(DD,matmul(AR,rmem(:,:,l)))
                ! Multiplier of part 4, as v28's.
                bound_mult = h*A_PI_RADAU
                if (solver%gam_coef(l) > 0.0_dp) bound_mult = min(bound_mult,1.0_dp/solver%gam_coef(l))
                r3_emult = r3_emult+r3_cl*bound_mult
            end do
            r3_ks = (1.0_dp+r3_u)*r3_ks
            ! Blocked P and Q. This attempt's stage solve and residual use the blocked Q (it replaces
            ! weighted_sum_q's sequential one; the two differ by rounding).
            r3_pm = 0.0_dp
            qmat = 0.0_dp
            do r3_l0 = 1, r3_m, r3_b
                r3_l1 = min(r3_l0+r3_b-1,r3_m)
                r3_pblk = 0.0_dp
                r3_qblk = 0.0_dp
                do l = r3_l0, r3_l1
                    r3_pblk = r3_pblk+solver%c_coef(l)*rmem(:,:,l)
                    r3_qblk = r3_qblk+solver%c_coef(l)*ramem(:,:,l)
                end do
                r3_pm = r3_pm+r3_pblk
                qmat = qmat+r3_qblk
            end do
            if (.not. all(ieee_is_finite(qmat)) .or. .not. all(ieee_is_finite(r3_pm))) then
                info = 1
                goto 900
            end if
            r3_epm = r3_gmb*r3_sabsr+r3_crho
            r3_eq = r3_gb3*r3_sabsras+r3_scoefq
            r3_g = h*qmat
            r3_eg = r3_u*h*abs(qmat)+h*r3_eq
            r3_k0 = (r3_gb3+r3_g1)*abs(r3_pm)+(1.0_dp+r3_g1)*r3_epm
            ! Pass 1 over the memory (LEMMA.md 2): d = P w0 - sum_l p_l z_l, the stage sums
            ! sum_l s_l z_l, the ESTRAD sum, the inherited-field defect (part 3, 4(d)), the pointwise
            ! right-side term of part 2 (4(c)) and the bound inputs sum_l c_l|z_l| and ||z_l||^2.
            ! The seven bounded sums are blocked (block sums, then their sum); the others are not.
            r3_z_sq = certificate_squares()
            r3_delta_sq = certificate_squares()
            r3_k0_sq = certificate_squares()
            if (.not. skip_ind) then
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    r3_a1 = 0.0_dp
                    r3_a2 = 0.0_dp
                    r3_a3 = 0.0_dp
                    r3_s1a = 0.0_dp
                    r3_s2a = 0.0_dp
                    r3_s3a = 0.0_dp
                    r3_aq = 0.0_dp
                    r3_ac = 0.0_dp
                    r3_ab = 0.0_dp
                    do r3_l0 = 1, r3_m, r3_b
                        r3_l1 = min(r3_l0+r3_b-1,r3_m)
                        r3_pd1 = 0.0_dp
                        r3_pd2 = 0.0_dp
                        r3_pd3 = 0.0_dp
                        r3_ps1 = 0.0_dp
                        r3_ps2 = 0.0_dp
                        r3_ps3 = 0.0_dp
                        r3_pc = 0.0_dp
                        do l = r3_l0, r3_l1
                            r3_zl = zold(l,i,j)
                            r3_pd1 = r3_pd1+r3_p(1,l)*r3_zl
                            r3_pd2 = r3_pd2+r3_p(2,l)*r3_zl
                            r3_pd3 = r3_pd3+r3_p(3,l)*r3_zl
                            r3_ps1 = r3_ps1+r3_s(1,l)*r3_zl
                            r3_ps2 = r3_ps2+r3_s(2,l)*r3_zl
                            r3_ps3 = r3_ps3+r3_s(3,l)*r3_zl
                            r3_pc = r3_pc+solver%c_coef(l)*r3_zl
                            r3_aq = r3_aq+r3_om(l)*r3_zl
                            r3_ab = r3_ab+solver%c_coef(l)*abs(r3_zl)
                            call certificate_add_square(r3_z_sq(l),r3_zl)
                        end do
                        r3_a1 = r3_a1+r3_pd1
                        r3_a2 = r3_a2+r3_pd2
                        r3_a3 = r3_a3+r3_pd3
                        r3_s1a = r3_s1a+r3_ps1
                        r3_s2a = r3_s2a+r3_ps2
                        r3_s3a = r3_s3a+r3_ps3
                        r3_ac = r3_ac+r3_pc
                    end do
                    r3_w = luold(i,j)+fstage(2:4,i,j)
                    stage_a(1,i,j) = (r3_pm(1,1)*r3_w(1)+r3_pm(1,2)*r3_w(2)+r3_pm(1,3)*r3_w(3))-r3_a1
                    stage_a(2,i,j) = (r3_pm(2,1)*r3_w(1)+r3_pm(2,2)*r3_w(2)+r3_pm(2,3)*r3_w(3))-r3_a2
                    stage_a(3,i,j) = (r3_pm(3,1)*r3_w(1)+r3_pm(3,2)*r3_w(2)+r3_pm(3,3)*r3_w(3))-r3_a3
                    r3_store(1,i,j) = r3_s1a
                    r3_store(2,i,j) = r3_s2a
                    r3_store(3,i,j) = r3_s3a
                    r3_store(4,i,j) = r3_ab
                    qfield(i,j) = r3_aq
                    r3_uc = r3_ac+u0(i,j)
                    r3_dhat = r3_uc-uold(i,j)
                    call certificate_add_square(r3_delta_sq,abs(r3_dhat)/(1.0_dp-r3_u)+r3_g1*abs(r3_uc)+ &
                        r3_gmb*r3_ab+r3_tiny)
                    r3_v = matmul(r3_k0,abs(r3_w))+r3_tiny
                    call certificate_add_square(r3_k0_sq,r3_v)
                end do
            end do
            else
            ! v31 (BOUND_SKIP_INDICATOR): the same pass without the bound inputs (sum_l c_l|z_l|, ||z_l||^2, u_c and
            ! the pointwise terms of parts 2 and 3); the kept sums are formed by the same statements in the same order.
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    r3_a1 = 0.0_dp
                    r3_a2 = 0.0_dp
                    r3_a3 = 0.0_dp
                    r3_s1a = 0.0_dp
                    r3_s2a = 0.0_dp
                    r3_s3a = 0.0_dp
                    r3_aq = 0.0_dp
                    do r3_l0 = 1, r3_m, r3_b
                        r3_l1 = min(r3_l0+r3_b-1,r3_m)
                        r3_pd1 = 0.0_dp
                        r3_pd2 = 0.0_dp
                        r3_pd3 = 0.0_dp
                        r3_ps1 = 0.0_dp
                        r3_ps2 = 0.0_dp
                        r3_ps3 = 0.0_dp
                        do l = r3_l0, r3_l1
                            r3_zl = zold(l,i,j)
                            r3_pd1 = r3_pd1+r3_p(1,l)*r3_zl
                            r3_pd2 = r3_pd2+r3_p(2,l)*r3_zl
                            r3_pd3 = r3_pd3+r3_p(3,l)*r3_zl
                            r3_ps1 = r3_ps1+r3_s(1,l)*r3_zl
                            r3_ps2 = r3_ps2+r3_s(2,l)*r3_zl
                            r3_ps3 = r3_ps3+r3_s(3,l)*r3_zl
                            r3_aq = r3_aq+r3_om(l)*r3_zl
                        end do
                        r3_a1 = r3_a1+r3_pd1
                        r3_a2 = r3_a2+r3_pd2
                        r3_a3 = r3_a3+r3_pd3
                        r3_s1a = r3_s1a+r3_ps1
                        r3_s2a = r3_s2a+r3_ps2
                        r3_s3a = r3_s3a+r3_ps3
                    end do
                    r3_w = luold(i,j)+fstage(2:4,i,j)
                    stage_a(1,i,j) = (r3_pm(1,1)*r3_w(1)+r3_pm(1,2)*r3_w(2)+r3_pm(1,3)*r3_w(3))-r3_a1
                    stage_a(2,i,j) = (r3_pm(2,1)*r3_w(1)+r3_pm(2,2)*r3_w(2)+r3_pm(2,3)*r3_w(3))-r3_a2
                    stage_a(3,i,j) = (r3_pm(3,1)*r3_w(1)+r3_pm(3,2)*r3_w(2)+r3_pm(3,3)*r3_w(3))-r3_a3
                    r3_store(1,i,j) = r3_s1a
                    r3_store(2,i,j) = r3_s2a
                    r3_store(3,i,j) = r3_s3a
                    qfield(i,j) = r3_aq
                end do
            end do
            end if
        else
        stage_a = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    stage_a(:,i,j) = stage_a(:,i,j)+solver%c_coef(l)*k_vector
                end do
            end do
        end do
        end if
        if (.not. all(ieee_is_finite(stage_a))) then
            info = 3
            goto 900
        end if

        ! Keep algebraic error below both the stage-consistency threshold and
        ! the requested temporal relative scale.  The original-system stage
        ! residual remains the final acceptance certificate.
        linear_rtol = min(options%linear_rtol,0.1_dp*options%stage_residual_tol, &
                          0.1_dp*options%rtol)
        linear_options = SpatialSolveOptions()
        if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            linear_options%backend = SPATIAL_VARIABLE_BLOCK_BICGSTAB
        else
            linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
        end if
        linear_options%rtol = linear_rtol
        linear_options%atol = options%linear_atol
        linear_options%max_iterations = options%linear_max_iterations
        linear_options%max_residual_replacements = options%stage_max_residual_replacements
        linear_options%allow_fallback = .false.
        if (operator_kind /= RADAU_OPERATOR_VARIABLE) then
            linear_options%drift_preconditioner = options%general_drift_preconditioner
            linear_options%general_solver = options%general_linear_solver
            linear_options%direct_threshold = options%general_direct_threshold
        end if
        if (present(accuracy)) then
            if (.not. present(stage_budget_cap)) then
                info = 3
                goto 900
            end if
            if (options%stage_linear_rtol > 0.0_dp) &
                linear_options%rtol = min(linear_options%rtol,options%stage_linear_rtol)
            if (options%stage_linear_atol >= 0.0_dp) &
                linear_options%atol = min(linear_options%atol,options%stage_linear_atol)
            stage_rhs_norm = maxval(abs(stage_a))
            stage_budget = linear_options%atol+linear_options%rtol*stage_rhs_norm
            if (.not. ieee_is_finite(stage_budget) .or. stage_budget < 0.0_dp) then
                info = 3
                goto 900
            end if
            if (stage_budget > stage_budget_cap) then
                budget_factor = stage_budget_cap/stage_budget
                if (.not. ieee_is_finite(budget_factor) .or. budget_factor <= 0.0_dp) then
                    info = 3
                    goto 900
                end if
                budget_factor = nearest(budget_factor,-1.0_dp)
                linear_options%rtol = budget_factor*linear_options%rtol
                linear_options%atol = budget_factor*linear_options%atol
                ! Ensure the rounded backend threshold obeys the rounded
                ! cap as well. Only downward adjustments are permitted.
                do budget_adjustment = 1, 3
                    stage_budget = linear_options%atol+linear_options%rtol*stage_rhs_norm
                    if (stage_budget <= stage_budget_cap) exit
                    if (linear_options%rtol > 0.0_dp) &
                        linear_options%rtol = nearest(linear_options%rtol,-1.0_dp)
                    if (linear_options%atol > 0.0_dp) &
                        linear_options%atol = nearest(linear_options%atol,-1.0_dp)
                end do
                stage_budget = linear_options%atol+linear_options%rtol*stage_rhs_norm
                if (stage_budget > stage_budget_cap .or. &
                    (linear_options%rtol <= 0.0_dp .and. linear_options%atol <= 0.0_dp)) then
                    info = 3
                    goto 900
                end if
            end if
            accuracy%stage_rtol = linear_options%rtol
            accuracy%stage_atol = linear_options%atol
            accuracy%stage_rhs_norm = stage_rhs_norm
            accuracy%stage_budget = stage_budget
            ! The stage-operator buffer is still unused. Its later overwrite
            ! occurs after these observations, so no extra retained or peak
            ! grid workspace is needed for the transfer calculation.
            accuracy_residual => stage_l
        end if
        call lever_init()
        stage_b = 0.0_dp
        if (bound_active .and. lever_warm > 0 .and. lever_last_its > 1 .and. workspace%nl_have_prev .and. allocated(workspace%nl_kprev)) then
            ! the last converged stage sum on its quadratic through the stage times, as the semilinear route's predictor;
            ! not where the last solve took one iteration (an exact preconditioner has nothing to save)
            do lever_a = 1, 3
                lever_s = (lever_t+cR(lever_a)*h-workspace%nl_tprev)/workspace%nl_hprev
                do lever_b = 1, 3
                    lever_lag(lever_b,lever_a) = 1.0_dp
                    do lever_c = 1, 3
                        if (lever_c /= lever_b) lever_lag(lever_b,lever_a) = lever_lag(lever_b,lever_a)* &
                            (lever_s-cR(lever_c))/(cR(lever_b)-cR(lever_c))
                    end do
                end do
            end do
            if (all(ieee_is_finite(lever_lag))) then
                do lever_j = 1, solver%Ny
                    do lever_i = 1, solver%Nx
                        do lever_a = 1, 3
                            stage_b(lever_a,lever_i,lever_j) = lever_lag(1,lever_a)*workspace%nl_kprev(1,lever_i,lever_j)+ &
                                lever_lag(2,lever_a)*workspace%nl_kprev(2,lever_i,lever_j)+ &
                                lever_lag(3,lever_a)*workspace%nl_kprev(3,lever_i,lever_j)
                        end do
                    end do
                end do
                ! keep it only if its fresh residual beats the zero start's
                lever_res = 0.0_dp
                lever_dn = maxval(abs(stage_a))
                do lever_c = 1, 3
                    do lever_j = 1, solver%Ny
                        do lever_i = 1, solver%Nx
                            work(lever_i,lever_j) = stage_b(lever_c,lever_i,lever_j)
                        end do
                    end do
                    call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                        lever_info,diffusion,general_op)
                    if (lever_info /= 0) lever_res = huge(1.0_dp)
                    do lever_j = 1, solver%Ny
                        do lever_i = 1, solver%Nx
                            stage_l(lever_c,lever_i,lever_j) = lwork(lever_i,lever_j)
                        end do
                    end do
                end do
                do lever_j = 1, solver%Ny
                    do lever_i = 1, solver%Nx
                        lever_res = max(lever_res,maxval(abs(stage_a(:,lever_i,lever_j)-stage_b(:,lever_i,lever_j)+ &
                            h*matmul(qmat,stage_l(:,lever_i,lever_j)))))
                    end do
                end do
                if (.not. (lever_res < lever_dn) .or. .not. all(ieee_is_finite(stage_b))) stage_b = 0.0_dp
            end if
        end if
        block_iterations = 0
        if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            if (options%use_stage_adi) then
                linear_options%backend = STAGE_ADI_GMRES
                stats%adi_stage_solves = stats%adi_stage_solves+1
                call solve_stage_adi_variable(solver,diffusion,h*qmat,stage_a,stage_b, &
                    linear_options,options%adi_delta,options%adi_max_cycles, &
                    workspace%adi_workspace,linear_result,adi_diagnostics)
                call accumulate_adi_work(stats,adi_diagnostics)
            else
                call fast_coupled_variable(solver,h,qmat,diffusion,stage_a,stage_b, &
                    linear_options,linear_result,workspace%block_workspace)
            end if
        else if (options%general_stage_linear_rtol > 0.0_dp .and. .not. present(accuracy)) then
            ! v27: stage-only linear target; the estimator solve below keeps linear_rtol.
            linear_options%rtol = min(linear_rtol,options%general_stage_linear_rtol)
            call fast_coupled_general(solver,general_op,h,qmat,stage_a,stage_b, &
                linear_options,linear_result,workspace%block_workspace)
            linear_options%rtol = linear_rtol
        else
            call fast_coupled_general(solver,general_op,h,qmat,stage_a,stage_b, &
                linear_options,linear_result,workspace%block_workspace)
        end if
        block_iterations = linear_result%iterations
        ! The estimator retains its original iteration policy.
        linear_options%max_residual_replacements = 0
        if (bound_active .and. lever_est > 0.0_dp) linear_options%rtol = max(linear_options%rtol,lever_est)
        if (present(accuracy)) then
            accuracy%block_attempted = .true.
            accuracy%block_result = linear_result
        end if
        if (linear_result%status /= SPATIAL_SUCCESS .or. &
            .not. linear_result%residual_certified) then
            info = merge(4,2,linear_result%status == SPATIAL_ALLOCATION_FAILURE)
            goto 900
        end if
        if (bound_active .and. lever_warm > 0) then
            lever_last_its = max(block_iterations,1)
            if (maxval(abs(stage_b)) <= 0.0_dp) lever_last_its = 2
            lever_alloc = 0
            if (allocated(workspace%nl_kprev)) then
                if (any(shape(workspace%nl_kprev) /= [3,solver%Nx,solver%Ny])) deallocate(workspace%nl_kprev)
            end if
            if (.not. allocated(workspace%nl_kprev)) &
                allocate(workspace%nl_kprev(3,solver%Nx,solver%Ny),stat=lever_alloc)
            if (lever_alloc == 0) then
                workspace%nl_kprev = stage_b
                workspace%nl_tprev = lever_t
                workspace%nl_hprev = h
                workspace%nl_have_prev = .true.
            end if
        end if

        if (present(accuracy)) then
            ! Observe r=d-(I-h*Q*L)S while RHS and committed S still exist.
            ! These extra actions only populate trial statistics. The
            ! original recovered derivative residual remains the gate.
            accuracy_residual = stage_b
            do component = 1, 3
                work = stage_b(component,:,:)
                call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                    operator_info,diffusion,general_op)
                stats%stage_accuracy_additional_operator_applications = &
                    stats%stage_accuracy_additional_operator_applications+1
                if (operator_info /= 0) then
                    info = 3
                    goto 900
                end if
                do a = 1, 3
                    accuracy_residual(a,:,:) = accuracy_residual(a,:,:)-h*qmat(a,component)*lwork
                end do
            end do
            accuracy_residual = stage_a-accuracy_residual
            accuracy%condensed_residual_inf = maxval(abs(accuracy_residual))
            do a = 1, 3
                work = 0.0_dp
                do component = 1, 3
                    work = work+AR(a,component)*accuracy_residual(component,:,:)
                end do
                call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                    operator_info,diffusion,general_op)
                stats%stage_accuracy_additional_operator_applications = &
                    stats%stage_accuracy_additional_operator_applications+1
                if (operator_info /= 0) then
                    info = 3
                    goto 900
                end if
                accuracy%transfer_inf = max(accuracy%transfer_inf,h*maxval(abs(lwork)))
            end do
            if (.not. ieee_is_finite(accuracy%condensed_residual_inf) .or. &
                .not. ieee_is_finite(accuracy%transfer_inf)) then
                info = 3
                goto 900
            end if
            accuracy%transfer_evaluated = .true.
        end if

        if (bound_active .and. .not. skip_ind) then
            ! Bound acceptance, condensed part.  STAGE_L is unused until the
            ! recovered stages are formed, so it holds L x for each component.
            ! r = d-(I-h Q L)x; the coefficient term compares Q and d with
            ! their evaluation in reversed mode order.
            do component = 1, 3
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        work(i,j) = stage_b(component,i,j)
                    end do
                end do
                if (r3_tau) then
                    call r3_apply_bound(solver,operator_kind,r3_ord,work,lwork,r3_trho,operator_info, &
                        diffusion,general_op)
                else if (rank3) then
                    call r3_apply(solver,operator_kind,r3_ord,work,lwork,operator_info,diffusion,general_op)
                else
                call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                    operator_info,diffusion,general_op)
                end if
                if (operator_info /= 0) then
                    info = 3
                    goto 900
                end if
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        stage_l(component,i,j) = lwork(i,j)
                    end do
                end do
                if (r3_tau) then
                    ! tau_L: rho_x for L x_c (computed with it above).
                    r3_tx_sq(component) = certificate_field_squares(r3_trho)
                    if (r3_dumping) then
                        r3_dump(1+component,:,:) = r3_trho
                        r3_dump(10+component,:,:) = work
                    end if
                end if
            end do
            if (rank3) then
                ! Part 1 as v28; the pointwise terms of part 2 (LEMMA.md 4(c)): the evaluation error of
                ! the residual and h E_Q |L x|. No reversed-order pass.
                r3_res_sq = certificate_squares()
                r3_ac_sq = certificate_squares()
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        rvec = stage_a(:,i,j)-stage_b(:,i,j)+h*matmul(qmat,stage_l(:,i,j))
                        call certificate_add_square(r3_res_sq,rvec)
                        r3_v = r3_g5*(abs(stage_a(:,i,j))+abs(stage_b(:,i,j))+ &
                            h*matmul(abs(qmat),abs(stage_l(:,i,j))))+h*matmul(r3_eq,abs(stage_l(:,i,j)))
                        call certificate_add_square(r3_ac_sq,r3_v)
                    end do
                end do
            else
            qrev = 0.0_dp
            do l = solver%n_exp, 1, -1
                qrev = qrev+solver%c_coef(l)*ramem(:,:,l)
            end do
            bound_r_ssq = 0.0_dp
            bound_ac_ssq = 0.0_dp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    drev = 0.0_dp
                    do l = solver%n_exp, 1, -1
                        base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                      fstage(2:4,i,j)
                        k_vector = matmul(rmem(:,:,l),base_vector)
                        drev = drev+solver%c_coef(l)*k_vector
                    end do
                    rvec = stage_a(:,i,j)-stage_b(:,i,j)+h*matmul(qmat,stage_l(:,i,j))
                    acvec = h*matmul(qmat-qrev,stage_l(:,i,j))+(stage_a(:,i,j)-drev)
                    bound_r_ssq = bound_r_ssq+dot_product(bR,rvec**2)
                    bound_ac_ssq = bound_ac_ssq+dot_product(bR,acvec**2)
                end do
            end do
            allocate(bound_e_ssq(solver%n_exp),bound_zeta_ssq(solver%n_exp))
            bound_e_ssq = 0.0_dp
            bound_zeta_ssq = 0.0_dp
            bound_delta_ssq = 0.0_dp
            bound_eta_ssq = 0.0_dp
            end if
        end if

        if (r3_tau) then
            ! tau_L: w = (gamma_3 + 2u) sum_k max_a |A_s,ak| |x_k| covers fl(A_s x)_a - A x for every a
            ! (the rounding of the three-term sum and |A - A_s| <= 2u|A_s|); one |L| w serves all stages.
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    r3_wa(i,j) = (r3_g3+2.0_dp*r3_u)*((maxval(abs(AR(:,1)))*abs(stage_b(1,i,j))+ &
                        maxval(abs(AR(:,2)))*abs(stage_b(2,i,j)))+maxval(abs(AR(:,3)))*abs(stage_b(3,i,j)))
                end do
            end do
            call r3_operator_abs(solver,operator_kind,r3_wa,r3_lw,diffusion,general_op)
        end if
        ! The block right-hand side is dead after the solve.  Reuse its three
        ! fields for L_D(A_R S), retaining only the block solution in STAGE_B.
        do a = 1, 3
            work = 0.0_dp
            do component = 1, 3
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        work(i,j) = work(i,j)+AR(a,component)*stage_b(component,i,j)
                    end do
                end do
            end do
            if (r3_tau) then
                call r3_apply_bound(solver,operator_kind,r3_ord,work,lwork,r3_trho,operator_info, &
                    diffusion,general_op)
            else if (rank3) then
                call r3_apply(solver,operator_kind,r3_ord,work,lwork,operator_info,diffusion,general_op)
            else
            call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                                                  operator_info,diffusion,general_op)
            end if
            if (operator_info /= 0) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_a(a,i,j) = lwork(i,j)
                end do
            end do
            if (r3_tau) then
                ! tau_L: rho_y = rho(L v_a) + |L| w, v_a = fl(A_s x)_a (r3_lw = |L| w, before the loop).
                r3_trho = r3_trho+r3_lw
                r3_ty_sq(a) = certificate_field_squares(r3_trho)
                if (r3_dumping) then
                    r3_dump(4+a,:,:) = work
                    r3_dump(7+a,:,:) = r3_trho
                end if
            end if
        end do

        if (r3_scr) then
            ! tau_L, mode 3: the norms of u^n and x for the screen, and (unless the running bound is fused into
            ! this attempt) a copy of x for a second pass, since pass 2 overwrites STAGE_B.
            if (.not. r3_tau) then
                if (allocated(r3_xs)) then
                    if (size(r3_xs,2) /= solver%Nx .or. size(r3_xs,3) /= solver%Ny) deallocate(r3_xs)
                end if
                if (.not. allocated(r3_xs)) then
                    allocate(r3_xs(3,solver%Nx,solver%Ny),stat=ierr)
                    if (ierr /= 0) then
                        info = 4
                        goto 900
                    end if
                end if
                r3_xs = stage_b
            end if
            r3_x_sq = certificate_squares()
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    call certificate_add_square(r3_x_sq,stage_b(:,i,j))
                end do
            end do
            r3_nx = certificate_norm(r3_x_sq)
            r3_nu = certificate_norm(certificate_field_squares(uold))
        end if
        if (rank3) then
            ! Pass 2 (LEMMA.md 2): z_new = rho_l z_l + beta_l.w (no reduction over the modes), the
            ! physical stages U = (sum_l s_l z_l + G w) + u0, the endpoint u_new = U_3, the ESTRAD right
            ! side, and the pointwise bounds of parts 4 and 6 (LEMMA.md 4(e)-(f)).
            r3_e_sq = certificate_squares()
            r3_eta_sq = certificate_squares()
            if (.not. skip_ind) then
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    r3_w = luold(i,j)+fstage(2:4,i,j)+h*stage_a(:,i,j)
                    do l = 1, r3_m
                        znew(l,i,j) = r3_rho(l)*zold(l,i,j)+(r3_beta(l,1)*r3_w(1)+r3_beta(l,2)*r3_w(2)+ &
                            r3_beta(l,3)*r3_w(3))
                    end do
                    do a = 1, 3
                        r3_gw(a) = r3_g(a,1)*r3_w(1)+r3_g(a,2)*r3_w(2)+r3_g(a,3)*r3_w(3)
                        r3_uh(a) = (r3_store(a,i,j)+r3_gw(a))+u0(i,j)
                    end do
                    stage_b(:,i,j) = r3_uh
                    unew(i,j) = r3_uh(3)
                    qfield(i,j) = qfield(i,j)+sigma_err*(luold(i,j)+fstage(1,i,j))+ &
                        (r3_theta(1)*r3_w(1)+r3_theta(2)*r3_w(2)+r3_theta(3)*r3_w(3))
                    do a = 1, 3
                        r3_v(a) = r3_g2*(abs(luold(i,j))+abs(fstage(1+a,i,j))+h*abs(stage_a(a,i,j)))+r3_tiny
                    end do
                    call certificate_add_square(r3_e_sq,r3_v)
                    r3_s1 = r3_store(4,i,j)
                    do a = 1, 3
                        r3_v(a) = r3_g1*abs(r3_uh(a))+(r3_gb3*r3_ks(a)+r3_kes(a))*r3_s1+ &
                            (r3_gb3*abs(r3_g(a,1))+r3_eg(a,1))*abs(r3_w(1))+ &
                            (r3_gb3*abs(r3_g(a,2))+r3_eg(a,2))*abs(r3_w(2))+ &
                            (r3_gb3*abs(r3_g(a,3))+r3_eg(a,3))*abs(r3_w(3))+r3_tiny
                    end do
                    call certificate_add_square(r3_eta_sq,r3_v)
                end do
            end do
            else
            ! v31 (BOUND_SKIP_INDICATOR): the same pass without the pointwise bounds of parts 4 and 6.
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    r3_w = luold(i,j)+fstage(2:4,i,j)+h*stage_a(:,i,j)
                    do l = 1, r3_m
                        znew(l,i,j) = r3_rho(l)*zold(l,i,j)+(r3_beta(l,1)*r3_w(1)+r3_beta(l,2)*r3_w(2)+ &
                            r3_beta(l,3)*r3_w(3))
                    end do
                    do a = 1, 3
                        r3_gw(a) = r3_g(a,1)*r3_w(1)+r3_g(a,2)*r3_w(2)+r3_g(a,3)*r3_w(3)
                        r3_uh(a) = (r3_store(a,i,j)+r3_gw(a))+u0(i,j)
                    end do
                    stage_b(:,i,j) = r3_uh
                    unew(i,j) = r3_uh(3)
                    qfield(i,j) = qfield(i,j)+sigma_err*(luold(i,j)+fstage(1,i,j))+ &
                        (r3_theta(1)*r3_w(1)+r3_theta(2)*r3_w(2)+r3_theta(3)*r3_w(3))
                end do
            end do
            end if
            if (vt_on) then
                ! v33 prototype: ||w^_k||_2^2 for Xi_n, with w^ formed as pass 2 formed it.
                vt_w_sq = certificate_squares()
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        r3_w = luold(i,j)+fstage(2:4,i,j)+h*stage_a(:,i,j)
                        call certificate_add_square(vt_w_sq,r3_w)
                    end do
                end do
            end if
        else
        ! Stream over memory modes.  Full (3,m,N) derivative and increment
        ! tensors are unnecessary: local three-vectors suffice to update the
        ! candidate, construct the ESTRAD right-hand side, and accumulate the
        ! three physical stage fields in the now-dead solution buffer.
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                stage_b(:,i,j) = u0(i,j)
            end do
        end do
        qfield = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                unew(i,j) = u0(i,j)
            end do
        end do
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                physical_sum = u0(i,j)
                physical_comp = 0.0_dp
                stage_sum = u0(i,j)
                stage_comp = 0.0_dp
                if (bound_active) then
                    old_hi = u0(i,j)
                    old_lo = 0.0_dp
                    st_hi = u0(i,j)
                    st_lo = 0.0_dp
                end if
                do l = 1, solver%n_exp
                    denom = aerr+solver%gam_coef(l)
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)+h*stage_a(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    znew(l,i,j) = zold(l,i,j)+h*dot_product(bR,k_vector)
                    ! Kahan accumulation changes only these weighted sums.
                    ! Preserve mode order and all original rounded products.
                    physical_y = solver%c_coef(l)*znew(l,i,j)-physical_comp
                    physical_tmp = physical_sum+physical_y
                    physical_comp = (physical_tmp-physical_sum)-physical_y
                    physical_sum = physical_tmp
                    stage_y = solver%c_coef(l)*(zold(l,i,j)+zinc_vector)-stage_comp
                    stage_tmp = stage_sum+stage_y
                    stage_comp = (stage_tmp-stage_sum)-stage_y
                    stage_sum = stage_tmp
                    if (bound_active) then
                        call dd_add_product(old_hi,old_lo,solver%c_coef(l),zold(l,i,j))
                        do a = 1, 3
                            zst = zold(l,i,j)+zinc_vector(a)
                            call dd_add_product(st_hi(a),st_lo(a),solver%c_coef(l),zst)
                            bound_zeta_ssq(l) = bound_zeta_ssq(l)+bR(a)*zst**2
                        end do
                        evec = k_vector+solver%gam_coef(l)*zinc_vector-base_vector
                        bound_e_ssq(l) = bound_e_ssq(l)+dot_product(bR,evec**2)
                    end if
                    if (present(witness_stage)) then
                        do a = 1, 3
                            witness_stage(a,l,i,j) = zold(l,i,j)+zinc_vector(a)
                        end do
                    end if
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                fstage(1,i,j)+dot_product(DD,zinc_vector)/h
                    qfield(i,j) = qfield(i,j)+solver%c_coef(l)*rhs_value/denom
                end do
                unew(i,j) = physical_sum
                stage_b(:,i,j) = stage_sum
                if (bound_active) then
                    bound_delta_ssq = bound_delta_ssq+((old_hi-uold(i,j))+old_lo)**2
                    do a = 1, 3
                        bound_eta_ssq = bound_eta_ssq+ &
                            bR(a)*((stage_sum(a)-st_hi(a))-st_lo(a))**2
                    end do
                end if
            end do
        end do
        end if
        if (.not. all(ieee_is_finite(stage_b)) .or. &
            .not. all(ieee_is_finite(znew)) .or. .not. all(ieee_is_finite(unew)) .or. &
            .not. all(ieee_is_finite(qfield))) then
            info = 3
            goto 900
        end if
        if (associated(obs%weights)) call observe_stages(obs,stage_b)
        if (skip_ind) then
            ! v31 (BOUND_SKIP_INDICATOR): no indicator; radau5_2d_integrate_variable accepts on the attempt alone.
            acceptance_bound = 0.0_dp
            if (present(acceptance_parts)) acceptance_parts = 0.0_dp
            if (present(acceptance_endpoint_mismatch)) acceptance_endpoint_mismatch = 0.0_dp
        else if (bound_active) then
            ! v25: for dissipative L on the general route the residual terms carry C_*h
            ! (Proposition 4.3); the symmetric route keeps h.
            resid_coef = h
            if (operator_kind == RADAU_OPERATOR_GENERAL) resid_coef = C_STAR_DISSIPATIVE*h
            if (rank3) then
                ! LEMMA.md 4, norm assembly. PHI = 1 + gamma_K, K = 2(N+m)+128, covers the binary64
                ! evaluation of every part (and of the final sum) and the u-level error of bR, a_Pi, C_*.
                r3_phi = 1.0_dp+r3_gamma(2*(solver%Nx*solver%Ny+r3_m)+128)
                r3_z_norm = certificate_norm(r3_z_sq)
                do a = 1, 3
                    r3_b2(a) = certificate_norm(r3_ac_sq(a))+certificate_norm(r3_k0_sq(a))+ &
                        sum(certificate_product(r3_pi(a,:),r3_z_norm))
                end do
                bound_parts(1) = certificate_product(resid_coef,certificate_stage_norm(r3_res_sq))
                bound_parts(2) = certificate_product(2.0_dp*resid_coef,certificate_vector_norm(r3_b2))
                bound_parts(3) = certificate_norm(r3_delta_sq)
                bound_parts(4) = certificate_product(r3_emult,certificate_stage_norm(r3_e_sq))
                bound_parts(5) = 0.0_dp
                bound_parts(6) = certificate_stage_norm(r3_eta_sq)
                bound_parts = certificate_product(r3_phi,bound_parts)
                if (vt_on) then
                    ! v33 prototype: Xi_n (THEORY.md §5) = phi [sum_l w_l a_l N_l + sum_k (sum_l w_l b_lk)||w^_k||_2
                    ! + 8 2^-1074 sqrt(N) sum_l w_l], phi = 1 + gamma_K, K = 2(N+m)+128, as the indicator's (N_l and
                    ! ||w^_k|| are sequential sums over the grid; review F2); plus 2^-1075(1+3h) sum_k||w^_k||_2 times
                    ! the weight of the modes with a subnormal coefficient (review F3).
                    vt_wn = certificate_norm(vt_w_sq)
                    vt_xi = 0.0_dp
                    do l = 1, r3_m
                        vt_xi = vt_xi+certificate_product(certificate_product(solver%c_coef(l),vt_a(l)),r3_z_norm(l))
                    end do
                    vt_xi = vt_xi+sum(certificate_product(vt_b,vt_wn))+ &
                        certificate_product(8.0_dp*sqrt(real(solver%Nx,dp)*real(solver%Ny,dp))*sum(solver%c_coef), &
                        tiny(1.0_dp)*epsilon(1.0_dp))
                    if (vt_wsub > 0.0_dp) then
                        vt_xi = vt_xi+certificate_product(certificate_product( &
                            certificate_product(0.5_dp*(1.0_dp+3.0_dp*h),sum(vt_wn)),vt_wsub), &
                            tiny(1.0_dp)*epsilon(1.0_dp))
                        stats%validated_subnormal_attempts = stats%validated_subnormal_attempts+1
                    end if
                    stats%last_validated_xi = certificate_product(r3_phi,vt_xi)
                end if
                if (r3_tau .or. r3_scr) then
                    ! tau_L (LEMMA.md 6): r_a gains h S_h lam_x + P 1 lam_u (residual, endpoint factor kappa);
                    ! e gains 1 lam_u + h lam_y (recovery, factor sum_l c_l min(h a_Pi, 1/gamma_l)).
                    do a = 1, 3
                        r3_p1(a) = sum(abs(r3_pm(a,:))+r3_epm(a,:))
                    end do
                    r3_pnorm = certificate_vector_norm(r3_p1)
                end if
                if (r3_tau) then
                    r3_tx_norm = certificate_stage_norm(r3_tx_sq)
                    r3_ty_norm = certificate_stage_norm(r3_ty_sq)
                    call certificate_operator_parts(r3_phi,resid_coef,r3_emult,r3_pnorm,h, &
                        r3_tu_norm,r3_tx_norm,r3_ty_norm,r3_tau1,r3_tau4)
                end if
                if (r3_scr) then
                    ! tau_L, mode 3 screen (TAU_L.md 6): every evaluation here has at most 10 roundings from a
                    ! leaf to the result, so |fl(L f) - L f| <= gamma_10 abs(L)|f| + the underflow term, and
                    ! ||abs(L)||_2 <= lam (once per solve). Norms replace the componentwise bounds.
                    if (stats%tau_lambda <= 0.0_dp) call r3_operator_lambda(solver,operator_kind, &
                        stats%tau_lambda,diffusion,general_op)
                    r3_un = certificate_product(certificate_product(64.0_dp*tiny(1.0_dp)*epsilon(1.0_dp), &
                        1.0_dp+stats%tau_lambda),sqrt(real(solver%Nx,dp)*real(solver%Ny,dp)))
                    r3_bu = certificate_product(r3_gamma(10)*stats%tau_lambda,r3_nu)+r3_un
                    r3_bx = certificate_vector_norm(certificate_product(r3_gamma(10)*stats%tau_lambda,r3_nx)+r3_un)
                    do a = 1, 3
                        r3_by(a) = certificate_product(r3_gamma(10)*stats%tau_lambda*(1.0_dp+r3_g3), &
                            sum(certificate_product(abs(AR(a,:)),r3_nx)))+r3_un+ &
                            certificate_product(stats%tau_lambda*(r3_g3+2.0_dp*r3_u), &
                            sum(certificate_product(maxval(abs(AR),dim=1),r3_nx)))
                    end do
                    call certificate_operator_parts(r3_phi,resid_coef,r3_emult,r3_pnorm,h, &
                        r3_bu,r3_bx,certificate_vector_norm(r3_by),r3_bt1,r3_bt4)
                    r3_btau = r3_bt1+3.0_dp*r3_bt4
                end if
            else
            bound_parts(1) = resid_coef*sqrt(bound_r_ssq)
            bound_parts(2) = 2.0_dp*resid_coef*sqrt(bound_ac_ssq)
            bound_parts(3) = sqrt(bound_delta_ssq)
            bound_parts(4) = 0.0_dp
            bound_parts(5) = 0.0_dp
            do l = 1, solver%n_exp
                bound_mult = h*A_PI_RADAU
                if (solver%gam_coef(l) > 0.0_dp) &
                    bound_mult = min(bound_mult,1.0_dp/solver%gam_coef(l))
                bound_parts(4) = bound_parts(4)+ &
                    solver%c_coef(l)*bound_mult*sqrt(bound_e_ssq(l))
                bound_parts(5) = bound_parts(5)+solver%c_coef(l)*sqrt(bound_zeta_ssq(l))
            end do
            bound_parts(5) = epsilon(1.0_dp)*bound_parts(5)
            bound_parts(6) = sqrt(bound_eta_ssq)
            end if
            if (.not. all(ieee_is_finite(bound_parts))) then
                info = 3
                goto 900
            end if
            ! DOT_PRODUCT(bR,K) and MATMUL(AR,K) can round separately.
            ! Compare the returned endpoint with the recovered third stage,
            ! then add its spatial norm directly to the empirical endpoint
            ! indicator. The six existing stage/recovery parts retain their API.
            work = unew-stage_b(3,:,:)
            call safe_norm2(work,bound_endpoint_mismatch,norm_info)
            if (norm_info /= 0) then
                info = 3
                goto 900
            end if
            acceptance_bound = bound_parts(1)+bound_parts(2)+3.0_dp*(bound_parts(3)+ &
                bound_parts(4)+bound_parts(5)+bound_parts(6))+bound_endpoint_mismatch
            if (r3_tau) then
                if (.not. r3_scr) then
                stats%last_tau_parts = [r3_tau1,r3_tau4]
                stats%max_tau_parts = max(stats%max_tau_parts,stats%last_tau_parts)
                stats%last_tau_value = r3_tau1+3.0_dp*r3_tau4
                if (acceptance_bound > 0.0_dp) stats%max_tau_over_bound = &
                    max(stats%max_tau_over_bound,stats%last_tau_value/acceptance_bound)
                end if
                if (r3_dumping) then
                    write(r3_dump_file,'(a,"/tau_",i5.5,".bin")') trim(r3_dump_dir),r3_tau_count
                    open(newunit=r3_dump_unit,file=trim(r3_dump_file),access='stream',form='unformatted', &
                         status='replace',action='write')
                    write(r3_dump_unit) 2, solver%Nx, solver%Ny, operator_kind, r3_ord, r3_tau_count
                    write(r3_dump_unit) h, resid_coef, r3_phi, r3_emult, r3_pnorm, r3_tau1, r3_tau4, &
                        acceptance_bound
                    if (operator_kind == RADAU_OPERATOR_GENERAL) then
                        write(r3_dump_unit) general_op%dx, general_op%dy, general_op%a_coef, general_op%b_coef, &
                            general_op%c_coef, general_op%d_coef, general_op%e_coef, general_op%g_coef
                    else
                        write(r3_dump_unit) solver%dx, solver%dy, diffusion
                    end if
                    write(r3_dump_unit) uold, luold, stage_l, stage_a, r3_dump
                    close(r3_dump_unit)
                end if
                if (options%bound_tau_l == 2) acceptance_bound = acceptance_bound+stats%last_tau_value
            end if
            if (r3_scr) then
                ! tau_L, mode 3: the screen's value decides unless the indicator lies within it below the
                ! tolerance (the integrator's, from the same norms); then the running bound is evaluated and the
                ! smaller of the two (both valid) is added. The next attempt fuses it if this one needed it.
                call safe_norm2(uold,r3_n1,r3_ninfo)
                if (r3_ninfo == 0) call safe_norm2(unew,r3_n2,r3_ninfo)
                r3_tol = options%bound_acceptance_fraction*(options%atol_u* &
                    sqrt(real(solver%Nx,dp)*real(solver%Ny,dp))+options%rtol*max(r3_n1,r3_n2))
                r3_full = r3_screen_test == 1 .or. (r3_ninfo == 0 .and. acceptance_bound <= r3_tol .and. &
                    acceptance_bound+r3_btau > r3_tol)
                if (r3_tau) then
                    stats%tau_full_passes = stats%tau_full_passes+1
                else if (r3_full) then
                    ! Second pass: the running bounds of the attempt's seven applications, on the same inputs
                    ! (u^n; the copy of x; v_a = fl(A_s x)_a recomputed in the code's order).
                    allocate(r3_trho(solver%Nx,solver%Ny),r3_wa(solver%Nx,solver%Ny),r3_lw(solver%Nx,solver%Ny), &
                             r3_vs(solver%Nx,solver%Ny),stat=ierr)
                    if (ierr /= 0) then
                        info = 4
                        goto 900
                    end if
                    call r3_operator_bound(solver,operator_kind,r3_ord,uold,r3_trho,diffusion,general_op)
                    r3_tu_norm = certificate_norm(certificate_field_squares(r3_trho))
                    do component = 1, 3
                        do j = 1, solver%Ny
                            do i = 1, solver%Nx
                                r3_vs(i,j) = r3_xs(component,i,j)
                            end do
                        end do
                        call r3_operator_bound(solver,operator_kind,r3_ord,r3_vs,r3_trho,diffusion,general_op)
                        r3_tx_sq(component) = certificate_field_squares(r3_trho)
                    end do
                    do j = 1, solver%Ny
                        do i = 1, solver%Nx
                            r3_wa(i,j) = (r3_g3+2.0_dp*r3_u)*((maxval(abs(AR(:,1)))*abs(r3_xs(1,i,j))+ &
                                maxval(abs(AR(:,2)))*abs(r3_xs(2,i,j)))+maxval(abs(AR(:,3)))*abs(r3_xs(3,i,j)))
                        end do
                    end do
                    call r3_operator_abs(solver,operator_kind,r3_wa,r3_lw,diffusion,general_op)
                    do a = 1, 3
                        r3_vs = 0.0_dp
                        do component = 1, 3
                            do j = 1, solver%Ny
                                do i = 1, solver%Nx
                                    r3_vs(i,j) = r3_vs(i,j)+AR(a,component)*r3_xs(component,i,j)
                                end do
                            end do
                        end do
                        call r3_operator_bound(solver,operator_kind,r3_ord,r3_vs,r3_trho,diffusion,general_op)
                        r3_trho = r3_trho+r3_lw
                        r3_ty_sq(a) = certificate_field_squares(r3_trho)
                    end do
                    r3_tx_norm = certificate_stage_norm(r3_tx_sq)
                    r3_ty_norm = certificate_stage_norm(r3_ty_sq)
                    call certificate_operator_parts(r3_phi,resid_coef,r3_emult,r3_pnorm,h, &
                        r3_tu_norm,r3_tx_norm,r3_ty_norm,r3_tau1,r3_tau4)
                    stats%tau_full_passes = stats%tau_full_passes+1
                    stats%tau_second_passes = stats%tau_second_passes+1
                end if
                if ((r3_tau .or. r3_full) .and. (r3_screen_test == 1 .or. &
                    r3_tau1+3.0_dp*r3_tau4 < r3_btau)) then
                    r3_bt1 = r3_tau1
                    r3_bt4 = r3_tau4
                    r3_btau = r3_tau1+3.0_dp*r3_tau4
                end if
                stats%tau_fuse_next = r3_full
                stats%last_tau_parts = [r3_bt1,r3_bt4]
                stats%max_tau_parts = max(stats%max_tau_parts,stats%last_tau_parts)
                stats%last_tau_value = r3_btau
                if (acceptance_bound > 0.0_dp) stats%max_tau_over_bound = &
                    max(stats%max_tau_over_bound,r3_btau/acceptance_bound)
                acceptance_bound = acceptance_bound+r3_btau
            end if
            ! Before a source turns on, the operator and pointwise products can
            ! underflow even when the spatial norms themselves are scaled.
            ! This independent bound uses only the stored data and returned field.
            if (rank3 .and. acceptance_bound < sqrt(tiny(1.0_dp))) then
                if (all(u0 == 0.0_dp) .and. all(zold == 0.0_dp)) then
                    acceptance_bound = max(acceptance_bound, &
                        zero_state_endpoint_bound(h,solver%c_coef,fstage(2:4,:,:),unew))
                end if
            end if
            if (.not. ieee_is_finite(acceptance_bound)) then
                info = 3
                goto 900
            end if
            if (present(acceptance_parts)) acceptance_parts = bound_parts
            if (present(acceptance_endpoint_mismatch)) &
                acceptance_endpoint_mismatch = bound_endpoint_mismatch
        end if
        if (present(witness_stage)) then
            if (.not. all(ieee_is_finite(witness_stage))) then
                info = 3
                goto 900
            end if
        end if

        if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            linear_options%backend = SPATIAL_VARIABLE_CG
            if (present(accuracy)) then
                linear_options%rtol = linear_rtol
                linear_options%atol = options%linear_atol
                accuracy%estimator_rhs_norm = maxval(abs(qfield))
                accuracy%estimator_rtol = linear_options%rtol
                accuracy%estimator_atol = linear_options%atol
            end if
            eu = 0.0_dp
            estimator_iterations = 0
            if (options%use_stage_adi) then
                linear_options%backend = STAGE_ADI_GMRES
                stats%adi_estimator_solves = stats%adi_estimator_solves+1
                call solve_scalar_adi_variable(solver,diffusion,sigma_err,qfield,eu, &
                    linear_options,options%adi_delta,options%adi_max_cycles, &
                    workspace%adi_workspace,linear_result,adi_diagnostics)
                call accumulate_adi_work(stats,adi_diagnostics)
            else
                call fast_shifted_variable(solver,sigma_err,diffusion,qfield,eu, &
                    linear_options,linear_result,workspace%scalar_workspace)
            end if
            estimator_iterations = linear_result%iterations
            if (present(accuracy)) then
                accuracy%estimator_attempted = .true.
                accuracy%estimator_result = linear_result
            end if
            if (linear_result%status /= SPATIAL_SUCCESS .or. &
                .not. linear_result%residual_certified) then
                info = merge(4,2,linear_result%status == SPATIAL_ALLOCATION_FAILURE)
                goto 900
            end if
            ! QFIELD is dead as soon as the scalar solve returns; reuse it for L_D e_u.
            call apply_selected_physical_operator(solver,operator_kind,eu,qfield, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0 .or. .not. all(ieee_is_finite(eu))) then
                info = 3
                goto 900
            end if
        end if

        if (lean) then
            ! v24 (opt1): the diagnostic original-stage residual and the per-mode ez are not formed.
            stage_residual = 0.0_dp
        else
        ! Apply the physical operator to all three reconstructed stage fields.
        ! Keeping these three fields makes it possible to evaluate the full
        ! original stage-value residual, rather than only its largest scaled
        ! derivative component.
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = stage_b(a,i,j)
                end do
            end do
            call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0) then
                info = 3
                goto 900
            end if
            stage_l(a,:,:) = lwork
        end do

        ! Recompute the cheap local mode algebra, certify every original
        ! derivative equation, directly form R=(Zstage-Zold)-h*A*Gstage from
        ! the rounded reconstructed stage values, diagnose the stiff-accuracy
        ! mismatch, and materialise ESTRAD's memory defect.  The absolute
        ! diagnostic uses ordinary l2 over stages, the c_l weights, and the
        ! mass-scaled grid norm.
        stage_residual = 0.0_dp
        certificate_scale = 0.0_dp
        certificate_ssq = 1.0_dp
        mismatch_scale = 0.0_dp
        mismatch_ssq = 1.0_dp
        mass_scale = sqrt(solver%dx)*sqrt(solver%dy)
        norm_info = 0
        if (measure_certificate .and. &
            (.not. ieee_is_finite(mass_scale) .or. mass_scale <= 0.0_dp)) then
            info = 3
            goto 900
        end if
        if (measure_certificate) then
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)+h*stage_a(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    expected_vector = -solver%gam_coef(l)* &
                        (zold(l,i,j)+zinc_vector)+stage_l(:,i,j)+fstage(2:4,i,j)
                    do a = 1, 3
                        expected = expected_vector(a)
                        res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                        local_res = abs(k_vector(a)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                    if (measure_certificate) then
                        do a = 1, 3
                            ystage = zold(l,i,j)+zinc_vector(a)
                            stage_value_vector(a) = (ystage-zold(l,i,j))- &
                                h*dot_product(AR(a,:),expected_vector)
                        end do
                        do a = 1, 3
                            call weighted_lassq_update(mass_scale*stage_value_vector(a), &
                                solver%c_coef(l),certificate_scale, &
                                certificate_ssq,norm_info)
                        end do
                        mismatch_value = znew(l,i,j)-(zold(l,i,j)+zinc_vector(3))
                        call weighted_lassq_update(mass_scale*mismatch_value, &
                            solver%c_coef(l),mismatch_scale, &
                            mismatch_ssq,norm_info)
                        if (norm_info /= 0) then
                            info = 3
                            goto 900
                        end if
                    end if
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                fstage(1,i,j)+dot_product(DD,zinc_vector)/h
                    if (operator_kind == RADAU_OPERATOR_VARIABLE) then
                        ez(l,i,j) = (rhs_value+qfield(i,j))/denom
                    else
                        ez(l,i,j) = rhs_value/denom
                    end if
                end do
            end do
        end do
        else
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    denom = aerr+solver%gam_coef(l)
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)+h*stage_a(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    expected_vector = -solver%gam_coef(l)* &
                        (zold(l,i,j)+zinc_vector)+stage_l(:,i,j)+fstage(2:4,i,j)
                    do a = 1, 3
                        expected = expected_vector(a)
                        res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                        local_res = abs(k_vector(a)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                    if (measure_certificate) then
                        do a = 1, 3
                            ystage = zold(l,i,j)+zinc_vector(a)
                            stage_value_vector(a) = (ystage-zold(l,i,j))- &
                                h*dot_product(AR(a,:),expected_vector)
                        end do
                        do a = 1, 3
                            call weighted_lassq_update(mass_scale*stage_value_vector(a), &
                                solver%c_coef(l),certificate_scale, &
                                certificate_ssq,norm_info)
                        end do
                        mismatch_value = znew(l,i,j)-(zold(l,i,j)+zinc_vector(3))
                        call weighted_lassq_update(mass_scale*mismatch_value, &
                            solver%c_coef(l),mismatch_scale, &
                            mismatch_ssq,norm_info)
                        if (norm_info /= 0) then
                            info = 3
                            goto 900
                        end if
                    end if
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                fstage(1,i,j)+dot_product(DD,zinc_vector)/h
                    if (operator_kind == RADAU_OPERATOR_VARIABLE) then
                        ez(l,i,j) = (rhs_value+qfield(i,j))/denom
                    else
                        ez(l,i,j) = rhs_value/denom
                    end if
                end do
            end do
        end do
        end if
        if (measure_certificate) then
            if (certificate_scale > 0.0_dp) &
                stage_value_residual = certificate_scale*sqrt(certificate_ssq)
            if (mismatch_scale > 0.0_dp) &
                endpoint_mismatch = mismatch_scale*sqrt(mismatch_ssq)
        end if
        if (.not. all(ieee_is_finite(ez)) .or. &
            .not. ieee_is_finite(stage_value_residual) .or. &
            .not. ieee_is_finite(endpoint_mismatch)) then
            info = 3
            goto 900
        end if
        end if

        if (operator_kind == RADAU_OPERATOR_GENERAL) then
            ! Reuse the already-reserved block Krylov pool for the scalar
            ! ESTRAD system.  The stage fields are dead after certification,
            ! so a diagonal three-field embedding needs no additional grid
            ! allocation: only component one solves (I-sigma*L)e_u=q.
            estimator_coupling = 0.0_dp
            estimator_coupling(1,1) = 1.0_dp
            stage_a = 0.0_dp
            stage_b = 0.0_dp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_a(1,i,j) = qfield(i,j)
                end do
            end do
            linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
            if (present(accuracy)) then
                linear_options%rtol = linear_rtol
                linear_options%atol = options%linear_atol
                accuracy%estimator_rhs_norm = maxval(abs(stage_a))
                accuracy%estimator_rtol = linear_options%rtol
                accuracy%estimator_atol = linear_options%atol
            end if
            estimator_iterations = 0
            call fast_coupled_general(solver,general_op,sigma_err, &
                estimator_coupling,stage_a,stage_b,linear_options,linear_result, &
                workspace%block_workspace)
            estimator_iterations = linear_result%iterations
            if (present(accuracy)) then
                accuracy%estimator_attempted = .true.
                accuracy%estimator_result = linear_result
            end if
            if (linear_result%status /= SPATIAL_SUCCESS .or. &
                .not. linear_result%residual_certified) then
                info = merge(4,2,linear_result%status == SPATIAL_ALLOCATION_FAILURE)
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    eu(i,j) = stage_b(1,i,j)
                end do
            end do
            if (lean) then
                ! v25: the lean bound path needs only e_u (block_error_reuse); L e_u and the
                ! per-mode e_z are not formed, as on the symmetric route.
                if (.not. all(ieee_is_finite(eu))) then
                    info = 3
                    goto 900
                end if
            else
            call apply_selected_physical_operator(solver,operator_kind,eu,qfield, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0 .or. .not. all(ieee_is_finite(eu))) then
                info = 3
                goto 900
            end if
            do l = 1, solver%n_exp
                denom = aerr+solver%gam_coef(l)
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        ez(l,i,j) = ez(l,i,j)+qfield(i,j)/denom
                    end do
                end do
            end do
            if (.not. all(ieee_is_finite(ez))) then
                info = 3
                goto 900
            end if
            end if
        end if

900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
            if (measure_certificate) then
                stage_value_residual = huge(1.0_dp)
                endpoint_mismatch = huge(1.0_dp)
            end if
            if (bound_active) acceptance_bound = huge(1.0_dp)
            if (present(acceptance_endpoint_mismatch)) acceptance_endpoint_mismatch = huge(1.0_dp)
        end if
    end subroutine attempt_subdiff_physical

    subroutine attempt_diffwave_physical(solver, operator_kind, options, h, &
                                          block_iterations, estimator_iterations, &
                                          stage_residual, info, workspace, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: h
        integer, intent(out) :: block_iterations, estimator_iterations
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        real(dp), pointer, contiguous :: u1field(:,:), uold(:,:), unew(:,:), eu(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fstage(:,:,:)
        real(dp), pointer, contiguous :: rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: stage_a(:,:,:), stage_b(:,:,:), stage_c(:,:,:)
        real(dp), pointer, contiguous :: luold(:,:), vn(:,:), qfield(:,:), work(:,:), lwork(:,:)
        real(dp) :: qmat(3,3), coupling(3,3), estimator_coupling(3,3)
        real(dp) :: base_vector(3), k_vector(3)
        real(dp) :: zinc_vector(3), denom, sigma_err, aerr, expected, rhs_value
        real(dp) :: res_scale, local_res, linear_rtol
        integer :: i, j, l, a, ierr, operator_info
        type(SpatialSolveOptions) :: linear_options
        type(SpatialSolveResult) :: linear_result

        info = 0
        stage_residual = huge(1.0_dp)
        block_iterations = -1
        estimator_iterations = -1
        if (.not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if ((operator_kind == RADAU_OPERATOR_VARIABLE .and. .not. present(diffusion)) .or. &
            (operator_kind == RADAU_OPERATOR_GENERAL .and. .not. present(general_op)) .or. &
            (operator_kind /= RADAU_OPERATOR_VARIABLE .and. &
             operator_kind /= RADAU_OPERATOR_GENERAL)) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.true.)) then
            info = 4
            return
        end if
        u1field => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        fstage => workspace%fstage
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        rmem => workspace%rmem
        ramem => workspace%ramem
        stage_a => workspace%stagebank(:,:,:,1)
        stage_b => workspace%stagebank(:,:,:,2)
        stage_c => workspace%stagebank(:,:,:,3)
        luold => workspace%scalarbank(:,:,1)
        vn => workspace%scalarbank(:,:,2)
        qfield => workspace%scalarbank(:,:,3)
        work => workspace%scalarbank(:,:,4)
        lwork => workspace%scalarbank(:,:,5)
        do l = 1, solver%n_exp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    znew(l,i,j) = zold(l,i,j)
                end do
            end do
        end do
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                unew(i,j) = uold(i,j)
            end do
        end do
        eu = 0.0_dp
        ez = 0.0_dp
        if (.not. all(ieee_is_finite(u1field)) .or. &
            .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fstage))) then
            info = 3
            return
        end if

        call prepare_resolvents(solver%gam_coef,h,rmem,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        call weighted_sum_q(solver%c_coef,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 1
            goto 900
        end if
        aerr = U1/h
        if (.not. ieee_is_finite(aerr)) then
            info = 3
            goto 900
        end if
        sigma_err = 0.0_dp
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            if (.not. ieee_is_finite(denom) .or. denom <= 0.0_dp) then
                info = 3
                goto 900
            end if
            sigma_err = sigma_err+solver%c_coef(l)/denom
        end do
        if (.not. ieee_is_finite(sigma_err) .or. sigma_err < 0.0_dp) then
            info = 3
            goto 900
        end if

        call apply_selected_physical_operator(solver,operator_kind,uold,luold, &
                                              operator_info,diffusion,general_op)
        if (operator_info /= 0) then
            info = 3
            goto 900
        end if
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                vn(i,j) = u1field(i,j)
            end do
        end do
        do l = 1, solver%n_exp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    vn(i,j) = vn(i,j)+solver%c_coef(l)*zold(l,i,j)
                end do
            end do
        end do
        stage_a = 0.0_dp
        do l = 1, solver%n_exp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    stage_a(:,i,j) = stage_a(:,i,j)+solver%c_coef(l)*k_vector
                end do
            end do
        end do
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                stage_b(:,i,j) = vn(i,j)+h*matmul(AR,stage_a(:,i,j))
            end do
        end do
        coupling = matmul(AR,qmat)
        if (.not. all(ieee_is_finite(stage_b)) .or. &
            .not. all(ieee_is_finite(coupling))) then
            info = 3
            goto 900
        end if

        linear_rtol = min(options%linear_rtol,0.1_dp*options%stage_residual_tol, &
                          0.1_dp*options%rtol)
        linear_options = SpatialSolveOptions()
        if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            linear_options%backend = SPATIAL_VARIABLE_BLOCK_BICGSTAB
        else
            linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
        end if
        linear_options%rtol = linear_rtol
        linear_options%atol = options%linear_atol
        linear_options%max_iterations = options%linear_max_iterations
        linear_options%allow_fallback = .false.
        stage_c = 0.0_dp
        block_iterations = 0
        if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            call fast_coupled_variable(solver,h*h,coupling,diffusion,stage_b, &
                stage_c,linear_options,linear_result,workspace%block_workspace)
        else
            call fast_coupled_general(solver,general_op,h*h,coupling,stage_b, &
                stage_c,linear_options,linear_result,workspace%block_workspace)
        end if
        block_iterations = linear_result%iterations
        if (linear_result%status /= SPATIAL_SUCCESS .or. &
            .not. linear_result%residual_certified) then
            info = merge(4,2,linear_result%status == SPATIAL_ALLOCATION_FAILURE)
            goto 900
        end if

        ! STAGE_C is K_u.  The block right-hand side is dead, so reuse STAGE_B
        ! for h*A_R*K_u and STAGE_A for its diffusion image.  Since L_D is
        ! linear, L_D(h*A_R*K_u)=h*L_D(A_R*K_u), exactly the term needed below.
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                stage_b(:,i,j) = h*matmul(AR,stage_c(:,i,j))
            end do
        end do
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = stage_b(a,i,j)
                end do
            end do
            call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_a(a,i,j) = lwork(i,j)
                end do
            end do
        end do

        qfield = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                unew(i,j) = uold(i,j)
            end do
        end do
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)+stage_a(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    znew(l,i,j) = zold(l,i,j)+h*dot_product(bR,k_vector)
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                fstage(1,i,j)+dot_product(DD,zinc_vector)/h
                    qfield(i,j) = qfield(i,j)+solver%c_coef(l)*rhs_value/denom
                end do
            end do
        end do
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    unew(i,j) = unew(i,j)+h*bR(a)*stage_c(a,i,j)
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(znew)) .or. &
            .not. all(ieee_is_finite(unew)) .or. .not. all(ieee_is_finite(qfield))) then
            info = 3
            goto 900
        end if

        work = 0.0_dp
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = work(i,j)+DD(a)*stage_b(a,i,j)
                end do
            end do
        end do
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                qfield(i,j) = (vn(i,j)+work(i,j)/h+qfield(i,j))/aerr
            end do
        end do
        if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            linear_options%backend = SPATIAL_VARIABLE_CG
            eu = 0.0_dp
            estimator_iterations = 0
            call fast_shifted_variable(solver,sigma_err/aerr,diffusion,qfield, &
                eu,linear_options,linear_result,workspace%scalar_workspace)
            estimator_iterations = linear_result%iterations
            if (linear_result%status /= SPATIAL_SUCCESS .or. &
                .not. linear_result%residual_certified) then
                info = merge(4,2,linear_result%status == SPATIAL_ALLOCATION_FAILURE)
                goto 900
            end if
            call apply_selected_physical_operator(solver,operator_kind,eu,qfield, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0 .or. .not. all(ieee_is_finite(eu))) then
                info = 3
                goto 900
            end if
        end if

        stage_residual = 0.0_dp
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = uold(i,j)+stage_b(a,i,j)
                end do
            end do
            call apply_selected_physical_operator(solver,operator_kind,work,lwork, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = u1field(i,j)
                end do
            end do
            do l = 1, solver%n_exp
                denom = aerr+solver%gam_coef(l)
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                      fstage(2:4,i,j)+stage_a(:,i,j)
                        k_vector = matmul(rmem(:,:,l),base_vector)
                        zinc_vector = h*matmul(AR,k_vector)
                        work(i,j) = work(i,j)+solver%c_coef(l)* &
                                    (zold(l,i,j)+zinc_vector(a))
                        expected = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))+ &
                                   lwork(i,j)+fstage(a+1,i,j)
                        res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                        local_res = abs(k_vector(a)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                        if (a == 1) then
                            rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                        fstage(1,i,j)+dot_product(DD,zinc_vector)/h
                            if (operator_kind == RADAU_OPERATOR_VARIABLE) then
                                ez(l,i,j) = (rhs_value+qfield(i,j))/denom
                            else
                                ez(l,i,j) = rhs_value/denom
                            end if
                        end if
                    end do
                end do
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    res_scale = max(1.0_dp,abs(stage_c(a,i,j)),abs(work(i,j)))
                    local_res = abs(stage_c(a,i,j)-work(i,j))/res_scale
                    if (.not. ieee_is_finite(local_res)) then
                        info = 3
                        goto 900
                    end if
                    stage_residual = max(stage_residual,local_res)
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(ez))) then
            info = 3
            goto 900
        end if

        if (operator_kind == RADAU_OPERATOR_GENERAL) then
            estimator_coupling = 0.0_dp
            estimator_coupling(1,1) = 1.0_dp
            stage_a = 0.0_dp
            stage_b = 0.0_dp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_a(1,i,j) = qfield(i,j)
                end do
            end do
            linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
            estimator_iterations = 0
            call fast_coupled_general(solver,general_op,sigma_err/aerr, &
                estimator_coupling,stage_a,stage_b,linear_options,linear_result, &
                workspace%block_workspace)
            estimator_iterations = linear_result%iterations
            if (linear_result%status /= SPATIAL_SUCCESS .or. &
                .not. linear_result%residual_certified) then
                info = merge(4,2,linear_result%status == SPATIAL_ALLOCATION_FAILURE)
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    eu(i,j) = stage_b(1,i,j)
                end do
            end do
            call apply_selected_physical_operator(solver,operator_kind,eu,qfield, &
                                                  operator_info,diffusion,general_op)
            if (operator_info /= 0 .or. .not. all(ieee_is_finite(eu))) then
                info = 3
                goto 900
            end if
            do l = 1, solver%n_exp
                denom = aerr+solver%gam_coef(l)
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        ez(l,i,j) = ez(l,i,j)+qfield(i,j)/denom
                    end do
                end do
            end do
            if (.not. all(ieee_is_finite(ez))) then
                info = 3
                goto 900
            end if
        end if

900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
        end if
    end subroutine attempt_diffwave_physical

    integer function rl_semi_mode() result(mode)
        ! v36: RADAU_SEMI_RANK3=1 puts the semilinear route's memory algebra in rank-3 form (bits 1, 2 and 4 of
        ! campaign/restore_lead's prototype S; campaign/restore_lead/LEMMA.md, Proposition S). Read once; unset or 0 = v35.
        integer, save :: cached = -1
        character(len=32) :: v
        integer :: n, st, k
        if (cached < 0) then
            cached = 0
            call get_environment_variable('RADAU_SEMI_RANK3',v,n,st)
            if (st == 0 .and. n > 0) then
                read(v,*,iostat=st) k
                if (st /= 0 .or. (k /= 0 .and. k /= 1)) error stop 'RADAU_SEMI_RANK3 must be 0 or 1'
                if (k == 1) cached = 7
            end if
        end if
        mode = cached
    end function rl_semi_mode

    ! v36: the semilinear rank-3 route (campaign/restore_lead/LEMMA.md); v35's attempt_subdiff_semilinear below is unchanged
    subroutine attempt_subdiff_semilinear_rank3(obs,solver,base_op,reaction,options,nl_options, &
                                           t,h,stage_residual,info,workspace,stats)
        type(StageObservation), intent(inout) :: obs
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: base_op
        class(NonlinearReaction2D), intent(inout) :: reaction
        type(Radau2DOptions), intent(in) :: options
        type(RadauNonlinearOptions), intent(in) :: nl_options
        real(dp), intent(in) :: t, h
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        type(Radau2DStats), intent(inout) :: stats

        real(dp), pointer, contiguous :: u0(:,:), uold(:,:), unew(:,:), eu(:,:), gn(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fstage(:,:,:), rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: base(:,:,:), iterate(:,:,:), gstage(:,:,:)
        real(dp), pointer, contiguous :: residual(:,:,:), correction(:,:,:)
        real(dp), pointer, contiguous :: luold(:,:), qfield(:,:), work(:,:), lwork(:,:)
        real(dp) :: qmat(3,3), pmat(3,3), estimator_coupling(3,3)
        real(dp) :: base_vector(3), k_vector(3), zinc_vector(3)
        real(dp) :: aerr, sigma_err, denom, rhs_value, expected
        real(dp) :: res_scale, local_res, linear_rtol, stage_value
        integer :: i, j, l, a, b, ierr, reaction_info
        type(SpatialSolveOptions) :: linear_options
        type(SpatialSolveResult) :: linear_result
        real(dp) :: s_pred, lag(3,3)
        integer :: nb, nc, alloc_stat
        logical :: use_predictor
        real(dp), allocatable :: gbank(:,:,:)
        ! v32 (stage_check_screen): the screen's per-point ranges and its scalars.
        real(dp), allocatable :: sc_hi(:,:,:), sc_lo(:,:,:)
        real(dp) :: sc_p, sc_d, sc_m, sc_c, sc_s, sc_bound, sc_pmax, sc_exact_pt, sc_u
        logical :: sc_on, sc_verify, sc_point_ok
        ! v36: the semilinear rank-3 route (campaign/restore_lead/LEMMA.md)
        integer :: rlm
        logical :: rl1, rl2, rl4
        real(dp), allocatable :: rl_cr(:,:), rl_rho(:), rl_beta(:,:), rl_s(:,:), rl_e(:), rl_theta(:)
        real(dp), allocatable :: rl_vb(:,:,:), rl_tv(:,:,:), rl_sv(:,:,:)
        real(dp) :: rl_sig(3), rl_r(3), rl_t(3), rl_w, rl_wsum, rl_dsum(3), rl_g(3,3), rl_mh(3,3), rl_eh(3,3), rl_th(3,3)
        real(dp) :: rl_v(3), rl_w0, rl_a1, rl_a2, rl_a3, rl_aq, rl_zl, rl_z1, rl_z2, rl_z3, rl_c, rl_d, rl_s3, rl_tmp
        real(dp) :: rl_g3, rl_g4, rl_hg
        integer :: rl_i, rl_j

        info = 0
        stage_residual = huge(1.0_dp)
        if (.not. ieee_is_finite(t) .or. .not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.false., &
                                      .true.,.true.)) then
            info = 4
            return
        end if

        u0 => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        gn => workspace%fieldbank(:,:,5)
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        fstage => workspace%fstage
        rmem => workspace%rmem
        ramem => workspace%ramem
        base => workspace%stagebank(:,:,:,1)
        iterate => workspace%stagebank(:,:,:,2)
        gstage => workspace%stagebank(:,:,:,3)
        residual => workspace%stagebank(:,:,:,4)
        correction => workspace%stagebank(:,:,:,5)
        luold => workspace%scalarbank(:,:,1)
        qfield => workspace%scalarbank(:,:,2)
        work => workspace%scalarbank(:,:,3)
        lwork => workspace%scalarbank(:,:,4)

        rlm = rl_semi_mode()
        ! review M1, M2: e_m = e_u holds on this (subdiffusion) route only, and the energy guard reads the per-mode e_z
        rl1 = iand(rlm,1) /= 0 .and. .not. options%use_energy_guard .and. solver%alpha_val < 1.0_dp
        rl2 = iand(rlm,2) /= 0
        rl4 = iand(rlm,4) /= 0 .and. rl1
        znew = zold
        unew = uold
        eu = 0.0_dp
        if (.not. rl1) ez = 0.0_dp
        if (.not. all(ieee_is_finite(u0)) .or. .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fstage))) then
            info = 3
            return
        end if

        call prepare_resolvents(solver%gam_coef,h,rmem,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        call weighted_sum_q(solver%c_coef,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        call weighted_sum_p(solver%c_coef,rmem,pmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if

        call freeze_reaction_jacobian(reaction,solver,base_op,uold,t, &
                                      workspace%effective_operator,reaction_info)
        stats%nonlinear_jacobian_evaluations = stats%nonlinear_jacobian_evaluations+1
        if (reaction_info /= 0) then
            if (reaction_info == 6) then
                stats%nonlinear_inadmissible_failures = &
                    stats%nonlinear_inadmissible_failures+1
            else
                stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
            end if
            info = reaction_info
            goto 900
        end if
        call evaluate_reaction(reaction,solver,uold,t,gn,reaction_info)
        stats%nonlinear_function_evaluations = stats%nonlinear_function_evaluations+1
        if (reaction_info /= 0) then
            stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
            info = reaction_info
            goto 900
        end if

        aerr = U1/h
        if (.not. ieee_is_finite(aerr)) then
            info = 3
            goto 900
        end if
        sigma_err = 0.0_dp
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            if (.not. ieee_is_finite(denom) .or. denom <= 0.0_dp) then
                info = 3
                goto 900
            end if
            sigma_err = sigma_err+solver%c_coef(l)/denom
        end do
        if (.not. ieee_is_finite(sigma_err) .or. sigma_err < 0.0_dp) then
            info = 3
            goto 900
        end if

        call gen_op_apply(base_op,uold,luold)
        if (.not. all(ieee_is_finite(luold))) then
            info = 3
            goto 900
        end if
        base = 0.0_dp
        if (rl2) then
            ! v36 (prototype S) bit 2: base = P w0 - sum_l p_l z_l (the Newton iterate is checked by the original-stage test)
            allocate(rl_cr(3,solver%n_exp),stat=alloc_stat)
            if (alloc_stat /= 0) then
                info = 4
                goto 900
            end if
            do l = 1, solver%n_exp
                rl_cr(:,l) = solver%c_coef(l)*(-solver%gam_coef(l))*(rmem(:,1,l)+rmem(:,2,l)+rmem(:,3,l))
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    rl_z1 = 0.0_dp
                    rl_z2 = 0.0_dp
                    rl_z3 = 0.0_dp
                    do l = 1, solver%n_exp
                        rl_zl = zold(l,i,j)
                        rl_z1 = rl_z1+rl_cr(1,l)*rl_zl
                        rl_z2 = rl_z2+rl_cr(2,l)*rl_zl
                        rl_z3 = rl_z3+rl_cr(3,l)*rl_zl
                    end do
                    rl_v = luold(i,j)+fstage(2:4,i,j)
                    base(1,i,j) = rl_z1+(pmat(1,1)*rl_v(1)+pmat(1,2)*rl_v(2)+pmat(1,3)*rl_v(3))
                    base(2,i,j) = rl_z2+(pmat(2,1)*rl_v(1)+pmat(2,2)*rl_v(2)+pmat(2,3)*rl_v(3))
                    base(3,i,j) = rl_z3+(pmat(3,1)*rl_v(1)+pmat(3,2)*rl_v(2)+pmat(3,3)*rl_v(3))
                end do
            end do
            deallocate(rl_cr)
        else
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    base(:,i,j) = base(:,i,j)+solver%c_coef(l)*k_vector
                end do
            end do
        end do
        end if
        if (.not. all(ieee_is_finite(base))) then
            info = 3
            goto 900
        end if

        use_predictor = .false.
        if (nl_options%newton_predictor == 1 .and. workspace%nl_have_prev) then
            if (allocated(workspace%nl_kprev)) then
                if (all(shape(workspace%nl_kprev) == [3,solver%Nx,solver%Ny]) .and. &
                    workspace%nl_hprev > 0.0_dp) then
                    ! The stage derivatives K_b of the last converged attempt (start tprev, step hprev) lie on
                    ! a quadratic in s = (time-tprev)/hprev through s = cR(b); evaluate it at this attempt's stages.
                    do a = 1, 3
                        s_pred = (t+cR(a)*h-workspace%nl_tprev)/workspace%nl_hprev
                        do nb = 1, 3
                            lag(nb,a) = 1.0_dp
                            do nc = 1, 3
                                if (nc /= nb) lag(nb,a) = lag(nb,a)*(s_pred-cR(nc))/(cR(nb)-cR(nc))
                            end do
                        end do
                    end do
                    use_predictor = all(ieee_is_finite(lag))
                    if (use_predictor) then
                        do j = 1, solver%Ny
                            do i = 1, solver%Nx
                                do a = 1, 3
                                    iterate(a,i,j) = lag(1,a)*workspace%nl_kprev(1,i,j)+ &
                                        lag(2,a)*workspace%nl_kprev(2,i,j)+lag(3,a)*workspace%nl_kprev(3,i,j)
                                end do
                            end do
                        end do
                    end if
                end if
            end if
        end if
        stats%nonlinear_stage_solves = stats%nonlinear_stage_solves+1
        call solve_semilinear_reduced_newton(solver,base_op, &
            workspace%effective_operator,reaction,options,nl_options,t,h,h,qmat, &
            1.0_dp,pmat,uold,base,iterate,gstage,residual,correction,work,lwork, &
            stats,reaction_info,workspace%block_workspace,start_from_iterate=use_predictor)
        if (reaction_info /= 0) then
            info = reaction_info
            goto 900
        end if
        if (nl_options%newton_predictor == 1) then
            ! Keep the converged stage derivatives for the next attempt's predictor.
            alloc_stat = 0
            if (allocated(workspace%nl_kprev)) then
                if (any(shape(workspace%nl_kprev) /= [3,solver%Nx,solver%Ny])) deallocate(workspace%nl_kprev)
            end if
            if (.not. allocated(workspace%nl_kprev)) &
                allocate(workspace%nl_kprev(3,solver%Nx,solver%Ny),stat=alloc_stat)
            if (alloc_stat == 0) then
                workspace%nl_kprev = iterate
                workspace%nl_tprev = t
                workspace%nl_hprev = h
                workspace%nl_have_prev = .true.
            end if
        end if

        ! Materialise L(A_R S) in RESIDUAL.  The Newton residual is dead.
        do a = 1, 3
            work = 0.0_dp
            do b = 1, 3
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        work(i,j) = work(i,j)+AR(a,b)*iterate(b,i,j)
                    end do
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    residual(a,i,j) = lwork(i,j)
                end do
            end do
        end do

        ! CORRECTION now stores the completed physical stage states.
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    correction(a,i,j) = u0(i,j)
                end do
            end do
        end do
        sc_on = nl_options%stage_check_screen == 1 .or. nl_options%stage_check_screen == 2
        sc_verify = nl_options%stage_check_screen == 2
        sc_u = 0.5_dp*epsilon(1.0_dp)
        if (rl4) sc_on = .false.
        if (sc_on) then
            allocate(sc_hi(3,solver%Nx,solver%Ny),sc_lo(3,solver%Nx,solver%Ny),stat=alloc_stat)
            if (alloc_stat /= 0) then
                info = 4
                goto 900
            end if
            sc_hi = -huge(1.0_dp)
            sc_lo = huge(1.0_dp)
        end if
        unew = u0
        qfield = 0.0_dp
        if (rl4) then
            ! v36 (prototype S) bit 4 (LEMMA.md section 2): the linear route's rank-3 recovery with w = l_u + F + g + h y.
            allocate(rl_rho(solver%n_exp),rl_beta(3,solver%n_exp),rl_s(3,solver%n_exp),rl_e(solver%n_exp), &
                rl_theta(solver%n_exp),rl_vb(3,solver%Nx,solver%Ny),rl_tv(3,solver%Nx,solver%Ny), &
                rl_sv(3,solver%Nx,solver%Ny),stat=alloc_stat)
            if (alloc_stat /= 0) then
                info = 4
                goto 900
            end if
            rl_g3 = 3.0_dp*sc_u/(1.0_dp-3.0_dp*sc_u)
            rl_g4 = 4.0_dp*sc_u/(1.0_dp-4.0_dp*sc_u)
            rl_wsum = 0.0_dp
            rl_dsum = 0.0_dp
            do l = 1, solver%n_exp
                ! LEMMA 4(a) of campaign/rank3_bound: M^ as prepare_resolvents forms it, E^ = fl(I - M^ R^),
                ! Theta = |E^| + gamma_4(I + |M^||R^|) + DeltaM |R^|, DeltaM = gamma_3(I + h gamma |A_s|) + h gamma 2u |A_s|.
                rl_hg = h*solver%gam_coef(l)
                rl_mh = h*solver%gam_coef(l)*AR
                rl_mh(1,1) = rl_mh(1,1)+1.0_dp
                rl_mh(2,2) = rl_mh(2,2)+1.0_dp
                rl_mh(3,3) = rl_mh(3,3)+1.0_dp
                do rl_j = 1, 3
                    do rl_i = 1, 3
                        rl_eh(rl_i,rl_j) = -((rl_mh(rl_i,1)*rmem(1,rl_j,l)+rl_mh(rl_i,2)*rmem(2,rl_j,l))+ &
                            rl_mh(rl_i,3)*rmem(3,rl_j,l))
                        if (rl_i == rl_j) rl_eh(rl_i,rl_j) = rl_eh(rl_i,rl_j)+1.0_dp
                    end do
                end do
                rl_th = rl_g3*rl_hg*abs(AR)+rl_hg*2.0_dp*sc_u*abs(AR)
                do rl_i = 1, 3
                    rl_th(rl_i,rl_i) = rl_th(rl_i,rl_i)+rl_g3
                end do
                rl_th = abs(rl_eh)+rl_g4*matmul(abs(rl_mh),abs(rmem(:,:,l)))+matmul(rl_th,abs(rmem(:,:,l)))
                do rl_i = 1, 3
                    rl_th(rl_i,rl_i) = rl_th(rl_i,rl_i)+rl_g4
                end do
                rl_theta(l) = maxval(sum(rl_th,dim=2))*(1.0_dp+1.0e-12_dp)
                ! review S2: theta_l <= 1e-8 (measured <= 7.7e-15) keeps varrho_l <= 1.00000001e-8 ||R^_l||, so that the a priori
                ! bounds of LEMMA.md (iii)-(iv) are rounding-level; also rejects NaN
                if (.not. (rl_theta(l) <= 1.0e-8_dp)) then
                    info = 3
                    goto 900
                end if
                rl_sig = (rmem(:,1,l)+rmem(:,2,l))+rmem(:,3,l)
                rl_rho(l) = rl_sig(3)
                rl_beta(:,l) = h*ramem(3,:,l)
                rl_s(:,l) = solver%c_coef(l)*rl_sig
                ! estimator right side q (sizes the next step only; no bound): q = sum_l e_l z_l + W w0 + D.w
                rl_r = -solver%gam_coef(l)*rl_sig
                rl_t = matmul(AR,rl_r)
                denom = aerr+solver%gam_coef(l)
                rl_w = solver%c_coef(l)/denom
                rl_e(l) = rl_w*(-solver%gam_coef(l)+dot_product(DD,rl_t))
                rl_wsum = rl_wsum+rl_w
                rl_dsum = rl_dsum+rl_w*matmul(DD,ramem(:,:,l))
            end do
            rl_g = h*qmat
            if (.not. (all(ieee_is_finite(rl_rho)) .and. all(ieee_is_finite(rl_beta)) .and. &
                all(ieee_is_finite(rl_s)) .and. all(ieee_is_finite(rl_e)) .and. all(ieee_is_finite(rl_g)))) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    rl_v = luold(i,j)+fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                    rl_w0 = luold(i,j)+fstage(1,i,j)+gn(i,j)
                    rl_a1 = 0.0_dp
                    rl_a2 = 0.0_dp
                    rl_a3 = 0.0_dp
                    rl_aq = 0.0_dp
                    do l = 1, solver%n_exp
                        rl_zl = zold(l,i,j)
                        znew(l,i,j) = rl_rho(l)*rl_zl+((rl_beta(1,l)*rl_v(1)+rl_beta(2,l)*rl_v(2))+rl_beta(3,l)*rl_v(3))
                        rl_a1 = rl_a1+rl_s(1,l)*rl_zl
                        rl_a2 = rl_a2+rl_s(2,l)*rl_zl
                        rl_a3 = rl_a3+rl_s(3,l)*rl_zl
                        rl_aq = rl_aq+rl_e(l)*rl_zl
                    end do
                    correction(1,i,j) = (rl_a1+((rl_g(1,1)*rl_v(1)+rl_g(1,2)*rl_v(2))+rl_g(1,3)*rl_v(3)))+u0(i,j)
                    correction(2,i,j) = (rl_a2+((rl_g(2,1)*rl_v(1)+rl_g(2,2)*rl_v(2))+rl_g(2,3)*rl_v(3)))+u0(i,j)
                    correction(3,i,j) = (rl_a3+((rl_g(3,1)*rl_v(1)+rl_g(3,2)*rl_v(2))+rl_g(3,3)*rl_v(3)))+u0(i,j)
                    unew(i,j) = correction(3,i,j)
                    qfield(i,j) = rl_aq+rl_wsum*rl_w0+dot_product(rl_dsum,rl_v)
                    rl_vb(:,i,j) = rl_v
                end do
            end do
        else
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    denom = aerr+solver%gam_coef(l)
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    if (sc_on) then
                        ! v32: the check's p_l(a) and d_l(a) = k_l(a) - p_l(a), formed as the check forms them,
                        ! and their range over the modes, widened for the roundings (apply_v32_patch.py).
                        do a = 1, 3
                            sc_p = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))
                            sc_d = k_vector(a)-sc_p
                            sc_m = 6.0_dp*sc_u*(abs(sc_d)+abs(sc_p))
                            sc_hi(a,i,j) = max(sc_hi(a,i,j),sc_d+sc_m)
                            sc_lo(a,i,j) = min(sc_lo(a,i,j),sc_d-sc_m)
                        end do
                    end if
                    znew(l,i,j) = zold(l,i,j)+h*dot_product(bR,k_vector)
                    unew(i,j) = unew(i,j)+solver%c_coef(l)*znew(l,i,j)
                    correction(:,i,j) = correction(:,i,j)+solver%c_coef(l)* &
                        (zold(l,i,j)+zinc_vector)
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(1,i,j)+gn(i,j)+dot_product(DD,zinc_vector)/h
                    qfield(i,j) = qfield(i,j)+solver%c_coef(l)*rhs_value/denom
                    if (.not. rl1) ez(l,i,j) = rhs_value/denom
                end do
            end do
        end do
        end if
        if (.not. all(ieee_is_finite(znew)) .or. &
            .not. all(ieee_is_finite(unew)) .or. &
            .not. all(ieee_is_finite(correction)) .or. &
            .not. all(ieee_is_finite(qfield))) then
            info = 3
            goto 900
        end if
        if (.not. rl1) then
            if (.not. all(ieee_is_finite(ez))) then
                info = 3
                goto 900
            end if
        end if

        if (associated(obs%weights)) call observe_stages(obs,correction)

        ! Independently substitute every original nonlinear memory-stage
        ! equation.  Re-evaluating G also catches a stateful/non-deterministic
        ! callback before a candidate can be accepted.
        stage_residual = 0.0_dp
        ! v29: L and G of the three stage fields first (L in the dead Newton right-hand side BASE, G in
        ! GBANK), then one pass over the modes for all three stages. Same values and maximum as v28's passes.
        allocate(gbank(3,solver%Nx,solver%Ny),stat=alloc_stat)
        if (alloc_stat /= 0) then
            info = 4
            goto 900
        end if
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = correction(a,i,j)
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                goto 900
            end if
            call evaluate_reaction(reaction,solver,work,t+cR(a)*h,eu,reaction_info)
            stats%nonlinear_function_evaluations = stats%nonlinear_function_evaluations+1
            if (reaction_info /= 0) then
                stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
                info = reaction_info
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base(a,i,j) = lwork(i,j)
                    gbank(a,i,j) = eu(i,j)
                end do
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_value = uold(i,j)
                    do b = 1, 3
                        stage_value = stage_value+h*AR(a,b)*iterate(b,i,j)
                    end do
                    res_scale = max(1.0_dp,abs(stage_value),abs(correction(a,i,j)))
                    local_res = abs(stage_value-correction(a,i,j))/res_scale
                    if (.not. ieee_is_finite(local_res)) then
                        info = 3
                        goto 900
                    end if
                    stage_residual = max(stage_residual,local_res)
                end do
            end do
        end do
        if (rl4) then
            ! v36 (prototype S) bit 4, LEMMA.md Proposition S: the original-stage residual of the virtual exact recovery is
            ! w - c for every mode; T_a >= |w_a - c_a| with c = base + gbank + F exactly; relative to max(1,|w_a|,|c_a|).
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    do a = 1, 3
                        rl_c = (base(a,i,j)+gbank(a,i,j))+fstage(a+1,i,j)
                        rl_d = rl_vb(a,i,j)-rl_c
                        rl_s3 = (abs(base(a,i,j))+abs(gbank(a,i,j)))+abs(fstage(a+1,i,j))
                        rl_tmp = (abs(rl_d)*(1.0_dp+8.0_dp*sc_u)+rl_s3*(8.0_dp*sc_u))+ &
                            4.0_dp*tiny(1.0_dp)*epsilon(1.0_dp)
                        rl_tv(a,i,j) = rl_tmp
                        rl_sv(a,i,j) = max(1.0_dp,abs(rl_vb(a,i,j)),abs(rl_c))
                        local_res = rl_tmp/rl_sv(a,i,j)
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                end do
            end do
            deallocate(rl_rho,rl_beta,rl_s,rl_e,rl_theta,rl_vb,rl_tv,rl_sv)
        else if (sc_on) then
            ! v32 (stage_check_screen): bound every point's check from its ranges; the exact check, mode by mode,
            ! only where the bound is not finite or exceeds the threshold (and everywhere in mode 2).
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    sc_point_ok = .true.
                    sc_pmax = 0.0_dp
                    do a = 1, 3
                        sc_c = (base(a,i,j)+gbank(a,i,j))+fstage(a+1,i,j)
                        sc_s = abs(base(a,i,j))+abs(gbank(a,i,j))+abs(fstage(a+1,i,j))
                        sc_bound = (max(sc_hi(a,i,j)-sc_c,sc_c-sc_lo(a,i,j))+6.0_dp*sc_u*sc_s)* &
                            (1.0_dp+16.0_dp*sc_u)
                        if (.not. ieee_is_finite(sc_bound) .or. sc_bound > options%stage_residual_tol) then
                            sc_point_ok = .false.
                        else
                            sc_pmax = max(sc_pmax,sc_bound)
                        end if
                    end do
                    if (sc_point_ok .and. .not. sc_verify) then
                        stats%stage_screen_points_passed = stats%stage_screen_points_passed+1
                        stage_residual = max(stage_residual,sc_pmax)
                        cycle
                    end if
                    sc_exact_pt = 0.0_dp
                    do l = 1, solver%n_exp
                        base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                            fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                        k_vector = matmul(rmem(:,:,l),base_vector)
                        zinc_vector = h*matmul(AR,k_vector)
                        do a = 1, 3
                            expected = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))+ &
                                       base(a,i,j)+gbank(a,i,j)+fstage(a+1,i,j)
                            res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                            local_res = abs(k_vector(a)-expected)/res_scale
                            if (.not. ieee_is_finite(local_res)) then
                                info = 3
                                goto 900
                            end if
                            sc_exact_pt = max(sc_exact_pt,local_res)
                        end do
                    end do
                    stage_residual = max(stage_residual,sc_exact_pt)
                    if (sc_point_ok) then
                        stats%stage_screen_points_passed = stats%stage_screen_points_passed+1
                        if (sc_exact_pt > sc_pmax) stats%stage_screen_violations = stats%stage_screen_violations+1
                        if (sc_pmax > 0.0_dp) stats%stage_screen_max_ratio = &
                            max(stats%stage_screen_max_ratio,sc_exact_pt/sc_pmax)
                    else
                        stats%stage_screen_points_exact = stats%stage_screen_points_exact+1
                    end if
                end do
            end do
        else
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    do a = 1, 3
                        expected = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))+ &
                                   base(a,i,j)+gbank(a,i,j)+fstage(a+1,i,j)
                        res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                        local_res = abs(k_vector(a)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                end do
            end do
        end do
        end if
        deallocate(gbank)

        ! Frozen-J ESTRAD solve: (I-sigma*(A_h+D_n)) e_u=q.
        estimator_coupling = 0.0_dp
        estimator_coupling(1,1) = 1.0_dp
        residual = 0.0_dp
        correction = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                residual(1,i,j) = qfield(i,j)
            end do
        end do
        linear_rtol = min(options%linear_rtol,0.1_dp*options%stage_residual_tol, &
                          0.1_dp*options%rtol)
        linear_options = SpatialSolveOptions()
        linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
        linear_options%rtol = linear_rtol
        linear_options%atol = options%linear_atol
        ! v29: e_u only sizes the next step, so its solve may stop earlier.
        if (nl_options%estimator_rtol > 0.0_dp) linear_options%rtol = nl_options%estimator_rtol
        linear_options%max_iterations = options%linear_max_iterations
        linear_options%allow_fallback = .false.
        call fast_coupled_general(solver,workspace%effective_operator, &
            sigma_err,estimator_coupling,residual,correction,linear_options, &
            linear_result,workspace%block_workspace)
        stats%estimator_spatial_solves = stats%estimator_spatial_solves+1
        stats%estimator_spatial_iterations = stats%estimator_spatial_iterations+ &
            linear_result%iterations
        if (linear_result%status == SPATIAL_ALLOCATION_FAILURE) then
            info = 4
            goto 900
        end if
        if (linear_result%status /= SPATIAL_SUCCESS .or. &
            .not. linear_result%residual_certified) then
            info = 2
            goto 900
        end if
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                eu(i,j) = correction(1,i,j)
            end do
        end do
        call gen_op_apply(workspace%effective_operator,eu,qfield)
        if (.not. all(ieee_is_finite(eu)) .or. &
            .not. all(ieee_is_finite(qfield))) then
            info = 3
            goto 900
        end if
        if (.not. rl1) then
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    denom = aerr+solver%gam_coef(l)
                    ez(l,i,j) = ez(l,i,j)+qfield(i,j)/denom
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(ez))) info = 3
        end if

900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
        end if
    end subroutine attempt_subdiff_semilinear_rank3

    subroutine attempt_subdiff_semilinear(obs,solver,base_op,reaction,options,nl_options, &
                                           t,h,stage_residual,info,workspace,stats)
        type(StageObservation), intent(inout) :: obs
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: base_op
        class(NonlinearReaction2D), intent(inout) :: reaction
        type(Radau2DOptions), intent(in) :: options
        type(RadauNonlinearOptions), intent(in) :: nl_options
        real(dp), intent(in) :: t, h
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        type(Radau2DStats), intent(inout) :: stats

        real(dp), pointer, contiguous :: u0(:,:), uold(:,:), unew(:,:), eu(:,:), gn(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fstage(:,:,:), rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: base(:,:,:), iterate(:,:,:), gstage(:,:,:)
        real(dp), pointer, contiguous :: residual(:,:,:), correction(:,:,:)
        real(dp), pointer, contiguous :: luold(:,:), qfield(:,:), work(:,:), lwork(:,:)
        real(dp) :: qmat(3,3), pmat(3,3), estimator_coupling(3,3)
        real(dp) :: base_vector(3), k_vector(3), zinc_vector(3)
        real(dp) :: aerr, sigma_err, denom, rhs_value, expected
        real(dp) :: res_scale, local_res, linear_rtol, stage_value
        integer :: i, j, l, a, b, ierr, reaction_info
        type(SpatialSolveOptions) :: linear_options
        type(SpatialSolveResult) :: linear_result
        real(dp) :: s_pred, lag(3,3)
        integer :: nb, nc, alloc_stat
        logical :: use_predictor
        real(dp), allocatable :: gbank(:,:,:)
        ! v32 (stage_check_screen): the screen's per-point ranges and its scalars.
        real(dp), allocatable :: sc_hi(:,:,:), sc_lo(:,:,:)
        real(dp) :: sc_p, sc_d, sc_m, sc_c, sc_s, sc_bound, sc_pmax, sc_exact_pt, sc_u
        logical :: sc_on, sc_verify, sc_point_ok

        info = 0
        stage_residual = huge(1.0_dp)
        if (.not. ieee_is_finite(t) .or. .not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.false., &
                                      .true.,.true.)) then
            info = 4
            return
        end if

        u0 => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        gn => workspace%fieldbank(:,:,5)
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        fstage => workspace%fstage
        rmem => workspace%rmem
        ramem => workspace%ramem
        base => workspace%stagebank(:,:,:,1)
        iterate => workspace%stagebank(:,:,:,2)
        gstage => workspace%stagebank(:,:,:,3)
        residual => workspace%stagebank(:,:,:,4)
        correction => workspace%stagebank(:,:,:,5)
        luold => workspace%scalarbank(:,:,1)
        qfield => workspace%scalarbank(:,:,2)
        work => workspace%scalarbank(:,:,3)
        lwork => workspace%scalarbank(:,:,4)

        znew = zold
        unew = uold
        eu = 0.0_dp
        ez = 0.0_dp
        if (.not. all(ieee_is_finite(u0)) .or. .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fstage))) then
            info = 3
            return
        end if

        call prepare_resolvents(solver%gam_coef,h,rmem,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        call weighted_sum_q(solver%c_coef,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        call weighted_sum_p(solver%c_coef,rmem,pmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if

        call freeze_reaction_jacobian(reaction,solver,base_op,uold,t, &
                                      workspace%effective_operator,reaction_info)
        stats%nonlinear_jacobian_evaluations = stats%nonlinear_jacobian_evaluations+1
        if (reaction_info /= 0) then
            if (reaction_info == 6) then
                stats%nonlinear_inadmissible_failures = &
                    stats%nonlinear_inadmissible_failures+1
            else
                stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
            end if
            info = reaction_info
            goto 900
        end if
        call evaluate_reaction(reaction,solver,uold,t,gn,reaction_info)
        stats%nonlinear_function_evaluations = stats%nonlinear_function_evaluations+1
        if (reaction_info /= 0) then
            stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
            info = reaction_info
            goto 900
        end if

        aerr = U1/h
        if (.not. ieee_is_finite(aerr)) then
            info = 3
            goto 900
        end if
        sigma_err = 0.0_dp
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            if (.not. ieee_is_finite(denom) .or. denom <= 0.0_dp) then
                info = 3
                goto 900
            end if
            sigma_err = sigma_err+solver%c_coef(l)/denom
        end do
        if (.not. ieee_is_finite(sigma_err) .or. sigma_err < 0.0_dp) then
            info = 3
            goto 900
        end if

        call gen_op_apply(base_op,uold,luold)
        if (.not. all(ieee_is_finite(luold))) then
            info = 3
            goto 900
        end if
        base = 0.0_dp
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    base(:,i,j) = base(:,i,j)+solver%c_coef(l)*k_vector
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(base))) then
            info = 3
            goto 900
        end if

        use_predictor = .false.
        if (nl_options%newton_predictor == 1 .and. workspace%nl_have_prev) then
            if (allocated(workspace%nl_kprev)) then
                if (all(shape(workspace%nl_kprev) == [3,solver%Nx,solver%Ny]) .and. &
                    workspace%nl_hprev > 0.0_dp) then
                    ! The stage derivatives K_b of the last converged attempt (start tprev, step hprev) lie on
                    ! a quadratic in s = (time-tprev)/hprev through s = cR(b); evaluate it at this attempt's stages.
                    do a = 1, 3
                        s_pred = (t+cR(a)*h-workspace%nl_tprev)/workspace%nl_hprev
                        do nb = 1, 3
                            lag(nb,a) = 1.0_dp
                            do nc = 1, 3
                                if (nc /= nb) lag(nb,a) = lag(nb,a)*(s_pred-cR(nc))/(cR(nb)-cR(nc))
                            end do
                        end do
                    end do
                    use_predictor = all(ieee_is_finite(lag))
                    if (use_predictor) then
                        do j = 1, solver%Ny
                            do i = 1, solver%Nx
                                do a = 1, 3
                                    iterate(a,i,j) = lag(1,a)*workspace%nl_kprev(1,i,j)+ &
                                        lag(2,a)*workspace%nl_kprev(2,i,j)+lag(3,a)*workspace%nl_kprev(3,i,j)
                                end do
                            end do
                        end do
                    end if
                end if
            end if
        end if
        stats%nonlinear_stage_solves = stats%nonlinear_stage_solves+1
        call solve_semilinear_reduced_newton(solver,base_op, &
            workspace%effective_operator,reaction,options,nl_options,t,h,h,qmat, &
            1.0_dp,pmat,uold,base,iterate,gstage,residual,correction,work,lwork, &
            stats,reaction_info,workspace%block_workspace,start_from_iterate=use_predictor)
        if (reaction_info /= 0) then
            info = reaction_info
            goto 900
        end if
        if (nl_options%newton_predictor == 1) then
            ! Keep the converged stage derivatives for the next attempt's predictor.
            alloc_stat = 0
            if (allocated(workspace%nl_kprev)) then
                if (any(shape(workspace%nl_kprev) /= [3,solver%Nx,solver%Ny])) deallocate(workspace%nl_kprev)
            end if
            if (.not. allocated(workspace%nl_kprev)) &
                allocate(workspace%nl_kprev(3,solver%Nx,solver%Ny),stat=alloc_stat)
            if (alloc_stat == 0) then
                workspace%nl_kprev = iterate
                workspace%nl_tprev = t
                workspace%nl_hprev = h
                workspace%nl_have_prev = .true.
            end if
        end if

        ! Materialise L(A_R S) in RESIDUAL.  The Newton residual is dead.
        do a = 1, 3
            work = 0.0_dp
            do b = 1, 3
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        work(i,j) = work(i,j)+AR(a,b)*iterate(b,i,j)
                    end do
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    residual(a,i,j) = lwork(i,j)
                end do
            end do
        end do

        ! CORRECTION now stores the completed physical stage states.
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    correction(a,i,j) = u0(i,j)
                end do
            end do
        end do
        sc_on = nl_options%stage_check_screen == 1 .or. nl_options%stage_check_screen == 2
        sc_verify = nl_options%stage_check_screen == 2
        sc_u = 0.5_dp*epsilon(1.0_dp)
        if (sc_on) then
            allocate(sc_hi(3,solver%Nx,solver%Ny),sc_lo(3,solver%Nx,solver%Ny),stat=alloc_stat)
            if (alloc_stat /= 0) then
                info = 4
                goto 900
            end if
            sc_hi = -huge(1.0_dp)
            sc_lo = huge(1.0_dp)
        end if
        unew = u0
        qfield = 0.0_dp
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    denom = aerr+solver%gam_coef(l)
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    if (sc_on) then
                        ! v32: the check's p_l(a) and d_l(a) = k_l(a) - p_l(a), formed as the check forms them,
                        ! and their range over the modes, widened for the roundings (apply_v32_patch.py).
                        do a = 1, 3
                            sc_p = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))
                            sc_d = k_vector(a)-sc_p
                            sc_m = 6.0_dp*sc_u*(abs(sc_d)+abs(sc_p))
                            sc_hi(a,i,j) = max(sc_hi(a,i,j),sc_d+sc_m)
                            sc_lo(a,i,j) = min(sc_lo(a,i,j),sc_d-sc_m)
                        end do
                    end if
                    znew(l,i,j) = zold(l,i,j)+h*dot_product(bR,k_vector)
                    unew(i,j) = unew(i,j)+solver%c_coef(l)*znew(l,i,j)
                    correction(:,i,j) = correction(:,i,j)+solver%c_coef(l)* &
                        (zold(l,i,j)+zinc_vector)
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(1,i,j)+gn(i,j)+dot_product(DD,zinc_vector)/h
                    qfield(i,j) = qfield(i,j)+solver%c_coef(l)*rhs_value/denom
                    ez(l,i,j) = rhs_value/denom
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(znew)) .or. &
            .not. all(ieee_is_finite(unew)) .or. &
            .not. all(ieee_is_finite(correction)) .or. &
            .not. all(ieee_is_finite(qfield)) .or. &
            .not. all(ieee_is_finite(ez))) then
            info = 3
            goto 900
        end if

        if (associated(obs%weights)) call observe_stages(obs,correction)

        ! Independently substitute every original nonlinear memory-stage
        ! equation.  Re-evaluating G also catches a stateful/non-deterministic
        ! callback before a candidate can be accepted.
        stage_residual = 0.0_dp
        ! v29: L and G of the three stage fields first (L in the dead Newton right-hand side BASE, G in
        ! GBANK), then one pass over the modes for all three stages. Same values and maximum as v28's passes.
        allocate(gbank(3,solver%Nx,solver%Ny),stat=alloc_stat)
        if (alloc_stat /= 0) then
            info = 4
            goto 900
        end if
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = correction(a,i,j)
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                goto 900
            end if
            call evaluate_reaction(reaction,solver,work,t+cR(a)*h,eu,reaction_info)
            stats%nonlinear_function_evaluations = stats%nonlinear_function_evaluations+1
            if (reaction_info /= 0) then
                stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
                info = reaction_info
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base(a,i,j) = lwork(i,j)
                    gbank(a,i,j) = eu(i,j)
                end do
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    stage_value = uold(i,j)
                    do b = 1, 3
                        stage_value = stage_value+h*AR(a,b)*iterate(b,i,j)
                    end do
                    res_scale = max(1.0_dp,abs(stage_value),abs(correction(a,i,j)))
                    local_res = abs(stage_value-correction(a,i,j))/res_scale
                    if (.not. ieee_is_finite(local_res)) then
                        info = 3
                        goto 900
                    end if
                    stage_residual = max(stage_residual,local_res)
                end do
            end do
        end do
        if (sc_on) then
            ! v32 (stage_check_screen): bound every point's check from its ranges; the exact check, mode by mode,
            ! only where the bound is not finite or exceeds the threshold (and everywhere in mode 2).
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    sc_point_ok = .true.
                    sc_pmax = 0.0_dp
                    do a = 1, 3
                        sc_c = (base(a,i,j)+gbank(a,i,j))+fstage(a+1,i,j)
                        sc_s = abs(base(a,i,j))+abs(gbank(a,i,j))+abs(fstage(a+1,i,j))
                        sc_bound = (max(sc_hi(a,i,j)-sc_c,sc_c-sc_lo(a,i,j))+6.0_dp*sc_u*sc_s)* &
                            (1.0_dp+16.0_dp*sc_u)
                        if (.not. ieee_is_finite(sc_bound) .or. sc_bound > options%stage_residual_tol) then
                            sc_point_ok = .false.
                        else
                            sc_pmax = max(sc_pmax,sc_bound)
                        end if
                    end do
                    if (sc_point_ok .and. .not. sc_verify) then
                        stats%stage_screen_points_passed = stats%stage_screen_points_passed+1
                        stage_residual = max(stage_residual,sc_pmax)
                        cycle
                    end if
                    sc_exact_pt = 0.0_dp
                    do l = 1, solver%n_exp
                        base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                            fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                        k_vector = matmul(rmem(:,:,l),base_vector)
                        zinc_vector = h*matmul(AR,k_vector)
                        do a = 1, 3
                            expected = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))+ &
                                       base(a,i,j)+gbank(a,i,j)+fstage(a+1,i,j)
                            res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                            local_res = abs(k_vector(a)-expected)/res_scale
                            if (.not. ieee_is_finite(local_res)) then
                                info = 3
                                goto 900
                            end if
                            sc_exact_pt = max(sc_exact_pt,local_res)
                        end do
                    end do
                    stage_residual = max(stage_residual,sc_exact_pt)
                    if (sc_point_ok) then
                        stats%stage_screen_points_passed = stats%stage_screen_points_passed+1
                        if (sc_exact_pt > sc_pmax) stats%stage_screen_violations = stats%stage_screen_violations+1
                        if (sc_pmax > 0.0_dp) stats%stage_screen_max_ratio = &
                            max(stats%stage_screen_max_ratio,sc_exact_pt/sc_pmax)
                    else
                        stats%stage_screen_points_exact = stats%stage_screen_points_exact+1
                    end if
                end do
            end do
        else
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(2:4,i,j)+gstage(:,i,j)+h*residual(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    do a = 1, 3
                        expected = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))+ &
                                   base(a,i,j)+gbank(a,i,j)+fstage(a+1,i,j)
                        res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                        local_res = abs(k_vector(a)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                end do
            end do
        end do
        end if
        deallocate(gbank)

        ! Frozen-J ESTRAD solve: (I-sigma*(A_h+D_n)) e_u=q.
        estimator_coupling = 0.0_dp
        estimator_coupling(1,1) = 1.0_dp
        residual = 0.0_dp
        correction = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                residual(1,i,j) = qfield(i,j)
            end do
        end do
        linear_rtol = min(options%linear_rtol,0.1_dp*options%stage_residual_tol, &
                          0.1_dp*options%rtol)
        linear_options = SpatialSolveOptions()
        linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
        linear_options%rtol = linear_rtol
        linear_options%atol = options%linear_atol
        ! v29: e_u only sizes the next step, so its solve may stop earlier.
        if (nl_options%estimator_rtol > 0.0_dp) linear_options%rtol = nl_options%estimator_rtol
        linear_options%max_iterations = options%linear_max_iterations
        linear_options%allow_fallback = .false.
        call fast_coupled_general(solver,workspace%effective_operator, &
            sigma_err,estimator_coupling,residual,correction,linear_options, &
            linear_result,workspace%block_workspace)
        stats%estimator_spatial_solves = stats%estimator_spatial_solves+1
        stats%estimator_spatial_iterations = stats%estimator_spatial_iterations+ &
            linear_result%iterations
        if (linear_result%status == SPATIAL_ALLOCATION_FAILURE) then
            info = 4
            goto 900
        end if
        if (linear_result%status /= SPATIAL_SUCCESS .or. &
            .not. linear_result%residual_certified) then
            info = 2
            goto 900
        end if
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                eu(i,j) = correction(1,i,j)
            end do
        end do
        call gen_op_apply(workspace%effective_operator,eu,qfield)
        if (.not. all(ieee_is_finite(eu)) .or. &
            .not. all(ieee_is_finite(qfield))) then
            info = 3
            goto 900
        end if
        ! v34: mode loop innermost (z is stored mode-fastest); the per-point order over l is v33's
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    denom = aerr+solver%gam_coef(l)
                    ez(l,i,j) = ez(l,i,j)+qfield(i,j)/denom
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(ez))) info = 3

900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
        end if
    end subroutine attempt_subdiff_semilinear

    subroutine attempt_diffwave_semilinear(solver,base_op,reaction,options,nl_options, &
                                            t,h,stage_residual,info,workspace,stats)
        type(FracPDESolver2D), intent(in) :: solver
        type(GeneralOperator2D), intent(in) :: base_op
        class(NonlinearReaction2D), intent(inout) :: reaction
        type(Radau2DOptions), intent(in) :: options
        type(RadauNonlinearOptions), intent(in) :: nl_options
        real(dp), intent(in) :: t, h
        real(dp), intent(out) :: stage_residual
        integer, intent(out) :: info
        type(Radau2DWorkspace), target, intent(inout) :: workspace
        type(Radau2DStats), intent(inout) :: stats

        real(dp), pointer, contiguous :: u1field(:,:), uold(:,:), unew(:,:), eu(:,:), gn(:,:)
        real(dp), pointer, contiguous :: zold(:,:,:), znew(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: fstage(:,:,:), rmem(:,:,:), ramem(:,:,:)
        real(dp), pointer, contiguous :: base(:,:,:), iterate(:,:,:), gstage(:,:,:)
        real(dp), pointer, contiguous :: residual(:,:,:), correction(:,:,:)
        real(dp), pointer, contiguous :: luold(:,:), vn(:,:), qfield(:,:), work(:,:), lwork(:,:)
        real(dp) :: qmat(3,3), pmat(3,3), linear_coupling(3,3)
        real(dp) :: reaction_coupling(3,3), estimator_coupling(3,3)
        real(dp) :: base_vector(3), k_vector(3), zinc_vector(3)
        real(dp) :: aerr, sigma_err, denom, rhs_value, expected
        real(dp) :: res_scale, local_res, linear_rtol
        integer :: i, j, l, a, ierr, reaction_info
        type(SpatialSolveOptions) :: linear_options
        type(SpatialSolveResult) :: linear_result

        info = 0
        stage_residual = huge(1.0_dp)
        if (.not. ieee_is_finite(t) .or. .not. ieee_is_finite(h) .or. h <= 0.0_dp) then
            info = 3
            return
        end if
        if (.not. workspace%ready_for(solver%Nx,solver%Ny,solver%n_exp,.true., &
                                      .true.,.true.)) then
            info = 4
            return
        end if

        u1field => workspace%fieldbank(:,:,1)
        uold => workspace%fieldbank(:,:,2)
        unew => workspace%fieldbank(:,:,3)
        eu => workspace%fieldbank(:,:,4)
        gn => workspace%fieldbank(:,:,5)
        zold => workspace%zbank(:,:,:,1)
        znew => workspace%zbank(:,:,:,2)
        ez => workspace%zbank(:,:,:,3)
        fstage => workspace%fstage
        rmem => workspace%rmem
        ramem => workspace%ramem
        base => workspace%stagebank(:,:,:,1)
        iterate => workspace%stagebank(:,:,:,2)
        gstage => workspace%stagebank(:,:,:,3)
        residual => workspace%stagebank(:,:,:,4)
        correction => workspace%stagebank(:,:,:,5)
        luold => workspace%scalarbank(:,:,1)
        vn => workspace%scalarbank(:,:,2)
        qfield => workspace%scalarbank(:,:,3)
        work => workspace%scalarbank(:,:,4)
        lwork => workspace%scalarbank(:,:,5)

        znew = zold
        unew = uold
        eu = 0.0_dp
        ez = 0.0_dp
        if (.not. all(ieee_is_finite(u1field)) .or. &
            .not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(fstage))) then
            info = 3
            return
        end if

        call prepare_resolvents(solver%gam_coef,h,rmem,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        call weighted_sum_q(solver%c_coef,ramem,qmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        call weighted_sum_p(solver%c_coef,rmem,pmat,ierr)
        if (ierr /= 0) then
            info = 3
            goto 900
        end if
        linear_coupling = matmul(AR,qmat)
        reaction_coupling = matmul(AR,pmat)
        if (.not. all(ieee_is_finite(linear_coupling)) .or. &
            .not. all(ieee_is_finite(reaction_coupling))) then
            info = 3
            goto 900
        end if

        call freeze_reaction_jacobian(reaction,solver,base_op,uold,t, &
                                      workspace%effective_operator,reaction_info)
        stats%nonlinear_jacobian_evaluations = stats%nonlinear_jacobian_evaluations+1
        if (reaction_info /= 0) then
            if (reaction_info == 6) then
                stats%nonlinear_inadmissible_failures = &
                    stats%nonlinear_inadmissible_failures+1
            else
                stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
            end if
            info = reaction_info
            goto 900
        end if
        call evaluate_reaction(reaction,solver,uold,t,gn,reaction_info)
        stats%nonlinear_function_evaluations = stats%nonlinear_function_evaluations+1
        if (reaction_info /= 0) then
            stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
            info = reaction_info
            goto 900
        end if

        aerr = U1/h
        if (.not. ieee_is_finite(aerr)) then
            info = 3
            goto 900
        end if
        sigma_err = 0.0_dp
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            if (.not. ieee_is_finite(denom) .or. denom <= 0.0_dp) then
                info = 3
                goto 900
            end if
            sigma_err = sigma_err+solver%c_coef(l)/denom
        end do
        if (.not. ieee_is_finite(sigma_err) .or. sigma_err < 0.0_dp) then
            info = 3
            goto 900
        end if

        call gen_op_apply(base_op,uold,luold)
        if (.not. all(ieee_is_finite(luold))) then
            info = 3
            goto 900
        end if
        vn = u1field
        do l = 1, solver%n_exp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    vn(i,j) = vn(i,j)+solver%c_coef(l)*zold(l,i,j)
                end do
            end do
        end do
        base = 0.0_dp
        do l = 1, solver%n_exp
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                                  fstage(2:4,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    base(:,i,j) = base(:,i,j)+solver%c_coef(l)*k_vector
                end do
            end do
        end do
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                base(:,i,j) = vn(i,j)+h*matmul(AR,base(:,i,j))
            end do
        end do
        if (.not. all(ieee_is_finite(base))) then
            info = 3
            goto 900
        end if

        stats%nonlinear_stage_solves = stats%nonlinear_stage_solves+1
        call solve_semilinear_reduced_newton(solver,base_op, &
            workspace%effective_operator,reaction,options,nl_options,t,h,h*h, &
            linear_coupling,h,reaction_coupling,uold,base,iterate,gstage,residual, &
            correction,work,lwork,stats,reaction_info,workspace%block_workspace)
        if (reaction_info /= 0) then
            info = reaction_info
            goto 900
        end if

        ! CORRECTION stores h*A_R*K_u, and RESIDUAL its base-operator image.
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                correction(:,i,j) = h*matmul(AR,iterate(:,i,j))
            end do
        end do
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = correction(a,i,j)
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                goto 900
            end if
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    residual(a,i,j) = lwork(i,j)
                end do
            end do
        end do

        qfield = 0.0_dp
        unew = uold
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(2:4,i,j)+gstage(:,i,j)+residual(:,i,j)
                    k_vector = matmul(rmem(:,:,l),base_vector)
                    zinc_vector = h*matmul(AR,k_vector)
                    znew(l,i,j) = zold(l,i,j)+h*dot_product(bR,k_vector)
                    rhs_value = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                        fstage(1,i,j)+gn(i,j)+dot_product(DD,zinc_vector)/h
                    qfield(i,j) = qfield(i,j)+solver%c_coef(l)*rhs_value/denom
                    ez(l,i,j) = rhs_value/denom
                end do
            end do
        end do
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    unew(i,j) = unew(i,j)+h*bR(a)*iterate(a,i,j)
                end do
            end do
        end do
        work = 0.0_dp
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = work(i,j)+DD(a)*correction(a,i,j)
                end do
            end do
        end do
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                qfield(i,j) = (vn(i,j)+work(i,j)/h+qfield(i,j))/aerr
            end do
        end do
        if (.not. all(ieee_is_finite(znew)) .or. &
            .not. all(ieee_is_finite(unew)) .or. &
            .not. all(ieee_is_finite(qfield)) .or. &
            .not. all(ieee_is_finite(ez))) then
            info = 3
            goto 900
        end if

        ! Independently substitute the memory and physical stage equations.
        stage_residual = 0.0_dp
        do a = 1, 3
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    work(i,j) = uold(i,j)+correction(a,i,j)
                end do
            end do
            call gen_op_apply(base_op,work,lwork)
            if (.not. all(ieee_is_finite(lwork))) then
                info = 3
                goto 900
            end if
            call evaluate_reaction(reaction,solver,work,t+cR(a)*h,eu,reaction_info)
            stats%nonlinear_function_evaluations = stats%nonlinear_function_evaluations+1
            if (reaction_info /= 0) then
                stats%nonlinear_callback_failures = stats%nonlinear_callback_failures+1
                info = reaction_info
                goto 900
            end if
            gn = u1field
            do l = 1, solver%n_exp
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        base_vector = -solver%gam_coef(l)*zold(l,i,j)+luold(i,j)+ &
                            fstage(2:4,i,j)+gstage(:,i,j)+residual(:,i,j)
                        k_vector = matmul(rmem(:,:,l),base_vector)
                        zinc_vector = h*matmul(AR,k_vector)
                        gn(i,j) = gn(i,j)+solver%c_coef(l)* &
                            (zold(l,i,j)+zinc_vector(a))
                        expected = -solver%gam_coef(l)*(zold(l,i,j)+zinc_vector(a))+ &
                                   lwork(i,j)+eu(i,j)+fstage(a+1,i,j)
                        res_scale = max(1.0_dp,abs(k_vector(a)),abs(expected))
                        local_res = abs(k_vector(a)-expected)/res_scale
                        if (.not. ieee_is_finite(local_res)) then
                            info = 3
                            goto 900
                        end if
                        stage_residual = max(stage_residual,local_res)
                    end do
                end do
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    res_scale = max(1.0_dp,abs(iterate(a,i,j)),abs(gn(i,j)))
                    local_res = abs(iterate(a,i,j)-gn(i,j))/res_scale
                    if (.not. ieee_is_finite(local_res)) then
                        info = 3
                        goto 900
                    end if
                    stage_residual = max(stage_residual,local_res)
                end do
            end do
        end do

        estimator_coupling = 0.0_dp
        estimator_coupling(1,1) = 1.0_dp
        residual = 0.0_dp
        correction = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                residual(1,i,j) = qfield(i,j)
            end do
        end do
        linear_rtol = min(options%linear_rtol,0.1_dp*options%stage_residual_tol, &
                          0.1_dp*options%rtol)
        linear_options = SpatialSolveOptions()
        linear_options%backend = SPATIAL_GENERAL_BLOCK_BICGSTAB
        linear_options%rtol = linear_rtol
        linear_options%atol = options%linear_atol
        linear_options%max_iterations = options%linear_max_iterations
        linear_options%allow_fallback = .false.
        call fast_coupled_general(solver,workspace%effective_operator, &
            sigma_err/aerr,estimator_coupling,residual,correction,linear_options, &
            linear_result,workspace%block_workspace)
        stats%estimator_spatial_solves = stats%estimator_spatial_solves+1
        stats%estimator_spatial_iterations = stats%estimator_spatial_iterations+ &
            linear_result%iterations
        if (linear_result%status == SPATIAL_ALLOCATION_FAILURE) then
            info = 4
            goto 900
        end if
        if (linear_result%status /= SPATIAL_SUCCESS .or. &
            .not. linear_result%residual_certified) then
            info = 2
            goto 900
        end if
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                eu(i,j) = correction(1,i,j)
            end do
        end do
        call gen_op_apply(workspace%effective_operator,eu,qfield)
        if (.not. all(ieee_is_finite(eu)) .or. &
            .not. all(ieee_is_finite(qfield))) then
            info = 3
            goto 900
        end if
        do l = 1, solver%n_exp
            denom = aerr+solver%gam_coef(l)
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    ez(l,i,j) = ez(l,i,j)+qfield(i,j)/denom
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(ez))) info = 3

900     continue
        if (info /= 0 .or. .not. ieee_is_finite(stage_residual)) then
            if (info == 0) info = 3
            stage_residual = huge(1.0_dp)
        end if
    end subroutine attempt_diffwave_semilinear

    pure logical function bound_lean_path(options)
        ! v26: in bound mode, whether the lean path (v24 opt1) is taken. It does not form the
        ! per-mode estimator memory e_z, which BLOCK_ERROR and the energy guard read; so both
        ! BOUND_DIAGNOSTICS and USE_ENERGY_GUARD select the full path. The attempt and the
        ! integrator's block-error choice must agree, so both use this function.
        type(Radau2DOptions), intent(in) :: options
        bound_lean_path = .not. options%bound_diagnostics .and. .not. options%use_energy_guard
    end function bound_lean_path

    subroutine block_error_reuse(solver, options, u0, uold, unew, eu, erru, errm, err, info, scratch)
        ! v24 (opt1): block_error with e_m = e_u (exact identity on the variable-diffusion route) and the
        ! memory scale ||sum_l c_l z_l|| replaced by ||u - u0||; no pass over the m x N memory.
        type(FracPDESolver2D), intent(in) :: solver
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: u0(solver%Nx,solver%Ny), uold(solver%Nx,solver%Ny)
        real(dp), intent(in) :: unew(solver%Nx,solver%Ny), eu(solver%Nx,solver%Ny)
        real(dp), intent(out) :: erru, errm, err
        integer, intent(out) :: info
        real(dp), intent(inout) :: scratch(solver%Nx,solver%Ny)
        real(dp) :: nuold, nunew, ne, nzold, nznew, cu, cz, nscale
        integer :: ierr
        info = 1
        erru = huge(1.0_dp); errm = huge(1.0_dp); err = huge(1.0_dp)
        if (.not. all(ieee_is_finite(uold)) .or. .not. all(ieee_is_finite(unew)) .or. &
            .not. all(ieee_is_finite(eu))) return
        call safe_norm2(uold,nuold,ierr); if (ierr /= 0) return
        call safe_norm2(unew,nunew,ierr); if (ierr /= 0) return
        call safe_norm2(eu,ne,ierr); if (ierr /= 0) return
        nscale = sqrt(real(solver%Nx,dp)*real(solver%Ny,dp))
        cu = options%atol_u*nscale+options%rtol*max(nuold,nunew)
        if (.not. ieee_is_finite(cu) .or. cu <= 0.0_dp) return
        erru = ne/max(cu,tiny(1.0_dp))
        if (.not. ieee_is_finite(erru)) then
            erru = huge(1.0_dp)
            return
        end if
        scratch = uold-u0
        call safe_norm2(scratch,nzold,ierr); if (ierr /= 0) return
        scratch = unew-u0
        call safe_norm2(scratch,nznew,ierr); if (ierr /= 0) return
        cz = options%atol_m*nscale+options%rtol*max(nzold,nznew,nuold,nunew)
        if (.not. ieee_is_finite(cz) .or. cz <= 0.0_dp) return
        errm = ne/max(cz,tiny(1.0_dp))
        err = max(erru,errm)
        if (.not. ieee_is_finite(errm) .or. .not. ieee_is_finite(err)) then
            errm = huge(1.0_dp); err = huge(1.0_dp)
            return
        end if
        info = 0
    end subroutine block_error_reuse

    subroutine block_error(solver, options, uold, unew, eu, zold, znew, ez, &
                           erru, errm, err, info, scratch_old, scratch_new, scratch_error)
        type(FracPDESolver2D), intent(in) :: solver
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: uold(solver%Nx,solver%Ny), unew(solver%Nx,solver%Ny)
        real(dp), intent(in) :: eu(solver%Nx,solver%Ny)
        real(dp), intent(in) :: zold(solver%n_exp,solver%Nx,solver%Ny)
        real(dp), intent(in) :: znew(solver%n_exp,solver%Nx,solver%Ny)
        real(dp), intent(in) :: ez(solver%n_exp,solver%Nx,solver%Ny)
        real(dp), intent(out) :: erru, errm, err
        integer, intent(out) :: info
        real(dp), target, intent(inout) :: scratch_old(solver%Nx,solver%Ny), &
            scratch_new(solver%Nx,solver%Ny), scratch_error(solver%Nx,solver%Ny)
        real(dp), pointer :: zmold(:,:), zmnew(:,:), ezm(:,:)
        real(dp) :: nuold, nunew, ne, nzold, nznew, nez
        real(dp) :: cu, cz, nscale
        integer :: i, j, l, ierr

        info = 1
        erru = huge(1.0_dp)
        errm = huge(1.0_dp)
        err = huge(1.0_dp)
        if (.not. all(ieee_is_finite(uold)) .or. &
            .not. all(ieee_is_finite(unew)) .or. &
            .not. all(ieee_is_finite(eu)) .or. &
            .not. all(ieee_is_finite(zold)) .or. &
            .not. all(ieee_is_finite(znew)) .or. &
            .not. all(ieee_is_finite(ez))) return

        call safe_norm2(uold,nuold,ierr)
        if (ierr /= 0) return
        call safe_norm2(unew,nunew,ierr)
        if (ierr /= 0) return
        call safe_norm2(eu,ne,ierr)
        if (ierr /= 0) return
        nscale = sqrt(real(solver%Nx,dp)*real(solver%Ny,dp))
        cu = options%atol_u*nscale &
             + options%rtol*max(nuold,nunew)
        if (.not. ieee_is_finite(cu) .or. cu <= 0.0_dp) return
        erru = ne/max(cu,tiny(1.0_dp))
        if (.not. ieee_is_finite(erru)) then
            erru = huge(1.0_dp)
            return
        end if

        zmold => scratch_old
        zmnew => scratch_new
        ezm => scratch_error
        zmold = 0.0_dp
        zmnew = 0.0_dp
        ezm = 0.0_dp
        do j = 1, solver%Ny
            do i = 1, solver%Nx
                do l = 1, solver%n_exp
                    zmold(i,j) = zmold(i,j)+solver%c_coef(l)*zold(l,i,j)
                    zmnew(i,j) = zmnew(i,j)+solver%c_coef(l)*znew(l,i,j)
                    ezm(i,j) = ezm(i,j)+solver%c_coef(l)*ez(l,i,j)
                    if (.not. ieee_is_finite(zmold(i,j)) .or. &
                        .not. ieee_is_finite(zmnew(i,j)) .or. &
                        .not. ieee_is_finite(ezm(i,j))) goto 900
                end do
            end do
        end do
        call safe_norm2(zmold,nzold,ierr)
        if (ierr /= 0) goto 900
        call safe_norm2(zmnew,nznew,ierr)
        if (ierr /= 0) goto 900
        call safe_norm2(ezm,nez,ierr)
        if (ierr /= 0) goto 900
        ! The compressed memory enters the physical equations only through
        ! sum(c_l z_l).  Include the physical-state scale at startup so a
        ! zero initial memory block does not force resolution of 1/gamma_max.
        cz = options%atol_m*nscale &
             + options%rtol*max(nzold,nznew,nuold,nunew)
        if (.not. ieee_is_finite(cz) .or. cz <= 0.0_dp) goto 900
        errm = nez/max(cz,tiny(1.0_dp))
        err = max(erru,errm)
        if (.not. ieee_is_finite(errm) .or. .not. ieee_is_finite(err)) then
            errm = huge(1.0_dp)
            err = huge(1.0_dp)
            goto 900
        end if
        info = 0
900     continue
    end subroutine block_error

    function controller_factor(options, err, h, have_previous, h_previous, &
                               err_previous, rejected) result(factor)
        type(Radau2DOptions), intent(in) :: options
        real(dp), intent(in) :: err, h, h_previous, err_previous
        logical, intent(in) :: have_previous, rejected
        real(dp) :: factor, errsafe, predictive

        if (.not. ieee_is_finite(err) .or. err < 0.0_dp .or. &
            .not. ieee_is_finite(h) .or. h <= 0.0_dp .or. &
            (have_previous .and. (.not. ieee_is_finite(h_previous) .or. &
                                  .not. ieee_is_finite(err_previous) .or. &
                                  h_previous <= 0.0_dp .or. err_previous < 0.0_dp))) then
            factor = options%fac_min
            return
        end if
        errsafe = max(err,100.0_dp*spacing(1.0_dp))
        factor = options%safety*errsafe**(-0.25_dp)
        if (options%predictive_controller .and. have_previous) then
            predictive = options%safety*(h/h_previous) &
                         *(max(err_previous,1.0e-2_dp)/(errsafe*errsafe))**0.25_dp
            factor = min(factor,predictive)
        end if
        if (.not. ieee_is_finite(factor)) factor = options%fac_min
        factor = max(options%fac_min,min(options%fac_max,factor))
        if (rejected) factor = min(1.0_dp,factor)
    end function controller_factor

    subroutine radau5_2d_integrate(solver, source, options, stats, info, &
                                   t_hist, h_hist, err_hist, n_hist, diffusion, workspace, &
                                   general_op,reaction,nonlinear_options,accepted_witness, &
                                   validated,validated_hist,observation_weights)
        type(FracPDESolver2D), intent(inout) :: solver
        procedure(source_2d) :: source
        type(Radau2DOptions), intent(in) :: options
        type(Radau2DStats), intent(out) :: stats
        integer, intent(out) :: info
        real(dp), intent(out), optional :: t_hist(:), h_hist(:), err_hist(:)
        integer, intent(out), optional :: n_hist
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(Radau2DWorkspace), target, intent(inout), optional :: workspace
        type(GeneralOperator2D), intent(in), optional :: general_op
        class(NonlinearReaction2D), intent(inout), optional :: reaction
        type(RadauNonlinearOptions), intent(in), optional :: nonlinear_options
        type(RadauAcceptedRunWitness2D), intent(inout), optional :: accepted_witness
        ! v33 prototype (validated_trajectory_bound): the run's running bound, required with the option; and, with the
        ! history arrays, per accepted step of this call [A_n, Xi_n, B after step n].
        type(RadauValidatedBound), intent(inout), optional :: validated
        real(dp), intent(out), optional :: validated_hist(:,:)
        real(dp), intent(in), optional, target :: observation_weights(:,:)

        type(StageObservation) :: obs
        real(dp), pointer, contiguous :: error_scratch(:,:)

        real(dp), pointer, contiguous :: zhat(:,:,:), zcand(:,:,:), ez(:,:,:)
        real(dp), pointer, contiguous :: u0hat(:,:), u1hat(:,:), uhat(:,:), ucand(:,:), eu(:,:)
        real(dp), pointer, contiguous :: f(:,:), fhat(:,:,:), tmp(:,:), field(:,:), fieldhat(:,:)
        type(Radau2DWorkspace), target :: local_workspace
        type(Radau2DWorkspace), pointer :: active_workspace
        type(RadauCertificateCapResult) :: certificate_cap
        type(RadauAcceptedRunWitness2D) :: pending_witness
        real(dp), allocatable :: witness_stage_candidate(:,:,:,:)
        real(dp) :: t, tf, h, hnew, remaining, err, err_output, err_energy
        real(dp) :: erru, errm, factor, proposal
        real(dp) :: stage_residual, h_previous, err_previous, tnew
        real(dp) :: constraint_defect, constraint_scale, constraint_tolerance
        real(dp) :: entry_y, entry_tmp
        real(dp) :: h_limit, certificate_stage_value_residual
        real(dp) :: certificate_endpoint_mismatch, certificate_increment
        real(dp) :: certificate_allowance, certificate_ratio, certificate_factor
        real(dp) :: certificate_observation_factor
        real(dp) :: certificate_observation_mismatch, certificate_candidate_time
        real(dp) :: certificate_observation_norm, certificate_mass_scale
        real(dp) :: certificate_residual_compensation, certificate_mismatch_compensation
        real(dp) :: certificate_sum_term, certificate_sum_next
        real(dp) :: certificate_residual_candidate_sum
        real(dp) :: certificate_mismatch_candidate_sum
        integer :: i, j, l, s, ierr, transform_info, consecutive_rejects
        integer :: stored_hist, history_capacity
        integer :: alloc_status
        integer :: witness_status
        integer :: block_iterations, estimator_iterations, operator_kind
        integer(int64) :: witness_stage_entries, witness_stage_bytes
        integer(int64) :: witness_record_budget, witness_pending_budget
        integer(int64) :: old_witness_bytes, bytes_per_real
        logical :: accepted, have_previous, previous_rejected, retry
        logical :: history_any, history_all, entry_ok, exit_ok
        logical :: variable_diffusion, general_operator_path, physical_operator
        logical :: stage_accuracy_path
        logical :: bound_mode, algebraic_pass, algebraic_fail
        real(dp) :: bound_value, bound_parts_value(6), bound_tolerance, bound_ratio
        real(dp) :: bound_old_norm, bound_new_norm, bound_endpoint_mismatch_value
        integer :: bound_info
        logical :: vt_on
        type(RadauValidatedBound) :: vt_run
        logical :: nonlinear_path, nonlinear_attempted, nonlinear_stage_failure
        logical :: certification_enabled, certificate_gate_failed
        logical :: witness_enabled

        stats = Radau2DStats()
        info = RADAU_SUCCESS
        certification_enabled = options%use_successful_run_certificate
        witness_enabled = present(accepted_witness)
        stats%certificate_requested = certification_enabled
        if (present(n_hist)) n_hist = 0
        ! The adaptive Radau path evolves the legacy compressed-memory
        ! representation.  Startup-subtracted remainder memory belongs to the
        ! startup-aware fixed-step path and must never be reinterpreted here.
        ! Reject it before inspecting callbacks or reserving workspace so the
        ! caller-owned solver and workspace remain untouched.
        if (solver%startup_remainder_state) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (present(observation_weights)) then
            if (solver%alpha_val >= 1.0_dp .or. &
                any(shape(observation_weights) /= [solver%Nx,solver%Ny])) then
                info = RADAU_BAD_INPUT
                return
            end if
            if (.not. all(ieee_is_finite(observation_weights))) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if
        variable_diffusion = present(diffusion)
        general_operator_path = present(general_op)
        nonlinear_path = present(reaction) .or. present(nonlinear_options)
        if (present(reaction) .neqv. present(nonlinear_options)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (variable_diffusion .and. general_operator_path) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (nonlinear_path .and. &
            (.not. general_operator_path .or. variable_diffusion)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (nonlinear_path) then
            if (.not. valid_nonlinear_options(nonlinear_options)) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if
        if (variable_diffusion) then
            operator_kind = RADAU_OPERATOR_VARIABLE
        else if (general_operator_path) then
            operator_kind = RADAU_OPERATOR_GENERAL
        else
            operator_kind = RADAU_OPERATOR_MODAL
        end if
        physical_operator = operator_kind /= RADAU_OPERATOR_MODAL
        ! Periodic backend (v6 campaign): only the general-operator route with
        ! the transform preconditioner is implemented for periodic boundaries.
        if (periodic_boundary()) then
            if (.not. general_operator_path .or. options%use_stage_adi .or. &
                options%use_energy_guard .or. certification_enabled .or. witness_enabled .or. &
                ! v30: tau_L's running bounds and reordered stencil mirror the Dirichlet stencils.
                options%bound_tau_l /= 0 .or. options%rank3_operator_order /= 0) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        if (.not. ieee_is_finite(options%stage_linear_rtol) .or. &
            .not. ieee_is_finite(options%stage_linear_atol)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (options%stage_linear_rtol < 0.0_dp .or. &
            (options%stage_linear_atol < 0.0_dp .and. options%stage_linear_atol /= -1.0_dp) .or. &
            options%stage_accuracy_max_retries < 0 .or. options%stage_accuracy_max_retries > 1) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (options%use_stage_accuracy_control .and. options%use_stage_defect_feedback) then
            info = RADAU_BAD_INPUT
            return
        end if
        stage_accuracy_path = options%use_stage_accuracy_control .or. options%use_stage_defect_feedback .or. &
            options%stage_linear_rtol > 0.0_dp .or. options%stage_linear_atol >= 0.0_dp
        if (stage_accuracy_path) then
            ! The first policy is restricted to affine physical subdiffusion;
            ! unsupported combinations fail before callbacks or state changes.
            if (.not. physical_operator .or. nonlinear_path .or. options%use_stage_adi .or. &
                options%use_energy_guard .or. certification_enabled .or. witness_enabled .or. &
                .not. (solver%alpha_val > 0.0_dp .and. solver%alpha_val < 1.0_dp)) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        ! Bound-based acceptance is restricted to the symmetric variable-
        ! diffusion subdiffusive route without stage-accuracy control,
        ! certificates or witnesses; unsupported combinations fail early.
        ! v25: GENERAL_BOUND_ACCEPTANCE extends it to the linear general route, for
        ! dissipative operators (checked below, before any callback).
        bound_mode = options%use_bound_acceptance
        if (options%general_bound_acceptance) then
            if (.not. bound_mode .or. .not. general_operator_path .or. variable_diffusion .or. &
                nonlinear_path .or. stage_accuracy_path .or. certification_enabled .or. &
                witness_enabled .or. options%use_stage_adi .or. &
                .not. (solver%alpha_val > 0.0_dp .and. solver%alpha_val < 1.0_dp) .or. &
                .not. ieee_is_finite(options%bound_acceptance_fraction) .or. &
                options%bound_acceptance_fraction <= 0.0_dp .or. &
                .not. ieee_is_finite(options%dissipativity_margin) .or. &
                options%dissipativity_margin < 0.0_dp) then
                info = RADAU_BAD_INPUT
                return
            end if
        else if (bound_mode) then
            if (.not. variable_diffusion .or. general_operator_path .or. nonlinear_path .or. &
                stage_accuracy_path .or. certification_enabled .or. witness_enabled .or. &
                .not. (solver%alpha_val > 0.0_dp .and. solver%alpha_val < 1.0_dp) .or. &
                .not. ieee_is_finite(options%bound_acceptance_fraction) .or. &
                options%bound_acceptance_fraction <= 0.0_dp) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        ! tau_L prototype: both options need the rank-3 mode algebra.
        if (options%bound_tau_l < 0 .or. options%bound_tau_l > 3 .or. &
            options%rank3_operator_order < 0 .or. options%rank3_operator_order > 1 .or. &
            ((options%bound_tau_l /= 0 .or. options%rank3_operator_order /= 0) .and. &
             .not. options%bound_rank3)) then
            info = RADAU_BAD_INPUT
            return
        end if
        ! rank3_bound: the rank-3 mode algebra exists only on the lean bound path.
        if (options%bound_rank3 .and. (.not. bound_mode .or. .not. bound_lean_path(options))) then
            info = RADAU_BAD_INPUT
            return
        end if
        ! v31: BOUND_SKIP_INDICATOR needs the rank-3 mode algebra.
        if (options%bound_skip_indicator .and. .not. options%bound_rank3) then
            info = RADAU_BAD_INPUT
            return
        end if

        ! v27: the drift-aware preconditioner and the stage-only linear target exist
        ! only on the linear general-operator subdiffusive route without stage-accuracy
        ! control (attempt_subdiff_physical's general branch).
        if (options%general_drift_preconditioner .or. options%general_stage_linear_rtol /= 0.0_dp .or. &
            options%general_linear_solver /= 0 .or. options%general_step_ladder /= 0.0_dp) then
            if (.not. general_operator_path .or. variable_diffusion .or. nonlinear_path .or. &
                stage_accuracy_path .or. .not. (solver%alpha_val > 0.0_dp .and. solver%alpha_val < 1.0_dp) .or. &
                .not. ieee_is_finite(options%general_stage_linear_rtol) .or. &
                options%general_stage_linear_rtol < 0.0_dp .or. &
                options%general_linear_solver < 0 .or. options%general_linear_solver > 3 .or. &
                .not. ieee_is_finite(options%general_direct_threshold) .or. &
                options%general_direct_threshold < 0.0_dp .or. &
                .not. ieee_is_finite(options%general_step_ladder) .or. &
                (options%general_step_ladder /= 0.0_dp .and. options%general_step_ladder <= 1.0_dp)) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        ! Scope and controls of the opt-in ADI stage backend are checked before
        ! callbacks, workspace reservation, or even a zero-duration return.
        if (options%use_stage_adi) then
            if (.not. variable_diffusion .or. general_operator_path .or. nonlinear_path) then
                info = RADAU_BAD_INPUT
                return
            end if
            if (.not. ieee_is_finite(solver%alpha_val) .or. &
                .not. ieee_is_finite(options%adi_delta)) then
                info = RADAU_BAD_INPUT
                return
            end if
            if (solver%alpha_val <= 0.0_dp .or. solver%alpha_val >= 1.0_dp .or. &
                options%adi_delta <= 0.0_dp .or. options%adi_delta >= 1.0_dp .or. &
                options%adi_max_cycles < 1 .or. options%adi_gmres_restart < 1) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        history_any = present(t_hist) .or. present(h_hist) .or. present(err_hist)
        history_all = present(t_hist) .and. present(h_hist) .and. present(err_hist)
        if (history_any .and. .not. history_all) then
            info = RADAU_BAD_INPUT
            return
        end if
        history_capacity = 0
        if (history_all) history_capacity = min(size(t_hist),size(h_hist),size(err_hist))
        ! v33 prototype: the validated trajectory bound exists in certified mode on the symmetric route of a linear
        ! problem (rank-3 indicator with tau_L added), and it needs the caller's running state.
        vt_on = options%validated_trajectory_bound
        if (vt_on) then
            if (.not. present(validated) .or. .not. bound_mode .or. .not. options%bound_rank3 .or. &
                options%bound_skip_indicator .or. options%bound_tau_l < 2 .or. &
                .not. variable_diffusion .or. general_operator_path .or. nonlinear_path .or. &
                options%general_bound_acceptance) then
                info = RADAU_BAD_INPUT
                return
            end if
            if (present(validated_hist)) then
                if (.not. history_all .or. size(validated_hist,1) < 3 .or. &
                    size(validated_hist,2) < history_capacity) then
                    info = RADAU_BAD_INPUT
                    return
                end if
            end if
            vt_run = validated
        end if

        if (solver%Nx < 1 .or. solver%Ny < 1 .or. solver%n_exp < 1) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (.not. ieee_is_finite(options%rtol) .or. &
            .not. ieee_is_finite(options%atol_u) .or. &
            .not. ieee_is_finite(options%atol_m) .or. &
            .not. ieee_is_finite(options%rtol_energy) .or. &
            .not. ieee_is_finite(options%atol_energy) .or. &
            .not. ieee_is_finite(options%h_init) .or. &
            .not. ieee_is_finite(options%h_min) .or. &
            .not. ieee_is_finite(options%h_max) .or. &
            .not. ieee_is_finite(options%safety) .or. &
            .not. ieee_is_finite(options%fac_min) .or. &
            .not. ieee_is_finite(options%fac_max) .or. &
            .not. ieee_is_finite(options%stage_residual_tol) .or. &
            .not. ieee_is_finite(options%linear_rtol) .or. &
            .not. ieee_is_finite(options%linear_atol) .or. &
            .not. ieee_is_finite(options%certificate_h_max) .or. &
            .not. ieee_is_finite(options%certificate_algebraic_budget) .or. &
            .not. ieee_is_finite(options%certificate_temporal_budget) .or. &
            .not. ieee_is_finite(options%certificate_forcing_d5_mass_bound) .or. &
            .not. ieee_is_finite(options%certificate_forcing_d6_mass_bound)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (options%rtol <= 0.0_dp .or. options%atol_u <= 0.0_dp .or. &
            options%atol_m <= 0.0_dp .or. options%rtol_energy <= 0.0_dp .or. &
            options%atol_energy <= 0.0_dp .or. options%h_init <= 0.0_dp .or. &
            options%h_min <= 0.0_dp .or. options%h_max < options%h_min .or. &
            options%safety <= 0.0_dp .or. options%safety > 1.0_dp .or. &
            options%fac_min <= 0.0_dp .or. options%fac_min > 1.0_dp .or. &
            options%fac_max < 1.0_dp .or. options%fac_max < options%fac_min .or. &
            options%stage_residual_tol <= 0.0_dp .or. options%max_steps < 1 .or. &
            options%linear_rtol <= 0.0_dp .or. options%linear_atol < 0.0_dp .or. &
            options%linear_max_iterations < 0 .or. &
            options%stage_max_residual_replacements < 0 .or. &
            options%max_consecutive_rejects < 1 .or. &
            options%max_workspace_bytes < 0_int64 .or. &
            options%max_witness_bytes < 0_int64) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (options%derive_certificate_h_max .and. .not. certification_enabled) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (certification_enabled .and. options%certificate_algebraic_budget <= 0.0_dp) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (certification_enabled .and. .not. options%derive_certificate_h_max .and. &
            (options%certificate_h_max <= 0.0_dp .or. &
             options%certificate_h_max < options%h_min)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (certification_enabled .and. options%derive_certificate_h_max .and. &
            (.not. options%certificate_flat_forcing_asserted .or. &
             options%certificate_temporal_budget < tiny(1.0_dp) .or. &
             options%certificate_forcing_d5_mass_bound < 0.0_dp .or. &
             options%certificate_forcing_d6_mass_bound < 0.0_dp .or. &
             options%certificate_h_max < 0.0_dp .or. &
             (options%certificate_h_max > 0.0_dp .and. &
              options%certificate_h_max < options%h_min))) then
            info = RADAU_BAD_INPUT
            return
        end if

        if (.not. allocated(solver%x_grid) .or. .not. allocated(solver%y_grid) .or. &
            .not. allocated(solver%c_coef) .or. .not. allocated(solver%gam_coef) .or. &
            .not. allocated(solver%u0_arr) .or. .not. allocated(solver%u1_arr) .or. &
            .not. allocated(solver%u_current_arr) .or. .not. allocated(solver%z_arr)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (size(solver%x_grid) /= solver%Nx .or. size(solver%y_grid) /= solver%Ny .or. &
            size(solver%c_coef) /= solver%n_exp .or. &
            size(solver%gam_coef) /= solver%n_exp) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (size(solver%u0_arr,1) /= solver%Nx .or. &
            size(solver%u0_arr,2) /= solver%Ny .or. &
            size(solver%u1_arr,1) /= solver%Nx .or. &
            size(solver%u1_arr,2) /= solver%Ny .or. &
            size(solver%u_current_arr,1) /= solver%Nx .or. &
            size(solver%u_current_arr,2) /= solver%Ny .or. &
            size(solver%z_arr,1) /= solver%n_exp .or. &
            size(solver%z_arr,2) /= solver%Nx .or. &
            size(solver%z_arr,3) /= solver%Ny) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (.not. ieee_is_finite(solver%alpha_val) .or. &
            .not. ieee_is_finite(solver%t_current) .or. &
            .not. ieee_is_finite(solver%T_final_val) .or. &
            .not. ieee_is_finite(solver%dx) .or. .not. ieee_is_finite(solver%dy) .or. &
            .not. ieee_is_finite(solver%Lx) .or. .not. ieee_is_finite(solver%Ly)) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (.not. ((solver%alpha_val > 0.0_dp .and. solver%alpha_val < 1.0_dp) .or. &
                   (solver%alpha_val > 1.0_dp .and. solver%alpha_val < 2.0_dp)) .or. &
            abs(solver%alpha_val-1.0_dp) < 100.0_dp*spacing(1.0_dp) .or. &
            solver%t_current < 0.0_dp .or. solver%T_final_val < solver%t_current .or. &
            solver%dx <= 0.0_dp .or. &
            solver%dy <= 0.0_dp .or. solver%Lx <= 0.0_dp .or. solver%Ly <= 0.0_dp) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (.not. all(ieee_is_finite(solver%x_grid)) .or. &
            .not. all(ieee_is_finite(solver%y_grid)) .or. &
            .not. all(ieee_is_finite(solver%c_coef)) .or. &
            any(solver%c_coef <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(solver%gam_coef)) .or. &
            any(solver%gam_coef <= 0.0_dp) .or. &
            .not. all(ieee_is_finite(solver%u0_arr)) .or. &
            .not. all(ieee_is_finite(solver%u1_arr)) .or. &
            .not. all(ieee_is_finite(solver%u_current_arr)) .or. &
            .not. all(ieee_is_finite(solver%z_arr))) then
            info = RADAU_BAD_INPUT
            return
        end if
        if (variable_diffusion) then
            if (size(diffusion,1) /= solver%Nx .or. size(diffusion,2) /= solver%Ny .or. &
                .not. all(ieee_is_finite(diffusion)) .or. any(diffusion <= 0.0_dp)) then
                info = RADAU_BAD_INPUT
                return
            end if
        else if (general_operator_path) then
            if (.not. general_operator_valid_for_solver(solver,general_op)) then
                info = RADAU_BAD_INPUT
                return
            end if
            if (bound_mode) then
                ! v25: the endpoint bound behind the indicator needs Re<Lv,v> <= 0 in the
                ! Euclidean inner product of the route's norms (Proposition 4.3).
                call check_general_dissipative(general_op,options%dissipativity_margin, &
                                               stats%dissipativity)
                if (.not. stats%dissipativity%dissipative) then
                    write(error_unit,'(a)') 'radau5_2d: bound acceptance on the general route refused: '// &
                        trim(dissipativity_status_name(stats%dissipativity%status))
                    write(error_unit,'(a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
                        '  largest eigenvalue of (L+L^T)/2: estimate ',stats%dissipativity%lambda_max, &
                        ', residual ',stats%dissipativity%residual, &
                        ', margin ',stats%dissipativity%margin, &
                        ', norm bound ',stats%dissipativity%norm_bound
                    info = RADAU_NOT_DISSIPATIVE
                    return
                end if
            end if
            ! For alpha<1 the existing guard measures only the positive
            ! weighted memory defect.  Above one it also includes a physical
            ! energy seminorm that is not justified for a nonsymmetric L.
            if (solver%alpha_val > 1.0_dp .and. options%use_energy_guard) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        t = solver%t_current
        tf = solver%T_final_val
        h_limit = options%h_max
        certificate_observation_factor = 0.0_dp
        certificate_mass_scale = 0.0_dp
        if (witness_enabled) then
            ! This record is purpose-built for the independent successful-run
            ! theorem: positive variable diffusion, 0<alpha<1, zero origin,
            ! and the globally corrected zero-data formulation.  Keeping the
            ! producer's scope identical prevents an unsupported trajectory
            ! from looking validation-ready merely because it has the right
            ! array ranks.
            if (.not. variable_diffusion .or. solver%alpha_val >= 1.0_dp .or. &
                general_operator_path .or. nonlinear_path .or. abs(t) > 0.0_dp .or. &
                maxval(abs(solver%u0_arr)) > 0.0_dp .or. &
                maxval(abs(solver%u_current_arr)) > 0.0_dp .or. &
                maxval(abs(solver%z_arr)) > 0.0_dp) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if
        if (certification_enabled) then
            ! The proved successful-run wrapper covers only the globally
            ! corrected, zero-data, linear self-adjoint subdiffusive system.
            ! A positive conservative variable diffusion is self-adjoint;
            ! the general and semilinear interfaces are not in scope.
            if (solver%alpha_val >= 1.0_dp .or. general_operator_path .or. &
                nonlinear_path .or. abs(t) > 0.0_dp .or. &
                maxval(abs(solver%u0_arr)) > 0.0_dp .or. &
                maxval(abs(solver%u_current_arr)) > 0.0_dp .or. &
                maxval(abs(solver%z_arr)) > 0.0_dp) then
                info = RADAU_BAD_INPUT
                return
            end if
            call memory_observation_factor(solver%c_coef, &
                                           certificate_observation_factor,ierr)
            if (ierr /= 0) then
                info = RADAU_BAD_INPUT
                return
            end if
            certificate_mass_scale = sqrt(solver%dx)*sqrt(solver%dy)
            if (.not. ieee_is_finite(certificate_mass_scale) .or. &
                certificate_mass_scale <= 0.0_dp) then
                info = RADAU_BAD_INPUT
                return
            end if
            if (options%derive_certificate_h_max) then
                call radau5_subdiffusive_certificate_cap(solver%alpha_val,tf, &
                    solver%c_coef,solver%gam_coef, &
                    options%certificate_forcing_d5_mass_bound, &
                    options%certificate_forcing_d6_mass_bound, &
                    options%certificate_temporal_budget,certificate_cap,ierr)
                if (ierr /= RADAU_SUCCESS .or. .not. certificate_cap%constructed) then
                    info = RADAU_BAD_INPUT
                    return
                end if
                stats%certificate_h_max_derived = .true.
                stats%certificate_theorem_h_max = certificate_cap%h_max
                stats%certificate_measure_constant = certificate_cap%measure_constant
                stats%certificate_temporal_d5_coefficient = certificate_cap%d5_coefficient
                stats%certificate_temporal_d6_coefficient = certificate_cap%d6_coefficient
                stats%certificate_temporal_prefactor = certificate_cap%temporal_prefactor
                stats%certificate_temporal_budget = options%certificate_temporal_budget
                stats%certificate_forcing_d5_mass_bound = &
                    options%certificate_forcing_d5_mass_bound
                stats%certificate_forcing_d6_mass_bound = &
                    options%certificate_forcing_d6_mass_bound
                stats%certificate_physical_temporal_bound = certificate_cap%bound_at_h_max
                h_limit = min(options%h_max,certificate_cap%h_max)
                if (options%certificate_h_max > 0.0_dp) &
                    h_limit = min(h_limit,options%certificate_h_max)
            else
                h_limit = min(options%h_max,options%certificate_h_max)
            end if
            if (.not. ieee_is_finite(h_limit) .or. &
                (tf > t .and. h_limit < options%h_min) .or. h_limit < 0.0_dp) then
                info = RADAU_BAD_INPUT
                return
            end if
            stats%certificate_effective_h_max = h_limit
            stats%certificate_observation_factor = certificate_observation_factor
        end if
        if (tf <= t) then
            stats%h_min_accepted = 0.0_dp
            stats%certificate_binary64_passed = certification_enabled
            if (witness_enabled) then
                witness_record_budget = options%max_witness_bytes
                witness_pending_budget = witness_record_budget
                if (witness_record_budget > 0_int64) then
                    call existing_witness_bytes(accepted_witness,old_witness_bytes, &
                                                witness_status)
                    if (witness_status /= RADAU_WITNESS_SUCCESS) then
                        info = radau_status_from_witness(witness_status)
                        return
                    end if
                    ! During transactional replacement both records coexist.
                    ! A zero remainder would mean ``unlimited'' to INITIALIZE,
                    ! so refuse it explicitly instead.
                    if (old_witness_bytes >= witness_record_budget) then
                        info = RADAU_ALLOCATION_FAILURE
                        return
                    end if
                    witness_pending_budget = witness_record_budget-old_witness_bytes
                end if
                call pending_witness%initialize(solver%alpha_val,tf,t,solver%dx, &
                    solver%dy,solver%x_grid,solver%y_grid,diffusion,solver%c_coef, &
                    solver%gam_coef,solver%z_arr,solver%u_current_arr,witness_status, &
                    max_bytes=witness_pending_budget)
                if (witness_status /= RADAU_WITNESS_SUCCESS) then
                    info = radau_status_from_witness(witness_status)
                    return
                end if
                call pending_witness%finish(RADAU_SUCCESS,witness_status)
                if (witness_status /= RADAU_WITNESS_SUCCESS) then
                    info = radau_status_from_witness(witness_status)
                    return
                end if
                call accepted_witness%move_from(pending_witness)
                accepted_witness%max_bytes = witness_record_budget
            end if
            return
        end if

        if (present(workspace)) then
            active_workspace => workspace
        else
            active_workspace => local_workspace
        end if
        active_workspace%nl_have_prev = .false.
        call active_workspace%reserve(solver%Nx,solver%Ny,solver%n_exp, &
            solver%alpha_val > 1.0_dp,alloc_status, &
            max_bytes=options%max_workspace_bytes, &
            variable_diffusion=physical_operator,semilinear=nonlinear_path, &
            adi_restart=merge(options%adi_gmres_restart,0,options%use_stage_adi))
        if (alloc_status /= RADAU_SUCCESS) then
            if (alloc_status == RADAU_BAD_INPUT) then
                info = RADAU_BAD_INPUT
            else
                info = RADAU_ALLOCATION_FAILURE
            end if
            return
        end if
        if (nonlinear_path) then
            call refresh_effective_operator(general_op, &
                                            active_workspace%effective_operator,ierr)
            if (ierr /= 0) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if
        zhat => active_workspace%zbank(:,:,:,1)
        zcand => active_workspace%zbank(:,:,:,2)
        ez => active_workspace%zbank(:,:,:,3)
        u0hat => active_workspace%fieldbank(:,:,1)
        u1hat => active_workspace%fieldbank(:,:,1)
        uhat => active_workspace%fieldbank(:,:,2)
        ucand => active_workspace%fieldbank(:,:,3)
        eu => active_workspace%fieldbank(:,:,4)
        f => active_workspace%fieldbank(:,:,5)
        fhat => active_workspace%fstage
        error_scratch => active_workspace%scalarbank(:,:,2)
        if (physical_operator) then
            nullify(tmp,field,fieldhat)
        else
            tmp => active_workspace%scalarbank(:,:,1)
            field => active_workspace%scalarbank(:,:,2)
            fieldhat => active_workspace%scalarbank(:,:,3)
        end if

        ! In the subdiffusive formulation u is a redundant reconstruction of
        ! the accepted memory state.  Reject a malformed public solver object
        ! before transforming or attempting a step; otherwise a failed call
        ! could silently replace the caller's field by the reconstruction.
        if (solver%alpha_val < 1.0_dp) then
            ucand = solver%u0_arr
            entry_ok = all(ieee_is_finite(ucand))
            do l = 1, solver%n_exp
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        ucand(i,j) = ucand(i,j)+solver%c_coef(l)*solver%z_arr(l,i,j)
                    end do
                end do
                entry_ok = entry_ok .and. all(ieee_is_finite(ucand))
            end do
            constraint_scale = max(1.0_dp,maxval(abs(ucand)), &
                                   maxval(abs(solver%u_current_arr)))
            constraint_tolerance = 256.0_dp*epsilon(1.0_dp)* &
                real(max(1,solver%n_exp),dp)*constraint_scale
            constraint_defect = maxval(abs(ucand-solver%u_current_arr))
            if (.not. entry_ok .or. .not. ieee_is_finite(constraint_defect) .or. &
                constraint_defect > constraint_tolerance) then
                info = RADAU_BAD_INPUT
                return
            end if
        end if

        if (physical_operator) then
            ! Physical-operator branches evolve the accepted augmented
            ! state directly in physical coordinates.
            ! The legacy block preconditioner needs the reference DST plan.
            ! The opt-in real-ADI path uses only directional line solves.
            entry_ok = .true.
            if (.not. options%use_stage_adi) entry_ok = solver%dst_plan%valid()
            if (solver%alpha_val < 1.0_dp) then
                u0hat = solver%u0_arr
            else
                u1hat = solver%u1_arr
            end if
            uhat = solver%u_current_arr
            zhat = solver%z_arr
        else
            ! The constant Laplacian fast path retains its accepted state in
            ! the orthonormal sine basis between attempted steps.
            entry_ok = solver%dst_plan%valid()
            if (solver%alpha_val < 1.0_dp) then
                call dst2_real_out_of_place(solver%dst_plan,solver%u0_arr,u0hat, &
                                            tmp,transform_info)
                entry_ok = entry_ok .and. transform_info == DST_SUCCESS .and. &
                    all(ieee_is_finite(u0hat))
            else
                call dst2_real_out_of_place(solver%dst_plan,solver%u1_arr,u1hat, &
                                            tmp,transform_info)
                entry_ok = entry_ok .and. transform_info == DST_SUCCESS .and. &
                    all(ieee_is_finite(u1hat))
                call dst2_real_out_of_place(solver%dst_plan,solver%u_current_arr, &
                                            uhat,tmp,transform_info)
                entry_ok = entry_ok .and. transform_info == DST_SUCCESS .and. &
                    all(ieee_is_finite(uhat))
            end if
            do l = 1, solver%n_exp
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        field(i,j) = solver%z_arr(l,i,j)
                    end do
                end do
                call dst2_real_out_of_place(solver%dst_plan,field,fieldhat,tmp,transform_info)
                if (transform_info /= DST_SUCCESS .or. &
                    .not. all(ieee_is_finite(fieldhat))) entry_ok = .false.
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        zhat(l,i,j) = fieldhat(i,j)
                    end do
                end do
            end do
        end if
        if (solver%alpha_val < 1.0_dp) then
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    uhat(i,j) = u0hat(i,j)
                end do
            end do
            if (physical_operator .and. .not. nonlinear_path) then
                ! Match physical endpoint/stage reconstruction on every
                ! segment entry. The original rounded products and mode
                ! order are retained. eu is dead entry scratch; each
                ! attempted-step estimator overwrites it before any use.
                eu = 0.0_dp
                do l = 1, solver%n_exp
                    do j = 1, solver%Ny
                        do i = 1, solver%Nx
                            entry_y = solver%c_coef(l)*zhat(l,i,j)-eu(i,j)
                            entry_tmp = uhat(i,j)+entry_y
                            eu(i,j) = (entry_tmp-uhat(i,j))-entry_y
                            uhat(i,j) = entry_tmp
                        end do
                    end do
                    if (.not. all(ieee_is_finite(uhat))) entry_ok = .false.
                end do
            else
            do l = 1, solver%n_exp
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        uhat(i,j) = uhat(i,j)+solver%c_coef(l)*zhat(l,i,j)
                    end do
                end do
                if (.not. all(ieee_is_finite(uhat))) entry_ok = .false.
            end do
            end if
        end if
        if (.not. entry_ok) then
            info = RADAU_BAD_INPUT
            return
        end if

        if (present(observation_weights)) then
            if (physical_operator) then
                obs%weights => observation_weights
            else
                ! The orthonormal transform preserves the spatial dot product.
                ! Reserve FIELD until the exit transform. The error estimator
                ! borrows the dead source buffer F in its place.
                error_scratch => f
                call dst2_real_out_of_place(solver%dst_plan,observation_weights,field,tmp,transform_info)
                if (transform_info /= DST_SUCCESS .or. .not. all(ieee_is_finite(field))) then
                    info = RADAU_BAD_INPUT
                    return
                end if
                obs%weights => field
            end if
        end if

        if (witness_enabled) then
            ! The tentative slab is deliberately outside Radau2DWorkspace so
            ! the disabled path keeps its established storage footprint.  A
            ! configured witness cap covers this slab together with the
            ! record's own peak old-plus-new geometric-growth ownership.
            bytes_per_real = int(storage_size(0.0_dp)/8,int64)
            witness_stage_entries = 3_int64
            if (bytes_per_real < 1_int64 .or. &
                int(solver%n_exp,int64) > huge(witness_stage_entries)/ &
                    witness_stage_entries) then
                info = RADAU_ALLOCATION_FAILURE
                return
            end if
            witness_stage_entries = witness_stage_entries*int(solver%n_exp,int64)
            if (int(solver%Nx,int64) > huge(witness_stage_entries)/ &
                    witness_stage_entries) then
                info = RADAU_ALLOCATION_FAILURE
                return
            end if
            witness_stage_entries = witness_stage_entries*int(solver%Nx,int64)
            if (int(solver%Ny,int64) > huge(witness_stage_entries)/ &
                    witness_stage_entries) then
                info = RADAU_ALLOCATION_FAILURE
                return
            end if
            witness_stage_entries = witness_stage_entries*int(solver%Ny,int64)
            if (witness_stage_entries > huge(witness_stage_bytes)/bytes_per_real) then
                info = RADAU_ALLOCATION_FAILURE
                return
            end if
            witness_stage_bytes = witness_stage_entries*bytes_per_real
            witness_record_budget = 0_int64
            witness_pending_budget = 0_int64
            if (options%max_witness_bytes > 0_int64) then
                ! A zero value means unlimited to the neutral record, so do
                ! not pass a zero remainder after accounting for the slab.
                if (witness_stage_bytes >= options%max_witness_bytes) then
                    info = RADAU_ALLOCATION_FAILURE
                    return
                end if
                witness_record_budget = options%max_witness_bytes-witness_stage_bytes
                call existing_witness_bytes(accepted_witness,old_witness_bytes, &
                                            witness_status)
                if (witness_status /= RADAU_WITNESS_SUCCESS) then
                    info = radau_status_from_witness(witness_status)
                    return
                end if
                if (old_witness_bytes >= witness_record_budget) then
                    info = RADAU_ALLOCATION_FAILURE
                    return
                end if
                witness_pending_budget = witness_record_budget-old_witness_bytes
            end if
            allocate(witness_stage_candidate(3,solver%n_exp,solver%Nx,solver%Ny), &
                     stat=alloc_status)
            if (alloc_status /= 0) then
                info = RADAU_ALLOCATION_FAILURE
                return
            end if
            witness_stage_candidate = ieee_value(0.0_dp,ieee_quiet_nan)
            call pending_witness%initialize(solver%alpha_val,tf,t,solver%dx, &
                solver%dy,solver%x_grid,solver%y_grid,diffusion,solver%c_coef, &
                solver%gam_coef,zhat,uhat,witness_status, &
                max_bytes=witness_pending_budget)
            if (witness_status /= RADAU_WITNESS_SUCCESS) then
                info = radau_status_from_witness(witness_status)
                return
            end if
            ! Publish only after all pre-run checks and allocations succeed.
            ! From this point a terminal failure deliberately replaces any
            ! older record with the new, explicitly incomplete prefix.
            call accepted_witness%move_from(pending_witness)
            ! The old record no longer exists, so subsequent geometric growth
            ! may use the full record share of the joint cap.
            accepted_witness%max_bytes = witness_record_budget
        end if

        h = max(options%h_min,min(h_limit,options%h_init))
        have_previous = .false.
        previous_rejected = .false.
        h_previous = h
        err_previous = 1.0_dp
        consecutive_rejects = 0
        stored_hist = 0
        certificate_residual_compensation = 0.0_dp
        certificate_mismatch_compensation = 0.0_dp

        do while (t < tf)
            if (stats%attempted_steps >= options%max_steps) then
                info = RADAU_MAX_STEPS
                exit
            end if
            remaining = tf-t
            h = min(h,remaining)
            if (.not. ieee_is_finite(remaining) .or. remaining <= 0.0_dp .or. &
                .not. ieee_is_finite(h) .or. h <= 0.0_dp .or. t+h <= t) then
                info = RADAU_STEP_UNDERFLOW
                exit
            end if
            stats%attempted_steps = stats%attempted_steps + 1

            ierr = 0
            nonlinear_attempted = .false.
            nonlinear_stage_failure = .false.
            stage_residual = huge(1.0_dp)
            certificate_stage_value_residual = 0.0_dp
            certificate_endpoint_mismatch = 0.0_dp
            certificate_observation_mismatch = 0.0_dp
            certificate_increment = 0.0_dp
            certificate_allowance = 0.0_dp
            certificate_ratio = 0.0_dp
            certificate_gate_failed = .false.
            lever_t = t
            call evaluate_source(solver,source,t,f)
            stats%rhs_evaluations = stats%rhs_evaluations + 1
            if (.not. all(ieee_is_finite(f))) then
                ierr = 3
            else if (physical_operator) then
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        fhat(1,i,j) = f(i,j)
                    end do
                end do
            else
                call dst2_real_out_of_place(solver%dst_plan,f,fieldhat,tmp,transform_info)
                if (transform_info /= DST_SUCCESS .or. &
                    .not. all(ieee_is_finite(fieldhat))) then
                    ierr = 3
                else
                    do j = 1, solver%Ny
                        do i = 1, solver%Nx
                            fhat(1,i,j) = fieldhat(i,j)
                        end do
                    end do
                end if
            end if
            if (ierr == 0) then
                do s = 1, 3
                    tnew = t+cR(s)*h
                    if (.not. ieee_is_finite(tnew)) then
                        ierr = 3
                        exit
                    end if
                    call evaluate_source(solver,source,tnew,f)
                    stats%rhs_evaluations = stats%rhs_evaluations + 1
                    if (.not. all(ieee_is_finite(f))) then
                        ierr = 3
                        exit
                    end if
                    if (physical_operator) then
                        do j = 1, solver%Ny
                            do i = 1, solver%Nx
                                fhat(s+1,i,j) = f(i,j)
                            end do
                        end do
                    else
                        call dst2_real_out_of_place(solver%dst_plan,f,fieldhat,tmp,transform_info)
                        if (transform_info /= DST_SUCCESS .or. &
                            .not. all(ieee_is_finite(fieldhat))) then
                            ierr = 3
                            exit
                        end if
                        do j = 1, solver%Ny
                            do i = 1, solver%Nx
                                fhat(s+1,i,j) = fieldhat(i,j)
                            end do
                        end do
                    end if
                end do
            end if

            if (ierr == 0) then
                block_iterations = 0
                estimator_iterations = 0
                if (nonlinear_path .and. solver%alpha_val < 1.0_dp) then
                    nonlinear_attempted = .true.
                    if (iand(rl_semi_mode(),1) /= 0 .and. .not. options%use_energy_guard) then
                        call attempt_subdiff_semilinear_rank3(obs,solver,general_op,reaction,options, &
                            nonlinear_options,t,h,stage_residual,ierr,active_workspace,stats)
                    else
                        call attempt_subdiff_semilinear(obs,solver,general_op,reaction,options, &
                            nonlinear_options,t,h,stage_residual,ierr,active_workspace,stats)
                    end if
                else if (nonlinear_path) then
                    nonlinear_attempted = .true.
                    call attempt_diffwave_semilinear(solver,general_op,reaction,options, &
                        nonlinear_options,t,h,stage_residual,ierr,active_workspace,stats)
                else if (physical_operator .and. solver%alpha_val < 1.0_dp) then
                    if (stage_accuracy_path) then
                        call attempt_subdiff_physical_controlled(obs,solver,operator_kind,options,h, &
                            block_iterations,estimator_iterations,stage_residual,ierr, &
                            active_workspace,stats,certificate_stage_value_residual, &
                            certificate_endpoint_mismatch,diffusion,general_op)
                    else if (variable_diffusion) then
                        if (witness_enabled) then
                            call attempt_subdiff_physical(obs,solver,operator_kind,options,h, &
                                block_iterations,estimator_iterations,stage_residual,ierr, &
                                active_workspace,stats,certification_enabled, &
                                certificate_stage_value_residual, &
                                certificate_endpoint_mismatch,diffusion=diffusion, &
                                witness_stage=witness_stage_candidate)
                        else if (bound_mode) then
                            call attempt_subdiff_physical(obs,solver,operator_kind,options,h, &
                                block_iterations,estimator_iterations,stage_residual,ierr, &
                                active_workspace,stats,certification_enabled, &
                                certificate_stage_value_residual, &
                                certificate_endpoint_mismatch,diffusion=diffusion, &
                                acceptance_bound=bound_value, &
                                acceptance_parts=bound_parts_value, &
                                acceptance_endpoint_mismatch=bound_endpoint_mismatch_value)
                        else
                            call attempt_subdiff_physical(obs,solver,operator_kind,options,h, &
                                block_iterations,estimator_iterations,stage_residual,ierr, &
                                active_workspace,stats,certification_enabled, &
                                certificate_stage_value_residual, &
                                certificate_endpoint_mismatch,diffusion=diffusion)
                        end if
                    else if (bound_mode) then
                        ! v25: general route, dissipative operator (checked at entry).
                        call attempt_subdiff_physical(obs,solver,operator_kind,options,h, &
                            block_iterations,estimator_iterations,stage_residual,ierr, &
                            active_workspace,stats,certification_enabled, &
                            certificate_stage_value_residual, &
                            certificate_endpoint_mismatch,general_op=general_op, &
                            acceptance_bound=bound_value, &
                            acceptance_parts=bound_parts_value, &
                            acceptance_endpoint_mismatch=bound_endpoint_mismatch_value)
                    else
                        call attempt_subdiff_physical(obs,solver,operator_kind,options,h, &
                            block_iterations,estimator_iterations,stage_residual,ierr, &
                            active_workspace,stats,certification_enabled, &
                            certificate_stage_value_residual, &
                            certificate_endpoint_mismatch,general_op=general_op)
                    end if
                    if (block_iterations >= 0 .and. .not. stage_accuracy_path) then
                        stats%coupled_stage_solves = stats%coupled_stage_solves+1
                        stats%coupled_stage_iterations = stats%coupled_stage_iterations+ &
                                                         block_iterations
                    end if
                    if (estimator_iterations >= 0 .and. .not. stage_accuracy_path) then
                        stats%estimator_spatial_solves = stats%estimator_spatial_solves+1
                        stats%estimator_spatial_iterations = &
                            stats%estimator_spatial_iterations+estimator_iterations
                    end if
                else if (physical_operator) then
                    if (variable_diffusion) then
                        call attempt_diffwave_physical(solver,operator_kind,options,h, &
                            block_iterations,estimator_iterations,stage_residual,ierr, &
                            active_workspace,diffusion=diffusion)
                    else
                        call attempt_diffwave_physical(solver,operator_kind,options,h, &
                            block_iterations,estimator_iterations,stage_residual,ierr, &
                            active_workspace,general_op=general_op)
                    end if
                    if (block_iterations >= 0) then
                        stats%coupled_stage_solves = stats%coupled_stage_solves+1
                        stats%coupled_stage_iterations = stats%coupled_stage_iterations+ &
                                                         block_iterations
                    end if
                    if (estimator_iterations >= 0) then
                        stats%estimator_spatial_solves = stats%estimator_spatial_solves+1
                        stats%estimator_spatial_iterations = &
                            stats%estimator_spatial_iterations+estimator_iterations
                    end if
                else if (solver%alpha_val < 1.0_dp) then
                    call attempt_subdiff(obs,solver,h,stage_residual,ierr,active_workspace, &
                        certification_enabled,certificate_stage_value_residual, &
                        certificate_endpoint_mismatch)
                else
                    call attempt_diffwave(solver,h,stage_residual,ierr,active_workspace)
                end if
                if (nonlinear_path) then
                    stats%newton_iterations = stats%nonlinear_iterations
                else
                    stats%newton_iterations = stats%newton_iterations + 1
                end if
                if (.not. physical_operator) then
                    stats%transformed_stage_solves = stats%transformed_stage_solves &
                                                     + solver%Nx*solver%Ny
                end if
            end if
            if (ierr == 4) then
                info = RADAU_ALLOCATION_FAILURE
                exit
            end if
            if (ierr == 5) then
                info = RADAU_CALLBACK_FAILURE
                exit
            end if
            if (ierr == 6) then
                info = RADAU_NONLINEAR_INADMISSIBLE
                exit
            end if
            nonlinear_stage_failure = nonlinear_attempted .and. &
                (ierr /= 0 .or. stage_residual > options%stage_residual_tol)
            stats%max_stage_residual = max(stats%max_stage_residual,stage_residual)

            if (bound_mode .and. options%bound_skip_indicator) then
                ! v31 (BOUND_SKIP_INDICATOR): standard practice; the attempt formed no indicator.
                algebraic_pass = ierr == 0
                algebraic_fail = .not. algebraic_pass
            else if (bound_mode) then
                ! The original-stage residual is still evaluated and counted,
                ! but the algebraic decision uses the endpoint bound.
                algebraic_pass = .false.
                if (ierr == 0) then
                    call safe_norm2(uhat,bound_old_norm,bound_info)
                    if (bound_info == 0) call safe_norm2(ucand,bound_new_norm,bound_info)
                    bound_tolerance = options%bound_acceptance_fraction*(options%atol_u* &
                        sqrt(real(solver%Nx,dp)*real(solver%Ny,dp))+ &
                        options%rtol*max(bound_old_norm,bound_new_norm))
                    if (bound_info == 0 .and. ieee_is_finite(bound_value) .and. &
                        ieee_is_finite(bound_tolerance) .and. bound_tolerance > 0.0_dp) then
                        bound_ratio = bound_value/bound_tolerance
                        stats%bound_evaluations = stats%bound_evaluations+1
                        stats%last_bound_ratio = bound_ratio
                        stats%last_bound_parts = bound_parts_value
                        stats%max_bound_parts = max(stats%max_bound_parts,bound_parts_value)
                        stats%last_bound_endpoint_mismatch = bound_endpoint_mismatch_value
                        stats%max_bound_endpoint_mismatch = max(stats%max_bound_endpoint_mismatch, &
                            bound_endpoint_mismatch_value)
                        stats%last_bound_value = bound_value
                        stats%max_bound_ratio = max(stats%max_bound_ratio,bound_ratio)
                        if (options%bound_tau_l == 1) then
                            stats%max_tau_ratio = max(stats%max_tau_ratio, &
                                (bound_value+stats%last_tau_value)/bound_tolerance)
                            if (bound_ratio <= 1.0_dp .and. &
                                (bound_value+stats%last_tau_value)/bound_tolerance > 1.0_dp) &
                                stats%tau_extra_rejections = stats%tau_extra_rejections+1
                        else if (options%bound_tau_l >= 2) then
                            stats%max_tau_ratio = max(stats%max_tau_ratio,bound_ratio)
                        end if
                        if (stage_residual > options%stage_residual_tol) &
                            stats%bound_original_stage_exceedances = &
                                stats%bound_original_stage_exceedances+1
                        algebraic_pass = bound_ratio <= 1.0_dp
                        if (.not. algebraic_pass) stats%bound_rejections = stats%bound_rejections+1
                    end if
                end if
                algebraic_fail = .not. algebraic_pass
            else
                algebraic_pass = ierr == 0 .and. stage_residual <= options%stage_residual_tol
                algebraic_fail = ierr /= 0 .or. stage_residual > options%stage_residual_tol
            end if
            err = huge(1.0_dp)
            err_output = huge(1.0_dp)
            err_energy = 0.0_dp
            if (algebraic_pass) then
                if ((bound_mode .and. bound_lean_path(options)) .or. &
                    (nonlinear_path .and. iand(rl_semi_mode(),1) /= 0 .and. .not. options%use_energy_guard .and. &
                     solver%alpha_val < 1.0_dp)) then
                    call block_error_reuse(solver,options,u0hat,uhat,ucand,eu, &
                        erru,errm,err_output,ierr,active_workspace%scalarbank(:,:,1))
                else
                call block_error(solver,options,uhat,ucand,eu,zhat,zcand,ez, &
                    erru,errm,err_output,ierr, &
                    active_workspace%scalarbank(:,:,1), &
                    error_scratch,active_workspace%scalarbank(:,:,3))
                end if
                if (ierr == 0) then
                    err = err_output
                    if (options%use_energy_guard) then
                        stats%energy_guard_evaluations = stats%energy_guard_evaluations + 1
                        if (variable_diffusion) then
                            call augmented_energy_error(solver,options,uhat,ucand,eu, &
                                zhat,zcand,ez,err_energy,ierr,diffusion)
                        else
                            call augmented_energy_error(solver,options,uhat,ucand,eu, &
                                zhat,zcand,ez,err_energy,ierr)
                        end if
                        if (ierr == 0) then
                            err = max(err_output,err_energy)
                            stats%max_error_energy = max(stats%max_error_energy,err_energy)
                        end if
                    end if
                end if
            end if
            ! BLOCK_ERROR and AUGMENTED_ENERGY_ERROR can fail after the
            ! algebraic decision. Every such later error must still reject.
            if (algebraic_fail .or. ierr /= 0) then
                if (nonlinear_stage_failure) stats%nonlinear_failures = &
                    stats%nonlinear_failures+1
                stats%stage_failures = stats%stage_failures + 1
                stats%rejected_steps = stats%rejected_steps + 1
                consecutive_rejects = consecutive_rejects + 1
                previous_rejected = .true.
                call rejected_step_proposal(h,remaining,options%h_min,0.5_dp*h, &
                                            consecutive_rejects, &
                                            options%max_consecutive_rejects,hnew,retry)
                if (.not. retry) then
                    if (nonlinear_stage_failure) then
                        info = RADAU_NONLINEAR_FAILURE
                    else
                        info = RADAU_STAGE_FAILURE
                    end if
                    exit
                end if
                h = ladder_step(hnew,options%general_step_ladder,options%h_min)
                cycle
            end if

            stats%last_error = err
            stats%last_error_output = err_output
            stats%last_error_u = erru
            stats%last_error_m = errm
            stats%last_error_energy = err_energy
            stats%last_error_guarded = err
            if (certification_enabled) then
                stats%certificate_residual_evaluations = &
                    stats%certificate_residual_evaluations+1
                stats%certificate_rounded_tableau_residual = .true.
                ! The public physical field is redundant below order one.
                ! Measure its departure from the exact weighted-memory
                ! observation and add the maximum once to the physical bound.
                f = ucand-u0hat
                do l = 1, solver%n_exp
                    f = f-solver%c_coef(l)*zcand(l,:,:)
                end do
                call safe_norm2(f,certificate_observation_norm,ierr)
                if (ierr /= 0 .or. &
                    .not. ieee_is_finite(certificate_observation_norm)) then
                    info = RADAU_CERTIFICATE_FAILURE
                    exit
                end if
                certificate_observation_mismatch = &
                    certificate_mass_scale*certificate_observation_norm
                certificate_candidate_time = min(tf,t+h)
                ! Form the prospective sums with the same compensated
                ! arithmetic that will be committed below.  This keeps the
                ! acceptance predicate and the stored bound identical even
                ! when the budget is within a few ulps of the boundary.
                certificate_sum_term = certificate_stage_value_residual- &
                    certificate_residual_compensation
                certificate_residual_candidate_sum = &
                    stats%certificate_stage_value_residual_sum+certificate_sum_term
                certificate_sum_term = certificate_endpoint_mismatch- &
                    certificate_mismatch_compensation
                certificate_mismatch_candidate_sum = &
                    stats%certificate_endpoint_mismatch_sum+certificate_sum_term
                certificate_increment = certificate_observation_factor*( &
                    certificate_residual_candidate_sum+ &
                    certificate_mismatch_candidate_sum)+max( &
                    stats%certificate_max_observation_mismatch, &
                    certificate_observation_mismatch)
                certificate_allowance = (certificate_candidate_time/tf)* &
                    options%certificate_algebraic_budget
                if (.not. ieee_is_finite(certificate_increment) .or. &
                    .not. ieee_is_finite(certificate_allowance) .or. &
                    certificate_increment < 0.0_dp .or. &
                    certificate_allowance <= 0.0_dp) then
                    info = RADAU_CERTIFICATE_FAILURE
                    exit
                end if
                certificate_ratio = certificate_increment/certificate_allowance
                if (.not. ieee_is_finite(certificate_ratio)) then
                    info = RADAU_CERTIFICATE_FAILURE
                    exit
                end if
                certificate_gate_failed = certificate_ratio > 1.0_dp
                stats%certificate_last_candidate_ratio = certificate_ratio
                if (certificate_gate_failed) &
                    stats%certificate_rejections = stats%certificate_rejections+1
            end if
            accepted = (err <= 1.0_dp .and. .not. certificate_gate_failed)
            if (options%use_energy_guard .and. .not. accepted .and. &
                err_output <= 1.0_dp .and. err_energy > 1.0_dp) then
                stats%energy_guard_rejections = stats%energy_guard_rejections + 1
            end if
            if (options%verbose) then
                if (options%use_energy_guard) then
                    write(*,'(A,I6,A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4)') &
                        'Radau attempt ',stats%attempted_steps,': h=',h,', err_u=',erru, &
                        ', err_m=',errm,', err_E=',err_energy,', stage_res=',stage_residual
                else
                    write(*,'(A,I6,A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4)') &
                        'Radau attempt ',stats%attempted_steps,': h=',h,', err_u=',erru, &
                        ', err_m=',errm,', stage_res=',stage_residual
                end if
                if (certification_enabled) then
                    write(*,'(A,ES12.4,A,ES12.4,A,ES12.4)') &
                        '  binary64 diagnostic: value_res=',certificate_stage_value_residual, &
                        ', endpoint_mismatch=',certificate_endpoint_mismatch, &
                        ', allocation_ratio=',certificate_ratio
                end if
            end if
            factor = controller_factor(options,err,h,have_previous,h_previous, &
                                       err_previous,previous_rejected .or. .not. accepted)
            if (certificate_gate_failed) then
                certificate_factor = options%safety* &
                    max(certificate_ratio,100.0_dp*spacing(1.0_dp))**(-0.25_dp)
                if (.not. ieee_is_finite(certificate_factor)) &
                    certificate_factor = options%fac_min
                certificate_factor = max(options%fac_min,min(1.0_dp,certificate_factor))
                factor = min(factor,certificate_factor)
            end if
            if (factor > 1.0_dp .and. h > h_limit/factor) then
                hnew = h_limit
            else
                hnew = max(options%h_min,min(h_limit,h*factor))
            end if

            if (accepted) then
                if (h >= remaining) then
                    tnew = tf
                else
                    tnew = t+h
                end if
                if (.not. ieee_is_finite(tnew) .or. tnew <= t) then
                    info = RADAU_STEP_UNDERFLOW
                    exit
                end if
                if (witness_enabled) then
                    ! This is the sole visibility point for captured data.
                    ! Failed stage solves and rejected candidates only poison
                    ! or overwrite the tentative slab; they never reach APPEND.
                    call accepted_witness%append(tnew,witness_stage_candidate, &
                        zcand,ucand,witness_status)
                    if (witness_status /= RADAU_WITNESS_SUCCESS) then
                        info = radau_status_from_witness(witness_status)
                        exit
                    end if
                end if
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        do l = 1, solver%n_exp
                            zhat(l,i,j) = zcand(l,i,j)
                        end do
                    end do
                end do
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        uhat(i,j) = ucand(i,j)
                    end do
                end do
                t = tnew
                stats%accepted_steps = stats%accepted_steps + 1
                if (associated(obs%weights)) call accept_observation(obs,h)
                stats%h_min_accepted = min(stats%h_min_accepted,h)
                stats%h_max_accepted = max(stats%h_max_accepted,h)
                stats%h_mean_accepted = stats%h_mean_accepted+h
                if (certification_enabled) then
                    stats%certificate_accepted_step_weight_sum = &
                        stats%certificate_accepted_step_weight_sum+h/tf
                    stats%certificate_max_stage_value_residual = max( &
                        stats%certificate_max_stage_value_residual, &
                        certificate_stage_value_residual)
                    stats%certificate_max_endpoint_mismatch = max( &
                        stats%certificate_max_endpoint_mismatch, &
                        certificate_endpoint_mismatch)
                    stats%certificate_max_observation_mismatch = max( &
                        stats%certificate_max_observation_mismatch, &
                        certificate_observation_mismatch)
                    certificate_sum_term = certificate_stage_value_residual- &
                        certificate_residual_compensation
                    certificate_sum_next = stats%certificate_stage_value_residual_sum+ &
                        certificate_sum_term
                    certificate_residual_compensation = &
                        (certificate_sum_next-stats%certificate_stage_value_residual_sum)- &
                        certificate_sum_term
                    stats%certificate_stage_value_residual_sum = certificate_sum_next
                    certificate_sum_term = certificate_endpoint_mismatch- &
                        certificate_mismatch_compensation
                    certificate_sum_next = stats%certificate_endpoint_mismatch_sum+ &
                        certificate_sum_term
                    certificate_mismatch_compensation = &
                        (certificate_sum_next-stats%certificate_endpoint_mismatch_sum)- &
                        certificate_sum_term
                    stats%certificate_endpoint_mismatch_sum = certificate_sum_next
                    stats%certificate_physical_algebraic_bound = &
                        certificate_observation_factor*( &
                        stats%certificate_stage_value_residual_sum+ &
                        stats%certificate_endpoint_mismatch_sum)+ &
                        stats%certificate_max_observation_mismatch
                end if
                if (vt_on) then
                    ! v33 prototype (THEORY.md §6): A_n enters at its own step end; Xi of the previous accepted step
                    ! (the rounding of the memories this step started from) from this step end on; Xi_n next.
                    vt_run%steps = vt_run%steps+1
                    vt_run%sum_indicator = vt_run%sum_indicator+bound_value
                    vt_run%sum_xi = vt_run%sum_xi+vt_run%pending_xi
                    vt_run%pending_xi = stats%last_validated_xi
                    ! gamma_{2k+4} covers the two sequential sums of nonnegative terms, their sum and this product.
                    vt_run%bound = (vt_run%sum_indicator+vt_run%sum_xi)*(1.0_dp+r3_gamma(2*vt_run%steps+4))
                    if (bound_value > 0.0_dp) then
                        vt_run%max_xi_over_indicator = max(vt_run%max_xi_over_indicator, &
                            stats%last_validated_xi/bound_value)
                        stats%validated_max_xi_over_indicator = max(stats%validated_max_xi_over_indicator, &
                            stats%last_validated_xi/bound_value)
                    end if
                end if
                if (history_all .and. stored_hist < history_capacity) then
                    stored_hist = stored_hist + 1
                    t_hist(stored_hist) = t
                    h_hist(stored_hist) = h
                    err_hist(stored_hist) = err
                    if (vt_on .and. present(validated_hist)) &
                        validated_hist(1:3,stored_hist) = [bound_value,stats%last_validated_xi,vt_run%bound]
                end if
                h_previous = h
                err_previous = max(err,1.0e-2_dp)
                have_previous = .true.
                previous_rejected = .false.
                consecutive_rejects = 0
                if (t < tf) h = min(ladder_step(hnew,options%general_step_ladder,options%h_min),tf-t)
            else
                stats%rejected_steps = stats%rejected_steps + 1
                consecutive_rejects = consecutive_rejects + 1
                previous_rejected = .true.
                proposal = min(h,hnew)
                call rejected_step_proposal(h,remaining,options%h_min,proposal, &
                                            consecutive_rejects, &
                                            options%max_consecutive_rejects,hnew,retry)
                if (.not. retry) then
                    if (certificate_gate_failed) then
                        info = RADAU_CERTIFICATE_FAILURE
                    else
                        info = RADAU_STEP_UNDERFLOW
                    end if
                    exit
                end if
                h = ladder_step(hnew,options%general_step_ladder,options%h_min)
            end if
        end do

        if (stats%accepted_steps > 0) then
            stats%h_mean_accepted = stats%h_mean_accepted/real(stats%accepted_steps,dp)
        else
            stats%h_min_accepted = 0.0_dp
        end if
        if (certification_enabled) then
            stats%certificate_terminal_time = t
        end if
        nullify(obs%weights)
        exit_ok = .true.
        if (stats%accepted_steps == 0) then
            ! A completely unsuccessful call is exactly transactional: do
            ! not round-trip or reconstruct the accepted entry state.
            exit_ok = .true.
        else if (physical_operator) then
            do l = 1, solver%n_exp
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        zcand(l,i,j) = zhat(l,i,j)
                    end do
                end do
            end do
            do j = 1, solver%Ny
                do i = 1, solver%Nx
                    ucand(i,j) = uhat(i,j)
                end do
            end do
            exit_ok = all(ieee_is_finite(zcand)) .and. all(ieee_is_finite(ucand))
        else
            do l = 1, solver%n_exp
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        field(i,j) = zhat(l,i,j)
                    end do
                end do
                call dst2_real_out_of_place(solver%dst_plan,field,fieldhat,tmp,transform_info)
                if (transform_info /= DST_SUCCESS .or. &
                    .not. all(ieee_is_finite(fieldhat))) exit_ok = .false.
                do j = 1, solver%Ny
                    do i = 1, solver%Nx
                        zcand(l,i,j) = fieldhat(i,j)
                    end do
                end do
            end do
            call dst2_real_out_of_place(solver%dst_plan,uhat,ucand,tmp,transform_info)
            if (transform_info /= DST_SUCCESS .or. &
                .not. all(ieee_is_finite(ucand))) exit_ok = .false.
        end if
        if (certification_enabled .and. exit_ok .and. stats%accepted_steps > 0) then
            ! The modal gate measures every accepted endpoint in the
            ! orthonormal transform coordinates.  Also measure the actual
            ! physical arrays returned to the caller so that final inverse-DST
            ! roundoff and cancellation cannot be omitted from the reported
            ! physical readout mismatch.
            f = ucand-solver%u0_arr
            do l = 1, solver%n_exp
                f = f-solver%c_coef(l)*zcand(l,:,:)
            end do
            call safe_norm2(f,certificate_observation_norm,ierr)
            if (ierr /= 0 .or. &
                .not. ieee_is_finite(certificate_observation_norm)) then
                info = RADAU_CERTIFICATE_FAILURE
            else
                certificate_observation_mismatch = &
                    certificate_mass_scale*certificate_observation_norm
                stats%certificate_max_observation_mismatch = max( &
                    stats%certificate_max_observation_mismatch, &
                    certificate_observation_mismatch)
            end if
        end if
        if (certification_enabled) then
            stats%certificate_physical_algebraic_bound = &
                certificate_observation_factor*( &
                stats%certificate_stage_value_residual_sum+ &
                stats%certificate_endpoint_mismatch_sum)+ &
                stats%certificate_max_observation_mismatch
            if (options%derive_certificate_h_max) then
                call subdiffusive_temporal_bound( &
                    stats%certificate_temporal_prefactor, &
                    stats%h_max_accepted,solver%alpha_val, &
                    stats%certificate_physical_temporal_bound,ierr)
                if (ierr /= 0) then
                    info = RADAU_CERTIFICATE_FAILURE
                else
                    stats%certificate_physical_time_algebraic_bound = &
                        stats%certificate_physical_temporal_bound+ &
                        stats%certificate_physical_algebraic_bound
                    if (ieee_is_finite( &
                        stats%certificate_physical_time_algebraic_bound)) then
                        stats%certificate_physical_time_algebraic_bound = nearest( &
                            stats%certificate_physical_time_algebraic_bound,1.0_dp)
                    end if
                    if (.not. ieee_is_finite( &
                            stats%certificate_physical_time_algebraic_bound) .or. &
                        stats%certificate_physical_temporal_bound > &
                            options%certificate_temporal_budget) &
                        info = RADAU_CERTIFICATE_FAILURE
                end if
            end if
            if (info == RADAU_SUCCESS .and. &
                (.not. ieee_is_finite(stats%certificate_physical_algebraic_bound) .or. &
                 t < tf .or. stats%h_max_accepted > h_limit .or. &
                 stats%certificate_physical_algebraic_bound > &
                    options%certificate_algebraic_budget)) then
                info = RADAU_CERTIFICATE_FAILURE
            end if
        end if
        if (.not. exit_ok) then
            info = RADAU_STAGE_FAILURE
        else if (stats%accepted_steps > 0) then
            solver%t_current = t
            solver%z_arr = zcand
            solver%u_current_arr = ucand
            if (present(observation_weights)) call report_observation(obs,stats)
            ! v33 prototype: the running bound is committed with the state it bounds.
            if (vt_on) validated = vt_run
        end if
        if (vt_on) then
            stats%validated_steps = validated%steps
            stats%validated_bound = validated%bound
        end if
        if (certification_enabled) then
            stats%certificate_binary64_passed = &
                info == RADAU_SUCCESS .and. t >= tf .and. &
                stats%h_max_accepted <= h_limit .and. &
                ieee_is_finite(stats%certificate_physical_algebraic_bound) .and. &
                stats%certificate_physical_algebraic_bound <= &
                    options%certificate_algebraic_budget
        end if
        if (witness_enabled) then
            call accepted_witness%finish(info,witness_status)
            if (witness_status /= RADAU_WITNESS_SUCCESS) &
                info = radau_status_from_witness(witness_status)
        end if
        if (present(n_hist)) n_hist = stored_hist

    end subroutine radau5_2d_integrate

    subroutine radau5_2d_integrate_variable(solver, diffusion, source, options, &
                                            stats, info, t_hist, h_hist, err_hist, n_hist, &
                                            workspace,accepted_witness,validated,validated_hist,observation_weights)
        type(FracPDESolver2D), intent(inout) :: solver
        real(dp), intent(in), contiguous :: diffusion(:,:)
        procedure(source_2d) :: source
        type(Radau2DOptions), intent(in) :: options
        type(Radau2DStats), intent(out) :: stats
        integer, intent(out) :: info
        real(dp), intent(out), optional :: t_hist(:), h_hist(:), err_hist(:)
        integer, intent(out), optional :: n_hist
        type(Radau2DWorkspace), intent(inout), optional, target :: workspace
        type(RadauAcceptedRunWitness2D), intent(inout), optional :: accepted_witness
        ! v33 prototype (validated_trajectory_bound): passed through (an absent one stays absent).
        type(RadauValidatedBound), intent(inout), optional :: validated
        real(dp), intent(out), optional :: validated_hist(:,:)
        real(dp), intent(in), optional :: observation_weights(:,:)

        call radau5_2d_integrate(solver,source,options,stats,info,t_hist,h_hist, &
            err_hist,n_hist,workspace=workspace,observation_weights=observation_weights, &
            diffusion=diffusion,accepted_witness=accepted_witness, &
            validated=validated,validated_hist=validated_hist)
    end subroutine radau5_2d_integrate_variable

    subroutine radau5_2d_integrate_general(solver, op, source, options, stats, info, &
                                           t_hist, h_hist, err_hist, n_hist, workspace,observation_weights)
        type(FracPDESolver2D), intent(inout) :: solver
        type(GeneralOperator2D), intent(in) :: op
        procedure(source_2d) :: source
        type(Radau2DOptions), intent(in) :: options
        type(Radau2DStats), intent(out) :: stats
        integer, intent(out) :: info
        real(dp), intent(out), optional :: t_hist(:), h_hist(:), err_hist(:)
        integer, intent(out), optional :: n_hist
        type(Radau2DWorkspace), intent(inout), optional, target :: workspace
        real(dp), intent(in), optional :: observation_weights(:,:)

        call radau5_2d_integrate(solver,source,options,stats,info,t_hist,h_hist, &
            err_hist,n_hist,workspace=workspace,observation_weights=observation_weights, &
            general_op=op)
    end subroutine radau5_2d_integrate_general

    subroutine radau5_2d_integrate_general_nonlinear(solver,op,reaction,source, &
            options,nonlinear_options,stats,info,t_hist,h_hist,err_hist,n_hist,workspace,observation_weights)
        type(FracPDESolver2D), intent(inout) :: solver
        type(GeneralOperator2D), intent(in) :: op
        class(NonlinearReaction2D), intent(inout) :: reaction
        procedure(source_2d) :: source
        type(Radau2DOptions), intent(in) :: options
        type(RadauNonlinearOptions), intent(in) :: nonlinear_options
        type(Radau2DStats), intent(out) :: stats
        integer, intent(out) :: info
        real(dp), intent(out), optional :: t_hist(:), h_hist(:), err_hist(:)
        integer, intent(out), optional :: n_hist
        type(Radau2DWorkspace), intent(inout), optional, target :: workspace
        real(dp), intent(in), optional :: observation_weights(:,:)

        call radau5_2d_integrate(solver,source,options,stats,info,t_hist,h_hist, &
            err_hist,n_hist,workspace=workspace,observation_weights=observation_weights, &
            general_op=op,reaction=reaction,nonlinear_options=nonlinear_options)
    end subroutine radau5_2d_integrate_general_nonlinear

    ! v28: the largest ratio**k <= h (k integer), at least hmin;
    ! h itself when ratio <= 1 (option off).
    pure real(dp) function ladder_step(h, ratio, hmin) result(hl)
        real(dp), intent(in) :: h, ratio, hmin
        integer :: k
        hl = h
        if (.not. (ratio > 1.0_dp) .or. .not. (h > 0.0_dp) .or. .not. ieee_is_finite(h)) return
        k = floor(log(h)/log(ratio))
        hl = ratio**k
        if (hl > h) hl = ratio**(k-1)
        hl = max(hmin,hl)
    end function ladder_step

    ! tau_L prototype (campaign/rank3_tauL): the rank-3 attempt's operator applications, in ORDER on the general route.
    subroutine r3_apply(solver, operator_kind, order, u, lu, info, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind, order
        real(dp), intent(in) :: u(solver%Nx,solver%Ny)
        real(dp), intent(out) :: lu(solver%Nx,solver%Ny)
        integer, intent(out) :: info
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        if (operator_kind == RADAU_OPERATOR_GENERAL .and. order == 1 .and. present(general_op)) then
            call gen_op_apply_ordered(general_op,u,lu,1)
            info = 0
            if (.not. all(ieee_is_finite(lu))) info = 1
        else
            call apply_selected_physical_operator(solver,operator_kind,u,lu,info,diffusion,general_op)
        end if
    end subroutine r3_apply

    ! tau_L prototype: rho >= |fl(L u) - L u| pointwise for r3_apply's evaluation.
    subroutine r3_operator_bound(solver, operator_kind, order, u, rho, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind, order
        real(dp), intent(in) :: u(solver%Nx,solver%Ny)
        real(dp), intent(out) :: rho(solver%Nx,solver%Ny)
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        if (operator_kind == RADAU_OPERATOR_GENERAL) then
            call gen_op_running_bound(general_op,u,order,rho)
        else
            call diffusion_divergence_running_bound(solver,diffusion,u,rho)
        end if
    end subroutine r3_operator_bound

    ! tau_L prototype: L u in r3_apply's evaluation and its running bound rho in one pass (the same L u).
    subroutine r3_apply_bound(solver, operator_kind, order, u, lu, rho, info, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind, order
        real(dp), intent(in) :: u(solver%Nx,solver%Ny)
        real(dp), intent(out) :: lu(solver%Nx,solver%Ny), rho(solver%Nx,solver%Ny)
        integer, intent(out) :: info
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        info = 1
        if (operator_kind == RADAU_OPERATOR_GENERAL) then
            if (.not. present(general_op)) return
            call gen_op_running_bound(general_op,u,order,rho,lu)
        else if (operator_kind == RADAU_OPERATOR_VARIABLE) then
            if (.not. present(diffusion)) return
            call diffusion_divergence_running_bound(solver,diffusion,u,rho,lu)
        else
            return
        end if
        info = 0
        if (.not. all(ieee_is_finite(lu))) info = 1
    end subroutine r3_apply_bound

    ! tau_L prototype: out = |L| w for w >= 0.
    subroutine r3_operator_abs(solver, operator_kind, w, out, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind
        real(dp), intent(in) :: w(solver%Nx,solver%Ny)
        real(dp), intent(out) :: out(solver%Nx,solver%Ny)
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        if (operator_kind == RADAU_OPERATOR_GENERAL) then
            call gen_op_abs_apply(general_op,w,out)
        else
            call diffusion_divergence_abs_apply(solver,diffusion,w,out)
        end if
    end subroutine r3_operator_abs

    ! tau_L prototype, screen: lam >= ||abs(L)||_2 for r3_apply's evaluation (lam + 1 >= its underflow row sums).
    subroutine r3_operator_lambda(solver, operator_kind, lam, diffusion, general_op)
        type(FracPDESolver2D), intent(in) :: solver
        integer, intent(in) :: operator_kind
        real(dp), intent(out) :: lam
        real(dp), intent(in), optional, contiguous :: diffusion(:,:)
        type(GeneralOperator2D), intent(in), optional :: general_op

        if (operator_kind == RADAU_OPERATOR_GENERAL) then
            call gen_op_abs_norm(general_op,lam)
        else
            call diffusion_divergence_abs_norm(solver,diffusion,lam)
        end if
    end subroutine r3_operator_lambda

    ! For any nonzero binary64 x, the selected power-of-two rescaling is
    ! exact and its square is normal. Even 2^63 inputs cannot overflow a bin:
    ! the largest possible individual square in any bin is at most 2^900.
    pure elemental subroutine certificate_add_square(q,x)
        type(certificate_squares), intent(inout) :: q
        real(dp), intent(in) :: x
        real(dp) :: scaled
        if (abs(x) < 2.0_dp**(-500)) then
            scaled = x*2.0_dp**600
            q%small = q%small+scaled*scaled
        else if (abs(x) >= 2.0_dp**450) then
            scaled = x*2.0_dp**(-600)
            q%large = q%large+scaled*scaled
        else
            q%ordinary = q%ordinary+x*x
        end if
    end subroutine certificate_add_square

    pure function certificate_field_squares(x) result(q)
        real(dp), intent(in) :: x(:,:)
        type(certificate_squares) :: q
        integer :: i,j
        q = certificate_squares()
        do j=1,size(x,2)
            do i=1,size(x,1)
                call certificate_add_square(q,x(i,j))
            end do
        end do
    end function certificate_field_squares

    ! Combine nonempty bins in the exponent of their largest term, chosen
    ! even so the final square-root rescaling is exact in the normal range.
    ! Rounding each positive merge operation upward also covers a contribution
    ! whose normalized value would round to zero. Nonfinite input propagates.
    pure elemental real(dp) function certificate_norm(q) result(value)
        type(certificate_squares), intent(in) :: q
        integer, parameter :: shifts(3) = [-1200,0,1200]
        real(dp) :: bins(3),total,term,up
        integer :: powers(3),anchor,k
        if (q%small == 0.0_dp .and. q%large == 0.0_dp) then
            value = sqrt(q%ordinary)
            return
        end if
        bins = [q%small,q%ordinary,q%large]
        if (.not. all(ieee_is_finite(bins))) then
            value = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        powers = exponent(bins)+shifts
        anchor = maxval(powers,mask=bins>0.0_dp)
        anchor = anchor-modulo(anchor,2)
        up = ieee_value(0.0_dp,ieee_positive_inf)
        total = 0.0_dp
        do k=1,3
            if (bins(k) == 0.0_dp) cycle
            term = scale(fraction(bins(k)),powers(k)-anchor)
            total = ieee_next_after(total+ieee_next_after(term,up),up)
        end do
        value = ieee_next_after(scale(ieee_next_after(sqrt(total),up),anchor/2),up)
    end function certificate_norm

    ! Each unscaled bin square is >= 2^-1000. The fixed stage weights
    ! exceed 1/16, so these positive products and sums stay normal.
    pure real(dp) function certificate_stage_norm(stages) result(value)
        type(certificate_squares), intent(in) :: stages(3)
        type(certificate_squares) :: q
        q%small = dot_product(bR,stages%small)
        q%ordinary = dot_product(bR,stages%ordinary)
        q%large = dot_product(bR,stages%large)
        value = certificate_norm(q)
    end function certificate_stage_norm

    pure real(dp) function certificate_vector_norm(x) result(value)
        real(dp), intent(in) :: x(3)
        type(certificate_squares) :: stages(3)
        stages = certificate_squares()
        call certificate_add_square(stages,x)
        value = certificate_stage_norm(stages)
    end function certificate_vector_norm

    ! The usual relative-error count applies to normal products. At the
    ! bottom of the range return an absolute upper bound, including a
    ! positive exact product that would otherwise round to zero.
    pure elemental real(dp) function certificate_product(x,y) result(value)
        real(dp), intent(in) :: x,y
        value = x*y
        if (value < tiny(value) .and. x > 0.0_dp .and. y > 0.0_dp) &
            value = ieee_next_after(value,ieee_value(0.0_dp,ieee_positive_inf))
    end function certificate_product

    pure subroutine certificate_operator_parts(phi,c,mu,p,h,nu,nx,ny,tau1,tau4)
        real(dp), intent(in) :: phi,c,mu,p,h,nu,nx,ny
        real(dp), intent(out) :: tau1,tau4
        tau1 = certificate_product(phi,certificate_product(c,certificate_product(mu,nx)+certificate_product(p,nu)))
        tau4 = certificate_product(phi,certificate_product(mu,nu+certificate_product(h,ny)))
    end subroutine certificate_operator_parts

    ! For zero incoming memories and u0 = 0, the exact endpoint is
    ! h b^T C^{-1} (sum_l w_l R_l) f.  In the weighted stage norm
    ! ||R_l|| <= 1 and ||b^T C^{-1}|| <= 1 + C_* < 3 for dissipative L.
    ! Upward bounds throughout keep this test valid for subnormal inputs.
    pure real(dp) function zero_state_endpoint_bound(h,weights,source,endpoint) result(bound)
        real(dp), intent(in) :: h, weights(:), source(:,:,:), endpoint(:,:)
        real(dp) :: inf, sqrt_n, peak, weight_sum, forcing
        integer :: l

        inf = ieee_value(0.0_dp,ieee_positive_inf)
        peak = maxval(abs(source))
        bound = maxval(abs(endpoint))
        if (peak > 0.0_dp) then
            weight_sum = 0.0_dp
            do l = 1, size(weights)
                weight_sum = ieee_next_after(weight_sum+weights(l),inf)
            end do
            forcing = ieee_next_after(h*peak,inf)
            forcing = ieee_next_after(forcing*weight_sum,inf)
            forcing = ieee_next_after(3.0_dp*forcing,inf)
            bound = ieee_next_after(bound+forcing,inf)
        end if
        if (bound > 0.0_dp) then
            sqrt_n = ieee_next_after(sqrt(real(size(endpoint,kind=int64),dp)),inf)
            bound = ieee_next_after(sqrt_n*bound,inf)
        end if
    end function zero_state_endpoint_bound

    ! rank3_bound: Higham's gamma_n = n u/(1 - n u), u = 2^-53 (LEMMA.md 1).
    pure real(dp) function r3_gamma(n) result(g)
        integer, intent(in) :: n
        real(dp) :: nu
        nu = real(n,dp)*(0.5_dp*epsilon(1.0_dp))
        g = nu/(1.0_dp-nu)
    end function r3_gamma

end module radau_iia5_2d
