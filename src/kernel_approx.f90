!======================================================================
! Kernel Approximation Module
! 
! Approximates t^(alpha-1)/Gamma(alpha) by sum of exponentials
! Based on Beylkin-Monzon approach (Guglielmi & Hairer 2025)
!======================================================================
module kernel_approx
    use precision_mod
    implicit none
    ! v24 (K): diagnostics of the last compression (0 when no compression took place).
    integer, save :: kernel_modes_uncompressed = 0
    real(dp), save :: kernel_compression_maxrel = 0.0_dp

contains

    !------------------------------------------------------------------
    ! Compute log of Gamma function (Lanczos approximation)
    !------------------------------------------------------------------
    function log_gamma_fn(x) result(lg)
        real(dp), intent(in) :: x
        real(dp) :: lg
        real(dp) :: tmp, ser
        real(dp), parameter :: cof(6) = (/ 76.18009172947146d0, &
            -86.50532032941677d0, 24.01409824083091d0, &
            -1.231739572450155d0, 0.1208650973866179d-2, &
            -0.5395239384953d-5 /)
        integer :: j
        
        tmp = x + 5.5d0
        tmp = (x + 0.5d0) * log(tmp) - tmp
        ser = 1.000000000190015d0
        do j = 1, 6
            ser = ser + cof(j) / (x + dble(j))
        end do
        lg = tmp + log(2.5066282746310005d0 * ser / x)
    end function log_gamma_fn
    
    !------------------------------------------------------------------
    ! Gamma function
    !------------------------------------------------------------------
    function gamma_fn(x) result(g)
        real(dp), intent(in) :: x
        real(dp) :: g
        g = exp(log_gamma_fn(x))
    end function gamma_fn

    !------------------------------------------------------------------
    ! Compute kernel approximation parameters
    !------------------------------------------------------------------
    subroutine compute_kernel_params(alpha, eps, T_final, delta, h, M, N, &
                                     n_exp, c, gam)
        real(dp), intent(in) :: alpha, eps, T_final
        real(dp), intent(out) :: delta, h
        integer, intent(out) :: M, N, n_exp
        real(dp), allocatable, intent(out) :: c(:), gam(:)
        
        real(dp) :: log_two_eps_inv, a, a0, cos_a, x_star_upper
        real(dp) :: prefactor
        real(dp) :: log_delta, log_x_lower, log_x_upper
        real(dp) :: idx_m_real, idx_n_real
        real(dp) :: log_prefactor, log_gam_min, log_gam_max
        real(dp) :: log_c_min, log_c_max, log_fp_min, log_fp_max
        integer :: k, idx

        if (alpha <= 0.0d0 .or. alpha >= 1.0d0) then
            error stop 'compute_kernel_params: alpha must lie in (0,1)'
        end if
        if (eps <= 0.0d0 .or. eps >= 1.0d0) then
            error stop 'compute_kernel_params: eps must lie in (0,1)'
        end if
        if (T_final <= 0.0d0) then
            error stop 'compute_kernel_params: T_final must be positive'
        end if

        ! Work in logarithms when forming the time-scale endpoints.  The
        ! direct powers in the mathematical algorithm can underflow when
        ! alpha is very close to 0 or 1, even though the logarithms and the
        ! truncation indices remain well defined.
        log_fp_min = log(tiny(1.0d0))
        log_fp_max = log(huge(1.0d0))
        log_delta = (log_gamma_fn(alpha + 1.0d0) + log(eps)) / alpha
        if (log_delta >= log(T_final)) then
            error stop 'compute_kernel_params: accuracy is too coarse for the requested time horizon'
        end if
        if (log_delta < log_fp_min) then
            error stop 'compute_kernel_params: delta is outside the normal floating-point range; use higher precision or a less extreme alpha/eps'
        end if
        delta = exp(log_delta)

        ! Strip angle from Algorithm alg:params in the manuscript.  Form
        ! log(2/eps) without the potentially overflowing quotient 2/eps.
        log_two_eps_inv = log(2.0d0) - log(eps)
        a0 = (PI / 2.0d0) * &
             (1.0d0 - (1.0d0 - alpha) / log_two_eps_inv)
        if (a0 > 0.0d0 .and. a0 < PI / 2.0d0) then
            a = a0
        else
            ! Any a in (0,pi/2) gives the rigorous strip bound.  The
            ! displayed heuristic is intended for sufficiently small eps;
            ! pi/4 is the algorithm's safe coarse-tolerance fallback.
            a = PI / 4.0d0
        end if
        cos_a = cos(a)
        h = 2.0d0 * PI * a / log(1.0d0 + 2.0d0 * (cos_a ** (alpha - 1.0d0)) / eps)

        ! The min/max safeguards make the sum--integral tail comparison
        ! rigorous.  In particular, the right tail starts at index N, so
        ! the comparison integral starts at (N-1)h; this accounts for the
        ! extra safety node in the definition of N.
        log_x_lower = min(log(1.0d0 - alpha), &
            (log_gamma_fn(2.0d0 - alpha) + log(eps)) / (1.0d0 - alpha))
        idx_m_real = (log_x_lower - log(T_final)) / h

        x_star_upper = max(1.0d0, &
            -(log_gamma_fn(1.0d0 - alpha) + log(eps)))
        log_x_upper = log(x_star_upper)
        idx_n_real = (log_x_upper - log_delta) / h

        if (idx_m_real < -real(huge(M), dp) .or. &
            idx_m_real >  real(huge(M), dp) .or. &
            idx_n_real < -real(huge(N), dp) .or. &
            idx_n_real >  real(huge(N) - 1, dp)) then
            error stop 'compute_kernel_params: truncation indices exceed the integer range'
        end if
        M = floor(idx_m_real)
        N = 1 + ceiling(idx_n_real)

        n_exp = N - M
        if (n_exp <= 0) then
            error stop 'compute_kernel_params: invalid truncation interval'
        end if
        
        prefactor = h * sin(PI * alpha) / PI
        log_prefactor = log(prefactor)
        log_gam_min = dble(M) * h
        log_gam_max = dble(N - 1) * h
        log_c_min = log_prefactor + (1.0d0 - alpha) * log_gam_min
        log_c_max = log_prefactor + (1.0d0 - alpha) * log_gam_max
        if (log_gam_min < log_fp_min .or. log_gam_max > log_fp_max .or. &
            log_c_min < log_fp_min .or. log_c_max > log_fp_max) then
            error stop 'compute_kernel_params: exponential rates or weights exceed the normal floating-point range; use higher precision or relax the parameters'
        end if

        allocate(c(n_exp), gam(n_exp))
        
        do idx = 1, n_exp
            k = M + idx - 1
            c(idx) = prefactor * exp((1.0d0 - alpha) * dble(k) * h)
            gam(idx) = exp(dble(k) * h)
        end do

        ! v24 (K): Gauss compression of the slow modes (gam < 1/T_final).
        call compress_slow_modes(T_final, delta, alpha, c, gam, n_exp)

    end subroutine compute_kernel_params

    !------------------------------------------------------------------
    ! v24 (K, profile_ours): replace the modes with gam < 1/T by the
    ! NG-point Gauss rule of their own positive discrete measure
    ! sum_j c_j delta(gamma - gam_j): Lanczos with full reorthogonalisation
    ! and the eigen-decomposition of the Jacobi matrix (Golub-Welsch), both
    ! in quadruple precision. Nodes lie inside (min gam, 1/T), weights are
    ! positive, and the rule is exact for polynomials of degree 2 NG - 1 in
    ! gamma; over [0, T] the slow modes are an almost polynomial function of
    ! gamma, so the sum on [delta, T] is unchanged to about 1e-15 relative
    ! (checked here; error stop above 1e-12). The fast modes are unchanged.
    ! RADAU_KERNEL_COMPRESSION=0 keeps the v23 sum.
    !------------------------------------------------------------------
    subroutine compress_slow_modes(T_final, delta, alpha, c, gam, n_exp)
        real(dp), intent(in) :: T_final, delta, alpha
        real(dp), allocatable, intent(inout) :: c(:), gam(:)
        integer, intent(inout) :: n_exp
        integer, parameter :: qp = selected_real_kind(30), ng = 8, ncheck = 400
        real(qp), allocatable :: g(:), q(:,:), v(:)
        real(qp) :: mass, a(ng), b(ng), jm(ng,ng), vec(ng,ng), dotp
        real(dp), allocatable :: cn(:), gn(:)
        real(dp) :: cut, t, k_old, k_new, maxrel, wk(ng), nk(ng), tmp
        integer :: ns, k, r, p, m_new, i, envlen, envstat
        character(len=16) :: env

        ! Reset even when the new call bypasses slow-mode reduction.
        kernel_modes_uncompressed = 0
        kernel_compression_maxrel = 0.0_dp
        if (qp < 0) error stop 'compress_slow_modes: quadruple precision is not available'
        call get_environment_variable('RADAU_KERNEL_COMPRESSION', env, envlen, envstat)
        if (envstat == 0 .and. trim(env) == '0') return
        cut = 1.0_dp / T_final
        ns = count(gam < cut)
        if (ns <= ng) return
        if (any(gam(1:ns) >= cut) .or. any(gam(ns+1:n_exp) < cut)) &
            error stop 'compress_slow_modes: rates are not in ascending order'
        allocate(g(ns), q(ns, ng), v(ns))
        g = real(gam(1:ns), qp)
        mass = sum(real(c(1:ns), qp))
        q(:, 1) = sqrt(real(c(1:ns), qp) / mass)
        b = 0.0_qp
        do k = 1, ng
            v = g * q(:, k)
            a(k) = sum(v * q(:, k))
            v = v - a(k) * q(:, k)
            if (k > 1) v = v - b(k-1) * q(:, k-1)
            do r = 1, 2
                do p = 1, k
                    dotp = sum(v * q(:, p))
                    v = v - dotp * q(:, p)
                end do
            end do
            if (k < ng) then
                b(k) = sqrt(sum(v * v))
                if (.not. (b(k) > 0.0_qp)) error stop 'compress_slow_modes: Lanczos breakdown'
                q(:, k+1) = v / b(k)
            end if
        end do
        jm = 0.0_qp
        do k = 1, ng
            jm(k, k) = a(k)
            if (k < ng) then
                jm(k, k+1) = b(k)
                jm(k+1, k) = b(k)
            end if
        end do
        call jacobi_eigen_qp(jm, vec, ng)
        do k = 1, ng
            nk(k) = real(jm(k, k), dp)
            wk(k) = real(mass * vec(1, k)**2, dp)
        end do
        do k = 1, ng - 1                       ! ascending nodes
            do i = 1, ng - k
                if (nk(i) > nk(i+1)) then
                    tmp = nk(i); nk(i) = nk(i+1); nk(i+1) = tmp
                    tmp = wk(i); wk(i) = wk(i+1); wk(i+1) = tmp
                end if
            end do
        end do
        if (any(.not. (nk > 0.0_dp)) .or. any(nk >= cut) .or. any(.not. (wk > 0.0_dp))) &
            error stop 'compress_slow_modes: Gauss rule is not positive inside (0, 1/T)'
        m_new = ng + (n_exp - ns)
        allocate(cn(m_new), gn(m_new))
        cn(1:ng) = wk; gn(1:ng) = nk
        cn(ng+1:m_new) = c(ns+1:n_exp); gn(ng+1:m_new) = gam(ns+1:n_exp)
        maxrel = 0.0_dp
        if (delta < T_final) then
            do i = 0, ncheck - 1
                t = exp(log(delta) + (log(T_final) - log(delta)) * real(i, dp) / real(ncheck - 1, dp))
                k_old = sum(c * exp(-gam * t))
                k_new = sum(cn * exp(-gn * t))
                maxrel = max(maxrel, abs(k_new - k_old) / k_old)
            end do
        end if
        if (.not. (maxrel <= 1.0e-12_dp)) error stop 'compress_slow_modes: compressed kernel check failed'
        kernel_compression_maxrel = maxrel
        kernel_modes_uncompressed = n_exp
        call move_alloc(cn, c)
        call move_alloc(gn, gam)
        n_exp = m_new
    end subroutine compress_slow_modes

    ! Cyclic Jacobi eigen-decomposition of a small symmetric matrix (quadruple
    ! precision): on return a is diagonal (the eigenvalues) and v holds the
    ! orthonormal eigenvectors as columns.
    subroutine jacobi_eigen_qp(a, v, n)
        integer, parameter :: qp = selected_real_kind(30)
        integer, intent(in) :: n
        real(qp), intent(inout) :: a(n, n)
        real(qp), intent(out) :: v(n, n)
        real(qp) :: off, total, theta, t, cs, sn, akp, akq
        integer :: sweep, p, q, k
        v = 0.0_qp
        do k = 1, n
            v(k, k) = 1.0_qp
        end do
        total = sum(a * a)
        do sweep = 1, 100
            off = 0.0_qp
            do p = 1, n
                do q = 1, n
                    if (p /= q) off = off + a(p, q)**2
                end do
            end do
            if (off <= 1.0e-60_qp * total) return
            do p = 1, n - 1
                do q = p + 1, n
                    if (a(p, q) == 0.0_qp) cycle
                    theta = (a(q, q) - a(p, p)) / (2.0_qp * a(p, q))
                    t = sign(1.0_qp, theta) / (abs(theta) + sqrt(theta * theta + 1.0_qp))
                    cs = 1.0_qp / sqrt(t * t + 1.0_qp)
                    sn = t * cs
                    do k = 1, n
                        akp = a(k, p); akq = a(k, q)
                        a(k, p) = cs * akp - sn * akq
                        a(k, q) = sn * akp + cs * akq
                    end do
                    do k = 1, n
                        akp = a(p, k); akq = a(q, k)
                        a(p, k) = cs * akp - sn * akq
                        a(q, k) = sn * akp + cs * akq
                    end do
                    do k = 1, n
                        akp = v(k, p); akq = v(k, q)
                        v(k, p) = cs * akp - sn * akq
                        v(k, q) = sn * akp + cs * akq
                    end do
                end do
            end do
        end do
        error stop 'jacobi_eigen_qp: no convergence'
    end subroutine jacobi_eigen_qp

end module kernel_approx
