!======================================================================
! Three-dimensional spatial layer for the production Radau integrator.
!
! Storage convention.  A cube field with n interior nodes per direction is
! stored in the integrator's rank-2 arrays as a(n, n*n), with
!     a(i, jy + n*(kz-1))  ==  c(i, jy, kz),
! i.e. Fortran column-major order of c(n,n,n).  The production integrator
! (radau_iia5_2d.f90, unchanged) only ever loops over all (i,j) pairs, so it
! advances the 3D state without modification.  Every geometric operation on
! the active variable-coefficient path is routed through this module:
!   * the conservative 7-point operator div(D grad u) with face-averaged D
!     and homogeneous Dirichlet data (the 2D five-point formula plus a z term);
!   * the orthonormal 3D DST-I (FFTW RODFT00) used by the constant-reference
!     preconditioners;
!   * the Dirichlet eigenvalues mu(i)+mu(jy)+mu(kz) of the reference Laplacian;
!   * (cluster_3d_v3) tau_L's running error bound of the operator, |L| w and the
!     screen's bound of ||abs(L)||_2 (frac_pde_2d's 3D branches call them).
!
! FFTW RODFT00 satisfies applying it twice = 2(n+1) times the identity per
! dimension, so the orthonormal 3D scale is 1/sqrt(2(n+1))**3 and the
! transform is its own inverse.  Planning uses FFTW_ESTIMATE (deterministic
! plan choice).  SERIAL ONLY: one module-owned plan and buffer pair.
!======================================================================
module grid3d_backend
    use precision_mod
    use, intrinsic :: iso_c_binding
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    include 'fftw3.f03'

    integer, parameter, public :: GRID3D_SUCCESS = 0
    integer, parameter, public :: GRID3D_BAD_INPUT = 1
    integer, parameter, public :: GRID3D_NONFINITE = 2

    logical, public, protected :: grid3d_active = .false.
    integer, public, protected :: grid3d_n = 0
    real(dp), public, protected :: grid3d_h = 0.0_dp
    real(dp), allocatable, public, protected :: grid3d_mu(:)
    integer(c_long), public, protected :: grid3d_transform_count = 0_c_long

    type(C_PTR), save :: plan = C_NULL_PTR
    type(C_PTR), save :: in_allocation = C_NULL_PTR, out_allocation = C_NULL_PTR
    real(C_DOUBLE), pointer, contiguous, save :: buf_in(:,:,:) => null()
    real(C_DOUBLE), pointer, contiguous, save :: buf_out(:,:,:) => null()
    real(dp), save :: scale = 0.0_dp

    public :: grid3d_init, grid3d_finalize, grid3d_matches
    public :: grid3d_dst, grid3d_eigenvalue, grid3d_apply_diffusion
    public :: grid3d_plane_index
    public :: grid3d_diffusion_running_bound, grid3d_diffusion_abs_apply, grid3d_diffusion_abs_norm

contains

    subroutine grid3d_init(n, h, status)
        integer, intent(in) :: n
        real(dp), intent(in) :: h
        integer, intent(out) :: status
        integer(C_SIZE_T) :: entries
        integer :: j
        status = GRID3D_BAD_INPUT
        if (n < 1 .or. .not. ieee_is_finite(h) .or. h <= 0.0_dp) return
        if (dp /= C_DOUBLE) return
        call grid3d_finalize()
        entries = int(n,C_SIZE_T)**3
        in_allocation = fftw_alloc_real(entries)
        out_allocation = fftw_alloc_real(entries)
        if (.not. c_associated(in_allocation) .or. .not. c_associated(out_allocation)) then
            call grid3d_finalize()
            return
        end if
        call c_f_pointer(in_allocation, buf_in, [n,n,n])
        call c_f_pointer(out_allocation, buf_out, [n,n,n])
        ! The Fortran interface takes dimensions in reversed (C) order; the
        ! cube is symmetric, so all three are n.
        plan = fftw_plan_r2r_3d(int(n,C_INT), int(n,C_INT), int(n,C_INT), buf_in, buf_out, &
                                FFTW_RODFT00, FFTW_RODFT00, FFTW_RODFT00, FFTW_ESTIMATE)
        if (.not. c_associated(plan)) then
            call grid3d_finalize()
            return
        end if
        scale = 1.0_dp/sqrt(2.0_dp*real(n+1,dp))**3
        allocate(grid3d_mu(n))
        do j = 1, n
            grid3d_mu(j) = 4.0_dp/h**2*sin(real(j,dp)*PI/real(2*(n+1),dp))**2
        end do
        grid3d_n = n
        grid3d_h = h
        grid3d_transform_count = 0_c_long
        grid3d_active = .true.
        status = GRID3D_SUCCESS
    end subroutine grid3d_init

    subroutine grid3d_finalize()
        if (c_associated(plan)) call fftw_destroy_plan(plan)
        plan = C_NULL_PTR
        nullify(buf_in, buf_out)
        if (c_associated(in_allocation)) call fftw_free(in_allocation)
        if (c_associated(out_allocation)) call fftw_free(out_allocation)
        in_allocation = C_NULL_PTR
        out_allocation = C_NULL_PTR
        if (allocated(grid3d_mu)) deallocate(grid3d_mu)
        grid3d_n = 0
        grid3d_h = 0.0_dp
        scale = 0.0_dp
        grid3d_active = .false.
    end subroutine grid3d_finalize

    ! True when a (nx,ny) integrator array is the flattened active cube.
    pure logical function grid3d_matches(nx, ny) result(matches)
        integer, intent(in) :: nx, ny
        matches = grid3d_active .and. nx == grid3d_n .and. ny == grid3d_n*grid3d_n
    end function grid3d_matches

    ! (jy,kz) of a flattened second index.
    pure subroutine grid3d_plane_index(jflat, jy, kz)
        integer, intent(in) :: jflat
        integer, intent(out) :: jy, kz
        jy = mod(jflat-1, grid3d_n) + 1
        kz = (jflat-1)/grid3d_n + 1
    end subroutine grid3d_plane_index

    ! Positive Dirichlet eigenvalue of -Laplacian for mode (i, jflat).
    pure real(dp) function grid3d_eigenvalue(i, jflat) result(value)
        integer, intent(in) :: i, jflat
        integer :: jy, kz
        call grid3d_plane_index(jflat, jy, kz)
        value = grid3d_mu(i)+grid3d_mu(jy)+grid3d_mu(kz)
    end function grid3d_eigenvalue

    ! Orthonormal 3D DST-I of a flattened (n, n*n) array; self-inverse.
    subroutine grid3d_dst(input, output, status)
        real(dp), intent(in) :: input(:,:)
        real(dp), intent(out) :: output(:,:)
        integer, intent(out) :: status
        integer :: n
        status = GRID3D_BAD_INPUT
        output = 0.0_dp
        if (.not. grid3d_active) return
        n = grid3d_n
        if (size(input,1) /= n .or. size(input,2) /= n*n .or. &
            size(output,1) /= n .or. size(output,2) /= n*n) return
        buf_in = reshape(input, [n,n,n])
        call fftw_execute_r2r(plan, buf_in, buf_out)
        grid3d_transform_count = grid3d_transform_count + 1_c_long
        output = reshape(scale*buf_out, [n,n*n])
        if (.not. all(ieee_is_finite(output))) then
            output = 0.0_dp
            status = GRID3D_NONFINITE
            return
        end if
        status = GRID3D_SUCCESS
    end subroutine grid3d_dst

    ! Conservative operator div(D grad u) on the flattened cube, homogeneous
    ! Dirichlet data.  Face coefficients are arithmetic means of the two
    ! adjacent nodal values; a boundary face uses the interior nodal value.
    ! The x and y terms are evaluated exactly as in the production 2D
    ! five-point routine; the z term is added last.
    subroutine grid3d_apply_diffusion(dx, D_coef, u, Lu)
        real(dp), intent(in) :: dx
        real(dp), intent(in) :: D_coef(:,:), u(:,:)
        real(dp), intent(out) :: Lu(:,:)
        real(dp) :: de, dw, dn, ds, dt, db, ue, uw, un, us, ut, ub, uc, dc
        integer :: n, i, j, jy, kz

        n = grid3d_n
        if (.not. grid3d_active .or. size(u,1) /= n .or. size(u,2) /= n*n) &
            error stop 'grid3d_apply_diffusion: array is not the active flattened cube'
        do j = 1, n*n
            jy = mod(j-1, n) + 1
            kz = (j-1)/n + 1
            do i = 1, n
                uc = u(i,j); dc = D_coef(i,j)
                if (i < n) then
                    de = 0.5_dp*dc+0.5_dp*D_coef(i+1,j); ue = u(i+1,j)
                else
                    de = dc; ue = 0.0_dp
                end if
                if (i > 1) then
                    dw = 0.5_dp*dc+0.5_dp*D_coef(i-1,j); uw = u(i-1,j)
                else
                    dw = dc; uw = 0.0_dp
                end if
                if (jy < n) then
                    dn = 0.5_dp*dc+0.5_dp*D_coef(i,j+1); un = u(i,j+1)
                else
                    dn = dc; un = 0.0_dp
                end if
                if (jy > 1) then
                    ds = 0.5_dp*dc+0.5_dp*D_coef(i,j-1); us = u(i,j-1)
                else
                    ds = dc; us = 0.0_dp
                end if
                if (kz < n) then
                    dt = 0.5_dp*dc+0.5_dp*D_coef(i,j+n); ut = u(i,j+n)
                else
                    dt = dc; ut = 0.0_dp
                end if
                if (kz > 1) then
                    db = 0.5_dp*dc+0.5_dp*D_coef(i,j-n); ub = u(i,j-n)
                else
                    db = dc; ub = 0.0_dp
                end if
                Lu(i,j) = (de*(ue-uc)-dw*(uc-uw))/dx**2 &
                         +(dn*(un-uc)-ds*(uc-us))/dx**2 &
                         +(dt*(ut-uc)-db*(uc-ub))/dx**2
            end do
        end do
    end subroutine grid3d_apply_diffusion

    ! tau_L in 3D (cluster_3d_v3): running error bound, rho >= |fl(L u) - L u| at every point, for
    ! grid3d_apply_diffusion, mirrored operation by operation as frac_pde_2d's diffusion_divergence_running_bound
    ! mirrors the 2D operator (campaign/rank3_tauL/TAU_L.md 3: x op y = fl(x op y)(1+d), |d| <= u). The face
    ! coefficients fl(0.5 D_i + 0.5 D_j) (D at the boundary) and fl(dx**2) are the exact operator's data. The value
    ! is lv = (x + y) + z, so the z term's bound ez and the rounding u|x + y| of the first sum join the 2D form.
    ! Gradual underflow: 64 * 2^-1074 times the row's coefficient sum per point.
    subroutine grid3d_diffusion_running_bound(dx, D_coef, u, rho, Lu)
        real(dp), intent(in) :: dx
        real(dp), intent(in) :: D_coef(:,:), u(:,:)
        real(dp), intent(out) :: rho(:,:)
        ! Optional: the computed L u itself, the same value as grid3d_apply_diffusion gives.
        real(dp), intent(out), optional :: Lu(:,:)
        real(dp) :: de, dw, dn, ds, dt, db, ue, uw, un, us, ut, ub, uc, dc, dx2, ur, uf
        real(dp) :: t1, t2, t3, t4, t5, t6, s1, s2, s3, s4, s5, s6, q1, q2, q3, q4, q5, q6, ex, ey, ez, xy, lv
        integer :: n, i, j, jy, kz

        n = grid3d_n
        if (.not. grid3d_active .or. size(u,1) /= n .or. size(u,2) /= n*n) &
            error stop 'grid3d_diffusion_running_bound: array is not the active flattened cube'
        ur = 0.5_dp*epsilon(1.0_dp)
        uf = 64.0_dp*tiny(1.0_dp)*epsilon(1.0_dp)
        dx2 = dx**2
        do j = 1, n*n
            jy = mod(j-1, n) + 1
            kz = (j-1)/n + 1
            do i = 1, n
                uc = u(i,j); dc = D_coef(i,j)
                if (i < n) then
                    de = 0.5_dp*dc+0.5_dp*D_coef(i+1,j); ue = u(i+1,j)
                else
                    de = dc; ue = 0.0_dp
                end if
                if (i > 1) then
                    dw = 0.5_dp*dc+0.5_dp*D_coef(i-1,j); uw = u(i-1,j)
                else
                    dw = dc; uw = 0.0_dp
                end if
                if (jy < n) then
                    dn = 0.5_dp*dc+0.5_dp*D_coef(i,j+1); un = u(i,j+1)
                else
                    dn = dc; un = 0.0_dp
                end if
                if (jy > 1) then
                    ds = 0.5_dp*dc+0.5_dp*D_coef(i,j-1); us = u(i,j-1)
                else
                    ds = dc; us = 0.0_dp
                end if
                if (kz < n) then
                    dt = 0.5_dp*dc+0.5_dp*D_coef(i,j+n); ut = u(i,j+n)
                else
                    dt = dc; ut = 0.0_dp
                end if
                if (kz > 1) then
                    db = 0.5_dp*dc+0.5_dp*D_coef(i,j-n); ub = u(i,j-n)
                else
                    db = dc; ub = 0.0_dp
                end if
                ! Lu = (de*(ue-uc)-dw*(uc-uw))/dx2 + (dn*(un-uc)-ds*(uc-us))/dx2 + (dt*(ut-uc)-db*(uc-ub))/dx2,
                ! as grid3d_apply_diffusion.
                t1 = ue-uc; t2 = de*t1; t3 = uc-uw; t4 = dw*t3; t5 = t2-t4; t6 = t5/dx2
                ex = (abs(de)*ur*abs(t1)+ur*abs(t2)+abs(dw)*ur*abs(t3)+ur*abs(t4)+ur*abs(t5))/dx2+ur*abs(t6)
                s1 = un-uc; s2 = dn*s1; s3 = uc-us; s4 = ds*s3; s5 = s2-s4; s6 = s5/dx2
                ey = (abs(dn)*ur*abs(s1)+ur*abs(s2)+abs(ds)*ur*abs(s3)+ur*abs(s4)+ur*abs(s5))/dx2+ur*abs(s6)
                q1 = ut-uc; q2 = dt*q1; q3 = uc-ub; q4 = db*q3; q5 = q2-q4; q6 = q5/dx2
                ez = (abs(dt)*ur*abs(q1)+ur*abs(q2)+abs(db)*ur*abs(q3)+ur*abs(q4)+ur*abs(q5))/dx2+ur*abs(q6)
                xy = t6+s6
                lv = xy+q6
                rho(i,j) = ex+ey+ur*abs(xy)+ez+ur*abs(lv)+uf*(1.0_dp+2.0_dp*(abs(de)+abs(dw))/dx2+ &
                    2.0_dp*(abs(dn)+abs(ds))/dx2+2.0_dp*(abs(dt)+abs(db))/dx2)
                if (present(Lu)) Lu(i,j) = lv
            end do
        end do
    end subroutine grid3d_diffusion_running_bound

    ! tau_L in 3D: out = |L| w for w >= 0, grid3d_apply_diffusion's operator with absolute leaf contributions.
    subroutine grid3d_diffusion_abs_apply(dx, D_coef, w, out)
        real(dp), intent(in) :: dx
        real(dp), intent(in) :: D_coef(:,:), w(:,:)
        real(dp), intent(out) :: out(:,:)
        real(dp) :: de, dw, dn, ds, dt, db, we, ww, wn, ws, wt, wb, c, dc, dx2
        integer :: n, i, j, jy, kz

        n = grid3d_n
        if (.not. grid3d_active .or. size(w,1) /= n .or. size(w,2) /= n*n) &
            error stop 'grid3d_diffusion_abs_apply: array is not the active flattened cube'
        dx2 = dx**2
        do j = 1, n*n
            jy = mod(j-1, n) + 1
            kz = (j-1)/n + 1
            do i = 1, n
                c = w(i,j); dc = D_coef(i,j)
                if (i < n) then
                    de = 0.5_dp*dc+0.5_dp*D_coef(i+1,j); we = w(i+1,j)
                else
                    de = dc; we = 0.0_dp
                end if
                if (i > 1) then
                    dw = 0.5_dp*dc+0.5_dp*D_coef(i-1,j); ww = w(i-1,j)
                else
                    dw = dc; ww = 0.0_dp
                end if
                if (jy < n) then
                    dn = 0.5_dp*dc+0.5_dp*D_coef(i,j+1); wn = w(i,j+1)
                else
                    dn = dc; wn = 0.0_dp
                end if
                if (jy > 1) then
                    ds = 0.5_dp*dc+0.5_dp*D_coef(i,j-1); ws = w(i,j-1)
                else
                    ds = dc; ws = 0.0_dp
                end if
                if (kz < n) then
                    dt = 0.5_dp*dc+0.5_dp*D_coef(i,j+n); wt = w(i,j+n)
                else
                    dt = dc; wt = 0.0_dp
                end if
                if (kz > 1) then
                    db = 0.5_dp*dc+0.5_dp*D_coef(i,j-n); wb = w(i,j-n)
                else
                    db = dc; wb = 0.0_dp
                end if
                out(i,j) = (abs(de)*(we+c)+abs(dw)*(c+ww))/dx2+(abs(dn)*(wn+c)+abs(ds)*(c+ws))/dx2+ &
                    (abs(dt)*(wt+c)+abs(db)*(c+wb))/dx2
            end do
        end do
    end subroutine grid3d_diffusion_abs_apply

    ! tau_L in 3D, screen: lam >= ||abs(L)||_1 and ||abs(L)||_inf (hence ||abs(L)||_2) for grid3d_diffusion_abs_apply's
    ! matrix. The largest 2(|de|+|dw|+|dn|+|ds|+|dt|+|db|)/dx2 bounds every row sum and every column sum (a face
    ! coefficient enters its two rows alike). lam + 1 also bounds the underflow row sum.
    subroutine grid3d_diffusion_abs_norm(dx, D_coef, lam)
        real(dp), intent(in) :: dx
        real(dp), intent(in) :: D_coef(:,:)
        real(dp), intent(out) :: lam
        real(dp) :: de, dw, dn, ds, dt, db, dc, dx2
        integer :: n, i, j, jy, kz

        n = grid3d_n
        if (.not. grid3d_active .or. size(D_coef,1) /= n .or. size(D_coef,2) /= n*n) &
            error stop 'grid3d_diffusion_abs_norm: array is not the active flattened cube'
        dx2 = dx**2
        lam = 0.0_dp
        do j = 1, n*n
            jy = mod(j-1, n) + 1
            kz = (j-1)/n + 1
            do i = 1, n
                dc = D_coef(i,j)
                de = dc; dw = dc; dn = dc; ds = dc; dt = dc; db = dc
                if (i < n) de = 0.5_dp*dc+0.5_dp*D_coef(i+1,j)
                if (i > 1) dw = 0.5_dp*dc+0.5_dp*D_coef(i-1,j)
                if (jy < n) dn = 0.5_dp*dc+0.5_dp*D_coef(i,j+1)
                if (jy > 1) ds = 0.5_dp*dc+0.5_dp*D_coef(i,j-1)
                if (kz < n) dt = 0.5_dp*dc+0.5_dp*D_coef(i,j+n)
                if (kz > 1) db = 0.5_dp*dc+0.5_dp*D_coef(i,j-n)
                lam = max(lam, 2.0_dp*(abs(de)+abs(dw))/dx2+2.0_dp*(abs(dn)+abs(ds))/dx2+2.0_dp*(abs(dt)+abs(db))/dx2)
            end do
        end do
    end subroutine grid3d_diffusion_abs_norm

end module grid3d_backend
