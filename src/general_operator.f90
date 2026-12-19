!======================================================================
! General Elliptic Operator Module
!
! Handles operators of the form:
!   L u = a(x,y) u_xx + 2b(x,y) u_xy + c(x,y) u_yy
!       + d(x,y) u_x  + e(x,y) u_y  + g(x,y) u
!
! Decomposes L = L_x + L_y + eps*C where:
!   L_x: x-direction terms (tridiagonal per row)
!   L_y: y-direction terms (tridiagonal per column)
!   C:   cross-derivative and mixed-variation coupling
!
! The ADI preconditioner P = (I - chat*L_x)(I - chat*L_y) is used
! with iterative solvers (Richardson and BiCGStab) for the full
! system (I - chat*L) u = b.
!======================================================================
module general_operator
    use precision_mod
    use tridiag_solver
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    integer, parameter, public :: GEN_SUCCESS = 0
    integer, parameter, public :: GEN_MAX_ITER = 1
    integer, parameter, public :: GEN_BREAKDOWN = 2
    integer, parameter, public :: GEN_PRECONDITIONER_FAILURE = 3
    integer, parameter, public :: GEN_BAD_INPUT = 4
    integer, parameter, public :: GEN_NONFINITE = 5

    public :: GeneralOperator2D
    public :: gen_op_init, gen_op_finalize
    public :: gen_op_apply, gen_op_apply_separable
    public :: gen_op_apply_ordered, gen_op_running_bound, gen_op_abs_apply, gen_op_abs_norm   ! tau_L prototype
    public :: gen_op_adi_precond_apply
    public :: gen_op_solve_richardson, gen_op_solve_bicgstab
    public :: gen_op_relative_residual

    type :: GeneralOperator2D
        integer :: Nx = 0, Ny = 0
        real(dp) :: dx = 0.0_dp, dy = 0.0_dp

        ! Coefficient fields (Nx x Ny each)
        real(dp), allocatable :: a_coef(:,:)   ! u_xx coefficient
        real(dp), allocatable :: b_coef(:,:)   ! u_xy coefficient (half of 2b)
        real(dp), allocatable :: c_coef(:,:)   ! u_yy coefficient
        real(dp), allocatable :: d_coef(:,:)   ! u_x  coefficient (advection)
        real(dp), allocatable :: e_coef(:,:)   ! u_y  coefficient (advection)
        real(dp), allocatable :: g_coef(:,:)   ! u    coefficient (reaction)

        ! Reference values for ADI preconditioner
        real(dp) :: a_ref = 0.0_dp, c_ref = 0.0_dp ! Mean diffusion coefficients

        ! Pre-allocated work arrays
        real(dp), allocatable :: w1(:,:), w2(:,:), w3(:,:)

        ! Cached diagnostics from GEN_OP_INIT.  Operator application derives
        ! its action from the live coefficient arrays and does not trust these
        ! fields after a caller mutates coefficients.
        logical :: has_cross_deriv = .false.    ! b /= 0 anywhere
        logical :: has_advection = .false.      ! d or e /= 0
        logical :: has_reaction = .false.       ! g /= 0
        logical :: is_symmetric = .false.       ! No advection, symmetric cross-deriv
    end type GeneralOperator2D

contains

    !==================================================================
    ! Range-safe Euclidean norm.  This is the scaled sum-of-squares
    ! recurrence used by BLAS xNRM2 and avoids avoidable overflow and
    ! underflow in sqrt(sum(x*x)).
    !==================================================================
    pure function safe_norm2_2d(x) result(xnorm)
        real(dp), intent(in) :: x(:,:)
        real(dp) :: xnorm
        real(dp) :: scale

        scale = maxval(abs(x))
        if (scale > 0.0_dp) then
            xnorm = scale * sqrt(sum((x/scale)**2))
        else
            xnorm = 0.0_dp
        end if
    end function safe_norm2_2d

    pure function relative_norm2_2d(r, b) result(value)
        real(dp), intent(in) :: r(:,:), b(:,:)
        real(dp) :: value
        real(dp) :: common_scale, rn, bn, bmax

        bmax = maxval(abs(b))
        common_scale = max(maxval(abs(r)), bmax)
        if (common_scale <= 0.0_dp) then
            value = 0.0_dp
        else if (bmax <= 0.0_dp) then
            value = huge(1.0_dp)
        else
            rn = sqrt(sum((r/common_scale)**2))
            bn = sqrt(sum((b/common_scale)**2))
            value = rn/bn
            if (.not. ieee_is_finite(value)) value = huge(1.0_dp)
        end if
    end function relative_norm2_2d

    !==================================================================
    ! Recompute the residual of the original shifted system.  Returning
    ! a large value on non-finite arithmetic prevents accidental success.
    !==================================================================
    function gen_op_relative_residual(op, chat, b, u) result(relres)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: chat
        real(dp), intent(in) :: b(op%Nx, op%Ny), u(op%Nx, op%Ny)
        real(dp) :: relres
        real(dp), allocatable :: Lu(:,:), r(:,:)

        allocate(Lu(op%Nx, op%Ny), r(op%Nx, op%Ny))
        call gen_op_apply(op, u, Lu)
        r = b - u + chat * Lu
        if (.not. all(ieee_is_finite(r)) .or. .not. all(ieee_is_finite(b))) then
            relres = huge(1.0_dp)
        else
            relres = relative_norm2_2d(r, b)
        end if
        deallocate(Lu, r)
    end function gen_op_relative_residual

    !==================================================================
    ! Initialise the general operator
    !==================================================================
    subroutine gen_op_init(op, Nx, Ny, dx, dy, a, b, c, d, e, g)
        type(GeneralOperator2D), intent(out) :: op
        integer, intent(in) :: Nx, Ny
        real(dp), intent(in) :: dx, dy
        real(dp), intent(in) :: a(Nx, Ny)  ! u_xx
        real(dp), intent(in), optional :: b(Nx, Ny)  ! u_xy
        real(dp), intent(in), optional :: c(Nx, Ny)  ! u_yy
        real(dp), intent(in), optional :: d(Nx, Ny)  ! u_x
        real(dp), intent(in), optional :: e(Nx, Ny)  ! u_y
        real(dp), intent(in), optional :: g(Nx, Ny)  ! u

        op%Nx = Nx
        op%Ny = Ny
        op%dx = dx
        op%dy = dy

        allocate(op%a_coef(Nx, Ny), op%b_coef(Nx, Ny), op%c_coef(Nx, Ny))
        allocate(op%d_coef(Nx, Ny), op%e_coef(Nx, Ny), op%g_coef(Nx, Ny))
        allocate(op%w1(Nx, Ny), op%w2(Nx, Ny), op%w3(Nx, Ny))

        op%a_coef = a
        if (present(c)) then; op%c_coef = c; else; op%c_coef = a; end if
        if (present(b)) then; op%b_coef = b; else; op%b_coef = 0.0d0; end if
        if (present(d)) then; op%d_coef = d; else; op%d_coef = 0.0d0; end if
        if (present(e)) then; op%e_coef = e; else; op%e_coef = 0.0d0; end if
        if (present(g)) then; op%g_coef = g; else; op%g_coef = 0.0d0; end if

        ! Compute reference values (spatial means for ADI preconditioner)
        op%a_ref = sum(op%a_coef) / dble(Nx * Ny)
        op%c_ref = sum(op%c_coef) / dble(Nx * Ny)

        ! Set flags
        op%has_cross_deriv = (maxval(abs(op%b_coef)) > 1.0d-15)
        op%has_advection   = (maxval(abs(op%d_coef)) > 1.0d-15) .or. &
                             (maxval(abs(op%e_coef)) > 1.0d-15)
        op%has_reaction    = (maxval(abs(op%g_coef)) > 1.0d-15)
        op%is_symmetric    = (.not. op%has_advection) .and. (.not. op%has_cross_deriv)

    end subroutine gen_op_init

    !==================================================================
    ! Apply the full operator: w = L u
    ! Uses centred differences for diffusion, upwind for advection
    ! Homogeneous Dirichlet BCs (u = 0 on boundary)
    !==================================================================
    subroutine gen_op_apply(op, u, Lu)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in)  :: u(op%Nx, op%Ny)
        real(dp), intent(out) :: Lu(op%Nx, op%Ny)

        integer :: i, j, Nx, Ny, stride
        logical :: plain
        real(dp) :: dx, dy, dx2, dy2, dxdy
        real(dp) :: uxx, uyy, uxy, ux, uy
        real(dp) :: uim, uip, ujm, ujp  ! Neighbours (with BC)

        Nx = op%Nx; Ny = op%Ny
        dx = op%dx; dy = op%dy
        dx2 = dx * dx; dy2 = dy * dy; dxdy = 4.0d0 * dx * dy

        ! Read the live coefficients, even when the cached diagnostic flag is stale.
        plain = Nx > 2 .and. Ny > 2 .and. all(op%b_coef == 0.0_dp)
        !$omp parallel do private(i,j,stride,uim,uip,ujm,ujp,uxx,uyy,uxy,ux,uy)
        do j = 1, Ny
            stride = 1
            if (plain .and. j > 1 .and. j < Ny) then
                ! Vectorizable interior for a five-point stencil. Select the
                ! upwind neighbours before subtracting and dividing. A zero
                ! drift gives a zero difference, including at a signed zero.
                stride = Nx-1
                do i = 2, Nx-1
                    uxx = (u(i+1,j) - 2.0_dp*u(i,j) + u(i-1,j)) / dx2
                    uyy = (u(i,j+1) - 2.0_dp*u(i,j) + u(i,j-1)) / dy2
                    ux = (merge(u(i+1,j),u(i,j),op%d_coef(i,j)>0.0_dp) &
                         -merge(u(i-1,j),u(i,j),op%d_coef(i,j)<0.0_dp)) / dx
                    uy = (merge(u(i,j+1),u(i,j),op%e_coef(i,j)>0.0_dp) &
                         -merge(u(i,j-1),u(i,j),op%e_coef(i,j)<0.0_dp)) / dy
                    Lu(i,j) = op%a_coef(i,j) * uxx &
                             + 2.0_dp * op%b_coef(i,j) * 0.0_dp &
                             + op%c_coef(i,j) * uyy &
                             + op%d_coef(i,j) * ux &
                             + op%e_coef(i,j) * uy &
                             + op%g_coef(i,j) * u(i,j)
                end do
            end if
            ! All rows with a cross derivative, otherwise just the boundary.
            do i = 1, Nx, stride
                ! Neighbours with Dirichlet BC (u=0 at boundaries)
                uim = u(max(1, i-1), j); if (i == 1) uim = 0.0d0
                uip = u(min(Nx, i+1), j); if (i == Nx) uip = 0.0d0
                ujm = u(i, max(1, j-1)); if (j == 1) ujm = 0.0d0
                ujp = u(i, min(Ny, j+1)); if (j == Ny) ujp = 0.0d0

                ! Second derivatives (centred)
                uxx = (uip - 2.0d0*u(i,j) + uim) / dx2
                uyy = (ujp - 2.0d0*u(i,j) + ujm) / dy2

                ! Always derive the action from the coefficient arrays.  The
                ! public HAS_* fields are cached diagnostics and may be stale
                ! if a caller intentionally updates a time-independent field.
                if (abs(op%b_coef(i,j)) > 0.0_dp) then
                    call cross_deriv_stencil(u, i, j, Nx, Ny, dxdy, uxy)
                else
                    uxy = 0.0_dp
                end if

                ! First derivatives (upwind for advection stability).
                if (op%d_coef(i,j) > 0.0d0) then
                    ! For u_t = ... + d*u_x, the transport velocity is
                    ! -d, hence generator-stable upwinding is forward.
                    ux = (uip - u(i,j)) / dx
                else if (op%d_coef(i,j) < 0.0d0) then
                    ux = (u(i,j) - uim) / dx
                else
                    ux = 0.0_dp
                end if
                if (op%e_coef(i,j) > 0.0d0) then
                    uy = (ujp - u(i,j)) / dy
                else if (op%e_coef(i,j) < 0.0d0) then
                    uy = (u(i,j) - ujm) / dy
                else
                    uy = 0.0_dp
                end if

                ! Assemble
                Lu(i,j) = op%a_coef(i,j) * uxx &
                         + 2.0d0 * op%b_coef(i,j) * uxy &
                         + op%c_coef(i,j) * uyy &
                         + op%d_coef(i,j) * ux &
                         + op%e_coef(i,j) * uy &
                         + op%g_coef(i,j) * u(i,j)
            end do
        end do
        !$omp end parallel do

    end subroutine gen_op_apply

    ! tau_L prototype (campaign/rank3_tauL): the four corners of the cross stencil, as cross_deriv_stencil reads them.
    pure subroutine gen_corners(u, i, j, Nx, Ny, upp, upm, ump, umm)
        integer, intent(in) :: i, j, Nx, Ny
        real(dp), intent(in) :: u(Nx, Ny)
        real(dp), intent(out) :: upp, upm, ump, umm
        if (i < Nx .and. j < Ny) then; upp = u(i+1,j+1); else; upp = 0.0d0; end if
        if (i < Nx .and. j > 1)  then; upm = u(i+1,j-1); else; upm = 0.0d0; end if
        if (i > 1  .and. j < Ny) then; ump = u(i-1,j+1); else; ump = 0.0d0; end if
        if (i > 1  .and. j > 1)  then; umm = u(i-1,j-1); else; umm = 0.0d0; end if
    end subroutine gen_corners

    ! tau_L prototype. ORDER 0: gen_op_apply. ORDER 1: the same exact operator, with the second differences formed
    ! from neighbour differences, ((u_{i+1}-u_i)-(u_i-u_{i-1}))/dx2 and ((u_pp-u_pm)-(u_mp-u_mm))/dxdy4.
    subroutine gen_op_apply_ordered(op, u, Lu, order)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in)  :: u(op%Nx, op%Ny)
        real(dp), intent(out) :: Lu(op%Nx, op%Ny)
        integer, intent(in) :: order
        integer :: i, j, Nx, Ny
        real(dp) :: dx, dy, dx2, dy2, dxdy
        real(dp) :: uxx, uyy, uxy, ux, uy, uim, uip, ujm, ujp, upp, upm, ump, umm

        if (order == 0) then
            call gen_op_apply(op, u, Lu)
            return
        end if
        Nx = op%Nx; Ny = op%Ny
        dx = op%dx; dy = op%dy
        dx2 = dx * dx; dy2 = dy * dy; dxdy = 4.0d0 * dx * dy
        do j = 1, Ny
            do i = 1, Nx
                uim = u(max(1, i-1), j); if (i == 1) uim = 0.0d0
                uip = u(min(Nx, i+1), j); if (i == Nx) uip = 0.0d0
                ujm = u(i, max(1, j-1)); if (j == 1) ujm = 0.0d0
                ujp = u(i, min(Ny, j+1)); if (j == Ny) ujp = 0.0d0
                uxx = ((uip - u(i,j)) - (u(i,j) - uim)) / dx2
                uyy = ((ujp - u(i,j)) - (u(i,j) - ujm)) / dy2
                if (abs(op%b_coef(i,j)) > 0.0_dp) then
                    call gen_corners(u, i, j, Nx, Ny, upp, upm, ump, umm)
                    uxy = ((upp - upm) - (ump - umm)) / dxdy
                else
                    uxy = 0.0_dp
                end if
                if (op%d_coef(i,j) > 0.0d0) then
                    ux = (uip - u(i,j)) / dx
                else if (op%d_coef(i,j) < 0.0d0) then
                    ux = (u(i,j) - uim) / dx
                else
                    ux = 0.0_dp
                end if
                if (op%e_coef(i,j) > 0.0d0) then
                    uy = (ujp - u(i,j)) / dy
                else if (op%e_coef(i,j) < 0.0d0) then
                    uy = (u(i,j) - ujm) / dy
                else
                    uy = 0.0_dp
                end if
                Lu(i,j) = op%a_coef(i,j) * uxx &
                         + 2.0d0 * op%b_coef(i,j) * uxy &
                         + op%c_coef(i,j) * uyy &
                         + op%d_coef(i,j) * ux &
                         + op%e_coef(i,j) * uy &
                         + op%g_coef(i,j) * u(i,j)
            end do
        end do
    end subroutine gen_op_apply_ordered

    ! tau_L prototype: running error bound, rho >= |fl(L u) - L u| at every point, for gen_op_apply_ordered(.,ORDER)
    ! (ORDER 0 is gen_op_apply). Every operation is mirrored in the same order, so the intermediate values are the
    ! code's; with x op y = fl(x op y)(1+d), |d| <= u, an operation adds u |its result| and passes on its inputs'
    ! errors linearly (scaled by the exact data it multiplies or divides by). The stored coefficients and dx2, dy2,
    ! dxdy are the exact operator's data. Gradual underflow: at most 2^-1075 per product or quotient, propagated at most
    ! by the row's coefficient sum; 64 such terms are added per point.
    subroutine gen_op_running_bound(op, u, order, rho, Lu)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in)  :: u(op%Nx, op%Ny)
        integer, intent(in) :: order
        real(dp), intent(out) :: rho(op%Nx, op%Ny)
        ! Optional: the computed L u itself, the same value as gen_op_apply_ordered(.,ORDER) gives (same operations).
        real(dp), intent(out), optional :: Lu(op%Nx, op%Ny)
        integer :: i, j, Nx, Ny
        real(dp) :: dx, dy, dx2, dy2, dxdy, ur, uf, c
        real(dp) :: uim, uip, ujm, ujp, upp, upm, ump, umm
        real(dp) :: t1, t2, t3, uxx, uyy, uxy, ux, uy, exx, eyy, exy, ex, ey
        real(dp) :: p, s, e, rowsum

        Nx = op%Nx; Ny = op%Ny
        dx = op%dx; dy = op%dy
        dx2 = dx * dx; dy2 = dy * dy; dxdy = 4.0d0 * dx * dy
        ur = 0.5_dp*epsilon(1.0_dp)
        uf = 64.0_dp*tiny(1.0_dp)*epsilon(1.0_dp)
        do j = 1, Ny
            do i = 1, Nx
                c = u(i,j)
                uim = u(max(1, i-1), j); if (i == 1) uim = 0.0d0
                uip = u(min(Nx, i+1), j); if (i == Nx) uip = 0.0d0
                ujm = u(i, max(1, j-1)); if (j == 1) ujm = 0.0d0
                ujp = u(i, min(Ny, j+1)); if (j == Ny) ujp = 0.0d0
                if (order == 0) then
                    t1 = uip - 2.0d0*c; t2 = t1 + uim; uxx = t2 / dx2
                    exx = (ur*abs(t1) + ur*abs(t2)) / dx2 + ur*abs(uxx)
                    t1 = ujp - 2.0d0*c; t2 = t1 + ujm; uyy = t2 / dy2
                    eyy = (ur*abs(t1) + ur*abs(t2)) / dy2 + ur*abs(uyy)
                else
                    t1 = uip - c; t2 = c - uim; t3 = t1 - t2; uxx = t3 / dx2
                    exx = ur*(abs(t1) + abs(t2) + abs(t3)) / dx2 + ur*abs(uxx)
                    t1 = ujp - c; t2 = c - ujm; t3 = t1 - t2; uyy = t3 / dy2
                    eyy = ur*(abs(t1) + abs(t2) + abs(t3)) / dy2 + ur*abs(uyy)
                end if
                if (abs(op%b_coef(i,j)) > 0.0_dp) then
                    call gen_corners(u, i, j, Nx, Ny, upp, upm, ump, umm)
                    if (order == 0) then
                        t1 = upp - upm; t2 = t1 - ump; t3 = t2 + umm
                    else
                        t1 = upp - upm; t2 = ump - umm; t3 = t1 - t2
                    end if
                    uxy = t3 / dxdy
                    exy = ur*(abs(t1) + abs(t2) + abs(t3)) / dxdy + ur*abs(uxy)
                else
                    uxy = 0.0_dp; exy = 0.0_dp
                end if
                if (op%d_coef(i,j) > 0.0d0) then
                    t1 = uip - c; ux = t1 / dx; ex = ur*abs(t1) / dx + ur*abs(ux)
                else if (op%d_coef(i,j) < 0.0d0) then
                    t1 = c - uim; ux = t1 / dx; ex = ur*abs(t1) / dx + ur*abs(ux)
                else
                    ux = 0.0_dp; ex = 0.0_dp
                end if
                if (op%e_coef(i,j) > 0.0d0) then
                    t1 = ujp - c; uy = t1 / dy; ey = ur*abs(t1) / dy + ur*abs(uy)
                else if (op%e_coef(i,j) < 0.0d0) then
                    t1 = c - ujm; uy = t1 / dy; ey = ur*abs(t1) / dy + ur*abs(uy)
                else
                    uy = 0.0_dp; ey = 0.0_dp
                end if
                ! Assembly, left to right as gen_op_apply: ((((a uxx + (2b) uxy) + c uyy) + d ux) + e uy) + g u.
                p = op%a_coef(i,j) * uxx
                e = abs(op%a_coef(i,j))*exx + ur*abs(p)
                s = p
                p = 2.0d0 * op%b_coef(i,j) * uxy
                e = e + abs(2.0d0*op%b_coef(i,j))*exy + ur*abs(p)
                s = s + p; e = e + ur*abs(s)
                p = op%c_coef(i,j) * uyy
                e = e + abs(op%c_coef(i,j))*eyy + ur*abs(p)
                s = s + p; e = e + ur*abs(s)
                p = op%d_coef(i,j) * ux
                e = e + abs(op%d_coef(i,j))*ex + ur*abs(p)
                s = s + p; e = e + ur*abs(s)
                p = op%e_coef(i,j) * uy
                e = e + abs(op%e_coef(i,j))*ey + ur*abs(p)
                s = s + p; e = e + ur*abs(s)
                p = op%g_coef(i,j) * c
                e = e + ur*abs(p)
                s = s + p; e = e + ur*abs(s)
                rowsum = 1.0_dp + 4.0_dp*abs(op%a_coef(i,j))/dx2 + 4.0_dp*abs(op%c_coef(i,j))/dy2 + &
                    8.0_dp*abs(op%b_coef(i,j))/dxdy + 2.0_dp*abs(op%d_coef(i,j))/dx + &
                    2.0_dp*abs(op%e_coef(i,j))/dy + abs(op%g_coef(i,j))
                rho(i,j) = e + uf*rowsum
                if (present(Lu)) Lu(i,j) = s
            end do
        end do
    end subroutine gen_op_running_bound

    ! tau_L prototype: out = |L| w for w >= 0, with |L| the absolute values of the exact operator's matrix entries
    ! (the sum of the absolute contributions to each entry, an upper bound of its absolute value).
    subroutine gen_op_abs_apply(op, w, out)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in)  :: w(op%Nx, op%Ny)
        real(dp), intent(out) :: out(op%Nx, op%Ny)
        integer :: i, j, Nx, Ny
        real(dp) :: dx, dy, dx2, dy2, dxdy, c, wim, wip, wjm, wjp, wpp, wpm, wmp, wmm, s

        Nx = op%Nx; Ny = op%Ny
        dx = op%dx; dy = op%dy
        dx2 = dx * dx; dy2 = dy * dy; dxdy = 4.0d0 * dx * dy
        do j = 1, Ny
            do i = 1, Nx
                c = w(i,j)
                wim = w(max(1, i-1), j); if (i == 1) wim = 0.0d0
                wip = w(min(Nx, i+1), j); if (i == Nx) wip = 0.0d0
                wjm = w(i, max(1, j-1)); if (j == 1) wjm = 0.0d0
                wjp = w(i, min(Ny, j+1)); if (j == Ny) wjp = 0.0d0
                s = abs(op%a_coef(i,j))*((wip + 2.0d0*c) + wim)/dx2 + abs(op%c_coef(i,j))*((wjp + 2.0d0*c) + wjm)/dy2
                if (abs(op%b_coef(i,j)) > 0.0_dp) then
                    call gen_corners(w, i, j, Nx, Ny, wpp, wpm, wmp, wmm)
                    s = s + abs(2.0d0*op%b_coef(i,j))*(((wpp + wpm) + wmp) + wmm)/dxdy
                end if
                if (op%d_coef(i,j) > 0.0d0) then
                    s = s + abs(op%d_coef(i,j))*(wip + c)/dx
                else if (op%d_coef(i,j) < 0.0d0) then
                    s = s + abs(op%d_coef(i,j))*(c + wim)/dx
                end if
                if (op%e_coef(i,j) > 0.0d0) then
                    s = s + abs(op%e_coef(i,j))*(wjp + c)/dy
                else if (op%e_coef(i,j) < 0.0d0) then
                    s = s + abs(op%e_coef(i,j))*(c + wjm)/dy
                end if
                out(i,j) = s + abs(op%g_coef(i,j))*c
            end do
        end do
    end subroutine gen_op_abs_apply

    ! tau_L prototype, screen: lam >= ||abs(L)||_1 and ||abs(L)||_inf, hence >= ||abs(L)||_2, for gen_op_abs_apply's
    ! matrix (the absolute contributions of every leaf of gen_op_apply_ordered's evaluation, either order). Each row
    ! has one entry per stencil offset and each column receives at most one per offset, so the sum over the offsets
    ! of the largest entry bounds both. lam + 1 also bounds gen_op_running_bound's underflow row sum.
    subroutine gen_op_abs_norm(op, lam)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(out) :: lam
        integer :: i, j
        real(dp) :: dx2, dy2, dxdy, ad, ae, wc, wxp, wxm, wyp, wym, wd

        dx2 = op%dx * op%dx; dy2 = op%dy * op%dy; dxdy = 4.0d0 * op%dx * op%dy
        wc = 0.0_dp; wxp = 0.0_dp; wxm = 0.0_dp; wyp = 0.0_dp; wym = 0.0_dp; wd = 0.0_dp
        do j = 1, op%Ny
            do i = 1, op%Nx
                ad = abs(op%d_coef(i,j))/op%dx
                ae = abs(op%e_coef(i,j))/op%dy
                wc = max(wc, 2.0_dp*abs(op%a_coef(i,j))/dx2 + 2.0_dp*abs(op%c_coef(i,j))/dy2 + ad + ae + &
                    abs(op%g_coef(i,j)))
                wxp = max(wxp, abs(op%a_coef(i,j))/dx2 + merge(ad, 0.0_dp, op%d_coef(i,j) > 0.0d0))
                wxm = max(wxm, abs(op%a_coef(i,j))/dx2 + merge(ad, 0.0_dp, op%d_coef(i,j) < 0.0d0))
                wyp = max(wyp, abs(op%c_coef(i,j))/dy2 + merge(ae, 0.0_dp, op%e_coef(i,j) > 0.0d0))
                wym = max(wym, abs(op%c_coef(i,j))/dy2 + merge(ae, 0.0_dp, op%e_coef(i,j) < 0.0d0))
                wd = max(wd, abs(2.0d0*op%b_coef(i,j))/dxdy)
            end do
        end do
        lam = wc + wxp + wxm + wyp + wym + 4.0_dp*wd
    end subroutine gen_op_abs_norm

    !==================================================================
    ! Cross-derivative stencil helper
    !==================================================================
    subroutine cross_deriv_stencil(u, i, j, Nx, Ny, dxdy4, uxy)
        integer, intent(in) :: i, j, Nx, Ny
        real(dp), intent(in) :: u(Nx, Ny)
        real(dp), intent(in) :: dxdy4
        real(dp), intent(out) :: uxy

        real(dp) :: upp, upm, ump, umm

        ! u(i+1,j+1)
        if (i < Nx .and. j < Ny) then; upp = u(i+1,j+1); else; upp = 0.0d0; end if
        ! u(i+1,j-1)
        if (i < Nx .and. j > 1)  then; upm = u(i+1,j-1); else; upm = 0.0d0; end if
        ! u(i-1,j+1)
        if (i > 1  .and. j < Ny) then; ump = u(i-1,j+1); else; ump = 0.0d0; end if
        ! u(i-1,j-1)
        if (i > 1  .and. j > 1)  then; umm = u(i-1,j-1); else; umm = 0.0d0; end if

        uxy = (upp - upm - ump + umm) / dxdy4

    end subroutine cross_deriv_stencil

    !==================================================================
    ! Apply the separable part only: w = (L_x + L_y) u
    ! L_x includes: a(x,y) u_xx + d(x,y) u_x + g(x,y)/2 u
    ! L_y includes: c(x,y) u_yy + e(x,y) u_y + g(x,y)/2 u
    !==================================================================
    subroutine gen_op_apply_separable(op, u, Lu)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in)  :: u(op%Nx, op%Ny)
        real(dp), intent(out) :: Lu(op%Nx, op%Ny)

        integer :: i, j, Nx, Ny
        real(dp) :: dx, dy, dx2, dy2
        real(dp) :: uxx, uyy, ux, uy, uim, uip, ujm, ujp

        Nx = op%Nx; Ny = op%Ny
        dx = op%dx; dy = op%dy
        dx2 = dx*dx; dy2 = dy*dy

        do j = 1, Ny
            do i = 1, Nx
                uim = u(max(1, i-1), j); if (i == 1) uim = 0.0d0
                uip = u(min(Nx, i+1), j); if (i == Nx) uip = 0.0d0
                ujm = u(i, max(1, j-1)); if (j == 1) ujm = 0.0d0
                ujp = u(i, min(Ny, j+1)); if (j == Ny) ujp = 0.0d0

                uxx = (uip - 2.0d0*u(i,j) + uim) / dx2
                uyy = (ujp - 2.0d0*u(i,j) + ujm) / dy2

                if (op%d_coef(i,j) >= 0.0d0) then
                    ux = (uip - u(i,j)) / dx
                else
                    ux = (u(i,j) - uim) / dx
                end if
                if (op%e_coef(i,j) >= 0.0d0) then
                    uy = (ujp - u(i,j)) / dy
                else
                    uy = (u(i,j) - ujm) / dy
                end if

                Lu(i,j) = op%a_coef(i,j)*uxx + op%d_coef(i,j)*ux + 0.5d0*op%g_coef(i,j)*u(i,j) &
                         + op%c_coef(i,j)*uyy + op%e_coef(i,j)*uy + 0.5d0*op%g_coef(i,j)*u(i,j)
            end do
        end do

    end subroutine gen_op_apply_separable

    !==================================================================
    ! Apply ADI preconditioner: solve P z = r
    ! where P = (I - chat*L_x)(I - chat*L_y)
    !
    ! L_x uses per-row variable coefficients (tridiagonal per row)
    ! L_y uses per-column variable coefficients (tridiagonal per col)
    !==================================================================
    subroutine gen_op_adi_precond_apply(op, chat, rhs, z, info)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in)  :: chat
        real(dp), intent(in)  :: rhs(op%Nx, op%Ny)
        real(dp), intent(out) :: z(op%Nx, op%Ny)
        integer, intent(out), optional :: info

        integer :: i, j, Nx, Ny, line_info
        real(dp) :: dx, dy, dx2, dy2
        real(dp) :: a_loc, d_loc, g_half, c_loc, e_loc
        real(dp), allocatable :: al(:), bl(:), cl(:), dl(:), xl(:), work(:,:)

        Nx = op%Nx; Ny = op%Ny
        dx = op%dx; dy = op%dy
        dx2 = dx*dx; dy2 = dy*dy
        z = 0.0_dp
        if (present(info)) info = GEN_SUCCESS
        if (.not. ieee_is_finite(chat) .or. chat < 0.0_dp .or. &
            .not. all(ieee_is_finite(rhs))) then
            if (present(info)) info = GEN_BAD_INPUT
            return
        end if
        allocate(work(Nx, Ny))

        ! Step 1: X-sweep — solve (I - chat*L_x) w1 = rhs, one row at a time
        allocate(al(Nx), bl(Nx), cl(Nx), dl(Nx), xl(Nx))
        do j = 1, Ny
            do i = 1, Nx
                a_loc = op%a_coef(i,j)
                d_loc = op%d_coef(i,j)
                g_half = 0.5d0 * op%g_coef(i,j)

                ! Diagonal: 1 + chat*(2a/dx^2 - g/2) + upwind contribution
                bl(i) = 1.0d0 + chat * (2.0d0*a_loc/dx2 - g_half)

                ! Off-diagonals include the first-order upwind term chat*d/dx.
                if (d_loc >= 0.0d0) then
                    ! Forward difference: d*(u_{i+1} - u_i)/dx
                    bl(i) = bl(i) + chat * d_loc / dx
                    al(i) = -chat * a_loc/dx2
                    cl(i) = -chat * (a_loc/dx2 + d_loc/dx)
                else
                    ! Backward difference: d*(u_i - u_{i-1})/dx
                    bl(i) = bl(i) - chat * d_loc / dx
                    al(i) = -chat * (a_loc/dx2 - d_loc/dx)
                    cl(i) = -chat * a_loc/dx2
                end if

                dl(i) = rhs(i, j)
            end do
            call solve_tridiag(Nx, al, bl, cl, dl, xl, line_info)
            if (line_info /= 0) then
                if (present(info)) then
                    if (line_info < 0) then
                        info = GEN_NONFINITE
                    else
                        info = GEN_PRECONDITIONER_FAILURE
                    end if
                end if
                deallocate(al, bl, cl, dl, xl, work)
                return
            end if
            work(:, j) = xl
        end do
        deallocate(al, bl, cl, dl, xl)

        ! Step 2: Y-sweep — solve (I - chat*L_y) z = w1, one column at a time
        allocate(al(Ny), bl(Ny), cl(Ny), dl(Ny), xl(Ny))
        do i = 1, Nx
            do j = 1, Ny
                c_loc = op%c_coef(i,j)
                e_loc = op%e_coef(i,j)
                g_half = 0.5d0 * op%g_coef(i,j)

                bl(j) = 1.0d0 + chat * (2.0d0*c_loc/dy2 - g_half)

                if (e_loc >= 0.0d0) then
                    bl(j) = bl(j) + chat * e_loc / dy
                    al(j) = -chat * c_loc/dy2
                    cl(j) = -chat * (c_loc/dy2 + e_loc/dy)
                else
                    bl(j) = bl(j) - chat * e_loc / dy
                    al(j) = -chat * (c_loc/dy2 - e_loc/dy)
                    cl(j) = -chat * c_loc/dy2
                end if

                dl(j) = work(i, j)
            end do
            call solve_tridiag(Ny, al, bl, cl, dl, xl, line_info)
            if (line_info /= 0) then
                z = 0.0_dp
                if (present(info)) then
                    if (line_info < 0) then
                        info = GEN_NONFINITE
                    else
                        info = GEN_PRECONDITIONER_FAILURE
                    end if
                end if
                deallocate(al, bl, cl, dl, xl, work)
                return
            end if
            z(i, :) = xl
        end do
        deallocate(al, bl, cl, dl, xl)
        deallocate(work)

        if (.not. all(ieee_is_finite(z))) then
            z = 0.0_dp
            if (present(info)) info = GEN_NONFINITE
        end if

    end subroutine gen_op_adi_precond_apply

    !==================================================================
    ! Richardson iteration: solve (I - chat*L) u = b
    ! using ADI preconditioner P = (I - chat*L_x)(I - chat*L_y)
    !==================================================================
    subroutine gen_op_solve_richardson(op, chat, b, u, tol, max_iter, n_iter, info, residual)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: chat, tol
        real(dp), intent(in) :: b(op%Nx, op%Ny)
        real(dp), intent(inout) :: u(op%Nx, op%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: residual

        real(dp), allocatable :: z(:,:), Lu(:,:), r(:,:)
        real(dp) :: relres
        integer :: k, precond_info

        n_iter = 0
        if (present(info)) info = GEN_SUCCESS
        if (present(residual)) residual = huge(1.0_dp)
        if (.not. ieee_is_finite(chat) .or. chat < 0.0_dp .or. &
            .not. ieee_is_finite(tol) .or. tol <= 0.0_dp .or. max_iter < 0 .or. &
            .not. all(ieee_is_finite(b)) .or. .not. all(ieee_is_finite(u))) then
            if (present(info)) info = GEN_BAD_INPUT
            return
        end if

        allocate(z(op%Nx, op%Ny), Lu(op%Nx, op%Ny), r(op%Nx, op%Ny))
        call gen_op_apply(op, u, Lu)
        r = b - u + chat * Lu
        if (.not. all(ieee_is_finite(r))) then
            if (present(info)) info = GEN_NONFINITE
            deallocate(z, Lu, r)
            return
        end if
        relres = relative_norm2_2d(r, b)
        if (present(residual)) residual = relres
        if (relres <= tol) then
            deallocate(z, Lu, r)
            return
        end if

        do k = 1, max_iter
            ! Apply preconditioner: z = P^{-1} r
            call gen_op_adi_precond_apply(op, chat, r, z, precond_info)
            if (precond_info /= GEN_SUCCESS) then
                if (present(info)) info = precond_info
                deallocate(z, Lu, r)
                return
            end if

            ! Update: u = u + z
            u = u + z
            n_iter = k
            if (.not. all(ieee_is_finite(u))) then
                if (present(info)) info = GEN_NONFINITE
                deallocate(z, Lu, r)
                return
            end if

            ! Recompute the residual of the original shifted system.
            call gen_op_apply(op, u, Lu)
            r = b - u + chat * Lu
            if (.not. all(ieee_is_finite(r))) then
                if (present(info)) info = GEN_NONFINITE
                deallocate(z, Lu, r)
                return
            end if
            relres = relative_norm2_2d(r, b)
            if (present(residual)) residual = relres
            if (relres <= tol) then
                deallocate(z, Lu, r)
                return
            end if
        end do
        if (present(info)) info = GEN_MAX_ITER
        deallocate(z, Lu, r)

    end subroutine gen_op_solve_richardson

    !==================================================================
    ! BiCGStab: solve (I - chat*L) u = b
    ! using ADI preconditioner (for non-symmetric operators)
    !==================================================================
    subroutine gen_op_solve_bicgstab(op, chat, b, u, tol, max_iter, n_iter, info, residual)
        type(GeneralOperator2D), intent(in) :: op
        real(dp), intent(in) :: chat, tol
        real(dp), intent(in) :: b(op%Nx, op%Ny)
        real(dp), intent(inout) :: u(op%Nx, op%Ny)
        integer, intent(in) :: max_iter
        integer, intent(out) :: n_iter
        integer, intent(out), optional :: info
        real(dp), intent(out), optional :: residual

        real(dp), allocatable :: r(:,:), r0(:,:), p(:,:), v(:,:), s(:,:), t_arr(:,:)
        real(dp), allocatable :: p_hat(:,:), s_hat(:,:), Au(:,:)
        real(dp) :: rho, rho_old, alpha, omega, beta, rnorm, r0norm
        real(dp) :: vnorm, snorm, tnorm, denom, omega_num, breakdown, relres
        integer :: Nx, Ny, k, status, precond_info

        Nx = op%Nx; Ny = op%Ny
        n_iter = 0
        status = GEN_SUCCESS
        relres = huge(1.0_dp)
        if (present(info)) info = status
        if (present(residual)) residual = relres
        if (.not. ieee_is_finite(chat) .or. chat < 0.0_dp .or. &
            .not. ieee_is_finite(tol) .or. tol <= 0.0_dp .or. max_iter < 0 .or. &
            .not. all(ieee_is_finite(b)) .or. .not. all(ieee_is_finite(u))) then
            if (present(info)) info = GEN_BAD_INPUT
            return
        end if

        allocate(r(Nx,Ny), r0(Nx,Ny), p(Nx,Ny), v(Nx,Ny))
        allocate(s(Nx,Ny), t_arr(Nx,Ny), p_hat(Nx,Ny), s_hat(Nx,Ny), Au(Nx,Ny))

        breakdown = 64.0_dp * epsilon(1.0_dp)

        ! Initial residual: r = b - (I - chat*L) u
        call gen_op_apply(op, u, Au)
        r = b - u + chat * Au
        if (.not. all(ieee_is_finite(r))) then
            status = GEN_NONFINITE
            goto 900
        end if
        relres = relative_norm2_2d(r, b)
        if (relres <= tol) goto 900

        r0 = r  ! Shadow residual
        p = 0.0d0; v = 0.0d0
        rho = 1.0d0; alpha = 1.0d0; omega = 1.0d0

        do k = 1, max_iter
            rho_old = rho
            rho = sum(r0 * r)
            r0norm = safe_norm2_2d(r0)
            rnorm = safe_norm2_2d(r)
            if (.not. ieee_is_finite(rho) .or. .not. ieee_is_finite(r0norm) .or. &
                .not. ieee_is_finite(rnorm)) then
                status = GEN_NONFINITE
                goto 900
            end if
            if (r0norm <= 0.0_dp .or. rnorm <= 0.0_dp .or. &
                abs(rho)/r0norm <= breakdown*rnorm) then
                status = GEN_BREAKDOWN
                goto 900
            end if

            beta = (rho / rho_old) * (alpha / omega)
            if (.not. ieee_is_finite(beta)) then
                status = GEN_NONFINITE
                goto 900
            end if
            p = r + beta * (p - omega * v)

            ! Preconditioned direction: p_hat = P^{-1} p
            call gen_op_adi_precond_apply(op, chat, p, p_hat, precond_info)
            if (precond_info /= GEN_SUCCESS) then
                status = precond_info
                goto 900
            end if

            ! v = (I - chat*L) p_hat = p_hat - chat*L*p_hat
            call gen_op_apply(op, p_hat, Au)
            v = p_hat - chat * Au
            if (.not. all(ieee_is_finite(v))) then
                status = GEN_NONFINITE
                goto 900
            end if

            denom = sum(r0 * v)
            vnorm = safe_norm2_2d(v)
            if (.not. ieee_is_finite(denom) .or. .not. ieee_is_finite(vnorm)) then
                status = GEN_NONFINITE
                goto 900
            end if
            if (vnorm <= 0.0_dp .or. abs(denom)/r0norm <= breakdown*vnorm) then
                status = GEN_BREAKDOWN
                goto 900
            end if
            alpha = rho / denom
            s = r - alpha * v

            snorm = safe_norm2_2d(s)
            if (.not. ieee_is_finite(snorm)) then
                status = GEN_NONFINITE
                goto 900
            end if
            if (relative_norm2_2d(s, b) <= tol) then
                u = u + alpha * p_hat
                n_iter = k
                call gen_op_apply(op, u, Au)
                r = b - u + chat * Au
                if (.not. all(ieee_is_finite(r))) then
                    status = GEN_NONFINITE
                    goto 900
                end if
                relres = relative_norm2_2d(r, b)
                if (relres <= tol) goto 900

                ! A recursive residual declared convergence but the true
                ! residual did not.  Restart safely from the current iterate.
                r0 = r
                p = 0.0_dp; v = 0.0_dp
                rho = 1.0_dp; alpha = 1.0_dp; omega = 1.0_dp
                cycle
            end if

            ! Preconditioned: s_hat = P^{-1} s
            call gen_op_adi_precond_apply(op, chat, s, s_hat, precond_info)
            if (precond_info /= GEN_SUCCESS) then
                status = precond_info
                goto 900
            end if

            ! t = (I - chat*L) s_hat
            call gen_op_apply(op, s_hat, Au)
            t_arr = s_hat - chat * Au
            if (.not. all(ieee_is_finite(t_arr))) then
                status = GEN_NONFINITE
                goto 900
            end if

            tnorm = safe_norm2_2d(t_arr)
            if (.not. ieee_is_finite(tnorm)) then
                status = GEN_NONFINITE
                goto 900
            end if
            if (tnorm <= 0.0_dp) then
                status = GEN_BREAKDOWN
                goto 900
            end if
            denom = sum(t_arr * t_arr)
            omega_num = sum(t_arr * s)
            if (.not. ieee_is_finite(denom) .or. .not. ieee_is_finite(omega_num)) then
                status = GEN_NONFINITE
                goto 900
            end if
            if (snorm <= 0.0_dp .or. abs(omega_num)/tnorm <= breakdown*snorm) then
                status = GEN_BREAKDOWN
                goto 900
            end if
            omega = omega_num / denom

            u = u + alpha * p_hat + omega * s_hat
            r = s - omega * t_arr
            n_iter = k
            if (.not. all(ieee_is_finite(u)) .or. .not. all(ieee_is_finite(r))) then
                status = GEN_NONFINITE
                goto 900
            end if

            rnorm = safe_norm2_2d(r)
            if (relative_norm2_2d(r, b) <= tol) then
                call gen_op_apply(op, u, Au)
                r = b - u + chat * Au
                if (.not. all(ieee_is_finite(r))) then
                    status = GEN_NONFINITE
                    goto 900
                end if
                relres = relative_norm2_2d(r, b)
                if (relres <= tol) goto 900

                r0 = r
                p = 0.0_dp; v = 0.0_dp
                rho = 1.0_dp; alpha = 1.0_dp; omega = 1.0_dp
            end if
        end do

        status = GEN_MAX_ITER
        call gen_op_apply(op, u, Au)
        r = b - u + chat * Au
        if (.not. all(ieee_is_finite(r))) then
            status = GEN_NONFINITE
            relres = huge(1.0_dp)
        else
            relres = relative_norm2_2d(r, b)
            if (relres <= tol) status = GEN_SUCCESS
        end if

900     continue
        ! Every finite exit reports a freshly recomputed residual of the
        ! original shifted system, including breakdown and exhaustion.
        if (all(ieee_is_finite(u)) .and. all(ieee_is_finite(b))) then
            call gen_op_apply(op, u, Au)
            r = b - u + chat * Au
            if (.not. all(ieee_is_finite(r))) then
                status = GEN_NONFINITE
                relres = huge(1.0_dp)
            else
                relres = relative_norm2_2d(r, b)
                if (status == GEN_SUCCESS .and. relres > tol) status = GEN_MAX_ITER
            end if
        else
            status = GEN_NONFINITE
            relres = huge(1.0_dp)
        end if
        if (present(info)) info = status
        if (present(residual)) residual = relres
        deallocate(r, r0, p, v, s, t_arr, p_hat, s_hat, Au)

    end subroutine gen_op_solve_bicgstab

    !==================================================================
    ! Deallocate
    !==================================================================
    subroutine gen_op_finalize(op)
        type(GeneralOperator2D), intent(inout) :: op
        if (allocated(op%a_coef)) deallocate(op%a_coef)
        if (allocated(op%b_coef)) deallocate(op%b_coef)
        if (allocated(op%c_coef)) deallocate(op%c_coef)
        if (allocated(op%d_coef)) deallocate(op%d_coef)
        if (allocated(op%e_coef)) deallocate(op%e_coef)
        if (allocated(op%g_coef)) deallocate(op%g_coef)
        if (allocated(op%w1)) deallocate(op%w1)
        if (allocated(op%w2)) deallocate(op%w2)
        if (allocated(op%w3)) deallocate(op%w3)
        op%Nx = 0
        op%Ny = 0
        op%dx = 0.0_dp
        op%dy = 0.0_dp
        op%a_ref = 0.0_dp
        op%c_ref = 0.0_dp
        op%has_cross_deriv = .false.
        op%has_advection = .false.
        op%has_reaction = .false.
        op%is_symmetric = .false.
    end subroutine gen_op_finalize

end module general_operator
