! Compare the optimized interior and fallback stencil with a zero-padded
! reference. Dyadic inputs keep every operation in this test exact.
program test_stencil
    use precision_mod, only: dp
    use general_operator, only: GeneralOperator2D, gen_op_init, gen_op_apply, gen_op_finalize
    implicit none
    integer :: nx, ny
    do nx=1,9
        do ny=1,6
            call check_grid(nx,ny)
        end do
    end do
contains
    subroutine check_grid(m,n)
        integer, intent(in) :: m,n
        type(GeneralOperator2D) :: op
        real(dp), parameter :: dx=0.125_dp, dy=0.25_dp
        real(dp) :: u(0:m+1,0:n+1), a(m,n), field(m,n), result(m,n), ref(m,n)
        real(dp) :: ux, uy, uxx, uyy, uxy, d, e
        integer :: i,j,pass

        u = 0.0_dp
        do j=1,n
            do i=1,m
                u(i,j) = real(mod(17*i*j+3*i-7*j,31),dp)/8
            end do
        end do
        field = u(1:m,1:n)
        a = 1.0_dp + abs(field)/16
        call gen_op_init(op,m,n,dx,dy,a=a,c=2*a,g=-a)
        do j=1,n
            do i=1,m
                op%d_coef(i,j) = real(mod(i+j,3)-1,dp)
                op%e_coef(i,j) = real(mod(2*i+j,3)-1,dp)
            end do
        end do
        do pass=1,3
            ! The cached diagnostics intentionally disagree with live fields.
            op%has_cross_deriv = pass /= 2
            op%b_coef = 0.0_dp
            if (pass == 2) op%b_coef = a/16
            call gen_op_apply(op,field,result)
            do j=1,n
                do i=1,m
                    d=op%d_coef(i,j)
                    e=op%e_coef(i,j)
                    ux=(u(i+int(d),j)-u(i,j))*d/dx
                    uy=(u(i,j+int(e))-u(i,j))*e/dy
                    uxx=(u(i-1,j)+u(i+1,j)-2*u(i,j))/dx**2
                    uyy=(u(i,j-1)+u(i,j+1)-2*u(i,j))/dy**2
                    uxy=(u(i+1,j+1)+u(i-1,j-1)-u(i+1,j-1)-u(i-1,j+1))/(4*dx*dy)
                    ref(i,j)=a(i,j)*(uxx+2*uyy-u(i,j)) + 2*op%b_coef(i,j)*uxy + d*ux + e*uy
                end do
            end do
            if (any(result /= ref)) error stop 'stencil disagrees with zero-padded reference'
        end do
        call gen_op_finalize(op)
    end subroutine
end program test_stencil
