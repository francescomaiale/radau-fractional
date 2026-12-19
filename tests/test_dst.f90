! Compare the internal valid-grid path with the public plan for rectangular shapes.
program test_dst
   use precision_mod
   use dst_backend
   use, intrinsic :: ieee_arithmetic
   implicit none
   type(DstPlan2D) :: p
   integer :: i,j,k,m,n,info
   real(dp), allocatable :: v(:,:), y(:,:), z(:,:), tmp(:,:)
   do k=1,5
      m=2*k+3
      n=7*k-1
      call dst_plan_init(p,m,n,1.0_dp/(m+1),1.0_dp/(n+1),info)
      if (info/=DST_SUCCESS .or. .not.p%valid()) error stop 'create'
      allocate(v(m,n),y(m,n),z(m,n),tmp(m,n))
      do j=1,n
         do i=1,m
            v(i,j)=cos(real(i+j*k,dp))*(i-2*j)
         end do
      end do
      tmp=0
      call dst2_real_grid(m,n,v,z,tmp,info)
      if (info/=DST_SUCCESS .or. all(z==0)) error stop 'shape'
      call dst2_real_out_of_place(p,v,y,tmp,info)
      if (info/=DST_SUCCESS .or. any(y/=z)) error stop 'mismatch'
      call dst2_real_grid(m,n-1,v,z,tmp,info)
      if (info/=DST_BAD_INPUT .or. any(z/=0)) error stop 'bad n'
      call dst2_real_grid(m,n,v,z,tmp(2:m,:),info)
      if (info/=DST_BAD_INPUT .or. any(z/=0)) error stop 'bad size'
      v(m,n)=ieee_value(0.0_dp,ieee_quiet_nan)
      call dst2_real_grid(m,n,v,y,tmp,info)
      if (info/=DST_NONFINITE .or. any(y/=0)) error stop 'nonfinite'
      v=huge(1.0_dp)
      call dst2_real_grid(m,n,v,y,tmp,info)
      if (info/=DST_NONFINITE .or. any(y/=0)) error stop 'overflow'
      v=1
      p%qx(1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
      call dst2_real_out_of_place(p,v,y,tmp,info)
      if (info/=DST_BAD_INPUT .or. any(y/=0)) error stop 'plan'
      call dst_plan_destroy(p)
      call dst2_real_out_of_place(p,v,y,tmp,info)
      if (info/=DST_BAD_INPUT .or. any(y/=0)) error stop 'destroyed'
      deallocate(v,y,z,tmp)
      print *,m,n,'passed'
   end do
end program test_dst
