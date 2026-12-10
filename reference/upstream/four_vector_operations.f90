program four_vector_operations
  use class_four_vector
  use iso_fortran_env, only: output_unit
  implicit none
  type(four_vector) :: x(4), y(4), v, a(4), empty(0)
  real(8) :: xd(4,4), yd(4,4), xm(10,4), ym(10,4), offset
  integer :: i, u
  open(newunit=u,file='four_vector_operations.txt',status='replace')
  offset=0.31415926535897d0
  do i=1,4
     xd(:,i)=dble(i)*[.1234567891d0,-.24d0,1.345678901d0,.456d0]
     yd(:,i)=dble(5-i)*[-.57d0,.68d0,-.76d0,1.0123456789d0]
     xm(:,i)=[-1d0,.02d0,0d0,0d0,1.1d0,.04d0,0d0,1.2d0,.03d0,1.3d0]*i
     ym(:,i)=[-1d0,0d0,.04d0,0d0,1d0,.02d0,0d0,1.5d0,.01d0,1.1d0]*i
  enddo
  ! Exercise the double- and single-precision normalization cutoffs.
  xd(:,3)=xd(:,3)*1d-9
  xd(:,4)=0d0
  call row('xd',reshape(xd,[16])); call row('yd',reshape(yd,[16]))
  call row('xm',reshape(xm,[40])); call row('ym',reshape(ym,[40]))
  x=make_four_vector_arr(xd,xm); y=make_four_vector_arr(yd,ym)
  v=add_four_vector(x(1),y(1)); call row('add_four_vector',v%data)
  v=subtract_four_vector(x(1),y(1)); call row('subtract_four_vector',v%data)
  v=copy_four_vector(x(1)); call row('copy_four_vector',v%data)
  v=lower(x(1)); call row('lower',v%data)
  v=normalize_four_vector(x(1)); call row('normalize_four_vector',v%data)
  v=normalize_four_vector_real(x(1)); call row('normalize_four_vector_real',v%data)
  a=add_four_vector_arr(x,y); call row('add_four_vector_arr',reshape(values_arr(a),[16]))
  a=subtract_four_vector_arr(x,y); call row('subtract_four_vector_arr',reshape(values_arr(a),[16]))
  a=subtract_four_vector_single_arr(x(1),y); call row('subtract_four_vector_single_arr',reshape(values_arr(a),[16]))
  a=subtract_four_vector_arr_single(x,y(1)); call row('subtract_four_vector_arr_single',reshape(values_arr(a),[16]))
  a=copy_four_vector_arr(x); call row('copy_four_vector_arr',reshape(values_arr(a),[16]))
  a=lower_arr(x); call row('lower_arr',reshape(values_arr(a),[16]))
  a=normalize_four_vector_arr(x); call row('normalize_four_vector_arr',reshape(values_arr(a),[16]))
  a=normalize_four_vector_arr_real(x); call row('normalize_four_vector_arr_real',reshape(values_arr(a),[16]))
  v=add_double_to_four_vector(x(1),offset); call row('add_double_to_four_vector',v%data)
  a=add_double_to_four_vector_arr(x,offset); call row('add_double_to_four_vector_arr',reshape(values_arr(a),[16]))
  v=subtract_double(x(1),offset); call row('subtract_double',v%data)
  a=subtract_double_arr(x,offset); call row('subtract_double_arr',reshape(values_arr(a),[16]))
  v=double_mult_four_vector(offset,x(1)); call row('double_mult_four_vector',v%data)
  a=double_mult_four_vector_arr(offset,x); call row('double_mult_four_vector_arr',reshape(values_arr(a),[16]))
  v=four_vector_mult_double(x(1),offset); call row('four_vector_mult_double',v%data)
  a=four_vector_mult_double_arr(x,offset); call row('four_vector_mult_double_arr',reshape(values_arr(a),[16]))
  v=add_real_to_four_vector(x(1),real(offset)); call row('add_real_to_four_vector',v%data)
  a=add_real_to_four_vector_arr(x,real(offset)); call row('add_real_to_four_vector_arr',reshape(values_arr(a),[16]))
  v=subtract_real(x(1),real(offset)); call row('subtract_real',v%data)
  a=subtract_real_arr(x,real(offset)); call row('subtract_real_arr',reshape(values_arr(a),[16]))
  v=real_mult_four_vector(real(offset),x(1)); call row('real_mult_four_vector',v%data)
  a=real_mult_four_vector_arr(real(offset),x); call row('real_mult_four_vector_arr',reshape(values_arr(a),[16]))
  v=four_vector_mult_real(x(1),real(offset)); call row('four_vector_mult_real',v%data)
  a=four_vector_mult_real_arr(x,real(offset)); call row('four_vector_mult_real_arr',reshape(values_arr(a),[16]))
  call row('dot_four_vector',[dble(dot_four_vector(x(1),y(1)))])
  call row('dot_four_vector_real',[dble(dot_four_vector_real(x(1),y(1)))])
  call row('four_vector_size',[dble(four_vector_size(x))])
  call row('size_four_vector',[dble(size_four_vector(x))])
  call row('dot_four_vector_arr',dble(dot_four_vector_arr(x,y)))
  call row('dot_four_vector_arr_single',dble(dot_four_vector_arr_single(x,y(1))))
  call row('dot_four_vector_single_arr',dble(dot_four_vector_single_arr(x(1),y)))
  call row('dot_four_vector_arr_real',dble(dot_four_vector_arr_real(x,y)))
  call row('four_vector_min_value',[dble(four_vector_min_value(x(1)))])
  call row('four_vector_min_value_real',[dble(four_vector_min_value_real(x(1)))])
  call row('four_vector_max_value',[dble(four_vector_max_value(x(1)))])
  call row('four_vector_max_value_real',[dble(four_vector_max_value_real(x(1)))])
  call row('values',values(x(1)))
  call row('values_real',dble(values_real(x(1))))
  call row('values_arr',reshape(values_arr(x),[16]))
  call row('values_arr_real',dble(reshape(values_arr_real(x),[16])))
  v=make_four_vector(xd(:,1),xm(:,1)); call row('make_four_vector',[v%data,v%metric])
  v=four_vector_(xd(:,1),xm(:,1)); call row('four_vector_',[v%data,v%metric])
  a=make_four_vector_arr(xd,xm); call batch('make_four_vector_arr',a)
  v=make_four_vector_real(real(xd(:,1)),real(xm(:,1))); call row('make_four_vector_real',[v%data,v%metric])
  v=four_vector_real_(real(xd(:,1)),real(xm(:,1))); call row('four_vector_real_',[v%data,v%metric])
  a=make_four_vector_arr_real(real(xd),real(xm)); call batch('make_four_vector_arr_real',a)
  v=make_four_vector()
  call row('default',[v%data,v%metric])
  v=x(1); call assign(v,yd(:,1)); call row('assign',[v%data,v%metric])
  v=x(1); call assign_real(v,real(yd(:,1))); call row('assign_real',[v%data,v%metric])
  v=x(1); call equal_double(v,offset); call row('equal_double',[v%data,v%metric])
  v=x(1); call equal_real(v,real(offset)); call row('equal_real',[v%data,v%metric])
  v=x(1); call assign_metric(v,ym(:,1)); call row('assign_metric',[v%data,v%metric])
  v=x(1); call assign_metric_real(v,real(ym(:,1))); call row('assign_metric_real',[v%data,v%metric])
  v=x(1); call delete_four_vector(v); call row('delete_four_vector',[v%data,v%metric])
  a=x; call assign_arr(a,yd); call batch('assign_arr',a)
  a=x; call assign_arr_real(a,real(yd)); call batch('assign_arr_real',a)
  a=x; call equal_double_arr(a,offset); call batch('equal_double_arr',a)
  a=x; call equal_real_arr(a,real(offset)); call batch('equal_real_arr',a)
  a=x; call assign_metric_arr(a,ym); call batch('assign_metric_arr',a)
  a=x; call assign_metric_arr_same(a,ym(:,1)); call batch('assign_metric_arr_same',a)
  a=x; call assign_metric_arr_real(a,real(ym)); call batch('assign_metric_arr_real',a)
  a=x; call assign_metric_arr_real_same(a,real(ym(:,1))); call batch('assign_metric_arr_real_same',a)
  a=x; call delete_four_vector_arr(a); call batch('delete_four_vector_arr',a)
  v=x(1);v%metric=ym(:,1)
  call row('is_equal_to',[flag(is_equal_to(x(1),v)),flag(is_equal_to(x(1),y(1)))])
  a=x;a(1)%metric=ym(:,1)
  call row('is_equal_to_arr',[flag(is_equal_to_arr(x,a)),flag(is_equal_to_arr(x,y)),flag(is_equal_to_arr(empty,empty))])
  close(u)
  ! Both Fortran list entry points write a single vector to standard output.
  open(unit=output_unit,file='four_vector_operations.txt',position='append')
  call list(x(1))
  call list_arr(y(1))
contains
  real(8) function flag(b)
    logical, intent(in) :: b
    flag=merge(1d0,0d0,b)
  end function
  subroutine row(name, numbers)
    character(*), intent(in) :: name
    real(8), intent(in) :: numbers(:)
    write(u,'(a,*(1x,es26.17e3))') name,numbers
  end subroutine
  subroutine batch(name, vectors)
    character(*), intent(in) :: name
    type(four_vector), intent(in) :: vectors(:)
    integer :: j
    write(u,'(a,*(1x,es26.17e3))') name,(vectors(j)%data,vectors(j)%metric,j=1,size(vectors))
  end subroutine
end program
