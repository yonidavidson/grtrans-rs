program math_operations
  use math, only: dot_product_arr, tsum, cum_sum, zbrent, zbrent_array
  implicit none
  integer :: u,i,j
  real(8) :: a(3,4),b(3,4),x(5),y(5),lo(5),hi(5),target(5),root,roots(5)
  open(newunit=u,file='math_operations.txt',status='replace')
  do j=1,4
    do i=1,3
      a(i,j)=(i+j*j)/13d0
      b(i,j)=(-1d0)**(i+j)*(i*2-j)/7d0
    enddo
  enddo
  call row('a',reshape(transpose(a),[12]))
  call row('b',reshape(transpose(b),[12]))
  call row('dot',dot_product_arr(a,b))
  x=[2.5d0,1d0,-1d0,-1d0,0d0]
  y=[.01d0,-2.5d0,1d0,.79d0,-.033d0]
  call row('x',x)
  call row('y',y)
  call row('integral',tsum(x,y))
  call row('cumulative',cum_sum(y,1))
  lo=[0d0,0d0,-3d0,1d0,2d0]
  hi=[2d0,12d0,4d0,7d0,-2d0]
  target=[1d0,32d0,0d0,343d0,-.125d0]
  call row('lo',lo)
  call row('hi',hi)
  call row('target',target)
  do i=1,5
    root=zbrent(scalar,lo(i),hi(i),[target(i)],1d-11)
    call row('root',[root])
  enddo
  roots=zbrent_array(batch,lo,hi,reshape(target,[1,5]),1d-11)
  call row('roots',roots)
  target(3)=5d0
  call row('target2',target)
  roots=zbrent_array(batch,lo,hi,reshape(target,[1,5]),1d-11)
  call row('roots',roots)
  close(u)
contains
  subroutine row(label,values)
    character(*),intent(in)::label
    real(8),intent(in)::values(:)
    write(u,'(a,*(1x,es25.16e3))') label,values
  end subroutine
  function scalar(v,args) result(f)
    real(8),intent(in)::v,args(:)
    real(8)::f
    call row('step',[v])
    f=v*v*v-args(1)
  end function
  function batch(v,args) result(f)
    real(8),intent(in)::v(:),args(:,:)
    real(8)::f(size(v))
    call row('batch',v)
    f=v*v*v-args(1,:)
  end function
end program
