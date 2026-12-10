module implicit_problem
  implicit none
  integer :: direction, algebraic, banded, method
contains
  subroutine residual(n,t,y,s,r,ires)
    integer :: n,ires,i
    real(8) :: t,y(n),s(n),r(n),z(n),k
    z=s+direction*y
    do i=1,n
      r(i)=-(1d0+y(i)/32d0)*z(i)
      if(i<n) r(i)=r(i)-0.125d0*z(i+1)
      if(i>1) then
        k=0.5d0*i
        r(i)=r(i)+0.0625d0*z(i-1)+k*(dble(i)/dble(i-1)*y(i-1)-y(i))
      endif
    enddo
    if(algebraic==1)r(n)=dble(n)/dble(n-1)*y(n-1)-y(n)
  end subroutine
  subroutine put(a,ld,row,col,mu,v)
    integer :: ld,row,col,mu,index
    real(8) :: a(ld,*),v
    index=row
    if(banded==1)index=mu+1+row-col
    a(index,col)=a(index,col)+v
  end subroutine
  subroutine mass(n,t,y,ml,mu,a,ld)
    integer :: n,ml,mu,ld,i
    real(8) :: t,y(n),a(ld,*)
    do i=1,n-algebraic
      call put(a,ld,i,i,mu,1d0+y(i)/32d0)
      if(i<n)call put(a,ld,i,i+1,mu,0.125d0)
      if(i>1)call put(a,ld,i,i-1,mu,-0.0625d0)
    enddo
  end subroutine
  subroutine jac(n,t,y,s,ml,mu,a,ld)
    integer :: n,ml,mu,ld,i
    real(8) :: t,y(n),s(n),a(ld,*),k,diag
    do i=1,n-algebraic
      diag=-direction*(1d0+y(i)/32d0)-(s(i)+direction*y(i))/32d0
      if(i<n)call put(a,ld,i,i+1,mu,-0.125d0*direction)
      if(i>1)then
        k=0.5d0*i
        call put(a,ld,i,i-1,mu,0.0625d0*direction+k*(dble(i)/dble(i-1)))
        diag=diag-k
      endif
      call put(a,ld,i,i,mu,diag)
    enddo
    if(algebraic==1)then
      call put(a,ld,n,n-1,mu,dble(n)/dble(n-1))
      call put(a,ld,n,n,mu,-1d0)
    endif
  end subroutine
end module
