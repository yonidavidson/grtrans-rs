module krylov_problem
  implicit none
  integer::dir
contains
  subroutine rhs(n,t,y,f)
    integer::n,i
    real(8)::t,y(n),f(n)
    do i=1,n
      f(i)=-dble(2*i+1)*y(i)
      if(i>1)f(i)=f(i)+0.375d0*y(i-1)
      if(i<n)f(i)=f(i)+0.375d0*y(i+1)
      f(i)=f(i)*dir
    enddo
  end subroutine
  subroutine setup(f,n,t,y,ysv,w,fy,ft,hl,wp,iwp,ier)
    external f
    integer::n,iwp(*),ier
    real(8)::t,y(n),ysv(n),w(n),fy(n),ft(n),hl,wp(*)
    ier=0
  end subroutine
  subroutine pre(n,t,y,fy,wk,hl,wp,iwp,b,lr,ier)
    integer::n,iwp(*),lr,ier,i
    real(8)::t,y(n),fy(n),wk(n),hl,wp(*),b(n)
    do i=1,n
      b(i)=b(i)/(1d0+hl*dir*(2*i+1))
    enddo
    ier=0
  end subroutine
end module
