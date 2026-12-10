program root_reference
  implicit none
  integer :: task,dir,k,state,jroot(5),iw(40),r,idx
  real(8) :: y(2),t,tout,rw(200),rt,at,rate,targets(4)
  common /problem/ rate
  external rhs,jac,g
  targets=[.35d0,.7d0,.9d0,1d0]; rt=1d-8; at=1d-10
  do dir=-1,1,2
    rate=dble(dir)
    do task=1,5
      y=[0d0,1d0];t=0; state=1; iw=0; rw=0; idx=1
      rw(1)=rate;rw(5)=rate*0.002d0;rw(6)=0.15d0
      do k=1,200
        tout=targets(idx)*rate
        call dlsodar(rhs,2,y,t,tout,1,rt,at,task,state,1,rw,200,iw,40,jac,2,g,5,jroot)
        if(state<0) stop 1
        write(*,'(5I4,3ES26.16E3,7I6)')dir,task,k,idx,state,t,y,jroot,iw(10),iw(11)
        if(state==2 .and. t*rate>=targets(idx)) idx=idx+1
        if(idx==5)exit
        state=2
      enddo
      if(idx/=5) stop 2
    enddo
  enddo
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n
  real(8) :: t,y(n),f(n),rate
  common /problem/ rate
  f(1)=rate*y(2);f(2)=-rate*y(1)
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,ml,mu,ld
  real(8) :: t,y(n),p(ld,n)
end subroutine
subroutine g(n,t,y,ng,out)
  implicit none
  integer :: n,ng
  real(8) :: t,y(n),out(ng),rate
  common /problem/ rate
  out=[y(1)-0.25d0,2d0*(y(1)-0.25d0),(rate*t-0.30d0)*(rate*t-0.675d0),rate*t-0.31d0,y(1)]
end subroutine
