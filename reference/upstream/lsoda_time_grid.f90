program lsoda_time_grid
  use odepack
  implicit none
  integer,parameter:: nt=6
  real(8):: y(2),t(nt),samples(2,nt),rate
  integer:: u,c,s(4),i
  character(50):: message
  external rhs,jac
  common /test_rate/ rate
  open(newunit=u,file='lsoda_time_grid.txt',status='replace')
  do i=-7,2
    if(i==0)cycle
    istate=i
    call lsoda_err(message)
    write(u,'(i0,1x,a)')i,trim(message)
  enddo
  do c=1,16
    t=[0d0,.015625d0,.0625d0,.1875d0,.4375d0,1d0]
    y=[1.25d0,-.625d0]
    rate=1.5d0
    if(c==2.or.c==7)t=-t
    if(c==6)t(2)=t(1)
    if(c==8)t(4)=t(3)
    if(c==12)rate=600d0
    if(c==13)t(4)=-.5d0
    if(c==16)t=0d0
    select case(c)
    case(1,2,6,8,12,13)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,si=s)
    case(3)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mt=0,si=s)
    case(4)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mxs=0,si=s,hmax=.015625d0)
    case(5)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mt=-2,mxs=100,si=s,hmax=.03125d0,hmin=1d-8)
    case(7)
      ! Native ITASK=4 takes MAXVAL(t), even on a descending grid.
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mt=1)
    case(9)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mxs=1,si=s)
    case(10)
      ! With no MXSTEP argument, IOPT=0 ignores both optional step bounds.
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,si=s,hmax=1d-8,hmin=2d0)
    case(14)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mxs=30,hmax=-.5d0)
    case(15)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mxs=30,hmin=-.5d0)
    case(16)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples)
    case(11)
      call lsoda_basic(rhs,y,t,1d-8,1d-6,jac,samples,mxs=30,si=s,hmin=.25d0)
    end select
    if(allocated(rwork).or.allocated(iwork))error stop 'time-grid call retained work arrays'
    ! ODEPACK leaves optional work outputs undefined on illegal initial input.
    if(c==7.or.c>=14)s=0
    write(u,'(6(i0,1x))') c,istate,s
    write(u,'(*(es25.17e3,1x))') t,y,samples
  enddo
  close(u)
end program

subroutine rhs(neq,t,y,ydot)
  implicit none
  integer :: neq
  real(8):: t,y(neq),ydot(neq),rate
  common /test_rate/ rate
  ydot(1)=-rate*y(1)+.25d0*y(2)
  ydot(2)=-2d0*y(2)
end subroutine

subroutine jac(neq,t,y,ml,mu,pd,nrowpd)
  implicit none
  integer :: neq,ml,mu,nrowpd
  real(8):: t,y(neq),pd(nrowpd,neq),rate
  common /test_rate/ rate
  pd=0d0
  pd(1,1)=-rate;pd(1,2)=.25d0;pd(2,2)=-2d0
end subroutine
