program wrapper_lifecycle
  use odepack
  implicit none
  integer :: c, k, u, mode, method, opt, calls, jc, stats(4)
  integer, parameter :: methods(4)=[1,2,4,5]
  real(8) :: y(3), start, target, direction
  character(50) :: msg
  external rhs,jac
  real(8) :: rate
  common /counts/ calls,jc
  common /decay/ rate
  open(newunit=u,file='lsoda_wrapper.txt',status='replace')
  do c=0,11
    start=0d0
    y=[1.25d0,-.625d0,99d0]
    calls=0; jc=0
    mode=mod(max(c-1,0),5)+1
    method=1
    if(c>=6.and.c<=9)method=methods(c-5)
    rate=1.5d0
    if(c>=6.and.c<=10)mode=1
    if(c>=6.and.c<=9)rate=600d0
    opt=0
    if(c==10)opt=1
    if(c==0)then
      call lsoda_init(y,start,1d-8,1d-6)
    else
      call lsoda_init(y,start,1d-8,1d-6,opt,mode,method,2)
    endif
    write(u,'(10(i0,1x))')c,neq,itol,iopt,itask,jt,istate,lrw,liw,calls
    ! Initialize inputs that native lsoda_init allocates without assigning.
    iwork=0; rwork=0d0
    rwork(1)=1d0
    if(method>=4)iwork(1:2)=[0,1]
    if(c==10)iwork(6)=1
    direction=1d0
    if(c==11)direction=-1d0
    do k=0,4
      target=direction*k*.25d0
      call lsoda_wrapper(rhs,y,target,jac,msg)
      stats=0
      if(istate==2.or.istate==-1)stats=[iwork(12),iwork(13),iwork(19),iwork(11)]
      write(u,'(9(i0,1x),5(es25.17e3,1x),a)')c,k,istate,stats,calls,jc,target,tsave,y,trim(msg)
      if(istate<0)exit
    enddo
    call lsoda_destroy()
    if(allocated(rwork).or.allocated(iwork))error stop 'retained work arrays'
  enddo
  close(u)
end program
subroutine rhs(n,t,y,dy)
  implicit none
  integer :: n,calls,jc
  real(8) :: t,y(n),dy(n)
  real(8) :: rate
  common /counts/ calls,jc
  common /decay/ rate
  calls=calls+1
  dy(1)=-rate*y(1)+.25d0*y(2)
  dy(2)=-2d0*y(2)
end subroutine
subroutine jac(n,t,y,ml,mu,pd,nrow)
  use odepack, only: jt
  implicit none
  integer :: n,ml,mu,nrow,calls,jc
  real(8) :: t,y(n),pd(nrow,n)
  real(8) :: rate
  common /counts/ calls,jc
  common /decay/ rate
  jc=jc+1
  pd=0d0
  if(jt==4)then
    pd(mu+1,1)=-rate; pd(mu,2)=.25d0; pd(mu+1,2)=-2d0
  else
    pd(1,1)=-rate; pd(1,2)=.25d0; pd(2,2)=-2d0
  endif
end subroutine
