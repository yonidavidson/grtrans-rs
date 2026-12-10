! Probe Adams-only workspace, interrupted BDF switches and ISTATE=3 recovery.
program lsoda_workspace
  implicit none
  integer, parameter :: n=8
  integer :: unit,driver,jt,route,phase,iw(60),state,lr,li,ng,flags(2)
  real(8) :: y(n),t,rw(300),target
  external rhs,jac,events
  call xsetf(0)
  open(newunit=unit,file='lsoda_workspace.txt',status='replace')
  do driver=1,2
    ng=2*(driver-1)
    do jt=2,5,3
      do route=1,6
        rw=0; iw=0; state=1; t=0; y=1
        rw(5)=1d-6; iw(8)=2; iw(6)=10000; iw(1:2)=1
        lr=300; li=60
        if(route==1) lr=67+3*ng
        if(route==2) li=19
        if(route==3.or.route==5) lr=68+3*ng
        if(route==4.or.route==5) li=20
        do phase=1,3
          if(phase==3.and.route==6) exit
          target=.35d0
          if(phase>1) then
            if(state==-3) exit
            if(state==-7) state=3
            target=.6d0
            if(phase==3.or.route==6) then
              lr=300; li=60
            endif
          endif
          if(driver==1) then
            call dlsoda(rhs,n,y,t,target,1,1d-6,1d-8,1,state,1,rw,lr,iw,li,jac,jt)
          else
            call dlsodar(rhs,n,y,t,target,1,1d-6,1d-8,1,state,1,rw,lr,iw,li,jac,jt,events,ng,flags)
          endif
          write(unit,'(8(i0,1x),10(es24.16e3,1x),9(i0,1x))') driver,jt,route,phase,lr,li,state,ng, &
            t,y,rw(13),iw(11:15),iw(17:20)
        enddo
      enddo
    enddo
  enddo
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n,i
  real(8) :: t,y(n),f(n)
  do i=1,n
    f(i)=-1000d0*y(i)
  enddo
end subroutine
subroutine jac
  stop 2
end subroutine
subroutine events(n,t,y,ng,g)
  implicit none
  integer :: n,ng
  real(8) :: t,y(n),g(ng)
  g=1
end subroutine
