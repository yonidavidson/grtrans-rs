! Observe accepted tiny steps, work-limit returns, and the native NHNIL counter.
program ode_time_resolution
  implicit none
  integer :: driver,direction,limited,k,unit,iw(40),state,task,flags(1),isav(37)
  real(8) :: t,y(1),rw(160),target,rt,at,rsav(218)
  common /dls001/ rsav,isav
!$omp threadprivate(/dls001/)
  external rhs,jac,event
  open(newunit=unit,file='ode_time_resolution.txt',status='replace')
  call xsetf(0)
  do driver=1,4
    do direction=-1,1,2
      do limited=0,1
        t=2d0**50; target=t+16*direction; y=0; rw=0; iw=0
        state=1; rt=1d-7; at=1d-8
        rw(5)=direction*2d0**(-12); iw(6)=500
        if(limited==1) then
          rw(6)=abs(rw(5)); iw(6)=3
        endif
        do k=1,5
          task=2
          if(k>=4) task=1
          if(driver==1) then
            call dlsoda(rhs,1,y,t,target,1,rt,at,task,state,1,rw,160,iw,40,jac,2)
          else if(driver==2) then
            call dlsode(rhs,1,y,t,target,1,rt,at,task,state,1,rw,160,iw,40,jac,10)
          else if(driver==3) then
            call dlsodar(rhs,1,y,t,target,1,rt,at,task,state,1,rw,160,iw,40,jac,2,event,1,flags)
          else
            call dlsodpk(rhs,1,y,t,target,1,rt,at,task,state,1,rw,160,iw,40,jac,jac,10)
          endif
          if(state/=2.and.state/=-1) stop 1
          write(unit,'(6(i0,1x),5(es24.16e3,1x),6(i0,1x))') driver,direction,limited,k,task,state, &
            t,y(1),rw(11:13),iw(11:15),isav(4)
          state=2
        enddo
      enddo
    enddo
  enddo
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n
  real(8) :: t,y(n),f(n)
  f=1
end subroutine
subroutine jac
  stop 2
end subroutine
subroutine event(n,t,y,ng,g)
  implicit none
  integer :: n,ng
  real(8) :: t,y(n),g(ng)
  g=1
end subroutine
