! Change NG after a reported event, retaining the existing adaptive mesh and roots.
program reference
  implicit none
  integer :: driver,dir,route,phase,state,ng,task,lr,iw(50),flags(3),unit,mode
  real(8) :: target,t,y(1),rw(150),sign
  common /event_case/ sign,mode
  external rhs,jac,events
  call xsetf(0)
  do driver=1,2
    if(driver==1) then
      open(newunit=unit,file='lsodar_event_changes.txt',status='replace')
    else
      open(newunit=unit,file='lsodkr_event_changes.txt',status='replace')
    endif
    do dir=-1,1,2
      sign=dir
      do route=1,5
        if(driver==2.and.route==4) cycle
        t=0; y=1; state=1; ng=1; iw=0; rw=0; rw(5)=dir*.12d0; rw(6)=.12d0; lr=150
        do phase=1,4
          mode=phase; task=1; target=dir*.6d0
          flags=0
          if(phase==1.and.route==5) target=.02d0*dir
          if(phase==2) then
            state=3
            ng=3
            if(route==2.or.route==3) then
              ng=0; task=2
              if(route==3) then
                task=5; rw(1)=dir*.9d0
              endif
            endif
            if(route==4) lr=41
          endif
          if(phase==3) then
            if(route==4) then
              state=3; lr=150; ng=3; mode=2
            else if(route==1) then
              ng=1; state=3
            endif
          endif
          if(phase==4.and.route==4) then
            ng=1; state=3; mode=3
          endif
          if(driver==1) then
            call dlsodar(rhs,1,y,t,target,1,1d-7,1d-9,task,state,1,rw,lr,iw,50,jac,2,events,ng,flags)
          else
            call dlsodkr(rhs,1,y,t,target,1,1d-7,1d-9,task,state,1,rw,lr,iw,50,jac,jac,10,events,ng,flags)
          endif
          write(unit,'(7(i0,1x),3(es24.16e3,1x),13(i0,1x))') dir,route,phase,task,ng,lr,state,t,y,rw(13), &
            flags,iw(10:15),iw(17:20)
          if(state==-3) exit
          if(state==3) state=2
        enddo
      enddo
    enddo
    close(unit)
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
subroutine events(n,t,y,ng,g)
  implicit none
  integer :: n,ng,mode
  real(8) :: t,y(n),g(ng),sign
  common /event_case/ sign,mode
  if(ng==0) return
  if(mode==1) then
    g(1)=sign*t-.05d0
  else if(ng==3) then
    g=[sign*t-.08d0,sign*t-.08d0,sign*t-.22d0]
  else
    g=sign*t-.3d0
  endif
end subroutine
