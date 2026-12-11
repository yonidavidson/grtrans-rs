! Link the unmodified ODEPACK drivers with their DRCHEK reference redirected
! to record_check. The recorder calls the original DRCHEK with the same arguments.
module event_case
  implicit none
  integer :: mode,direction
end module
program event_checks
  use event_case
  implicit none
  integer :: task,iw(40),state,roots(3),step,idx
  real(8) :: rw(200),y(2),t,targets(2)
  external rhs,jac,events
  open(unit=81,file='ode_event_checks.txt',status='replace')
  do mode=0,4
    do direction=-1,1,2
      do task=1,5,2
        t=0d0
        y=[0d0,1d0]
        rw=0d0
        iw=0
        rw(1)=direction
        rw(5)=0.125d0*direction
        rw(6)=0.25d0
        targets=[0.4375d0,1d0]*direction
        state=1
        roots=0
        idx=1
        write(81,'(a,3(1x,i0))') 'case',mode,direction,task
        do step=1,50
          write(81,'(a,1x,es25.17e3)') 'target',targets(idx)
          call dlsodar(rhs,2,y,t,targets(idx),1,1d-8,1d-10,task,state,1,rw,200,iw,40,jac,2,events,3,roots)
          if(state<0)then
            write(81,'(a,1x,i0)') 'error',state
            if(mode/=1) error stop 'unexpected driver failure'
            exit
          endif
          write(81,'(a,3(1x,i0),3(1x,es25.17e3),3(1x,i0))') 'return',state,iw(10),iw(11),t,y,roots
          if(state==2.and.direction*t>=direction*targets(idx)) idx=idx+1
          if(idx>2)exit
          state=2
        enddo
        if(step>50) error stop 'unfinished event problem'
      enddo
    enddo
  enddo
end program
subroutine record_check(job,g,neq,y,yh,nyh,g0,g1,gx,jroot,irt)
  implicit none
  external g
  integer :: job,neq(*),nyh,jroot(*),irt
  real(8)::y(*),yh(nyh,*),g0(*),g1(*),gx(*)
  write(81,'(a,1x,i0)') 'job',job
  call drchek(job,g,neq,y,yh,nyh,g0,g1,gx,jroot,irt)
  write(81,'(a,4(1x,i0))') 'exit',irt,jroot(:3)
end subroutine
subroutine rhs(n,t,y,dy)
  implicit none
  integer :: n
  real(8)::t,y(n),dy(n)
  dy=[1d0,-0.5d0]
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer::n,ml,mu,ld
  real(8)::t,y(n),p(ld,n)
  p=0d0
end subroutine
subroutine events(n,t,y,ng,g)
  use event_case
  implicit none
  integer :: n,ng
  real(8)::t,y(n),g(ng),z
  z=t*direction
  select case(mode)
  case(0)
    g=[z-0.375d0,2d0*(z-0.375d0),y(2)-1d0]
  case(1)
    g=[z-0.375d0,0d0,y(2)-1d0]
  case(2)
    g=[z-0.4375d0,z-0.625d0,1d0]
  case(3)
    g=[z**2-0.25d0,z-0.25d0,z-0.875d0]
  case(4)
    g=[1d0,z+1d0,3d0]
  end select
  write(81,'(a,6(1x,es25.17e3))') 'event',t,y,g
end subroutine
