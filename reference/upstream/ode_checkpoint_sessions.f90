module sessions
  implicit none
  type :: trajectory
    real(8) :: t=0d0,y(2),rw(600)=0d0,rsav(245)=0d0
    integer :: iw(150)=0,isav(71)=0,state=1,dir=1
  end type
  integer :: active_dir
contains
  subroutine checkpoint(kind,s,job)
    integer :: kind,job
    type(trajectory)::s
    select case(kind)
    case(1)
      call dsrcom(s%rsav,s%isav,job)
    case(2)
      call dsrcms(s%rsav,s%isav,job)
    case(3)
      call dsrcma(s%rsav,s%isav,job)
    case(4)
      call dsrcar(s%rsav,s%isav,job)
    case(5)
      call dsrcpk(s%rsav,s%isav,job)
    case(6)
      call dsrckr(s%rsav,s%isav,job)
    end select
  end subroutine
  subroutine rhs(n,t,y,dy)
    integer :: n
    real(8)::t,y(n),dy(n)
    dy(1)=active_dir*(-2d0*y(1)+0.25d0*y(2))
    dy(2)=-active_dir*47d0*y(2)
  end subroutine
  subroutine events(n,t,y,ng,g)
    integer::n,ng
    real(8)::t,y(n),g(ng)
    g(1)=(active_dir*t-0.125d0)*(active_dir*t-0.375d0)
  end subroutine
  subroutine setup(f,n,t,y,ysv,w,fy,ft,hl,jok,wp,iwp,ier)
    external f
    integer :: n,jok,iwp(*),ier
    real(8)::t,y(n),ysv(n),w(n),fy(n),ft(n),hl,wp(*)
    ier=0
  end subroutine
  subroutine pre(n,t,y,fy,wk,hl,wp,iwp,b,lr,ier)
    integer::n,iwp(*),lr,ier
    real(8)::t,y(n),fy(n),wk(n),hl,wp(*),b(n)
    ier=0
  end subroutine
  subroutine unused()
    error stop 'unexpected analytic Jacobian or preconditioner'
  end subroutine
  subroutine advance(kind,slot,s,target)
    integer :: kind,slot,roots(1)
    real(8) :: target,rt,at
    type(trajectory)::s
    active_dir=s%dir
    rt=1d-7
    at=1d-10
    roots=0
    if(s%state/=1)then
      call checkpoint(kind,s,2)
      s%state=2
    endif
    associate(y=>s%y,t=>s%t,st=>s%state,rw=>s%rw,iw=>s%iw)
      select case(kind)
      case(1)
        call dlsode(rhs,2,y,t,target,1,rt,at,1,st,1,rw,600,iw,150,unused,22)
      case(2)
        call dlsodes(rhs,2,y,t,target,1,rt,at,1,st,1,rw,600,iw,150,unused,222)
      case(3)
        call dlsoda(rhs,2,y,t,target,1,rt,at,1,st,1,rw,600,iw,150,unused,2)
      case(4)
        call dlsodar(rhs,2,y,t,target,1,rt,at,1,st,1,rw,600,iw,150,unused,2,events,1,roots)
      case(5)
        call dlsodpk(rhs,2,y,t,target,1,rt,at,1,st,1,rw,600,iw,150,unused,unused,22)
      case(6)
        call dlsodkr(rhs,2,y,t,target,1,rt,at,1,st,1,rw,600,iw,150,setup,pre,22,events,1,roots)
      end select
      if(st<2)error stop 'solver failed during continuation'
      if(kind==6) write(82,'(a,2(1x,i0))') 'switch',iw(24:25)
      write(82,'(a,2(1x,i0),4(1x,es25.17e3),7(1x,i0))') 'step',slot,st,target,t,y,roots(1),iw(11:15),iw(10)
    end associate
    call checkpoint(kind,s,1)
  end subroutine
end module
program checkpoint_sessions
  use sessions
  implicit none
  type(trajectory)::paths(3)
  integer::kind,j,slot
  integer,parameter::slots(*)=[1,2,3,1,2,3,2,1,3,1,3,1,2]
  real(8),parameter::times(*)=[.2d0,.2d0,.47d0,.25d0,.35d0,.47d0,.8d0,.47d0,.9d0,.47d0,.9d0,.9d0,.9d0]
  open(unit=82,file='ode_checkpoint_sessions.txt',status='replace')
  do kind=1,6
    paths=trajectory(y=[1.25d0,-0.625d0])
    paths(2)%dir=-1
    paths(2)%y=[0.875d0,1.5d0]
    do slot=1,2
      paths(slot)%rw(5)=paths(slot)%dir*0.001d0
      paths(slot)%rw(6)=0.125d0
      if(kind==6) paths(slot)%iw(3:4)=[1,1]
      paths(slot)%iw(6)=500
    enddo
    write(82,'(a,1x,i0)') 'case',kind
    do j=1,size(slots)
      slot=slots(j)
      call advance(kind,slot,paths(slot),times(j)*paths(slot)%dir)
      if(j==1)paths(3)=paths(1)
    enddo
  enddo
end program
