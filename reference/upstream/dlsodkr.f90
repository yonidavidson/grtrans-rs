module switching_problem
  implicit none
  integer :: dir, fresh, reuse
contains
  real(8) function rate(i,x)
    integer :: i
    real(8) :: x
    rate = 2*i
    if (x < 0.8d0) rate = 100*i
  end function
  subroutine rhs(n,t,y,f)
    integer :: n,i
    real(8) :: t,y(n),f(n),x,p
    x = dir*t
    do i=1,n
      p = i/(1d0+x)
      f(i)=dir*(rate(i,x)*(p-y(i))-p/(1d0+x))
    enddo
  end subroutine
  subroutine setup(f,n,t,y,ysv,w,fy,ft,hl,jok,wp,iwp,ier)
    external f
    integer :: n,jok,iwp(*),ier
    real(8) :: t,y(n),ysv(n),w(n),fy(n),ft(n),hl,wp(*)
    if (jok==-1) fresh=fresh+1
    if (jok==1) reuse=reuse+1
    ier=0
  end subroutine
  subroutine pre(n,t,y,fy,wk,hl,wp,iwp,b,lr,ier)
    integer :: n,iwp(*),lr,ier,i
    real(8) :: t,y(n),fy(n),wk(n),hl,wp(*),b(n)
    do i=1,n
      b(i)=b(i)/(1d0+hl*dir*rate(i,dir*t))
    enddo
    ier=0
  end subroutine
  subroutine events(n,t,y,ng,g)
    integer :: n,ng
    real(8) :: t,y(n),g(ng)
    g(1)=dir*t*(dir*t-0.125d0)
    g(2)=y(1)-0.625d0
    g(3)=dir*t-1.25d0
  end subroutine
end module
program reference
  use switching_problem
  implicit none
  integer,parameter :: n=2,ng=3
  integer :: method,it,mf,state,iw(100),k,jroot(ng),initial
  real(8) :: rw(1200),t,y(n),rt,at,targets(3)
  targets=[.25d0,1d0,3d0];rt=1d-6;at=1d-8
  do dir=-1,1,2
    do method=1,2
      do it=0,9
        if(it>4.and.it<9)cycle
        mf=method*10+it
        do initial=0,1
          state=1;t=0;y=[1.125d0,2.25d0];rw=0;iw=0;jroot=0
          iw(3)=1;iw(4)=1;iw(6)=5000;rw(5)=initial*dir*0.001d0
          fresh=0;reuse=0
          do k=1,size(targets)
            do
              call dlsodkr(rhs,n,y,t,dir*targets(k),1,rt,at,1,state,1,rw,1200,iw,100,setup,pre,mf,events,ng,jroot)
              if(state<2)stop 1
              write(*,'(5I5,3ES25.16E3,18I8)') dir,mf,initial,k,state,t,y,jroot,iw(10:15),iw(19:25),fresh,reuse
              if(state==2)exit
              state=2
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  ! Run without events or scheduled preconditioner updates, stopping at TCRIT.
  ! NGE retains a previous common-block value when NG=0; no event evaluations occur.
  do dir=-1,1,2
    state=1;t=0;y=[1.125d0,2.25d0];rw=0;iw=0;jroot=0
    fresh=0;reuse=0;rw(1)=2d0*dir
    do k=1,2
      call dlsodkr(rhs,n,y,t,dble(k)*dir,1,rt,at,4,state,1,rw,1200,iw,100,setup,pre,22,events,0,jroot)
      if(state/=2)stop 2
      write(*,'(5I5,3ES25.16E3,18I8)') dir,22,0,k,state,t,y,jroot,0,iw(11:15),iw(19:25),fresh,reuse
    enddo
  enddo
end program
