! Fixed and root-capable Krylov drivers reconfigured on accepted history.
program krylov_changes
  implicit none
  integer,parameter :: n=4,methods(*)=[10,22,13,29,11,24,10],caps(*)=[4,2,3,4,2,5,4]
  character(len=12) :: cmd
  logical :: stiff
  integer :: direction
  common /mode/ direction,stiff
  integer :: out,driver,phase,k,dir,ng,state,mf,iw(128),flags(2),task
  real(8) :: y(n),t,rw(512),target
  external rhs,psolve,events,setup,setup_root
  call xsetf(0)
  call get_command_argument(1,cmd)
  if(cmd=='--reduce')then
    call reductions()
    stop
  endif
  stiff=cmd=='--stiff'
  if(stiff)then
    open(newunit=out,file='krylov_stiff_changes.txt',status='replace')
  else
    open(newunit=out,file='krylov_changes.txt',status='replace')
  endif
  do driver=1,2
    ng=2*(driver-1)
    do dir=-1,1,2
      direction=dir
      state=1;t=0;y=1;rw=0;iw=0;rw(5)=dir*.001d0
      do phase=1,size(methods)
        mf=methods(phase)
        if(stiff.and.phase==1)mf=22
        iw(1)=11; iw(2)=5; iw(3)=1; iw(4)=merge(1,0,stiff); iw(5)=caps(phase);iw(6)=5000
        if(mod(mf,10)==1.or.mod(mf,10)==2)iw(3)=1+mod(phase,3)
        iw(8)=min(phase,n); iw(9)=min(2,iw(8));rw(6)=.12d0/phase
        if(phase>1)state=3
        do k=1,3
          task=1;target=dir*(phase*.18d0+k*.02d0)
          if(phase>1.and.k==1)target=t
          if(k==3.and..not.stiff)then
            task=4;rw(1)=target
          endif
          if(driver==1)then
            call dlsodpk(rhs,n,y,t,target,1,1d-7,1d-10,task,state,1,rw,512,iw,128,setup,psolve,mf)
          else
            call dlsodkr(rhs,n,y,t,target,1,1d-7,1d-10,task,state,1,rw,512,iw,128,setup_root,psolve,mf,events,ng,flags)
          endif
          if(state/=2)error stop 'unexpected return'
          write(out,'(9(i0,1x),8(es25.17e3,1x),15(i0,1x))') driver,dir,phase,k,mf,iw(5),iw(8),iw(9),task, &
            t,y,rw(11:13),iw(10:15),iw(17:25)
        enddo
      enddo
    enddo
  enddo
  close(out)
contains
  subroutine reductions()
    integer :: active,trial,stage,pass
    integer,parameter :: sizes(*)=[4,3,1], flags_by_stage(*)=[22,11,29]
    external reduction_events
    open(newunit=out,file='krylov_reductions.txt',status='replace')
    do driver=1,2
      ng=2*(driver-1)
      do dir=-1,1,2
        direction=dir
        do trial=0,1
          stiff=trial==1
          state=1;t=0;y=1;rw=0;iw=0;rw(5)=dir*.001d0
          iw(1)=11;iw(2)=5;iw(3)=1;iw(4)=trial;iw(5)=3;iw(6)=5000
          do stage=1,3
            active=sizes(stage)
            if(stage>1)state=3
            mf=flags_by_stage(stage)
            do pass=1,2
              target=dir*((stage-1)*.1d0+pass*.03d0)
              flags=0
              if(driver==1)then
                call dlsodpk(rhs,active,y,t,target,1,1d-7,1d-10,1,state,1,rw,512,iw,128,setup,psolve,mf)
              else
                call dlsodkr(rhs,active,y,t,target,1,1d-7,1d-10,1,state,1,rw,512,iw,128,setup_root,psolve,mf, &
                  reduction_events,ng,flags)
              endif
              if(state<2)error stop 'equation reduction failed'
              write(out,'(10(i0,1x),9(es25.17e3,1x),15(i0,1x))') driver,dir,trial,stage,pass,active,mf,state,flags, &
                target,t,y,rw(11:13),iw(10:15),iw(17:25)
              state=2
            enddo
          enddo
        enddo
      enddo
    enddo
    close(out)
  end subroutine
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer n,i,direction
  logical stiff
  common /mode/ direction,stiff
  real(8) t,y(n),f(n),p
  do i=1,n
    if(stiff)then
      p=i/(1d0+direction*t)
      f(i)=direction*(150d0*i*(p-y(i))-p/(1d0+direction*t))
    else
      f(i)=-i*y(i)
    endif
  enddo
end subroutine
subroutine psolve(n,t,y,fy,wk,hl,wp,iwp,b,lr,ier)
  implicit none
  logical stiff
  integer n,iwp(*),lr,ier,i,direction
  common /mode/ direction,stiff
  real(8) t,y(n),fy(n),wk(n),hl,wp(*),b(n)
  do i=1,n
    if(stiff)then
      b(i)=b(i)/(1d0+hl*150d0*i*direction)
    else
      b(i)=b(i)/(1d0+hl*i)
    endif
  enddo
  ier=0
end subroutine
subroutine setup(f,n,t,y,ysv,w,fy,ft,hl,wp,iwp,ier)
  implicit none
  integer n,iwp(*),ier
  real(8) t,y(n),ysv(n),w(n),fy(n),ft(n),hl,wp(*)
  external f
  ier=0
end subroutine
subroutine setup_root(f,n,t,y,ysv,w,fy,ft,hl,jok,wp,iwp,ier)
  implicit none
  integer n,jok,iwp(*),ier
  real(8) t,y(n),ysv(n),w(n),fy(n),ft(n),hl,wp(*)
  external f
  ier=0
end subroutine
subroutine events(n,t,y,ng,g)
  implicit none
  integer n,ng
  real(8) t,y(n),g(ng)
  g=[t-1.5d0,t+1.5d0]
end subroutine
subroutine reduction_events(n,t,y,ng,g)
  implicit none
  integer n,ng
  real(8) t,y(n),g(ng)
  g=[abs(t)-.045d0,abs(t)-.145d0]
end subroutine
