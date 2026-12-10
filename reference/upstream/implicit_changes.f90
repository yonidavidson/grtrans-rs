! Change implicit method, matrix layout and order limits on the accepted history.
program implicit_changes
  implicit none
  integer,parameter :: capacity=8
  integer :: n
  character(len=12) :: command
  logical :: reduce
  integer :: out,driver,dir,phase,k,mf,state,iw(128),mb,nb,cap,task
  integer, parameter :: methods(6)=[11,25,22,14,12,21], caps(6)=[5,2,4,3,2,5]
  real(8) :: t,y(capacity),yd(capacity),rw(1024),target
  common /implicit_case/ dir,mf
  external res,mass,jac,bmass,bjac
  call get_command_argument(1,command)
  if(command=='--workspace')then
    call workspace_cases()
    stop
  endif
  reduce=command=='--reduce'
  if(reduce)then
    open(newunit=out,file='implicit_reductions.txt',status='replace')
  else
    open(newunit=out,file='implicit_changes.txt',status='replace')
  endif
  do driver=1,2
    do dir=-1,1,2
      n=capacity;state=1;t=0;rw=0;iw=0
      do k=1,n
        y(k)=1d0/k
        yd(k)=-dir*k*y(k)
      enddo
      rw(5)=dir*0.001d0
      do phase=1,size(methods)
        mf=methods(phase);cap=caps(phase)
        if(reduce.and.phase==2)n=4
        mb=min(1+mod(phase,2),n/4);nb=n/mb
        if(driver==1)then
          iw(1:2)=mod(phase,2)
        else
          if(mod(mf,10)>=4)mf=mf-3
          iw(1)=mb;iw(2)=nb
        endif
        iw(5)=cap;iw(6)=5000;rw(6)=.12d0/phase;rw(7)=1d-12
        if(phase>1)state=3
        do k=1,3
          task=1;target=dir*(phase*.25d0+k*.02d0)
          if(phase>1.and.k==1)target=t
          if(k==3)then
            task=4;rw(1)=target
          endif
          if(driver==1)then
            call dlsodi(res,mass,jac,n,y,yd,t,target,1,1d-8,1d-10,task,state,1,rw,1024,iw,128,mf)
          else
            call dlsoibt(res,bmass,bjac,n,y,yd,t,target,1,1d-8,1d-10,task,state,1,rw,1024,iw,128,mf)
          endif
          if(state/=2)error stop 'implicit continuation failed'
          write(out,'(9(i0,1x),12(es25.17e3,1x),7(i0,1x))') driver,dir,phase,k,mf,cap,iw(1),task,state, &
            t,y,rw(11:13),iw(11:15),iw(17:18)
        enddo
      enddo
    enddo
  enddo
  close(out)
contains
  subroutine workspace_cases()
    integer :: variant,route,lr,li,needr,needi
    call xsetf(0)
    open(newunit=out,file='implicit_workspace.txt',status='replace')
    n=capacity;dir=1
    do driver=1,2
      do variant=1,8
        mf=10*(1+(variant-1)/4)+mod(variant-1,4)+1
        if(mod(mf,10)>=3)mf=mf+1
        if(driver==2.and.mod(mf,10)>2)cycle
        do route=0,5
          state=1;t=0;rw=0;iw=0
          do k=1,n
            y(k)=1d0/k
            yd(k)=-k*y(k)
          enddo
          rw(5)=.001d0;iw(5)=3;iw(1:2)=1
          if(driver==2)then
            iw(1)=2;iw(2)=n/2
          endif
          do phase=1,2
            target=.2d0*phase
            if(phase==2)state=3
            lr=size(rw);li=size(iw)
            if(route/=0)then
              lr=needr;li=needi
              if((phase==1.and.route==2).or.(phase==2.and.route==4))lr=lr-1
              if((phase==1.and.route==3).or.(phase==2.and.route==5))li=li-1
            endif
            if(driver==1)then
              call dlsodi(res,mass,jac,n,y,yd,t,target,1,1d-8,1d-10,1,state,1,rw,lr,iw,li,mf)
            else
              call dlsoibt(res,bmass,bjac,n,y,yd,t,target,1,1d-8,1d-10,1,state,1,rw,lr,iw,li,mf)
            endif
            write(out,'(10(i0,1x),9(es25.17e3,1x))') driver,mf,route,phase,lr,li,state,iw(11),iw(17:18),t,y
            if(route==0)then
              if(state/=2)error stop 'unrestricted workspace case failed'
              needr=iw(17);needi=iw(18)
            endif
            if(state<0)exit
          enddo
        enddo
      enddo
    enddo
    close(out)
  end subroutine
end program
subroutine res(n,t,y,s,r,ires)
  implicit none
  integer n,ires,dir,mf,i
  common /implicit_case/ dir,mf
  real(8) t,y(n),s(n),r(n)
  do i=1,n
    r(i)=-(1d0+i*.125d0)*(s(i)+dir*i*y(i))
  enddo
end subroutine
subroutine mass(n,t,y,ml,mu,p,ld)
  implicit none
  integer n,ml,mu,ld,i,j,dir,mf
  common /implicit_case/ dir,mf
  real(8) t,y(n),p(ld,n)
  do i=1,n
    j=i
    if(mod(mf,10)>=4)j=mu+1
    p(j,i)=p(j,i)+(1d0+i*.125d0)
  enddo
end subroutine
subroutine jac(n,t,y,s,ml,mu,p,ld)
  implicit none
  integer n,ml,mu,ld,i,j,dir,mf
  common /implicit_case/ dir,mf
  real(8) t,y(n),s(n),p(ld,n)
  do i=1,n
    j=i
    if(mod(mf,10)>=4)j=mu+1
    p(j,i)=-(1d0+i*.125d0)*dir*i
  enddo
end subroutine
subroutine bmass(n,t,y,m,b,pa,pb,pc)
  implicit none
  integer n,m,b,i,j,k
  real(8) t,y(n),pa(m,m,b),pb(m,m,b),pc(m,m,b)
  do k=1,b
    do j=1,m
      i=(k-1)*m+j
      pa(j,j,k)=pa(j,j,k)+(1d0+i*.125d0)
    enddo
  enddo
end subroutine
subroutine bjac(n,t,y,s,m,b,pa,pb,pc)
  implicit none
  integer n,m,b,i,j,k,dir,mf
  common /implicit_case/ dir,mf
  real(8) t,y(n),s(n),pa(m,m,b),pb(m,m,b),pc(m,m,b)
  do k=1,b
    do j=1,m
      i=(k-1)*m+j
      pa(j,j,k)=-(1d0+i*.125d0)*dir*i
    enddo
  enddo
end subroutine
