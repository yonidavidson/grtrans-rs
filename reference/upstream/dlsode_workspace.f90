! DLSODE real and integer workspace on initialization and parameter changes.
program dlsode_workspace
  implicit none
  integer,parameter :: n=4
  integer :: unit,driver,mf,needr,needi,route,phase,lr,li,state,iw(64)
  real(8) :: rw(256),t,y(n),target
  common /workspace_method/ mf
  external rhs,jac
  call xsetf(0)
  open(newunit=unit,file='dlsode_workspace.txt',status='replace')
  do driver=1,12
    mf=10*(1+(driver-1)/6)+mod(driver-1,6)
    do route=0,5
      t=0;y=1;rw=0;iw=0;state=1;lr=256;li=64
      iw(1:2)=1; iw(5)=3; rw(5)=.01d0
      do phase=1,2
        target=.2d0*phase
        if(phase==2) state=3
        if(route/=0)then
          lr=needr; li=needi
          if((phase==1.and.route==2).or.(phase==2.and.route==4)) lr=lr-1
          if((phase==1.and.route==3).or.(phase==2.and.route==5)) li=li-1
        endif
        call dlsode(rhs,n,y,t,target,1,1d-8,1d-10,1,state,1,rw,lr,iw,li,jac,mf)
        write(unit,'(7(i0,1x),5(es25.16e3,1x),2i6)') mf,route,phase,lr,li,state,iw(11),t,y,iw(17:18)
        if(route==0)then
          needr=iw(17);needi=iw(18)
        endif
        if(state<0) exit
      enddo
    enddo
  enddo
  close(unit)
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer n,i
  real(8) t,y(n),f(n)
  do i=1,n
    f(i)=-i*y(i)
  enddo
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer n,ml,mu,ld,i,mf
  common /workspace_method/ mf
  real(8) t,y(n),p(ld,n)
  do i=1,n
    if(mod(mf,10)<4)then
      p(i,i)=-i
    else
      p(mu+1,i)=-i
    endif
  enddo
end subroutine
