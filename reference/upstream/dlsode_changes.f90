! Change method, corrector, bandwidth, step bounds and order caps on one history.
program dlsode_changes
  implicit none
  integer :: n
  integer :: unit,dir,route,phase,operation,mf,cap,istate,task,iw(60)
  integer :: methods(6,2),orders(6,2)
  real(8) :: t,y(3),rw(250),target,rt,at,sign
  common /change_case/ sign,mf
  external rhs,jac
  methods=reshape([10,24,23,11,15,20, 10,21,11,13,14,22],[6,2])
  orders=reshape([0,2,4,0,2,4, 0,0,2,3,0,3],[6,2])
  open(newunit=unit,file='dlsode_changes.txt',status='replace')
  do dir=-1,1,2
    sign=dir
    do route=1,3
      n=3
      y=[1d0,2d0,.25d0]; t=0; rw=0; iw=0; istate=1
      rt=1d-8; at=1d-10
      iw(6)=50000; rw(5)=dir*1d-4
      do phase=1,6
        mf=methods(phase,min(route,2)); cap=orders(phase,min(route,2))
        if(route==3.and.phase==2) n=2
        if(route==3.and.phase==4) n=1
        if(n==1.and.mod(mf,10)>=4) mf=21
        iw(1:2)=min(n-1,1)
        iw(5)=cap
        rw(6)=.18d0/phase
        rw(7)=1d-12
        if(phase>1) istate=3
        do operation=1,3
          task=1
          target=dir*phase*.8d0
          if(operation==1.and.phase>1) target=t
          if(operation==2) target=dir*(phase*.8d0+.06d0)
          if(operation==3) then
            task=4
            target=dir*(phase*.8d0+.15d0); rw(1)=target
          endif
          call dlsode(rhs,n,y,t,target,1,rt,at,task,istate,1,rw,250,iw,60,jac,mf)
          if(istate/=2) stop 1
          write(unit,'(8(i0,1x),7(es24.16e3,1x),7(i0,1x))') dir,route,phase,operation,mf,cap,task,n, &
            t,y,rw(11:13),iw(11:15),iw(17:18)
        enddo
      enddo
    enddo
  enddo
  close(unit)
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n,mf,i
  real(8) :: t,y(n),f(n),sign
  common /change_case/ sign,mf
  do i=1,n
    f(i)=sign*(-i*y(i)+.1d0*sin(sign*t))
    if(i>1) f(i)=f(i)+sign*.3d0*y(i-1)
  enddo
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,mf,ml,mu,ld,j,k
  real(8) :: t,y(n),p(ld,n),sign
  common /change_case/ sign,mf
  do j=1,n
    k=j
    if(mod(mf,10)>=4) k=mu+1
    p(k,j)=-sign*j
    if(j<n) p(k+1,j)=sign*.3d0
  enddo
end subroutine
