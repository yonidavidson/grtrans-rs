! Continue DLSODA/R across Jacobian, step-control and equation-count changes.
program reference
  implicit none
  integer :: driver,stiff,reduce,dir,phase,op,jt,iw(60),state,task,n,unit,jroot(1)
  integer :: layouts(5)=[2,4,1,5,2]
  real(8) :: t,y(3),target,rw(200),sign,rate
  common /rhs_case/ sign,rate,jt
  external rhs,jac,event
  call xsetf(0)
  open(newunit=unit,file='lsoda_changes.txt',status='replace')
  do driver=1,2
    do stiff=0,1
      rate=merge(500d0,1d0,stiff==1)
      do reduce=0,1
        do dir=-1,1,2
          sign=dir; n=3; t=0; y=[1d0,.5d0,.25d0]; state=1; iw=0; rw=0
          rw(5)=sign*1d-5; iw(8:9)=[5,3]; iw(6)=4000
          do phase=1,5
            jt=layouts(phase)
            if(reduce==1.and.phase==2) n=2
            if(reduce==1.and.phase==4) n=1
            iw(1:2)=min(1,n-1)
            rw(6)=.024d0/phase; rw(7)=1d-12
            if(phase>1) then
              state=3
              ! On ISTATE=3 DLSODA/R keep the initial order caps and ignore H0.
              iw(8:9)=1; rw(5)=-sign
            endif
            do op=1,3
              task=1; target=sign*phase*.2d0
              if(op==1.and.phase>1) target=t
              if(op==2) target=sign*(phase*.2d0+.02d0)
              if(op==3) then
                task=4; target=sign*(phase*.2d0+.05d0); rw(1)=target
              endif
              if(driver==1) then
                call dlsoda(rhs,n,y,t,target,1,1d-7,1d-9,task,state,1,rw,200,iw,60,jac,jt)
              else
                call dlsodar(rhs,n,y,t,target,1,1d-7,1d-9,task,state,1,rw,200,iw,60,jac,jt,event,1,jroot)
              endif
              if(state/=2) stop 1
              write(unit,'(9(i0,1x),7(es24.16e3,1x),10(i0,1x))')driver,stiff,reduce,dir,phase,op,jt,n,task, &
                t,y,rw(11:13),iw(10:15),iw(17:20)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  close(unit)
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n,i,jt
  real(8) :: t,y(n),f(n),sign,rate
  common /rhs_case/ sign,rate,jt
  do i=1,n
    f(i)=-sign*rate*i*y(i)
    if(i>1) f(i)=f(i)+sign*.25d0*y(i-1)
  enddo
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,ml,mu,ld,jt,i,j
  real(8) :: t,y(n),p(ld,n),sign,rate
  common /rhs_case/ sign,rate,jt
  do j=1,n
    i=j
    if(jt==4) i=mu+1
    p(i,j)=-sign*rate*j
    if(j<n) p(i+1,j)=sign*.25d0
  enddo
end subroutine
subroutine event(n,t,y,ng,g)
  implicit none
  integer :: n,ng
  real(8) :: t,y(n),g(ng)
  g=1
end subroutine
