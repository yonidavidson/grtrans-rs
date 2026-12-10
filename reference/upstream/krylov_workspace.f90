program krylov_workspace
  implicit none
  integer,parameter :: n=4
  integer :: out,driver,meth,it,route,mode,lr,li,needr,needi,ng,state,iw(128),flags(2)
  real(8) :: y(n),t,rw(512)
  external rhs,psolve,events,unused_setup
  call xsetf(0)
  open(newunit=out,file='krylov_workspace.txt',status='replace')
  do driver=1,2
    ng=2*(driver-1)
    do meth=1,2
      do it=0,9
        if(it>4.and.it<9)cycle
        do mode=0,1
          do route=0,3
            state=1;t=0;y=1;rw=0;iw=0
            iw(1)=11*mode; iw(2)=5*mode; iw(3)=1
            iw(5)=3*mode; iw(8)=3*mode; iw(9)=mode; rw(5)=.001d0
            lr=512;li=128
            if(route>0)then
              lr=needr;li=needi
              if(route==2) lr=lr-1
              if(route==3) li=li-1
            endif
            if(driver==1)then
              call dlsodpk(rhs,n,y,t,.1d0,1,1d-7,1d-10,1,state,1,rw,lr,iw,li,unused_setup,psolve,10*meth+it)
            else
              call dlsodkr(rhs,n,y,t,.1d0,1,1d-7,1d-10,1,state,1,rw,lr,iw,li,unused_setup,psolve,10*meth+it,events,ng,flags)
            endif
            needr=iw(17);needi=iw(18)
            write(out,'(9(i0,1x),5(es25.16e3,1x))') driver,10*meth+it,mode,route,lr,li,state,needr,needi,t,y
          enddo
        enddo
      enddo
    enddo
  enddo
  close(out)
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer n,i
  real(8) t,y(n),f(n)
  do i=1,n
    f(i)=-i*y(i)
  enddo
end subroutine
subroutine psolve(n,t,y,fy,wk,hl,wp,iwp,b,lr,ier)
  implicit none
  integer n,iwp(*),lr,ier,i
  real(8) t,y(n),fy(n),wk(n),hl,wp(*),b(n)
  do i=1,n
    b(i)=b(i)/(1d0+hl*i)
  enddo
  ier=0
end subroutine
subroutine unused_setup()
  error stop 'unexpected setup'
end subroutine
subroutine events(n,t,y,ng,g)
  implicit none
  integer n,ng
  real(8) t,y(n),g(ng)
  g=[t-1d0,t+1d0]
end subroutine
