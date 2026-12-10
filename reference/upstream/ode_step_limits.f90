program ode_step_limits
  implicit none
  integer :: dir,solver,sample,istat,iw(40),unit,cap,mf
  real(8) :: y(2),rw(120),rtol(2),atol(2),t,tout,rate
  common /limits_problem/ rate
  external rhs,jac
  open(newunit=unit,file='ode_step_limits.txt',status='replace')
  call xsetf(0)
  do dir=-1,1,2
     rate=dble(dir)
     do solver=1,3
        do cap=1,3
           iw=0; rw=0d0; t=0d0; y=[1d0,2d0]; istat=1
           rtol=[1d-5,3d-5]; atol=1d-8
           iw(6)=50000; rw(5)=rate*1d-5; rw(6)=.1d0; rw(7)=1d-10
           if (solver==1) then
              iw(8)=cap; iw(9)=max(1,cap-1)
           else
              iw(5)=cap; mf=merge(10,21,solver==2)
           endif
           do sample=1,4
              tout=dir*sample*0.06d0
              if (sample==3) then
                 rtol=rtol*2d0; atol=atol*3d0
              endif
              if (solver==1) then
                 call dlsoda(rhs,2,y,t,tout,4,rtol,atol,1,istat,1,rw,120,iw,40,jac,1)
              else
                 call dlsode(rhs,2,y,t,tout,4,rtol,atol,1,istat,1,rw,120,iw,40,jac,mf)
              endif
              if (istat/=2) stop 1
              write(unit,'(4i4,4es26.17e3,5i9)') dir,solver,cap,sample,t,y,rw(11),iw(11:15)
           enddo
        enddo
     enddo
  enddo
  rate=1d0
  do sample=1,2
     iw=0; rw=0d0; t=0d0; y=[1d0,2d0]; istat=1
     rw(5)=.05d0;rw(7)=.05d0
     rtol=1d-8; atol=1d-12
     if(sample==2) then
        rtol=1d-21; atol=1d-25
     endif
     call dlsoda(rhs,2,y,t,1d0,4,rtol,atol,1,istat,1,rw,120,iw,40,jac,1)
     write(unit,'(2i5,2es26.17e3,3i8)') sample,istat,t,rw(14),iw(11:13)
  enddo
  close(unit)
end program

subroutine rhs(n,t,y,f)
  implicit none
  integer :: n
  real(8) :: t,y(n),f(n),rate
  common /limits_problem/ rate
  f(1)=-rate*y(1)
  f(2)=rate*(-1200d0*(y(2)-y(1))-y(1))
end subroutine

subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,ml,mu,ld
  real(8) :: t,y(n),p(ld,n),rate
  common /limits_problem/ rate
  p=0; p(1,1)=-rate; p(2,1)=1199d0*rate; p(2,2)=-1200d0*rate
end subroutine
