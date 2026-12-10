! Reproduce the weighted component reported on ISTATE=-4 and -5 for explicit, implicit and Krylov integration.
program ode_failure_component
  implicit none
  integer :: unit,driver,mode,turn,dir,i,iw(90),istate,mf
  real(8) :: y(3),rw(250),rt(3),at(3),scale(3),t,target,s(3)
  common /failure_rhs/ scale,mode
  external rhs,jac,res,mass,jacres
  open(newunit=unit,file='ode_failure_component.txt',status='replace')
  call xsetf(0)
  do dir=-1,1,2
    do driver=1,5
      mf=merge(10,21,driver==2)
      do mode=0,1
        do turn=0,4
          do i=1,3
            scale(i)=dble(10**mod(i+turn,3))
          enddo
          rt=0
          at=1d-8
          if(turn==3) at=[1d-10,1d-5,1d-8]
          if(turn==4) scale=100d0
          rw=0; iw=0
          t=0; target=dir; y=1; istate=1
          rw(5)=.1d0*dir; rw(7)=.1d0
          if(driver==1) then
            call dlsoda(rhs,3,y,t,target,4,rt,at,1,istate,1,rw,250,iw,90,jac,1)
          else if (driver==4) then
            call dlsodpk(rhs,3,y,t,target,4,rt,at,1,istate,1,rw,250,iw,90,jac,jac,10)
          else if (driver==5) then
            call rhs(3,t,y,s)
            s=s+[.01d0,-.02d0,.03d0]
            call dlsodi(res,mass,jacres,3,y,s,t,target,4,rt,at,1,istate,1,rw,250,iw,90,21)
          else
            call dlsode(rhs,3,y,t,target,4,rt,at,1,istate,1,rw,250,iw,90,jac,mf)
          endif
          if(istate/=-4.and.istate/=-5) stop 1
          write(unit,'(8(i0,1x))') dir,driver,mode,turn,istate,iw(16),iw(12),iw(13)
          if(driver==5) write(unit,'(a,3(1x,es24.16e3))') 'residual',s
        enddo
      enddo
    enddo
  enddo
  close(unit)
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n,mode
  real(8) :: t,y(n),f(n),scale(3)
  common /failure_rhs/ scale,mode
  if(mode==0) then
    f=scale*t
  else
    f=scale*y
  endif
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,ml,mu,ld
  real(8) :: t,y(n),p(ld,n)
  ! Intentionally poor chord Jacobian to exercise the convergence failure return.
  p=0
end subroutine
subroutine res(n,t,y,s,r,ires)
  implicit none
  integer :: n,ires
  real(8) :: t,y(n),s(n),r(n)
  call rhs(n,t,y,r)
  r=r-s
end subroutine
subroutine mass(n,t,y,ml,mu,a,ld)
  implicit none
  integer :: n,ml,mu,ld,i
  real(8) :: t,y(n),a(ld,n)
  do i=1,n
    a(i,i)=a(i,i)+1d0
  enddo
end subroutine
subroutine jacres(n,t,y,s,ml,mu,a,ld)
  implicit none
  integer :: n,ml,mu,ld
  real(8) :: t,y(n),s(n),a(ld,n)
  a=0
end subroutine
