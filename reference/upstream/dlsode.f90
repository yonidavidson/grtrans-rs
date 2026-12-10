program lsode_reference
  implicit none
  integer,parameter::n=3
  integer :: method,iteration,mode,mf,k,state,iw(100),direction
  real(8) :: y(n),rw(300),rt(n),at(n),t,tout,rate
  common /problem/ rate,mode
  external rhs,jac
  do direction=-1,1,2
    rate=dble(direction)
    do method=1,2
      do iteration=0,5
        mode=iteration; mf=method*10+iteration
        t=0; state=1; iw=0; rw=0
        iw(1)=1; iw(2)=1; iw(6)=2000
        rw(6)=0.09d0
        rt=[2d-7,4d-7,3d-7];at=[1d-9,4d-9,3d-8]; y=[1d0,2d0,3d0]
        do k=1,4
          tout=direction*k*0.2d0
          call dlsode(rhs,n,y,t,tout,4,rt,at,1,state,1,rw,300,iw,100,jac,mf)
          if(state/=2) stop 1
          write(*,'(3I4,4ES26.16E3,4I6)')direction,mf,k,t,y,iw(11),iw(12),iw(13),iw(15)
        enddo
      enddo
    enddo
  enddo
end program
subroutine rhs(n,t,y,f)
  implicit none
  integer::n,mode
  real(8)::t,y(n),f(n),rate
  common /problem/ rate,mode
  f(1)=rate*(-y(1)+0.01d0*y(2))
  f(2)=rate*(10d0*y(1)-35d0*y(2)+0.02d0*y(3))
  f(3)=rate*(2d0*y(2)-65d0*y(3))
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer::n,ml,mu,ld,i,j,mode
  real(8)::t,y(n),p(ld,n),a(3,3),rate
  common /problem/ rate,mode
  a=0
  a(1,:)=[-1d0,0.01d0,0d0]*rate
  a(2,:)=[10d0,-35d0,0.02d0]*rate
  a(3,:)=[0d0,2d0,-65d0]*rate
  do j=1,n
    if(mode==4)then
      do i=max(1,j-mu),min(n,j+ml)
        p(mu+1+i-j,j)=a(i,j)
      enddo
    else
      p(1:n,j)=a(:,j)
    endif
  enddo
end subroutine
