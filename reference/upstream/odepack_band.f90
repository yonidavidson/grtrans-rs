program odepack_band
  implicit none
  integer,parameter::n=7
  integer :: k,jt,mode,ml,mu,state,iw(20+n)
  real(8):: y(n),rw(500),t,tout,rt,at
  common /bandwidth/ ml,mu
  external rhs,jac
  do mode=1,3
    ml=mode-1;mu=3-mode
    do jt=4,5
      t=0; state=1; iw=0; rw=0
      iw(1)=ml; iw(2)=mu; iw(6)=2000
      rw(5)=1d-5; rw(6)=0.06d0; rt=2d-7; at=1d-9
      do k=1,n
        y(k)=0.5d0+k*0.125d0
      enddo
      do k=1,4
        tout=0.25d0*k
        call dlsoda(rhs,n,y,t,tout,1,rt,at,1,state,1,rw,500,iw,20+n,jac,jt)
        if(state/=2 .or. iw(13)==0) stop 1
        write(*,'(4I4,7ES26.16E3,5I6)') ml,mu,jt,k,y,iw(11),iw(12),iw(13),iw(15),iw(19)
      enddo
    enddo
  enddo
end program
real(8) function entry(i,j)
  implicit none
  integer::i,j
  if(i==j)then
    if(i==1)then
      entry=-1
    else
      entry=-1200-10*i
    endif
  else
    entry=2*i+j
  endif
end function
subroutine rhs(n,t,y,f)
  implicit none
  integer :: n,i,j,ml,mu
  real(8):: t,y(n),f(n),entry
  common /bandwidth/ ml,mu
  f=0
  do j=1,n
    do i=max(1,j-mu),min(n,j+ml)
      f(i)=f(i)+entry(i,j)*y(j)
    enddo
  enddo
end subroutine
subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,ml,mu,ld,i,j
  real(8)::t,y(n),p(ld,n),entry
  do j=1,n
    do i=max(1,j-mu),min(n,j+ml)
      p(mu+1+i-j,j)=entry(i,j)
    enddo
  enddo
end subroutine
