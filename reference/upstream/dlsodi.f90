! DLSODI reference: nonlinear mass matrix, optional algebraic constraint.
include 'implicit_problem.inc'
program reference
  use implicit_problem
  implicit none
  integer, parameter :: n=5
  integer :: m,mf,initial,i,k,state,iw(60)
  real(8) :: y(n),s(n),t,rw(300),targets(4),rt,at
  targets=[0.04d0,0.27d0,0.85d0,1.5d0]; rt=1d-7;at=1d-9
  do direction=-1,1,2
    do initial=0,2
      algebraic=initial/2
      do method=1,2
        if(algebraic==1 .and. method==1)cycle
        do m=1,5
          if(m==3)cycle
          mf=10*method+m;banded=m/4
          iw=0; iw(1:2)=1;rw=0; t=0; state=min(1,initial)
          y=[(dble(i),i=1,n)];s=-direction*y
          do k=1,4
            call dlsodi(residual,mass,jac,n,y,s,t,direction*targets(k),1,rt,at,1,state,0,rw,300,iw,60,mf)
            if(state/=2)stop 1
            write(*,'(4I4,6ES25.16E3,5I8)')direction,initial,mf,k,t,y,iw(11:15)
          enddo
        enddo
      enddo
    enddo
  enddo
end program
