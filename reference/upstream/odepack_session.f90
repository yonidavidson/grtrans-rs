program odepack_session
  implicit none
  integer :: dir,task,jt,k,istate,iw(22),itol,iflag,i
  real(8) :: y(2),rw(100),rt(2),at(2),t,tout,dy(2),dk(2),when,rate
  common /problem/ rate
  external rhs,jac
  do dir=-1,1,2
    rate=dble(dir)
    do jt=1,2
      do task=1,5
        y=[1d0,2d0]; t=0; istate=1; iw=0; rw=0
        rt=[2d-7,5d-7]; at=[1d-9,4d-10]; itol=4
        rw(1)=dir*0.9d0; rw(5)=dir*1d-5; rw(6)=0.08d0
        iw(6)=5000
        do k=1,4
          tout=dir*k*0.2d0
          call dlsoda(rhs,2,y,t,tout,itol,rt,at,task,istate,1,rw,100,iw,22,jac,jt)
          if(istate/=2) stop 1
          when=rw(13)-0.5d0*rw(11)
          call dintdy(when,1,rw(21),2,dy,iflag)
          if(iflag/=0) stop 2
          call dintdy(when,min(2,iw(15)),rw(21),2,dk,iflag)
          if(iflag/=0) stop 3
          write(*,'(4I4,7ES26.16E3,7I6,3ES26.16E3)') dir,jt,task,k,t,y,when,dy,rw(11), &
               iw(11),iw(15),iw(19),iw(12),iw(13),iw(14),iw(20),dk,rw(15)
        enddo
      enddo
    enddo
  enddo
end program

subroutine rhs(n,t,y,f)
  implicit none
  integer :: n
  real(8) :: t,y(n),f(n),rate
  common /problem/ rate
  f(1)=-rate*y(1)
  f(2)=rate*(-1200d0*(y(2)-y(1))-y(1))
end subroutine

subroutine jac(n,t,y,ml,mu,p,ld)
  implicit none
  integer :: n,ml,mu,ld
  real(8) :: t,y(n),p(ld,n),rate
  common /problem/ rate
  p=0; p(1,1)=-rate; p(2,1)=1199*rate; p(2,2)=-1200*rate
end subroutine
