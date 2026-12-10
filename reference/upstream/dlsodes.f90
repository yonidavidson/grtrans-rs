module sparse_problem
  implicit none
  integer :: direction
contains
  real(8) function coupling(i,j) result(v)
    integer :: i,j
    v=0.
    if(i==j)then
      v=-dble(i*i)/3d0
    else if(mod(3*i+5*j+i*j,7)<2)then
      v=dble(mod(3*i+j,5)+1)/8d0
    endif
    v=v*direction
  end function
  subroutine rhs(n,t,y,f)
    integer :: n,i,j
    real(8) :: t,y(n),f(n)
    do i=1,n
      f(i)=0.
      do j=1,n
        f(i)=f(i)+coupling(i,j)*y(j)
      enddo
    enddo
  end subroutine
  subroutine jac(n,t,y,j,ian,jan,pdj)
    integer :: n,j,ian(*),jan(*),i
    real(8) :: t,y(n),pdj(n)
    do i=1,n
      pdj(i)=coupling(i,j)
    enddo
  end subroutine
end module
program reference
  use sparse_problem
  implicit none
  integer,parameter :: n=8
  integer :: moss,method,it,mf,state,k,i,j,pos,iw(600),counts(5)
  real(8) :: y(n),t,rw(2000),targets(4),rt,at
  rt=1d-7;at=1d-10;targets=[0.03d0,.4d0,1.7d0,5d0]
  do direction=-1,1,2
    do method=1,2
      do moss=0,2
        do it=0,3
          if(moss>0 .and. (it==0 .or. it==3))cycle
          mf=100*moss+10*method+it;state=1;t=0d0
          y=[(dble(i)/3d0,i=1,n)];iw=0;rw=0;iw(6)=5000
          if(moss==0)then
            pos=1
            do j=1,n
              iw(30+j)=pos
              do i=1,n
                if(i==j .or. coupling(i,j)==0.)cycle
                iw(31+n+pos)=i;pos=pos+1
              enddo
            enddo
            iw(31+n)=pos
          endif
          do k=1,4
            call dlsodes(rhs,n,y,t,direction*targets(k),1,rt,at,1,state,1,rw,2000,iw,600,jac,mf)
            if(state/=2)stop 1
            counts=0
            if(it==1 .or. it==2)counts=[iw(19:21),iw(25:26)]
            write(*,'(3I5,9ES25.16E3,10I8)')direction,mf,k,t,y,iw(11:15),counts
          enddo
        enddo
      enddo
    enddo
  enddo
end program
