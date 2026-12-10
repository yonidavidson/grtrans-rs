include 'implicit_problem.inc'
module sparse_columns
  use implicit_problem
  implicit none
contains
  subroutine add_column(n,t,y,j,ian,jan,col)
    integer :: n,j,ian(*),jan(*)
    real(8) :: t,y(n),col(n),a(n,n)
    a=0d0
    call mass(n,t,y,0,0,a,n)
    col=col+a(:,j)
  end subroutine
  subroutine jac_column(n,t,y,s,j,ian,jan,col)
    integer :: n,j,ian(*),jan(*)
    real(8) :: t,y(n),s(n),col(n),a(n,n)
    a=0d0
    call jac(n,t,y,s,0,0,a,n)
    col=a(:,j)
  end subroutine
end module
program reference
  use sparse_columns
  implicit none
  integer,parameter::n=5
  integer::initial,moss,mit,mf,state,k,i,j,pos,addr,iw(600)
  real(8)::t,y(n),s(n),a(n,n),c(n,n),rw(2000),targets(3),rt,at
  rt=1d-7;at=1d-9;targets=[.04d0,.35d0,1.5d0];banded=0
  do direction=-1,1,2
    do initial=0,2
      algebraic=initial/2
      do method=1,2
        if(algebraic==1.and.method==1)cycle
        do moss=0,4
          do mit=1,2
            mf=100*moss+10*method+mit;state=min(1,initial);t=0;rw=0;iw=0
            y=[(dble(i),i=1,n)];s=-direction*y
            a=0;c=0;call mass(n,t,y,0,0,a,n);call jac(n,t,y,s,0,0,c,n)
            if(moss==0.or.moss>=3)then
              pos=1
              do j=1,n
                iw(30+j)=pos
                do i=1,n
                  if(a(i,j)==0.)cycle
                  iw(31+n+pos)=i;pos=pos+1
                enddo
              enddo
              iw(31+n)=pos;addr=31+n+pos
              if(moss==0)then
                pos=1
                do j=1,n
                  iw(addr+j-1)=pos
                  do i=1,n
                    if(c(i,j)==0.)cycle
                    iw(addr+n+pos)=i;pos=pos+1
                  enddo
                enddo
                iw(addr+n)=pos
              endif
            endif
            do k=1,3
              call dlsodis(residual,add_column,jac_column,n,y,s,t,direction*targets(k),1,rt,at,1,state,0,rw,2000,iw,600,mf)
              if(state/=2)stop 1
              write(*,'(4I5,6ES25.16E3,10I8)')direction,initial,mf,k,t,y,iw(11:15),iw(19:21),iw(25:26)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
end program
