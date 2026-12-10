include 'krylov_problem.inc'
program reference
  use krylov_problem
  implicit none
  integer,parameter::n=4
  integer::method,it,mf,side,state,iw(100),k,i
  real(8)::rw(1200),t,y(n),rt,at,targets(3)
  targets=[.05d0,.4d0,1.6d0];rt=1d-6;at=1d-8
  do dir=-1,1,2
    do method=1,2
      do it=0,9
        if(it>4.and.it<9)cycle
        mf=method*10+it
        do side=0,3
          if(it==0 .and. side>0)cycle
          if((it==3.or.it==4).and.side>1)cycle
          if(it==9.and.side/=0)cycle
          state=1;t=0;y=[1d0,2d0,1.5d0,0.75d0];rw=0;iw=0
          iw(3)=side;iw(4)=min(1,side);iw(8)=4;iw(9)=2
          do k=1,3
            call dlsodpk(rhs,n,y,t,dir*targets(k),1,rt,at,1,state,1,rw,1200,iw,100,setup,pre,mf)
            if(state/=2)stop 1
            write(*,'(4I5,5ES25.16E3,10I8)')dir,mf,side,k,t,y,iw(11:15),iw(19:23)
          enddo
        enddo
      enddo
    enddo
  enddo
end program
