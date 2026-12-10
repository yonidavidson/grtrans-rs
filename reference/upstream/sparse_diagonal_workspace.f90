! Check DPREP/DPREPI's extra packed word for NNZ=NEQ.
program sparse_diagonal_workspace
  implicit none
  integer :: n,driver,k,mf,state,iw(100),iwk(960),i,j,out
  integer, parameter :: methods(*)=[10,23,21,112,222,311,422]
  real(8) :: t,y(4),s(4),rw(500)
  external rhs,jac,res,add,implicit_jac
  open(newunit=out,file='sparse_diagonal_work.txt',status='replace')
  do n=1,4,3
    do driver=1,2
      do k=1,size(methods)
        mf=methods(k)
        if(driver==1.and.mf>222)cycle
        if(driver==2.and.k<=2)cycle
        y=1;s=-1;t=0;rw=0;iw=0;state=1
        if(mf==21.or.mf>=300)then
          do j=1,n+1
            iw(30+j)=j
          enddo
          do i=1,n
            iw(31+n+i)=i
          enddo
          if(driver==2.and.mf==21)then
            j=31+2*n+1
            iw(j:j+n)=[(i,i=1,n+1)]
            iw(j+n+1:j+2*n)=[(i,i=1,n)]
          endif
        endif
        if(driver==1)then
          call dlsodes(rhs,n,y,t,.1d0,1,1d-6,1d-8,1,state,0,rw,500,iw,100,jac,mf)
        else
          call dlsodis(res,add,implicit_jac,n,y,s,t,.1d0,1,1d-6,1d-8,1,state,0,rw,500,iw,100,mf)
        endif
        if(state/=2)error stop 'diagonal workspace probe failed'
        if(k<=2)then
          write(out,'(*(i0,1x))') driver,mf,1,n,iw(17:18),iw(22)
        else
          iwk=transfer(rw(21:),iwk)
          write(out,'(*(i0,1x))') driver,mf,1,n,iw(17:18),iw(22:24), &
            iwk(iw(23):iw(23)+n),iwk(iw(24):iw(24)+n-1)
        endif
      enddo
    enddo
  enddo
  close(out)
end program
subroutine rhs(n,t,y,f)
  integer :: n
  real(8) :: t,y(n),f(n)
  f=-y
end subroutine
subroutine jac(n,t,y,j,ia,ja,col)
  integer :: n,j,ia(*),ja(*)
  real(8) :: t,y(n),col(n)
  col(j)=-1
end subroutine
subroutine res(n,t,y,s,r,ires)
  integer :: n,ires
  real(8) :: t,y(n),s(n),r(n)
  r=-y-s
end subroutine
subroutine add(n,t,y,j,ia,ja,col)
  integer :: n,j,ia(*),ja(*)
  real(8) :: t,y(n),col(n)
  col(j)=col(j)+1
end subroutine
subroutine implicit_jac(n,t,y,s,j,ia,ja,col)
  integer :: n,j,ia(*),ja(*)
  real(8) :: t,y(n),s(n),col(n)
  col(j)=-1
end subroutine
