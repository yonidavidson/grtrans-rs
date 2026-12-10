module sparse_integer_problem
  implicit none
  integer :: calls
contains
  subroutine rhs(n,t,y,f)
    integer :: n
    real(8) :: t,y(n),f(n)
    calls=calls+1;f=-y
  end subroutine
  subroutine res(n,t,y,s,r,ires)
    integer :: n,ires
    real(8) :: t,y(n),s(n),r(n)
    calls=calls+1;r=-y-s
  end subroutine
  subroutine jac(n,t,y,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    real(8) :: t,y(n),col(n)
    col(j)=-1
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
  subroutine advance(driver,mf,li,itask,state,y,s,t,target,iw,rw)
    integer :: driver,mf,li,itask,state,iw(80)
    real(8) :: y(4),s(4),t,target,rw(500)
    if(driver==1)then
      call dlsodes(rhs,4,y,t,target,1,1d-6,1d-8,itask,state,0,rw,500,iw,li,jac,mf)
    else
      call dlsodis(res,add,implicit_jac,4,y,s,t,target,1,1d-6,1d-8,itask,state,0,rw,500,iw,li,mf)
    endif
  end subroutine
end module
program sparse_integer_input
  use sparse_integer_problem
  implicit none
  integer,parameter :: methods(*)=[10,23,21,22,111,112,221,222,311,322,411,422]
  integer :: driver,phase,k,li,mf,iw(80),state,out,first,previous(3),result(3)
  real(8) :: y(4),s(4),t,rw(500),old_y(4)
  call xsetf(0)
  open(newunit=out,file='sparse_integer_input.txt',status='replace')
  do driver=1,2
    do phase=1,2
      do k=1,size(methods)
        mf=methods(k)
        if(driver==1.and.mf>=300.or.driver==2.and.k<=2)cycle
        do li=20,60
          y=[1d0,-2d0,3d0,-4d0];s=-y;t=0;rw=0;iw=0;state=1;calls=0
          if(driver==1)then
            ! All four diagonal entries are absent. The third column is empty.
            iw(31:40)=[1,2,4,4,6,2,4,1,1,3]
          else
            ! The mass pattern contains its diagonal; the Jacobian can omit it.
            iw(31:41)=[1,3,4,5,7,2,1,2,3,1,4]
            iw(42:50)=[1,1,3,3,5,4,1,1,3]
          endif
          if(phase==2)then
            call advance(driver,mf,80,1,state,y,s,t,.15d0,iw,rw)
            if(state/=2)error stop 'baseline failed'
            state=3
          endif
          calls=0
          call advance(driver,mf,li,1,state,y,s,t,.3d0,iw,rw)
          if(state/=2.and.state/=-3)error stop 'unexpected status'
          result=[state,iw(18),calls]
          if(li==20)then
            first=li
          else if(any(result/=previous).or.any(y/=old_y))then
            write(out,'(9(i0,1x),4(es25.17e3,1x))') driver,phase,mf,first,li-1,previous,4,old_y
            first=li
          endif
          previous=result;old_y=y
        enddo
        write(out,'(9(i0,1x),4(es25.17e3,1x))') driver,phase,mf,first,60,previous,4,old_y
      enddo
    enddo
  enddo
  close(out)
end program
