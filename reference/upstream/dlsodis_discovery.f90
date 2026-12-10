! Compare the first residual with the original DLSODIS, and later residuals
! with the two branches corrected by dprepi-residual-return.patch.
module discovery_callbacks
  implicit none
  integer :: calls, fail_at, reason, purpose
contains
  subroutine res(n,t,y,s,r,ires)
    integer :: n,ires
    double precision :: t,y(n),s(n),r(n)
    calls=calls+1
    purpose=ires
    r=-y-s
    if(calls==fail_at)ires=reason
  end subroutine
  subroutine add(n,t,y,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    double precision :: t,y(n),col(n)
    col(j)=col(j)+1
  end subroutine
  subroutine jac(n,t,y,s,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    double precision :: t,y(n),s(n),col(n)
    col(j)=-1
  end subroutine
  ! Call only the preprocessing routine so its untouched output can be
  ! inspected without passing an incomplete matrix to the original solver.
  subroutine inspect_original_columns()
    integer :: common_i(37),sparse_i(34),iwk(1000),ia(5),ja(4),flag,moss,hit
    double precision :: common_r(218),sparse_r(6),wk(500),y(4),s(4),yh(8),saved(4),w(4),temp(4)
    common /dls001/common_r,common_i
    common /dlss01/sparse_r,sparse_i
    !$omp threadprivate(/dls001/, /dlss01/)
    equivalence(wk,iwk)
    ia=[1,2,3,4,5];ja=[1,2,3,4]
    do moss=2,4,2
      do hit=2,5
        do reason=2,3
          common_i=0;sparse_i=0;common_r=0;sparse_r=0;wk=0
          common_i(32)=4;common_i(27)=2
          sparse_i(3)=1;sparse_i(21)=500;sparse_i(22)=-123;sparse_i(23)=2;sparse_i(26)=moss
          calls=0;fail_at=hit;flag=0;y=1;s=0;yh=1;w=8
          call dprepi(4,y,s,yh,saved,w,temp,ia,ja,ia,ja,wk,iwk,flag,res,jac,add)
          if(flag/=0.or.sparse_i(22)/=-123.or.calls/=hit)error stop 'original control flow changed'
        enddo
      enddo
    enddo
  end subroutine
end module

program dlsodis_discovery
  use discovery_callbacks
  implicit none
  integer :: phase,moss,meth,iter,mf,n,hit,first,last,state,iw(80),opt
  double precision :: y(4),s(4),t,rw(500)
  character(12) :: mode
  call get_command_argument(1,mode)
  if(mode=='inspect')then
    call inspect_original_columns()
    stop
  endif
  if(mode/='base'.and.mode/='columns')error stop 'choose base or columns'
  do phase=0,3 ! initial derivative computed, supplied, continuation, reduction
    do meth=1,2
      do moss=1,4
        iter=1+mod(moss+1,2)
        mf=moss*100+meth*10+iter
        n=merge(2,4,phase==3)
        first=1
        last=1
        if(mode=='columns')then
          if(iter/=2)cycle
          first=2
          last=n+1
        endif
        do hit=first,last
          do reason=2,3
            calls=0;fail_at=0;state=1;t=0;iw=0;rw=0;opt=0
            iw(31:39)=[1,2,3,4,5,1,2,3,4]
            y=[1d0,-2d0,3d0,-4d0];s=-y
            if(phase>=2)then
              call dlsodis(res,add,jac,4,y,s,t,.15d0,1,1d-6,1d-8,1,state,opt,rw,500,iw,80,mf)
              if(state/=2)error stop 'baseline'
              state=3
              if(n==2)then
                iw(31:35)=[1,2,3,1,2]
                opt=1;iw(5)=2
              endif
            else if(phase==0)then
              state=0
            endif
            calls=0;fail_at=hit
            call dlsodis(res,add,jac,n,y,s,t,.3d0,1,1d-6,1d-8,1,state,opt,rw,500,iw,80,mf)
            if(state/=-3.or.calls/=hit)error stop 'failure missing'
            write(*,'(10(i0,1x))')phase,mf,n,hit,reason,state,iw(17),iw(18),calls,purpose
          enddo
        enddo
      enddo
    enddo
  enddo
end program
