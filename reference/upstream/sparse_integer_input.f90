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
  subroutine advance(driver,mf,li,itask,state,y,s,t,target,iw,rw,real_length,equations,options)
    integer :: driver,mf,li,itask,state,iw(80),lr,n,opt
    integer,optional :: real_length,equations,options
    real(8) :: y(4),s(4),t,target,rw(500)
    lr=500;n=4;opt=0
    if(present(real_length))lr=real_length
    if(present(equations))n=equations
    if(present(options))opt=options
    if(driver==1)then
      call dlsodes(rhs,n,y,t,target,1,1d-6,1d-8,itask,state,opt,rw,lr,iw,li,jac,mf)
    else
      call dlsodis(res,add,implicit_jac,n,y,s,t,target,1,1d-6,1d-8,itask,state,opt,rw,lr,iw,li,mf)
    endif
  end subroutine
  subroutine real_workspace()
    integer,parameter :: methods(*)=[10,23,21,22,111,112,221,222,311,322,411,422],last=200
    integer :: driver,phase,k,lr,mf,iw(80),state,out,first,previous(3),result(3),n,short_length
    real(8) :: y(4),s(4),t,rw(500),old_y(4)
    open(newunit=out,file='sparse_real_workspace.txt',status='replace')
    do driver=1,2
      do phase=0,4
        if(driver==1.and.phase==0)cycle
        do k=1,size(methods)
          mf=methods(k)
          if(driver==1.and.mf>=300.or.driver==2.and.k<=2)cycle
          do lr=20,last
            y=[1d0,-2d0,3d0,-4d0];s=-y;t=0;rw=0;iw=0;state=1;calls=0;n=4
            if(driver==1)then
              iw(31:40)=[1,2,4,4,6,2,4,1,1,3]
            else
              iw(31:41)=[1,3,4,5,7,2,1,2,3,1,4]
              iw(42:50)=[1,1,3,3,5,4,1,1,3]
            endif
            if(phase==2.or.phase==3)then
              call advance(driver,mf,80,1,state,y,s,t,.15d0,iw,rw)
              if(state/=2)error stop 'baseline failed'
              state=3
            endif
            if(phase==0)state=0
            if(phase>=3)then
              iw(5:7)=[2,0,0];rw(5:8)=0
            endif
            if(phase==3)then
              n=2
              if(driver==1)then
                iw(31:35)=[1,2,3,2,1]
              else
                iw(31:40)=[1,2,3,1,2,1,2,3,2,1]
              endif
            endif
            calls=0
            call advance(driver,mf,80,1,state,y,s,t,.3d0,iw,rw,lr,n,merge(1,0,phase>=3))
            if(state/=2.and.state/=-3)error stop 'unexpected state'
            result=[state,iw(17),merge(calls,0,state==-3)]
            if(lr==20)then
              first=20
            else if(any(previous/=result).or.(state==2.and.any(old_y(:n)/=y(:n))))then
              write(out,'(8(i0,1x),4(es25.17e3,1x))')driver,phase,mf,first,lr-1,previous,old_y(:merge(n,0,previous(1)==2))
              first=lr
            endif
            previous=result;old_y=y
          enddo
          write(out,'(8(i0,1x),4(es25.17e3,1x))')driver,phase,mf,first,last,previous,old_y(:n)
          if(state/=2)error stop 'final allocation too small'
          if(phase==2)then
            y=[1d0,-2d0,3d0,-4d0];s=-y;t=0;rw=0;state=1
            call advance(driver,mf,80,1,state,y,s,t,.15d0,iw,rw)
            if(state/=2)error stop 'retry baseline failed'
            state=3
            call advance(driver,mf,80,1,state,y,s,t,.3d0,iw,rw,20)
            if(state/=-3)error stop 'expected short allocation'
            short_length=iw(17)
            state=3
            call advance(driver,mf,80,1,state,y,s,t,.3d0,iw,rw)
            if(state/=2)error stop 'retry failed'
            write(out,'(a,1x,4(i0,1x),4(es25.17e3,1x))')'retry',driver,mf,20,short_length,y
          endif
        enddo
      enddo
    enddo
    close(out)
  end subroutine
  subroutine combined_workspace(messages)
    logical, intent(in) :: messages
    integer,parameter :: methods(*)=[10,23,21,22,111,112,221,222,311,322,411,422]
    integer :: driver,phase,k,mf,iw(80),state,out,first,previous(5),result(5),n,lr,li,idx,budgets(6),short
    real(8) :: y(4),s(4),t,rw(500),old_y(4)
    character(120) :: message
    open(newunit=out,file='sparse_combined_workspace.txt',status='replace')
    open(unit=77,status='scratch')
    call xsetun(77)
    call xsetf(1)
    do driver=1,2
      do phase=0,4
        if(driver==1.and.phase==0)cycle
        do k=1,size(methods)
          mf=methods(k)
          if(driver==1.and.mf>=300.or.driver==2.and.k<=2)cycle
          budgets(1)=20
          do idx=1,size(budgets)
            lr=budgets(idx)
            do li=20,55
              y=[1d0,-2d0,3d0,-4d0];s=-y;t=0;rw=0;iw=0;state=1;n=4
              if(driver==1)then
                iw(31:40)=[1,2,4,4,6,2,4,1,1,3]
              else
                iw(31:41)=[1,3,4,5,7,2,1,2,3,1,4]
                iw(42:50)=[1,1,3,3,5,4,1,1,3]
              endif
              if(phase==2.or.phase==3)then
                call advance(driver,mf,80,1,state,y,s,t,.15d0,iw,rw)
                if(state/=2)error stop 'baseline failed'
                state=3
              endif
              if(phase==0)state=0
              if(phase>=3)then
                iw(5:7)=[2,0,0];rw(5:8)=0
              endif
              if(phase==3)then
                n=2
                if(driver==1)then
                  iw(31:35)=[1,2,3,2,1]
                else
                  iw(31:40)=[1,2,3,1,2,1,2,3,2,1]
                endif
              endif
              calls=0;short=0
              rewind(77)
              call advance(driver,mf,li,1,state,y,s,t,.3d0,iw,rw,lr,n,merge(1,0,phase>=3))
              if(state==-3.and.messages)then
                rewind(77)
                read(77,'(a)')message
                if(index(message,'RWORK')/=0)then
                  short=1
                else if(index(message,'IWORK')/=0)then
                  short=2
                else
                  write(*,*)message
                  error stop 'unexpected workspace diagnostic'
                endif
              else if(state==-3)then
                short=-1
              else if(state/=2)then
                error stop 'unexpected solver return'
              endif
              if(idx==1.and.li==20)budgets(2:6)=[iw(17)-1,iw(17),iw(17)+8,iw(17)+25,200]
              result=[state,short,iw(17),iw(18),merge(calls,0,state==-3)]
              if(li==20)then
                first=li
              else if(any(previous/=result).or.(state==2.and.any(old_y(:n)/=y(:n))))then
                write(out,'(10(i0,1x),i0,4(1x,es25.17e3))')driver,phase,mf,lr,first,li-1,previous, &
                  old_y(:merge(n,0,previous(1)==2))
                first=li
              endif
              previous=result;old_y=y
            enddo
            write(out,'(10(i0,1x),i0,4(1x,es25.17e3))')driver,phase,mf,lr,first,55,previous,old_y(:merge(n,0,previous(1)==2))
          enddo
        enddo
      enddo
    enddo
    close(out)
    close(77)
  end subroutine
end module
program sparse_integer_input
  use sparse_integer_problem
  implicit none
  integer,parameter :: methods(*)=[10,23,21,22,111,112,221,222,311,322,411,422]
  integer :: driver,phase,k,li,mf,iw(80),state,out,first,previous(3),result(3)
  real(8) :: y(4),s(4),t,rw(500),old_y(4)
  character(20) :: arg
  call xsetf(0)
  call get_command_argument(1,arg)
  if(arg=='--combined'.or.arg=='--combined-quiet')then
    call combined_workspace(arg=='--combined')
    stop
  endif
  if(arg=='--real')then
    call real_workspace()
    stop
  endif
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
