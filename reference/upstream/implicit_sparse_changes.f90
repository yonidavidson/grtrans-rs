module sparse_problem
  implicit none
  integer :: direction, topol, seed_file
  logical :: capture = .false.
  real(8) :: expected_s(8)
contains
  real(8) function coupling(i,j) result(v)
    integer :: i,j
    v=0.
    if(i==j)then
      v=-dble(i*i)/3d0
    else if(mod(3*i+5*j+i*j+topol,7)<2)then
      v=dble(mod(3*i+j,5)+1)/8d0
    endif
    v=v*direction
  end function
  real(8) function mass(i,j) result(v)
    integer :: i,j
    v=0.
    if(i==j)then
      v=1.+i/16d0
    else if(i==j+1.and.mod(i+topol,3)==0)then
      v=.0625d0
    endif
  end function
  subroutine residual(n,t,y,s,r,ires)
    integer :: n,ires,i,j
    real(8) :: t,y(n),s(n),r(n)
    if(capture)then
      write(seed_file,'(4(i0,1x),*(es25.17e3,1x))') direction,topol+1,n,ires,t,y,s,expected_s(:n)
      capture=.false.
    endif
    do i=1,n
      r(i)=0.
      do j=1,n
        r(i)=r(i)+coupling(i,j)*y(j)-mass(i,j)*s(j)
      enddo
    enddo
  end subroutine
  subroutine add_column(n,t,y,j,ian,jan,col)
    integer :: n,j,ian(*),jan(*),i
    real(8) :: t,y(n),col(n)
    do i=1,n
      col(i)=col(i)+mass(i,j)
    enddo
  end subroutine
  subroutine jac(n,t,y,s,j,ian,jan,col)
    integer :: n,j,ian(*),jan(*),i
    real(8) :: t,y(n),s(n),col(n)
    do i=1,n
      col(i)=coupling(i,j)
    enddo
  end subroutine
end module
program implicit_sparse_changes
  use sparse_problem
  implicit none
  integer, parameter :: capacity=8,methods(*)=[21,112,222,311,422,221,22],caps(*)=[4,3,2,3,4,2,5]
  integer :: n,state,iw(600),i,j,k,phase,pos,mf,out,task,addr,work_file,iwk(3960)
  real(8) :: t,y(capacity),s(capacity),rw(2000),target
  logical :: reduce
  character(len=12) :: arg
  call get_command_argument(1,arg)
  reduce=arg=='--reduce'
  if(reduce)then
    open(newunit=work_file,file='implicit_sparse_reduced_work.txt',status='replace')
    open(newunit=seed_file,file='implicit_sparse_reduced_seeds.txt',status='replace')
    open(newunit=out,file='implicit_sparse_reductions.txt',status='replace')
  else
    open(newunit=work_file,file='implicit_sparse_work.txt',status='replace')
    open(newunit=seed_file,file='implicit_sparse_seeds.txt',status='replace')
    open(newunit=out,file='implicit_sparse_changes.txt',status='replace')
  endif
  do direction=-1,1,2
    n=capacity;state=0;t=0;s=0;y=[(dble(i)/3d0,i=1,n)];rw=0;iw=0
    rw(5)=direction*.001d0;iw(6)=5000
    do phase=1,size(methods)
      mf=methods(phase);topol=phase-1;iw(5)=caps(phase);rw(6)=.1d0/phase
      if(reduce.and.phase==2)n=5
      if(reduce.and.phase==6)n=3
      if(phase>1)then
        state=3
        ! DLSODIS documents YH as NYH (the original NEQ) by NQCUR+1.
        expected_s(:n)=rw(iw(22)+capacity:iw(22)+capacity+n-1)
        capture=mf>=100
      endif
      if(mf<100.or.mf>=300)then
        pos=1
        do j=1,n
          iw(30+j)=pos
          do i=1,n
            if(mass(i,j)==0.)cycle
            iw(31+n+pos)=i;pos=pos+1
          enddo
        enddo
        iw(31+n)=pos;addr=31+n+pos
        if(mf<100)then
          pos=1
          do j=1,n
            iw(addr+j-1)=pos
            do i=1,n
              if(coupling(i,j)==0.)cycle
              iw(addr+n+pos)=i;pos=pos+1
            enddo
          enddo
          iw(addr+n)=pos
        endif
      endif
      do k=1,3
        task=1;target=direction*(phase*.18d0+k*.02d0)
        if(phase>1.and.k==1)target=t
        if(k==3)then
          task=4;rw(1)=target
        endif
        call dlsodis(residual,add_column,jac,n,y,s,t,target,1,1d-7,1d-10,task,state,1,rw,2000,iw,600,mf)
        if(state/=2)then
          print *,direction,phase,k,state
          error stop 'sparse continuation failed'
        endif
        ! IAN and JAN are integer views of the matrix workspace at RWORK(21).
        iwk=transfer(rw(21:),iwk)
        write(work_file,'(*(i0,1x))') direction,phase,k,n,iw(17:18),iw(22:24), &
          iwk(iw(23):iw(23)+n),iwk(iw(24):iw(24)+iw(19)-1)
        write(out,'(7(i0,1x),12(es25.17e3,1x),10(i0,1x))') direction,phase,k,mf,n,task,state, &
          t,y,rw(11:13),iw(11:15),iw(19:21),iw(25:26)
      enddo
    enddo
  enddo
  close(out)
  close(seed_file)
  close(work_file)
end program
