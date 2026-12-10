module sparse_problem
  implicit none
  integer :: direction, topol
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
program sparse_changes
  use sparse_problem
  implicit none
  integer, parameter :: capacity=8,methods(*)=[21,112,222,10,23,111,22],caps(*)=[4,3,2,3,4,2,5]
  integer :: n,state,iw(600),i,j,k,phase,pos,mf,out,task,work_file,iwk(3960)
  real(8) :: t,y(capacity),rw(2000),target
  logical :: reduce
  character(len=12) :: arg
  call get_command_argument(1,arg)
  reduce=arg=='--reduce'
  if(reduce)then
    open(newunit=work_file,file='sparse_reduced_work.txt',status='replace')
    open(newunit=out,file='sparse_reductions.txt',status='replace')
  else
    open(newunit=work_file,file='sparse_work.txt',status='replace')
    open(newunit=out,file='sparse_changes.txt',status='replace')
  endif
  do direction=-1,1,2
    n=capacity;state=1;t=0;y=[(dble(i)/3d0,i=1,n)];rw=0;iw=0
    rw(5)=direction*.001d0;iw(6)=5000
    do phase=1,size(methods)
      mf=methods(phase);topol=phase-1;iw(5)=caps(phase);rw(6)=.1d0/phase
      if(reduce.and.phase==2)n=5
      if(reduce.and.phase==6)n=3
      if(phase>1)state=3
      if(mf<100.and.(mod(mf,10)==1.or.mod(mf,10)==2))then
        pos=1
        do j=1,n
          iw(30+j)=pos
          do i=1,n
            if(i==j.or.coupling(i,j)==0.)cycle
            iw(31+n+pos)=i;pos=pos+1
          enddo
        enddo
        iw(31+n)=pos
      endif
      do k=1,3
        task=1;target=direction*(phase*.18d0+k*.02d0)
        if(phase>1.and.k==1)target=t
        if(k==3)then
          task=4;rw(1)=target
        endif
        call dlsodes(rhs,n,y,t,target,1,1d-7,1d-10,task,state,1,rw,2000,iw,600,jac,mf)
        if(state/=2)then
          print *,direction,phase,k,state
          error stop 'sparse continuation failed'
        endif
        if(mod(mf,10)==1.or.mod(mf,10)==2)then
          iwk=transfer(rw(21:),iwk)
          write(work_file,'(*(i0,1x))') direction,phase,k,n,iw(17:18),iw(22:24), &
            iwk(iw(23):iw(23)+n),iwk(iw(24):iw(24)+iw(19)-1)
        else
          write(work_file,'(*(i0,1x))') direction,phase,k,n,iw(17:18),iw(22)
        endif
        write(out,'(7(i0,1x),12(es25.17e3,1x),10(i0,1x))') direction,phase,k,mf,n,task,state, &
          t,y,rw(11:13),iw(11:15),iw(19:21),iw(25:26)
      enddo
    enddo
  enddo
  close(out)
  close(work_file)
end program
