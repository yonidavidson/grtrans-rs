! Link to opkda2.f at c76cb11 and capture standard output.
program odepack_linpack
  implicit none
  integer :: n,ml,mu,kase
  do n=1,7,2
    do ml=0,min(2,n-1)
      do mu=0,min(2,n-1)
        do kase=0,2
          call compare(n,ml,mu,kase,.false.)
          call compare(n,ml,mu,kase,.true.)
        enddo
      enddo
    enddo
  enddo
contains
  subroutine compare(n,ml,mu,kase,banded)
    integer,intent(in) :: n,ml,mu,kase
    logical,intent(in) :: banded
    real(8),allocatable :: a(:,:),b(:)
    integer,allocatable :: ip(:)
    integer :: lda,i,j,row,info,job
    real(8) :: v
    lda=2+merge(2*ml+mu+1,n,banded)
    allocate(a(lda,n),ip(n),b(n+2))
    a=-73d0
    do j=1,n
      do i=1,n
        if(i-j>ml.or.j-i>mu)then
          if(banded)cycle
          v=0d0
        else
          v=(mod(7*i+5*j,17)-8)*.125d0
          if(i==j)v=v+3d0
          if(kase==1.and.i==j.and.i<n.and.ml>0)v=.0625d0
          if(kase==2.and.(j==1.or.j==n))v=0d0
        endif
        row=merge(ml+mu+1+i-j,i,banded)
        a(row,j)=v
      enddo
    enddo
    write(*,'(a,6(1x,i0))')'matrix',merge(1,0,banded),n,lda,ml,mu,kase
    call write_values(reshape(a,[size(a)]))
    if(banded)then
      call dgbfa(a,lda,n,ml,mu,ip,info)
    else
      call dgefa(a,lda,n,ip,info)
    endif
    write(*,'(*(i0,1x))')info,ip
    call write_values(reshape(a,[size(a)]))
    if(info/=0)return
    do job=0,1
      b=[((i-3)*.125d0+.0625d0,i=1,n+2)]
      if(banded)then
        call dgbsl(a,lda,n,ml,mu,ip,b,job)
      else
        call dgesl(a,lda,n,ip,b,job)
      endif
      call write_values(b)
    enddo
  end subroutine
  subroutine write_values(v)
    real(8),intent(in) :: v(:)
    character(32) :: word
    integer :: k,j
    do k=1,size(v)
      ! Input and padding have short exact representations.
      if(v(k)==anint(v(k)).and.abs(v(k))<1d8)then
        write(word,'(i0)')nint(v(k))
      else
        write(word,'(g0.17)')v(k)
        if(index(word,'E')==0 .and. index(word,'.')>0)then
          j=verify(trim(word),'0',back=.true.)
          word=word(:j)
        endif
      endif
      if(k>1)write(*,'(a)',advance='no')' '
      write(*,'(a)',advance='no')trim(word)
    enddo
    write(*,*)
  end subroutine
end program
