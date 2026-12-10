! Independent Yale row/column permutations, symbolic reuse and transposed solves.
program sparse_permutations
  implicit none
  integer,parameter :: n=7,nsp=2048
  integer :: r(n),c(n),ic(n),ir(n),ia(n+1),ja(n*n),iw(2*nsp),p(n+1),jar(n)
  integer :: i,j,k,nz,u,seed,flag,esp,path
  real(8) :: a(n*n),b(n),x(n),work(nsp),ar(n)
  equivalence(iw,work)
  open(newunit=u,file='sparse_permutations.txt',status='replace')
  do seed=0,6
    do k=1,n
      r(k)=1+mod(2*(k-1)+seed,n)
      c(k)=1+mod(3*(k-1)+2*seed,n)
      ir(r(k))=k
      ic(c(k))=k
      b(k)=(k+2d0*seed)/13d0
    enddo
    nz=0
    ia(1)=1
    do i=1,n
      do j=n,1,-1
        if (i/=j.and.ir(i)/=ic(j).and.mod(2*i+3*j+seed,5)>1) cycle
        nz=nz+1
        ja(nz)=j
        a(nz)=(i*3-j*4+seed)/31d0
        if(ir(i)==ic(j)) a(nz)=a(nz)+8d0
      enddo
      ia(i+1)=nz+1
    enddo
    write(u,'(a,*(1x,i0))') 'case',seed,r,c
    write(u,'(a,*(1x,i0))') 'ia',ia
    write(u,'(a,*(1x,i0))') 'ja',ja(:nz)
    call row('a',a(:nz))
    call row('rhs',b)
    flag=0
    call nroc(n,ic,ia,ja,a,jar,ar,p,flag)
    if(flag/=0) stop 1
    write(u,'(a,*(1x,i0))') 'ja_sorted',ja(:nz)
    call row('a_sorted',a(:nz))
    do k=1,6
      select case(k)
      case(1)
        path=5
      case(2)
        path=1
      case(3,5)
        path=3
      case(4)
        path=2
        a(:nz)=a(:nz)*1.25d0
      case(6)
        path=4
      end select
      call cdrv(n,r,c,ic,ia,ja,a,b,x,nsp,iw,work,esp,path,flag)
      if(flag/=0) stop 2
      if(k==1) then
        write(u,'(a,*(1x,i0))') 'fill',iw(2*n+2+n)-iw(2*n+2), iw(1+n)-iw(1)
      else
        call row('solve',x)
      endif
      b=b+0.125d0
    enddo
  enddo
  ! NROC uses n+k for duplicates. Rows preceding k have already been reordered.
  ia(1:3)=[1,3,5]
  ja(1:4)=[1,2,2,2]
  a(1:4)=[7d0,6d0,5d0,4d0]
  call nroc(2,[2,1],ia,ja,a,jar,ar,p,flag)
  write(u,'(a,*(1x,i0))') 'duplicate',flag,ja(1:4)
  call row('duplicate_values',a(1:4))
  close(u)
contains
  subroutine row(name,v)
    character(*),intent(in)::name
    real(8),intent(in)::v(:)
    write(u,'(a,*(1x,es24.16e3))') name,v
  end subroutine
end program
