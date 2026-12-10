! All CDRV paths, symbolic/numeric storage boundaries, ESP and singular pivots.
program yale_driver
  implicit none
  integer,parameter :: n=8,maxsp=180
  integer :: iw(2*maxsp),ia(n+1),ja(n*n),ja0(n*n),r(n),c(n),ic(n),r0(n)
  integer :: i,j,k,seed,words,flag,esp,path,nz,unit,step
  double precision :: w(maxsp),a(n*n),a0(n*n),rhs(n),z(n)
  equivalence(iw,w)
  open(newunit=unit,file='yale_driver.txt',status='replace')
  do seed=0,7
    do i=1,n
      r0(i)=i
      c(i)=i
      if(seed==2.or.seed==6) then
        r0(i)=1+mod(i+2,n)
        c(i)=n+1-i
      endif
      ic(c(i))=i
    enddo
    nz=0
    do i=1,n
      ia(i)=nz+1
      do j=1,n
        if(seed==5.and.i==3) cycle
        if(seed==0.and.i/=j) cycle
        if(seed==1.and.abs(i-j)>1) cycle
        if((seed==2.or.seed==6).and.r0(ic(j))/=i.and.mod(i*j+2*i+j,5)>1) cycle
        if(seed==4.and.i/=j) cycle
        nz=nz+1
        ja0(nz)=j
        a0(nz)=(3*i-4*j+seed)/31d0
        if(r0(ic(j))==i) a0(nz)=a0(nz)+6d0
        if(seed==4.and.i==5) a0(nz)=0
        if(seed>=6.and.i==2.and.j==2) then
          nz=nz+1
          ja0(nz)=j
          a0(nz)=1
        endif
      enddo
    enddo
    ia(n+1)=nz+1
    call integers('case',[seed])
    call integers('r',r0)
    call integers('c',c)
    call integers('ia',ia)
    call integers('ja',ja0(:nz))
    call reals('a',a0(:nz))
    do i=1,n
      rhs(i)=i/9d0
    enddo
    call reals('rhs',rhs)
    do path=1,5,4
      do words=0,maxsp
        iw=0
        ja=ja0
        a=a0
        r=r0
        flag=0
        esp=-9999
        call cdrv(n,r,c,ic,ia,ja,a,rhs,z,words,iw,w,esp,path,flag)
        call integers('probe',[path,words,esp,flag])
      enddo
    enddo
    if(flag/=0.or.seed==4) cycle
    r=r0
    ja=ja0
    a=a0
    do step=1,6
      select case(step)
      case(1)
        path=5
      case(2)
        path=2
      case(3,6)
        path=3
      case(4)
        path=4
      case(5)
        path=1
        a(:nz)=a(:nz)*1.25d0
      end select
      flag=0
      call cdrv(n,r,c,ic,ia,ja,a,rhs,z,maxsp,iw,w,esp,path,flag)
      call integers('reuse',[path,maxsp,esp,flag])
      if(flag/=0) stop 1
      if(path/=5) call reals('solution',z)
      rhs=rhs+0.25d0
    enddo
  enddo
  close(unit)
contains
  subroutine integers(label,data)
    character(*) :: label
    integer :: data(:)
    write(unit,'(a,*(1x,i0))') label,data
  end subroutine
  subroutine reals(label,data)
    character(*) :: label
    double precision :: data(:)
    write(unit,'(a,*(1x,es24.16e3))') label,data
  end subroutine
end program
