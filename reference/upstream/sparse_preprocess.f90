module sparse_preprocess_case
  implicit none
  integer :: shape
contains
  logical function entry(n,i,j)
    integer :: n,i,j
    select case(shape)
    case(1)
      entry=i==j
    case(2)
      entry=i==j.or.i==1.or.i==mod(2*j+1,n)+1
    case(3)
      entry=.true.
    case default
      entry=i==1
    end select
  end function
  subroutine rhs(n,t,y,f)
    integer :: n,i,j
    double precision :: t,y(n),f(n)
    f=0
    do j=1,n
      do i=1,n
        if(entry(n,i,j))f(i)=f(i)+y(j)
      enddo
    enddo
  end subroutine
  subroutine res(n,t,y,s,r,ires)
    integer :: n,ires
    double precision :: t,y(n),s(n),r(n)
    call rhs(n,t,y,r)
    if(shape/=4)r=r-s
  end subroutine
  subroutine jac(n,t,y,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*),i
    double precision :: t,y(n),col(n)
    do i=1,n
      if(entry(n,i,j))col(i)=1
    enddo
  end subroutine
  subroutine ijac(n,t,y,s,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    double precision :: t,y(n),s(n),col(n)
    call jac(n,t,y,j,ia,ja,col)
  end subroutine
  subroutine add(n,t,y,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    double precision :: t,y(n),col(n)
    if(shape/=4)col(j)=col(j)+1
  end subroutine
end module
program sparse_preprocess
  use sparse_preprocess_case
  implicit none
  integer,parameter :: dims(*)=[1,7,12],last=600
  integer :: i,j,k,n,driver,moss,miter,limit,flag,first,previous(2),result(2),out
  integer :: ia(13),ic(13),ja(144),jc(144),iwk(2400),ij(37),is(34),nz,edges
  double precision :: wr(218),ws(6),wk(1200),y(12),s(12),yh(24),ewt(12),temp(12),saved(12)
  common /dls001/wr,ij
  common /dlss01/ws,is
  !$omp threadprivate(/dls001/, /dlss01/)
  equivalence(wk,iwk)
  open(newunit=out,file='sparse_preprocess.txt',status='replace')
  do k=1,size(dims)
    n=dims(k)
    do shape=1,4
      do driver=1,2
        nz=0
        do j=1,n
          ic(j)=nz+1
          do i=1,n
            if(.not.entry(n,i,j))cycle
            nz=nz+1
            jc(nz)=i
          enddo
          ia(j)=merge(j,1,shape/=4)
          ja(j)=j
        enddo
        ic(n+1)=nz+1
        ia(n+1)=merge(n+1,1,shape/=4)
        call cntnzu(n,ic,jc,edges)
        do miter=1,2
          do moss=0,merge(2,4,driver==1)
            do limit=0,last
              ij=0;is=0;wr=0;ws=0;wk=0
              ij(32)=n;ij(27)=miter
              is(3)=1;is(21)=limit;is(23)=2;is(26)=moss
              y=1;s=0;yh=1;ewt=8;temp=0;saved=0;flag=0
              if(driver==1)then
                call dprep(n,y,yh,saved,ewt,temp,ic,jc,wk,iwk,flag,rhs,jac)
              else
                call dprepi(n,y,s,yh,saved,ewt,temp,ia,ja,ic,jc,wk,iwk,flag,res,ijac,add)
              endif
              result=[flag,is(22)]
              ! For two flags the native length is relative to the supplied capacity.
              if(flag==-1.or.flag==-6)result(2)=result(2)-limit
              if(limit==0)then
                first=0
              else if(any(previous/=result))then
                write(out,'(10(i0,1x))')n,shape,driver,miter,moss,first,limit-1,previous,edges
                first=limit
              endif
              previous=result
            enddo
            write(out,'(10(i0,1x))')n,shape,driver,miter,moss,first,last,previous,edges
          enddo
        enddo
      enddo
    enddo
  enddo
  close(out)
end program
