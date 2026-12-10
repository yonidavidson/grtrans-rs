! Full endpoint couplings and row pivoting inside diagonal blocks.
module block_problem
  implicit none
  integer :: dir,block_size,block_count
contains
  real(8) function mass_entry(i,j) result(v)
    integer :: i,j,r,c,bi,bj,p
    bi=(i-1)/block_size;bj=(j-1)/block_size
    r=mod(i-1,block_size);c=mod(j-1,block_size)
    v=0
    if(abs(bi-bj)>1 .and. .not.(bi==0.and.bj==2) .and. .not.(bi==block_count-1.and.bj==block_count-3)) return
    p=r
    if(block_size>1.and.r<2)p=1-r
    v=dble(mod(3*i+2*j,11)-5)/128d0
    if(bi==bj.and.p==c)v=v+2d0
  end function
  subroutine res(n,t,y,s,r,ires)
    integer :: n,ires,i,j
    real(8) :: t,y(n),s(n),r(n)
    do i=1,n
      r(i)=0d0
      do j=1,n
        r(i)=r(i)-mass_entry(i,j)*(s(j)+dir*(1d0+j/8d0)*y(j))
      enddo
    enddo
  end subroutine
  subroutine fill(m,b,pa,pb,pc,isjac)
    integer :: m,b,bi,bj,r,c,i,j
    logical :: isjac
    real(8) :: pa(m,m,b),pb(m,m,b),pc(m,m,b),v
    do bi=1,b
      do bj=max(1,min(bi-1,b-2)),min(b,max(3,bi+1))
        do c=1,m
          do r=1,m
            i=(bi-1)*m+r;j=(bj-1)*m+c;v=mass_entry(i,j)
            if(isjac)v=-v*dir*(1d0+j/8d0)
            if(bi==bj)then
              pa(r,c,bi)=pa(r,c,bi)+v
            else if(bj==bi+1.or.(bi==b.and.bj==b-2))then
              pb(r,c,bi)=pb(r,c,bi)+v
            else
              pc(r,c,bi)=pc(r,c,bi)+v
            endif
          enddo
        enddo
      enddo
    enddo
  end subroutine
  subroutine mass(n,t,y,m,b,pa,pb,pc)
    integer :: n,m,b
    real(8) :: t,y(n),pa(m,m,b),pb(m,m,b),pc(m,m,b)
    call fill(m,b,pa,pb,pc,.false.)
  end subroutine
  subroutine jac(n,t,y,s,m,b,pa,pb,pc)
    integer :: n,m,b
    real(8) :: t,y(n),s(n),pa(m,m,b),pb(m,m,b),pc(m,m,b)
    call fill(m,b,pa,pb,pc,.true.)
  end subroutine
end module
program block_reference
  use block_problem
  implicit none
  integer :: n,initial,iw(100),mf,method,mode,k,j,state
  real(8) :: y(12),s(12),t,rw(1000),targets(3),rt,at
  targets=[.08d0,.6d0,1.4d0];rt=1d-7;at=1d-9
  do block_size=1,3
    block_count=4
    if(block_size==2)block_count=5
    n=block_count*block_size
    do dir=-1,1,2
      do initial=0,1
        do method=1,2
          do mode=1,2
            mf=10*method+mode;state=initial;rw=0;iw=0;t=0.
            iw(1)=block_size;iw(2)=block_count
            do j=1,n
              y(j)=j/4d0;s(j)=-dir*(1d0+j/8d0)*y(j)
            enddo
            do k=1,3
              call dlsoibt(res,mass,jac,n,y,s,t,dir*targets(k),1,rt,at,1,state,0,rw,1000,iw,100,mf)
              if(state/=2)stop 1
              write(*,'(5I4,*(ES25.16E3))')block_size,dir,initial,mf,k,t,y(:n),dble(iw(11:15))
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
end program
