! Exercise DDECBT in place, then solve via both standalone and packed interfaces.
program ode_block_factors
  implicit none
  integer :: m,n,seed,i,j,k,idx,pass,words,eq,singular,ier,u
  integer,allocatable :: ip(:),iwm(:)
  real(8),allocatable :: a(:),b(:),c(:),x(:),y(:),wm(:),tmp(:)
  open(newunit=u,file='ode_block_factors.txt',status='replace')
  do seed=0,13
    m=1+mod(seed,4)
    n=4+mod(seed,3)
    if(seed==12)m=0
    if(seed==13)n=3
    words=m*m*n
    eq=m*n
    allocate(a(words),b(words),c(words),ip(eq),x(eq),y(eq),wm(2+3*words),iwm(20+eq),tmp(eq))
    singular=0
    if(seed>=8 .and. seed<=10) singular=seed-7
    if(seed==11) singular=n
    do k=1,n
      do j=1,m
        do i=1,m
          idx=i+m*(j-1)+m*m*(k-1)
          a(idx)=(mod(5*i+7*j+k+seed,15)-7)/32d0
          if(i==1+mod(j,m)) a(idx)=a(idx)+3d0
          b(idx)=(mod(3*i+5*j+7*k,11)-5)/16d0
          c(idx)=(mod(7*i+3*j+2*k,13)-6)/32d0
          if(k==singular) then
            a(idx)=0d0
            b(idx)=0d0
            c(idx)=0d0
          endif
        enddo
      enddo
    enddo
    ip=999
    write(u,'(a,3(1x,i0))') 'case',seed,m,n
    call row('a',a)
    call row('b',b)
    call row('c',c)
    call ddecbt(m,n,a,b,c,ip,ier)
    write(u,'(a,1x,i0)') 'status',ier
    write(u,'(a,*(1x,i0))') 'pivots',ip
    call row('da',a)
    call row('db',b)
    call row('dc',c)
    if(ier==0) then
      wm=[-987d0,654d0,a,b,c]
      iwm=-99
      iwm(1:2)=[m,n]
      iwm(21:)=ip
      do pass=1,2
        do i=1,eq
          x(i)=(mod(3*i+7*pass,19)-9)/8d0
        enddo
        call row('rhs',x)
        y=x
        call dsolbt(m,n,a,b,c,x,ip)
        call dslsbt(wm,iwm,y,tmp)
        if(any(y/=x)) error stop 'native solver interfaces disagree'
        call row('solution',x)
      enddo
    endif
    deallocate(a,b,c,ip,x,y,wm,iwm,tmp)
  enddo
contains
  subroutine row(label,v)
    character(*),intent(in)::label
    real(8),intent(in)::v(:)
    write(u,'(a,*(1x,es24.16e3))') label,v
  end subroutine
end program
