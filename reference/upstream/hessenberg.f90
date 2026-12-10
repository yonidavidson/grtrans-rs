program hessenberg
  implicit none
  integer,parameter :: maxn=6,ld=maxn+3
  integer :: mode,kind,scenario,n,k,i,j,job,info,ip(maxn+2)
  real(8) :: a(ld,maxn),orig(ld,maxn),q(2*(maxn+2)),b(maxn+3)
  do kind=1,2
    do scenario=1,5
      orig=-77d0
      do j=1,maxn
        do i=1,maxn+kind-1
          orig(i,j)=0d0
          if(i<=j+1) orig(i,j)=dble(mod(13*i+19*j+i*j,31)-15)/8d0
        enddo
        select case(scenario)
        case(1)
          orig(j,j)=orig(j,j)+8d0
        case(2)
          orig(j+1,j)=(-1d0)**j*4d0
        case(3)
          orig(j,j)=(-1d0)**j*3d0
          orig(j+1,j)=3d0
        case(4)
          orig(j+1,j)=0d0
          if(mod(j,2)==1)orig(j,j)=0d0
        case(5)
          if(j==maxn)orig(1:maxn+1,j)=0d0
        end select
      enddo
      do mode=1,2
        a=orig;q=-921d0;ip=-33
        do n=1,maxn
          if(mode==1)then
            a=orig;q=-921d0;ip=-33
          endif
          job=mode
          if(n==1)job=1
          do i=1,size(b)
            b(i)=(-1d0)**i*dble(7*i+3*n)/8d0
          enddo
          if(kind==1)then
            call dhefa(a,ld,n,ip,info,job)
            if(info==0.and.all([(a(i,i)/=0d0,i=1,n)]))call dhesl(a,ld,n,ip,b)
          else
            call dheqr(a,ld,n,q,info,job)
            if(info==0.and.all([(a(i,i)/=0d0,i=1,n)]))call dhels(a,ld,n,q,b)
          endif
          write(*,'(5(i0,1x))')kind,scenario,mode,n,info
          do j=1,n
            write(*,'(*(g0.17,1x))') a(1:n+kind-1,j)
          enddo
          if(kind==1)then
            write(*,'(*(i0,1x))')ip(1:n)
            if(any(ip(n+1:)/=-33))error stop 'pivot padding'
          else
            write(*,'(*(g0.17,1x))')q(1:2*n)
            if(any(q(2*n+1:)/=-921d0))error stop 'rotation padding'
          endif
          write(*,'(*(g0.17,1x))')b(1:n+kind-1)
          do j=1,n
            if(any(a(n+kind:ld,j)/=orig(n+kind:ld,j)))error stop 'matrix padding'
          enddo
        enddo
      enddo
    enddo
  enddo
end program
