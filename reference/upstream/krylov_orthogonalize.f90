program orthogonalize
  implicit none
  integer,parameter :: n=4,ll=3,ld=5
  real(8) :: basis(n,ll),orig(n),v(n),first(n),h(ld,ll),length,factor,ddot
  integer :: s,window,i,j
  basis(:,1)=[1d0,1d0,0d0,0d0]/sqrt(2d0)
  basis(:,2)=[1d0,-1d0,2d0,0d0]/sqrt(6d0)
  basis(:,3)=[1d0,-1d0,-1d0,0d0]/sqrt(3d0)
  do s=1,8
    select case(s)
    case(1)
      orig=0d0
    case(2)
      orig=[1d0,-2d0,4d0,-3.125d0]
    case(3)
      orig=basis(:,3)
    case(4)
      orig=basis(:,1)*1d14+basis(:,2)*1d-3
    case(5)
      orig=basis(:,1)*.125d0+basis(:,2)*.5d0+basis(:,3)*.666d0
    case(6)
      orig=[tiny(1d0),-tiny(1d0),tiny(1d0),tiny(1d0)]*1d8
    case(7)
      orig=basis(:,2)*1d90
    case(8)
      ! A small loss of orthogonality accumulates between earlier Krylov vectors.
      basis(:,1)=[1d0,0d0,0d0,0d0]
      basis(:,2)=[2d0**(-50),1d0,0d0,0d0]
      basis(:,3)=[0d0,0d0,1d0,0d0]
      orig=[0d0,1d0,0d0,2d0**(-55)]
    end select
    write(*,'(a,1x,*(es26.17e3,1x))') 'basis',basis
    do window=0,4
      v=orig;first=orig;h=-91d0
      do j=max(1,ll-window+1),ll
        factor=-ddot(n,basis(:,j),1,first,1)
        call daxpy(n,factor,basis(:,j),1,first,1)
      enddo
      call dorthog(v,basis,h,n,ll,ld,window,length)
      write(*,'(3(i0,1x),*(es26.17e3,1x))')s,window,merge(1,0,any(first/=v)),orig,v,length,h(:,ll)
      if(any(h(:,1:ll-1)/=-91d0))error stop 'changed earlier column'
    enddo
  enddo
end program
