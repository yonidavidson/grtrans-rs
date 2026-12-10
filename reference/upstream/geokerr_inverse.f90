! Invert polar motion to solve for radius; retain the working values between endpoints.
program geokerr_inverse
  implicit none
  integer :: k,ip
  do ip=0,1
    do k=1,19
      call run(k,ip==1)
    enddo
  enddo
contains
  subroutine run(k,pht)
    integer,intent(in) :: k
    logical,intent(in) :: pht
    integer :: i,tpm,tpr,ncase
    real(8) :: u0,uf,mu0,muf,a,l,q2,su,sm,imu,h1,u1,u2,u3,u4,rf0,rf1,rm1,rm2,rm3,iu0,im1,im3
    real(8) :: start,ufin,anchor,ur(4),mr(4),dr(4),phi(4),affine(4)
    integer :: tms(4),trs(4),ns
    a=0d0;l=0d0;q2=36d0;u0=.01d0;mu0=.2d0;sm=-1d0;su=1d0;tpm=0;tpr=0;uf=.025d0
    select case(k)
    case(1)
    case(2)
      u0=.47d0;su=-1d0
    case(3)
      u0=.32d0
    case(4)
      u0=.32d0;su=-1d0
    case(5)
      q2=26d0
    case(6)
      q2=27d0
    case(7)
      q2=27d0;u0=.4d0;uf=.38d0
    case(8)
      a=.9d0;l=6d0;q2=4d0
    case(9)
      a=.9d0;l=6d0;q2=4d0;u0=.55d0;su=-1d0
    case(10)
      a=.9d0;l=6d0;q2=4d0;u0=.32d0
    case(11)
      a=.9d0;l=6d0;q2=4d0;u0=.32d0;su=-1d0
    case(12)
      a=.7d0;l=2d0;q2=5d0
    case(13)
      a=.8d0;l=.2d0;q2=-.05d0;mu0=.8d0
    case(14)
      a=-.8d0;l=-.2d0;q2=-.05d0;mu0=-.8d0;sm=1d0
    case(15)
      a=.8d0;l=.2d0;q2=0d0;mu0=.8d0
    case(16)
      a=.8d0;l=.8d0;q2=0d0;mu0=0d0
    case(17)
      a=.7d0;l=2d0;q2=5d0;tpm=3
    case(18)
      a=.9d0;l=6d0;q2=4d0;tpm=1;sm=1d0
    case(19)
      a=.8d0;l=.3d0;q2=-.2d0;mu0=.75d0
    end select
    start=u0;ufin=uf
    h1=0;u1=0;u2=0;u3=0;u4=0;rf0=0;rf1=0;rm1=0;rm2=0;rm3=0;iu0=0;im1=0;im3=0;ncase=0;imu=0
    write(*,'(a,2(1x,i0),1x,*(g0.17,1x))') 'ray',k,merge(1,0,pht),start,ufin,mu0,a,l,q2,su,sm,tpm,tpr
    do i=1,4
      muf=mu0+.008d0*i*sm
      call geor(u0,uf,mu0,muf,a,l,l*l,q2,imu,tpm,tpr,su,sm,ncase,h1,u1,u2,u3,u4, &
           rf0,rf1,rm1,rm2,rm3,iu0,im1,im3,pht,i==1)
      write(*,'(a,1x,*(g0.17,1x))') 'sample',muf,u0,uf,imu,ncase,tpr,h1,u1,u2,u3,u4,rf0,rf1,rm1,rm2,rm3,iu0,im1,im3
      if(ncase==0)exit
    enddo
    if(pht.and.any(k==[2,4,8,12,19]))then
      u0=start;uf=ufin;muf=mu0+.032d0*sm;tpr=0;tpm=0;ns=4;ncase=0
      call geokerr(u0,uf,.01d0,mu0,muf,a,l,q2,0d0,sm,tpm,tpr,su,sm,ns,.5d0,.true.,.true.,.false., &
           ncase,0,0,ur,mr,dr,phi,tms,trs,affine)
      write(*,'(a,1x,*(g0.17,1x))') 'history',start,ufin,.01d0,mu0,a,l,q2,su,sm,muf,u0,uf,ncase,tpm,tpr,ns
      do i=1,ns
        write(*,'(a,1x,*(g0.17,1x))') 'point',ur(i),mr(i),dr(i),phi(i),tms(i),trs(i),affine(i)
      enddo
    endif
    if(pht.and.k==4)then
      anchor=.21d0
      u0=start;uf=.12d0;muf=0d0;tpr=0;tpm=0;ns=4;ncase=0
      call geokerr(u0,uf,anchor,mu0,muf,a,l,q2,0d0,sm,tpm,tpr,su,sm,ns,.5d0,.true.,.false.,.false., &
           ncase,0,0,ur,mr,dr,phi,tms,trs,affine)
      write(*,'(a,1x,*(g0.17,1x))') 'radial',start,.12d0,anchor,mu0,a,l,q2,su,sm,muf,u0,uf,ncase,tpm,tpr,ns
      do i=1,ns
        write(*,'(a,1x,*(g0.17,1x))') 'point',ur(i),mr(i),dr(i),phi(i),tms(i),trs(i),affine(i)
      enddo
    endif
  end subroutine
end program
