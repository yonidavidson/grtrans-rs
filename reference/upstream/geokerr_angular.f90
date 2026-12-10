program geokerr_angular
  implicit none
  real(8),parameter :: phases(*)=[0d0,.4d0,1.4d0,2.3d0,3d0],m1s(*)=[.0125d0,.375d0,1d0],ns(*)=[-.8d0,0d0,.4d0,1d0]
  real(8) :: y(8),p0,pf,m1,n,rf0,rff,rfc,rf,sp,mneg,mpos,mu0,muf,muplus,a,ak
  integer :: i,j,k,l,kind,h,hemisphere,t
  logical :: first
  do i=1,size(m1s)
    m1=m1s(i)
    ak=sqrt(1d0-m1)
    do j=1,size(ns)
      n=ns(j)
      do k=1,size(phases)
        p0=phases(k)
        y=[-1d0,-2d0,-3d0,-4d0,-5d0,-6d0,-7d0,0d0]
        do l=1,size(phases)
          pf=phases(l)
          first=l==1
          sp=sin(p0)
          rf0=rf(1d0-sp*sp,(1d0-sp*ak)*(1d0+sp*ak),1d0)
          sp=sin(pf)
          rff=rf(1d0-sp*sp,(1d0-sp*ak)*(1d0+sp*ak),1d0)
          rfc=rf(0d0,m1,1d0)
          call ellphitmu(p0,pf,m1,n,first,rf0,rff,rfc,y(7),y(8),y(1),y(2),y(3),y(4),y(5),y(6))
          write(*,'(a,1x,i0,1x,*(g0.17,1x))') 'legendre',merge(1,0,first),p0,pf,m1,n,rf0,rff,rfc,y
        enddo
      enddo
    enddo
  enddo
  do kind=1,2
    do h=1,2
      mpos=merge(.5625d0,1d0,h==1)
      mneg=merge(-.25d0,.0625d0,kind==1)
      do hemisphere=-1,1,2
        muplus=hemisphere*sqrt(mpos)
        mu0=muplus*.8d0
        a=-.7d0*hemisphere
        y=[-1d0,-2d0,-3d0,-4d0,-5d0,-6d0,-7d0,0d0]
        do t=1,5
          first=t==1
          if(kind==1)then
            muf=muplus*cos(phases(t))
            m1=-mneg/(mpos-mneg)
            p0=acos(mu0/muplus);pf=acos(muf/muplus)
          else
            muf=hemisphere*sqrt(mpos-(mpos-mneg)*sin(phases(t))**2)
            m1=mneg/mpos
            p0=asin(sqrt((mpos-mu0**2)/(mpos-mneg)))
            pf=asin(sqrt((mpos-muf**2)/(mpos-mneg)))
          endif
          ak=sqrt(1d0-m1);sp=sin(p0);rf0=rf(1d0-sp*sp,(1d0-sp*ak)*(1d0+sp*ak),1d0)
          sp=sin(pf);rff=rf(1d0-sp*sp,(1d0-sp*ak)*(1d0+sp*ak),1d0);rfc=rf(0d0,m1,1d0)
          if(kind==1)then
            call calcphitmusym(a,mneg,mpos,mu0,muf,muplus,y(1),y(2),y(3),y(4),y(5),y(6),rf0,rff,rfc,y(7),y(8),first)
          else
            call calcphitmuasym(a,mneg,mpos,mu0,muf,muplus,y(1),y(2),y(3),y(4),y(5),y(6),rf0,rff,rfc,y(7),y(8),first)
          endif
          write(*,'(a,2(1x,i0),1x,*(g0.17,1x))') 'polar',kind,merge(1,0,first),a,mneg,mpos,mu0,muf,muplus,rf0,rff,rfc,y
        enddo
      enddo
    enddo
  enddo
end program
