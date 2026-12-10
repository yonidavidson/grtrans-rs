! Repeated roots of the radial cubic, plus Schwarzschild rays crossing the pole.
program geokerr_critical
  implicit none
  real(8), parameter :: spins(*)=[-.95d0,-.3d0,0d0,.3d0,.95d0]
  real(8), parameter :: momenta(*)=[-4d0,0d0,4d0]
  real(8), parameter :: pairs(2,3)=reshape([-.5d0,.125d0,-1d0/6d0,1d0/3d0,-.04d0,.45d0],[2,3])
  real(8), parameter :: fractions(*)=[.001d0,.125d0,.5d0,1d0-2d0**(-24),1d0]
  real(8) :: a,l,u1,u2,u0,uf,phifnkerr,tfnkerr
  integer :: i,j,k,m,n
  do i=1,size(spins)
    a=spins(i)
    do j=1,size(momenta)
      l=momenta(j)
      do k=1,size(pairs,2)
        u1=pairs(1,k)
        u2=pairs(2,k)
        do m=1,size(fractions)
          uf=u2*fractions(m)
          do n=1,size(fractions)-1
            u0=u2*fractions(n)
            write(*,'(a,1x,*(g0.17,1x))') 'critical',u0,uf,u1,u2,l,a,phifnkerr(uf,u1,u2,l,a),tfnkerr(u0,uf,u1,u2,l,a)
          enddo
        enddo
      enddo
    enddo
  enddo
  call polar_ray(-0d0)
  call polar_ray(0d0)
contains
  subroutine polar_ray(spin)
    real(8),intent(in) :: spin
    integer :: i,tpm,tpr,ncase
    real(8) :: uf,mu0,muf,l,q2,iu,h1,u1,u2,u3,u4,r0,r1,rm1,rm2,rm3,iu0,i1mu,i3mu
    real(8) :: phimu,tmu,phiu,tu,lambda,rdc,rjc,tu01,tu02,tu03,tu04,tmu1,tmu3,phimu1,phimu3
    real(8),parameter :: endpoints(*)=[.0100001d0,.05d0,.10d0,.22d0,.31d0]
    logical :: first
    mu0=.999d0;l=0d0;q2=26d0;tpm=0;tpr=0;ncase=0
    h1=0;u1=0;u2=0;u3=0;u4=0;r0=0;r1=0;rm1=0;rm2=0;rm3=0;iu0=0;i1mu=0;i3mu=0
    rdc=0;rjc=0;tu01=0;tu02=0;tu03=0;tu04=0;tmu1=0;tmu3=0;phimu1=0;phimu3=0
    do i=1,size(endpoints)
      first=i==1
      uf=endpoints(i)
      muf=0d0
      call geomu(.01d0,uf,mu0,muf,spin,l,l*l,q2,iu,tpm,tpr,1d0,1d0,ncase,h1,u1,u2,u3,u4, &
          r0,r1,rm1,rm2,rm3,iu0,i1mu,i3mu,.true.,first)
      call geophitime(.01d0,uf,mu0,muf,spin,l,l*l,q2,tpm,tpr,1d0,1d0,iu,h1,phimu,tmu,ncase,u1,u2,u3,u4, &
          phiu,tu,lambda,r0,r1,rm1,rm2,rm3,rdc,rjc,tu01,tu02,tu03,tu04,tmu1,tmu3,phimu1,phimu3,first)
      write(*,'(a,1x,*(g0.17,1x))') 'polar',spin,uf,ncase,tpm,tpr,muf,iu,phimu,phiu,tmu,tu,lambda
    enddo
  end subroutine
end program
