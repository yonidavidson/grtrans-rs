! Sample one four-real-root ray, retaining both routines' caches between points.
program geokerr_quartic_ray
  implicit none
  integer :: i, tpm=0, tpr=0, ncase=0
  real(8) :: u0=0.01d0, uf, mu0=0.2d0, muf, a=0.9d0, l=6d0, l2, q2=4d0, su=1d0, sm=1d0
  real(8) :: iu, h1=0, u1=0, u2=0, u3=0, u4=0, rffu0=0, rffu1=0, rffmu1=0, rffmu2=0, rffmu3=0
  real(8) :: iu0=0, i1mu=0, i3mu=0, phimu, tmu, phiu, tu, lambda
  real(8) :: rdc=0, rjc=0, tu01=0, tu02=0, tu03=0, tu04=0, tmu1=0, tmu3=0, phimu1=0, phimu3=0
  real(8), parameter :: endpoints(5)=[0.01000001d0,0.011d0,0.06d0,0.13d0,0.14d0]
  logical :: first
  print '(a)', '# uf case tpm tpr muf iu phimu phiu tmu tu lambda'
  do i=1,size(endpoints)
    uf=endpoints(i)
    first=i==1
    l2=l*l
    muf=0
    call geomu(u0,uf,mu0,muf,a,l,l2,q2,iu,tpm,tpr,su,sm,ncase,h1,u1,u2,u3,u4, &
        rffu0,rffu1,rffmu1,rffmu2,rffmu3,iu0,i1mu,i3mu,.true.,first)
    if(ncase/=7) error stop 'expected radial case 7'
    call geophitime(u0,uf,mu0,muf,a,l,l2,q2,tpm,tpr,su,sm,iu,h1,phimu,tmu,ncase,u1,u2,u3,u4,phiu,tu,lambda, &
        rffu0,rffu1,rffmu1,rffmu2,rffmu3,rdc,rjc,tu01,tu02,tu03,tu04,tmu1,tmu3,phimu1,phimu3,first)
    print '(es25.17,3i4,7es26.17)', uf,ncase,tpm,tpr,muf,iu,phimu,phiu,tmu,tu,lambda
  end do
end program
