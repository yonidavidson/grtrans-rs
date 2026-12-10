! Carlson geodesic integrals evaluated at ordinary finite limits.
program geokerr_integrals
  implicit none
  real(8), external :: ellcubicreal, ellcubiccomplex, ellquarticreal, ellquarticcomplex, elldoublecomplex
  real(8), parameter :: lower(2)=[0.1d0,0.3d0], upper(2)=[0.7d0,1.4d0]
  real(8) :: x, y, value, rff
  integer :: k, i, exponent, p(5)
  print '(a)', '# kernel exponent y x integral RF'
  do i=1,size(lower)
    y=lower(i)
    x=upper(i)
    do k=1,5
      rff=0
      do exponent=0,-4,-2
        p=-1
        if (k<=2) then
          p(4)=exponent
          p(5)=0
        else
          p(5)=exponent
        end if
        select case(k)
        case(1)
          value=ellcubicreal(p,1d0,1d0,2d0,1d0,3d0,-1d0,4d0,1d0,rff,y,x)
        case(2)
          value=ellcubiccomplex(p,1d0,1d0,4d0,1d0,2d0,0.5d0,1d0,rff,y,x)
        case(3)
          value=ellquarticreal(p,1d0,1d0,2d0,1d0,3d0,-1d0,4d0,1d0,5d0,1d0,rff,y,x)
        case(4)
          value=ellquarticcomplex(p,1d0,1d0,4d0,1d0,5d0,1d0,2d0,0.5d0,1d0,rff,y,x)
        case(5)
          value=elldoublecomplex(p,2d0,0.5d0,1d0,3d0,-0.4d0,1d0,5d0,1d0,rff,y,x)
        end select
        print '(2i4,4es26.17)', k,exponent,y,x,value,rff
      end do
    end do
  end do
end program
