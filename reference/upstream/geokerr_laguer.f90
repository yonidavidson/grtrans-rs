! Independent LAGUER calls, including a zero-derivative start and an exact root.
program geokerr_laguer
  implicit none
  integer :: i, j, m, its
  complex(8) :: a(7), x, start
  print '(a)', '# degree iterations start-real start-imag final-real final-imag then coefficients (ascending real/imag pairs)'
  do i=1,10
    a=0
    select case(i)
    case(1)
      m=1; a(1:2)=[-2,1]; x=2
    case(2)
      m=1; a(1:2)=[-2,1]; x=(-1d0,0.5d0)
    case(3,4,5)
      m=3; a(1)=-1; a(4)=1; x=0
      if(i==4) x=(0.2d0,0.8d0)
      if(i==5) x=(-2d0,-3d0)
    case(6)
      m=2; a(1:3)=[1,-2,1]; x=(-0.4d0,0.2d0)
    case(7)
      m=4; a(1)=(1d0,2d0); a(2)=(0.3d0,-0.6d0); a(4)=(0.4d0,1d0); a(5)=1; x=0.3d0
    case(8)
      m=6; a(1)=-16; a(7)=1; x=0
    case(9,10)
      m=3; a(1)=-1; a(4)=1; x=(0.3d0,0.7d0)
      if(i==9) a=a*1d180
      if(i==10) a=a*1d-180
    end select
    start=x
    call laguer(a,m,x,its)
    print '(2i4,*(1x,es26.17e3))',m,its,real(start,8),aimag(start),real(x,8),aimag(x),(real(a(j),8),aimag(a(j)),j=1,m+1)
  end do
end program
