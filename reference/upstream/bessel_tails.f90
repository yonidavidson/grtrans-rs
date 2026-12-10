! Compare the high-argument decay and the two array polynomial routines.
program bessel_tails
  use bessel
  implicit none
  integer :: i, m, j, out
  real(8), parameter :: x(*) = [nearest(2d0,-1d0),2d0,nearest(2d0,1d0),3.75d0, &
    50d0,700d0,709d0,710d0,716d0,725d0,736d0,738d0,739d0,740d0,741d0,742d0,743d0,744d0,745d0,750d0]
  real(8), parameter :: a(*) = [-3d0,-.5d0,0d0,.25d0,1d0,3d0], c(*) = [1.125d0,-7d0,2.5d0,.25d0]
  real(8) :: p(size(a)), masked(size(a))
  logical :: mask(size(a))
  open(newunit=out,file='bessel_tails.txt',status='replace')
  do i=1,size(x)
    write(out,'(6(es26.18e3,1x))') x(i),besselk0(x(i:i)),besselk1(x(i:i)), &
      besselk(0,x(i:i)),besselk(2,x(i:i)),besselk(5,x(i:i))
  enddo
  close(out)
  open(newunit=out,file='bessel_polynomials.txt',status='replace')
  do m=0,size(c)
    do j=0,2
      mask=j==2.or.(j==1.and.a>=0d0)
      p=poly(a,c(:m))
      masked=poly_msk(a,c(:m),mask)
      do i=1,size(a)
        write(out,'(2(i2,1x),es26.18e3,1x,i1,1x,2(es26.18e3,1x))') m,j,a(i),merge(1,0,mask(i)),p(i),masked(i)
      enddo
    enddo
  enddo
  close(out)
end program
