program heroic
  use emissivity, only: brememisHEROIC
  use phys_constants, only: k,h,m,c2
  implicit none
  integer, parameter :: n=12
  real(8) :: nu(n),ne(n),t(n),theta(n),arg(n),coef(n,11),low
  integer :: i
  low=dble(1.e-8)
  theta=[1d-7,1d-5,.1d0,.99d0,1d0,1.01d0,3d0,10d0,.9d0,2d0,8d0,.2d0]
  arg=[1d-12,low*.999d0,low,(low+1d-8)/2,1d-5,.01d0,1d0,30d0,99.99d0,100d0,100.01d0,.3d0]
  t=theta*m*c2/k
  nu=arg*k*t/h
  ne=[(dble(i)*1d7,i=1,n)]
  ne(n)=0d0
  do i=1,11
     coef(:,i)=-200d0*i
  enddo
  call brememisHEROIC(nu,ne,t,coef)
  do i=1,n
     write(*,'(*(es26.17e3,1x))') nu(i),ne(i),t(i),coef(i,:)
  enddo
end program
