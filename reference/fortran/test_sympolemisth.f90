program test_sympolemisth
   use polsynchemis, only: sympolemisth
   implicit none
   real(8) :: nu(4), n(4), b(4), t(4), theta(4), e(4,11)
   integer :: i
   nu = [2.3d11, 3.45d11, 1.d9, 1.d12]
   n = [1.d6, 2.d4, 1.d8, 5.d5]
   b = [30.d0, 50.d0, 1.d0, 7.d0]
   t = [1.d11, 3.d10, 1.d7, 1.d12]
   theta = [0.5d0, 2.5d0, 1.2d0, 0.1d0]
   call sympolemisth(nu,n,b,t,theta,e)
   do i=1,4
      write(*,'(16(ES24.16E3,1X))') nu(i),n(i),b(i),t(i),theta(i),e(i,:)
   end do
end program test_sympolemisth
