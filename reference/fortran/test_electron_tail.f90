program test_electron_tail
   use fluid_model, only: source_params, tail, initialize_source_params, assign_source_params
   implicit none
   type(source_params) :: sp
   real(8) :: density(4), temp(4), nth(4)
   integer :: i, j
   density = [1d4, 1d5, 1d6, 1d7]
   temp = [0d0, 1d8, 5d10, 1d12]
   call initialize_source_params(sp,4)
   sp%type = tail
   sp%p2 = 3d0
   sp%muval = 0.25d0
   sp%gmax = 100d0
   do j=0,2
      sp%jetalphaval = 0.02d0*j
      nth = -1d0
      call assign_source_params(sp,density,temp,nth)
      do i=1,4
         write(*,'(8(ES24.16E3,1X))') sp%p2,sp%muval,sp%gmax,sp%jetalphaval, &
              density(i),temp(i),sp%gmin(i),nth(i)
      end do
   end do
end program test_electron_tail
