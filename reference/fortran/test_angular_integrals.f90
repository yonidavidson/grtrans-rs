program angular_integrals
  use kerr, only: surf_integral, th_integral, ph_integral
  implicit none
  real(8), dimension(2,3,2) :: r,th,ph,x
  integer :: i,j,k
  do i=1,2
    do j=1,3
      do k=1,2
        r(i,j,k)=3+i
        th(i,j,k)=0.12d0*j*j+0.02d0*k*j
        ph(i,j,k)=0.35d0*k
        x(i,j,k)=i-j+2*k
      enddo
    enddo
  enddo
  write(*,'(ES24.16)') surf_integral(x,r,th,ph,0.7d0)
  write(*,'(ES24.16)') th_integral(x,r,th,ph,0.7d0,1)
  write(*,'(ES24.16)') ph_integral(x,r,th,ph,0.7d0,1,1)
end program
