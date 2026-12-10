program physical_constants
  use iso_fortran_env, only: int64
  use phys_constants
  implicit none
  character(4), parameter :: names(*)=[character(4)::'H','K','C','E','G','M','MP','PI','C2','SIGB','MSUN','SIGT']
  real(8), parameter :: values(*)=[h,k,c,e,g,m,mp,pi,c2,sigb,msun,sigt]
  integer :: i
  call phys_constants_dummy()
  do i=1,size(values)
    write(*,'(a,1x,z16.16)')trim(names(i)),transfer(values(i),0_int64)
  enddo
end program
