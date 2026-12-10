program emission_bins
  use emissivity, only: emis, emis_model_bins
  implicit none
  type(emis) :: e
  real(8), parameter :: lo(*)=[1d0,1.25d0,11.123456789d0,3d0,1d8,1.0000000001d0]
  real(8), parameter :: hi(*)=[100d0,2048d0,12.123456789d0,3.00000001d0,1d16,1d9]
  integer, parameter :: counts(*)=[1,4,2,12,8,32]
  integer :: n,i
  do i=1,size(counts)
    n=counts(i)
    allocate(e%relel_gammas(n),e%delta_relel_gammas(n))
    call emis_model_bins(e,lo(i),hi(i),n)
    write(*,'(i0,1x,*(es26.17e3,1x))') n,lo(i),hi(i),e%relel_gammas,e%delta_relel_gammas
    deallocate(e%relel_gammas,e%delta_relel_gammas)
  enddo
end program
