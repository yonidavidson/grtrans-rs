! Run in the directory created by tests/python/test_mb09.py::write_mb09.
program test_mb09_power
  use fluid_model_mb09, only: initialize_mb09_model, load_mb09_data, calc_mb09_jet_power, nx1
  implicit none
  character(len=100) :: grid='grid', prefix='dump'
  character(len=20) :: sim='mb09'
  real(8), allocatable :: jet(:),wind(:)
  integer :: i
  call initialize_mb09_model(.9375d0,1,gf=grid,df=prefix,ntt=1,nft=1,indft=40,jf=1,simt=sim)
  ! calc_mb09_jet_power expects the raw velocity columns, prior to the LNRF transform.
  call load_mb09_data(1,0)
  allocate(jet(nx1),wind(nx1))
  call calc_mb09_jet_power(jet,wind)
  open(93,file='mb09_power.txt',status='replace')
  do i=1,nx1
    write(93,'(2ES25.16)') jet(i),wind(i)
  enddo
  close(93)
end program
