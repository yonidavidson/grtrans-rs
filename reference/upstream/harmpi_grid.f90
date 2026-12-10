! Write distinct values in each source column and read back the native grid arrays.
program reference
  use fluid_model_harmpi
  implicit none
  integer :: col,cell,unit
  real(4) :: row(58)
  nx1=2; nx2=2; nx3=3; n=nx1*nx2*nx3
  allocate(x1_arr(n),x2_arr(n),x3_arr(n),r_arr(n),th_arr(n),ph_arr(n))
  call init_harmpi_grid_data(n)
  open(newunit=unit,file='gdump',access='stream',form='unformatted',status='replace')
  write(unit) 'unparsed grid prefix',achar(10)
  do cell=1,n
    do col=1,58
      row(col)=(-1)**col*(100*cell+col)*.03125
    enddo
    write(unit) row
  enddo
  write(unit) 'suffix'
  close(unit)
  gfile='gdump'
  call read_harmpi_grid_file(gfile)
  open(newunit=unit,file='harmpi_grid.txt',status='replace')
  do cell=1,n
    write(unit,'(*(es16.8e2,1x))') x1_arr(cell),x2_arr(cell),x3_arr(cell),r_arr(cell),th_arr(cell),ph_arr(cell), &
      metric_cov(:,cell),metric_con(:,cell),gdet(cell),drdx(:,cell)
  enddo
  close(unit)
  call del_harmpi_grid_data()
end program
