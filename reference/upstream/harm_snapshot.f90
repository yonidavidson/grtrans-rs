! Run in a directory containing the distributed HARM dump040 at c76cb11.
program harm_snapshot
  use fluid_model_harm
  implicit none
  integer :: out,i,j
  integer, parameter :: cells(*) = [1,17,255,256,257,2048,8191,16385,32768,47511,65535,65536]
  real(8) :: snapshot_time
  real(8), allocatable :: density(:), energy(:)
  type(four_vector),allocatable :: velocity(:),magnetic(:)
  character(len=40) :: prefix,header
  prefix='dump';header='dump040'
  call initialize_harm_model(.9375d0,df=prefix,hf=header,ntt=1,indft=40)
  open(newunit=out,file='harm_snapshot.txt',status='replace')
  write(out,'(2(i0,1x),7(es25.17e3,1x))') nx1,nx2,startx1,startx2,dx1,dx2,asim,gam,h
  call read_harm_data_file(header,snapshot_time,density,energy,velocity,magnetic)
  write(out,'(es25.17e3)') snapshot_time
  do j=1,size(cells)
    i=cells(j)
    write(out,'(i0,1x,14(es25.17e3,1x))') i,x1_arr(i),x2_arr(i),r_arr(i),th_arr(i),rho_arr(i),p_arr(i), &
      u0_arr(i),vrl_arr(i),vtl_arr(i),vpl_arr(i),b0_arr(i),br_arr(i),bth_arr(i),bph_arr(i)
  enddo
  close(out)
  call del_harm_data()
end program
