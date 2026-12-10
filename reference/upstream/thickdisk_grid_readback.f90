program thickdisk_grid_readback
  use fluid_model_thickdisk, only: nx1,nx2,nx3,header_length,file_len,read_thickdisk_data_header, &
    read_thickdisk_grid_file,x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr
  implicit none
  character(16) :: mode,dimension
  character(file_len) :: path
  character(500) :: header
  integer :: nx,ny,nz,ncell,cols,i,j,q,out
  double precision :: t,row(56,4)
  call get_command_argument(1,mode);call get_command_argument(2,dimension)
  nx=4;ny=merge(4,2,dimension=='square');nz=3;ncell=nx*ny*nz
  do cols=53,56,3
    write(header,'(a,i0,a,i0,a,i0,a,i0)')'12.75 ',nx,' ',ny,' ',nz, &
      ' 0 0 0 1 1 1 0 1.5 0.5 0 1 100 0.3 1 9 1 0 0 0 0 0 0 0 0 0 ',cols
    path='grid'
    if(mode/='formatted')then
      open(81,file=path,access='stream',form='unformatted',status='replace');write(81)trim(header)
      if(mode=='padded')write(81)'        '
      write(81)achar(10)
    else
      open(81,file=path,form='formatted',status='replace');write(81,'(a)')trim(header)
    endif
    do i=0,ny*nz-1
      do j=1,nx
        row(:,j)=[((31d0*(i*nx+j)-7d0*q)/128d0,q=1,56)]
      enddo
      if(mode/='formatted')then
        write(81)row(:cols,:)
      else
        ! Each slab spans multiple records, with an unused trailing field.
        write(81,'(*(es24.16,1x))')row(:cols,1:2)
        write(81,'(*(es24.16,1x))')row(:cols,3:4),-123456d0
      endif
    enddo
    close(81)
    call read_thickdisk_data_header(path,header_length)
    if(mode/='formatted')then
      call read_thickdisk_grid_file(path,t,binary=1)
    else
      call read_thickdisk_grid_file(path,t)
    endif
    open(newunit=out,file='readback.txt',position='append')
    write(out,'(a,1x,4(i0,1x),es25.17e3)')'case',nx1,nx2,nx3,cols,t
    do i=1,ncell
      write(out,'(*(es25.17e3,1x))')x1_arr(i),x2_arr(i),x3_arr(i),r_arr(i),th_arr(i),ph_arr(i)
    enddo
    close(out)
  enddo
end program
