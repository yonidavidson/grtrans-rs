program thickdisk_fieldline
  use fluid_model_thickdisk, only: nx1,nx2,nx3,field_header_length,file_len,read_thickdisk_data_header, &
    read_thickdisk_fieldline_file,x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: nx=4,ny=3
  integer :: nz,n
  real(8),parameter :: base_x(nx)=[.875d0,1.75d0,2.25d0,6.7d0],base_y(ny)=[.125d0,.5d0,.875d0]
  character(16) :: mode
  character(file_len) :: path
  character(500) :: header
  real(8),allocatable :: density(:),pressure(:)
  type(four_vector),allocatable :: u(:),b(:)
  real :: row(15,nx)
  real(8) :: returned_time
  integer :: cols,outer,floor_flag,i,j,k,ix,iy,iz,out
  call get_command_argument(1,mode)
  if(mode/='binary'.and.mode/='formatted'.and.mode/='large')error stop 'choose binary, formatted or large'
  ! The original diagnostic print statements index cell 449827.
  nz=merge(37486,2,mode=='large');n=nx*ny*nz
  allocate(u(n),b(n))
  allocate(x1_arr(n),x2_arr(n),x3_arr(n),r_arr(n),th_arr(n),ph_arr(n),density(n),pressure(n))
  path='field'
  do cols=11,15,4
    do outer=500,1500,1000
      write(header,'(a,i0,a,i0,a,i0)')'8.25 4 3 ',nz,' 0 0 0 1 1 1 0 1.375 0.625 0 1 ',outer, &
         ' 0.3 1 9 1 0 0 0 0 0 0 0 0 0 ',cols
      if(mode/='formatted')then
        open(81,file=path,access='stream',form='unformatted',status='replace');write(81)trim(header)//achar(10)
      else
        open(81,file=path,form='formatted',status='replace');write(81,'(a)')trim(header)
      endif
      do j=0,ny*nz-1
        do ix=1,nx
          i=j*nx+ix;iy=mod(j,ny)+1;iz=j/ny
          x1_arr(i)=base_x(ix);x2_arr(i)=base_y(iy);x3_arr(i)=.125d0+.5d0*iz
          r_arr(i)=exp(x1_arr(i))+.125d0;ph_arr(i)=.5d0+iz
          row(:,ix)=[(real(i+3*k)/64.,k=1,15)]
          row(5,ix)=1.25+i/128.;row(6:8,ix)=[.0078125,-.00390625,.015625]
          row(9:11,ix)=merge(.5,1.e-8,mod(i,2)==0)*[.5,-.25,.125]
        enddo
        if(mode/='formatted')then
          write(81)row(:cols,:)
        else
          write(81,'(*(es18.9,1x))')row(:cols,1:2)
          write(81,'(*(es18.9,1x))')row(:cols,3:4),-123456.
        endif
      enddo
      close(81)
      call read_thickdisk_data_header(path,field_header_length)
      do floor_flag=0,1
        th_arr=0.375d0
        if(mode/='formatted')then
          call read_thickdisk_fieldline_file(path,returned_time,density,pressure,u,b,floor_flag,binary=1)
        else
          call read_thickdisk_fieldline_file(path,returned_time,density,pressure,u,b,floor_flag)
        endif
        open(newunit=out,file='readback.txt',position='append')
        write(out,'(a,1x,3(i0,1x))')'case',cols,outer,floor_flag
        do i=1,24
          if(any(u(i)%metric/=b(i)%metric))error stop 'different metrics'
          write(out,'(*(es25.17e3,1x))')th_arr(i),density(i),pressure(i),u(i)%data,b(i)%data,u(i)%metric
        enddo
        close(out)
      enddo
    enddo
  enddo
end program
