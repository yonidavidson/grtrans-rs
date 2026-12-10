! Run with a case name and a layout argument: 0 (regular), 1 (padded), or 2 (empty).
! GFORTRAN_CONVERT_UNIT selects endian order for both original readers.
program mckinney_grid
  use fluid_model_mb09, only: mread=>read_mb09_grid_file, mfile=>gfile, mnt=>nt, &
    mx=>x1_arr, my=>x2_arr, mz=>x3_arr, m1=>nx1, m2=>nx2, m3=>nx3
  use fluid_model_thickdisk, only: tread=>read_mb09_grid_file, tfile=>gfile, &
    tx=>x1_arr, ty=>x2_arr, tz=>x3_arr, t1=>nx1, t2=>nx2, t3=>nx3
  use iso_fortran_env, only: int8
  implicit none
  character(32) :: name, arg
  integer :: dims(3), n, i, j, k, u, padded, length
  integer(int8),allocatable :: bytes(:)
  real(8),allocatable :: values(:,:)
  call get_command_argument(1,name)
  call get_command_argument(2,arg)
  read(arg,*) padded
  dims=[3,2,2]
  if(padded==1)dims=[1,2,3]
  if(padded==2)dims=[0,2,3]
  n=product(dims)
  allocate(values(n,3))
  do j=1,3
    do i=1,n
      if(padded==1)then
        values(i,j)=(17*i-29*j)/16d0
      else
        values(i,j)=mod((i-1)/product(dims(:j-1)),dims(j)) / 8d0 + j
      endif
    enddo
  enddo
  mfile='mckinney_grid.bin'
  tfile=mfile
  open(newunit=u,file=mfile,status='replace',form='unformatted')
  if(padded==1)then
    write(u) dims, -931
    do j=1,3
      write(u) values(:,j), -1024d0
    enddo
  else
    write(u) dims
    do j=1,3
      write(u) values(:,j)
    enddo
  endif
  close(u)
  inquire(file=mfile,size=length)
  allocate(bytes(length))
  open(newunit=u,file=mfile,status='old',access='stream',form='unformatted')
  read(u)bytes
  close(u)
  mnt=1
  call mread(1)
  allocate(tx(n),ty(n),tz(n))
  call tread(1)
  open(newunit=u,file=trim(name)//'.txt',status='replace')
  write(u,'(a)')trim(name)
  write(u,'(*(z2.2))')bytes
  write(u,'(3(i0,1x))')m1,m2,m3
  do k=1,n
    write(u,'(3(es25.17e3,1x))')mx(k),my(k),mz(k)
  enddo
  write(u,'(3(i0,1x))')t1,t2,t3
  do k=1,n
    write(u,'(3(es25.17e3,1x))')tx(k),ty(k),tz(k)
  enddo
  close(u)
end program
