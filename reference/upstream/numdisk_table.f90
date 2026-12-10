program numdisk_table
  use iso_fortran_env, only: int8
  use fluid_model_numdisk, only: initialize_numdisk_model, del_numdisk_data, &
      nr, nphi, rc_arr, phc_arr, t_arr
  implicit none
  character(40) :: name, path, arg
  integer :: variant, nx, ny, i, j, n, u, length
  real, allocatable :: raw(:,:)
  integer(int8), allocatable :: bytes(:)
  real :: ts,rs
  call get_command_argument(1,name)
  call get_command_argument(2,arg)
  read(arg,*) variant
  select case(variant)
  case(0)
    nx=4;ny=3;ts=1.375;rs=0.625
  case(1)
    nx=1;ny=4;ts=-2.375;rs=1.75
  case(2)
    nx=3;ny=0;ts=0.;rs=1.
  end select
  n=nx*ny
  allocate(raw(n,3))
  do j=1,ny
    do i=1,nx
      raw(i+(j-1)*nx,:)=[(i+j*0.03)*2.1, (j-1)*1.45+i*0.02, (i-2*j)*1.134]
    enddo
  enddo
  path='numdisk_table.bin'
  open(newunit=u,file=path,form='unformatted',status='replace')
  if(variant==1)then
    write(u)nx,-217
    write(u)ny,-223
    write(u)raw,-1.25
  else
    write(u)nx
    write(u)ny
    write(u)raw
  endif
  close(u)
  call initialize_numdisk_model(df=path,ts=ts,rs=rs)
  inquire(file=path,size=length)
  allocate(bytes(length))
  open(newunit=u,file=path,status='old',form='unformatted',access='stream')
  read(u)bytes
  close(u)
  open(newunit=u,file=trim(name)//'.txt',status='replace')
  write(u,'(a)')trim(name)
  write(u,'(*(z2.2))')bytes
  write(u,'(2(i0,1x),2(es17.9e3,1x))')nr,nphi,ts,rs
  do i=1,size(t_arr)
    write(u,'(3(es17.9e3,1x))')rc_arr(i),phc_arr(i),t_arr(i)
  enddo
  close(u)
  call del_numdisk_data()
end program
