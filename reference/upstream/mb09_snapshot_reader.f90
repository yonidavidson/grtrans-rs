program mb09_snapshot_reader
  use fluid_model_mb09, only: read_mb09_data, nx1,nx2,nx3,r_arr,th_arr,asim
  use iso_fortran_env, only: int8
  use ieee_arithmetic, only: ieee_is_nan
  implicit none
  character(32) :: name,arg
  character(100) :: path
  integer :: i,j,n,u,length,padded
  real,allocatable :: fields(:,:), result(:,:)
  integer(int8),allocatable :: bytes(:)
  call get_command_argument(1,name)
  call get_command_argument(2,arg)
  read(arg,*)padded
  nx1=3;nx2=2;nx3=1;asim=0.875d0
  n=nx1*nx2*nx3
  allocate(fields(n,9),result(n,10),r_arr(n),th_arr(n))
  do i=1,n
    r_arr(i)=2.5d0+1.125d0*i
    th_arr(i)=0.2d0+0.375d0*i
    do j=1,9
      fields(i,j)=(13*i-9*j)/128.
    enddo
    fields(i,3:5)=fields(i,3:5)*0.0625
  enddo
  ! An intentionally spacelike velocity gives an undefined normalization.
  fields(n,5)=1.
  path='mb09_snapshot.bin'
  open(newunit=u,file=path,form='unformatted',status='replace')
  if(padded==1)then
    write(u)9*n,-1001
    write(u)fields,3.125
  else
    write(u)9*n
    write(u)fields
  endif
  close(u)
  call read_mb09_data(path,result(:,1),result(:,2),result(:,3),result(:,4),result(:,5), &
    result(:,6),result(:,7),result(:,8),result(:,9),result(:,10))
  inquire(file=path,size=length)
  allocate(bytes(length))
  open(newunit=u,file=path,status='old',form='unformatted',access='stream')
  read(u)bytes
  close(u)
  open(newunit=u,file=trim(name)//'.txt',status='replace')
  write(u,'(a)')trim(name)
  write(u,'(*(z2.2))')bytes
  write(u,'(i0,1x,f8.4)')n,asim
  do i=1,n
    write(u,'(2(es25.17e3,1x),10(es17.9e3,1x))')r_arr(i),th_arr(i),result(i,:)
  enddo
  if(.not.ieee_is_nan(result(n,3)))error stop 'expected undefined velocity norm'
  close(u)
end program
