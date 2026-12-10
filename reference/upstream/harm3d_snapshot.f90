! Link once with the binary HARM3D module and once with the formatted variant.
program harm3d_snapshot
  use fluid_model_harm3d, only: read_harm3d_data, read_harm3d_data_file, nx1,nx2,nx3,n,asim,h, &
    x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr
  use class_four_vector, only: four_vector
  implicit none
  integer, parameter :: indices(*)=[1,2,3,4,47,48,49,96,97,145,191,192]
  character(len=100) :: base='harm3d_dump',name='harm3d_dump.bin'
  character(len=12) :: mode
  integer :: out,i,j,k
  real(8) :: row(35),t
  real(8), allocatable :: raw(:,:),grid(:,:),rho(:),p(:)
  type(four_vector), allocatable :: u(:),b(:)
  call get_command_argument(1,mode)
  nx1=2; nx2=2; nx3=48; n=nx1*nx2*nx3
  asim=.875; h=1.
  if(mode=='binary')then
    open(unit=8,file=name,form='unformatted',access='stream',status='replace')
    write(8)'unused header'//achar(10)
  else
    open(unit=8,file=base,status='replace')
    write(8,*)83.25,(0,k=1,14)
  endif
  do i=1,n
    row=[(dble(i-3*k)/32d0+2d0**(-39),k=1,35)]
    if(mode=='binary')then
      row(4:6)=[1.25d0+i/256d0,(1+mod(i,15))/16d0,(i-50)/32d0]
    else
      row(1:3)=[1.25d0+i/256d0,(1+mod(i,15))/16d0,(i-50)/32d0]
      row(4:6)=[3d0+i/128d0,(1+mod(i,20))/8d0,(80-i)/16d0]
    endif
    select case(mod(i,4))
    case(0)
      row(11)=0d0
    case(1)
      row(11)=-1d0
    case(2)
      row(11)=1d-19
    end select
    if(mode=='binary')then
      write(8)real(row)
    else
      write(8,'(*(es25.17e3,1x))')row
    endif
  enddo
  if(mode=='binary')write(8)'tail'
  close(8)
  open(newunit=out,file='harm3d_snapshot_'//trim(mode)//'.txt',status='replace')
  if(mode=='binary')then
    allocate(raw(n,10),grid(n,6))
    call read_harm3d_data(name,raw(:,1),raw(:,2),raw(:,3),raw(:,4),raw(:,5),raw(:,6), &
      raw(:,7),raw(:,8),raw(:,9),raw(:,10),grid)
  endif
  call read_harm3d_data_file(base,t,rho,p,u,b)
  if(mode/='binary')write(out,'(es25.17e3)')t
  do j=1,size(indices)
    i=indices(j)
    if(mode=='binary')write(out,'(*(es25.17e3,1x))')grid(i,:),raw(i,:)
    write(out,'(i4,1x,*(es25.17e3,1x))')i,dble(x1_arr(i)),dble(x2_arr(i)),dble(x3_arr(i)), &
      dble(r_arr(i)),dble(th_arr(i)),dble(ph_arr(i)),rho(i),p(i),u(i)%data,b(i)%data,u(i)%metric,b(i)%metric
  enddo
  close(out)
end program
