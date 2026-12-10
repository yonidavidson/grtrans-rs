program ffjet_profiles
  use fluid_model_ffjet
  implicit none
  integer, parameter :: side=5, n=side*side, points=12
  integer :: j,k,i,s,out
  real :: col(n,14),spin,rho(points),pressure(points),magnitude(points)
  type(four_vector) :: x(points),u(points),b(points)
  real(8), parameter :: radii(points)=[3.9d0,4d0,4.123456789d0,5.75d0,7.8d0,12.3456789d0, &
      15.5d0,22.55d0,31.999999d0,43.21d0,54.321d0,63.777d0]
  real(8), parameter :: angles(points)=[.02d0,.1d0,.3456789123d0,.45d0,2.9d0,2.123456789d0, &
      1.5707d0,2.31d0,.12345678d0,.99d0,.61d0,.77d0]
  character(len=40) :: dump='ffjet_grid.dat'
  ! Test conditional allocation independently of file loading.
  call init_ffjet_data(7,11)
  if(size(rc_arr)/=7.or.size(p_arr)/=11.or.allocated(phc_arr).or.allocated(aux1_arr))error stop 'plain arrays'
  call del_ffjet_data()
  call init_ffjet_data(7,11,0,19,0)
  if(size(phc_arr)/=7.or.size(aux1_arr)/=11.or.size(aux2_arr)/=11)error stop 'optional arrays'
  call del_ffjet_data()
  do j=1,side
    do k=1,side
      i=(j-1)*side+k
      col(i,1)=real(2**(k+1)); col(i,2)=real(2*j-1)/8.
      do s=3,14
        col(i,s)=real(5*i+23*s)/1024.
      enddo
    enddo
  enddo
  open(40,file=dump,form='unformatted',status='replace')
  write(40) .375,n,123
  write(40) col(:,1:3),-3
  write(40) col(:,4:8),-5
  write(40) col(:,9:12),-4
  write(40) col(:,13:14),-2
  close(40)
  call initialize_ffjet_model(.375d0,df=dump)
  open(newunit=out,file='ffjet_profiles.txt',status='replace')
  do i=1,n
     write(out,'(a,i4,13es25.16e3)') 'C',i,rc_arr(i),thc_arr(i),rho_arr(i),b0_arr(i),br_arr(i),bth_arr(i),bph_arr(i), &
         u0_arr(i),vr_arr(i),vth_arr(i),vph_arr(i),aux1_arr(i),aux2_arr(i)
     ! Pressure is allocated but never defined by the file reader.
     p_arr(i)=real(i)/8.
  enddo
  do i=1,points
     x(i)%data=[0d0,radii(i),angles(i),0d0]
  enddo
  do s=1,3
     spin=real(s-2)*.875
     call ffjet_vals(x,spin,rho,pressure,b,u,magnitude)
     do i=1,points
        write(out,'(a,2i4,33es25.16e3)') 'P',s,i,radii(i),angles(i),rho(i),pressure(i),magnitude(i), &
            b(i)%data,u(i)%data,b(i)%metric,u(i)%metric
     enddo
  enddo
  close(out)
  call del_ffjet_data()
  if(allocated(rc_arr).or.allocated(rho_arr).or.allocated(aux2_arr))error stop 'release'
end program
