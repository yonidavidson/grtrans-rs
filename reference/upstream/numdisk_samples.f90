program numdisk_samples
  use fluid_model_numdisk, only: initialize_numdisk_model,numdisk_vals
  use fluid_model_thindisk, only: init_thindisk
  use iso_fortran_env, only: int8
  implicit none
  character(40) :: path='numdisk_samples.bin'
  integer,parameter :: n=8
  real :: rr(n,n),pp(n,n),temp(n,n),r(n),p(n),t(n),om(n),spin,pi
  real,parameter :: spins(*)=[-0.5,0.,0.9375]
  integer :: i,j,k,phase,u,out,length
  integer(int8),allocatable :: bytes(:)
  pi=acos(-1.)
  do j=1,n
    do i=1,n
      rr(i,j)=2.**(i-1)
      pp(i,j)=real(j-1)*2.*pi/(n-1)
      temp(i,j)=real(100*j+i)/8.
    enddo
  enddo
  open(newunit=u,file=path,form='unformatted',status='replace')
  write(u)n
  write(u)n
  write(u)rr,pp,temp
  close(u)
  call initialize_numdisk_model(df=path,ts=1.75,rs=1.)
  open(newunit=out,file='numdisk_samples.txt',status='replace')
  inquire(file=path,size=length)
  allocate(bytes(length))
  open(newunit=u,file=path,status='old',form='unformatted',access='stream')
  read(u)bytes
  close(u)
  write(out,'(*(z2.2))')bytes
  do k=1,size(spins)
    spin=spins(k)
    call init_thindisk(spin,mdott=0.01,mbht=10.,rint=0.,routt=1000.)
    do phase=1,3
      r=[1.,2.75,3.25,4.5,6.2,17.,33.,91.]
      select case(phase)
      case(1)
        p=[0.,0.17,1.8,2.4,3.5,5.7,6.281,2.*pi]
      case(2)
        p=[-1.,-4.4,2.*pi+1.3,2.*pi+3.4,-10.,11.5,-0.5,19.5]
      case(3)
        ! Azimuth reduction performed by get_numdisk_fluidvars for camera rays.
        p=mod([-1.,-4.4,2.*pi+1.3,2.*pi+3.4,-10.,11.5,-0.5,19.5]+12.*pi,2.*pi)
      end select
      call numdisk_vals(r,p,spin,t,om)
      do i=1,n
        write(out,'(2(i0,1x),5(es17.9e3,1x))')k,phase,spin,r(i),p(i),t(i),om(i)
      enddo
    enddo
  enddo
  close(out)
end program
