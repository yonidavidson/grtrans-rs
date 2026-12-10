program iharm_snapshot
  use fluid_model_iharm, only: read_iharm_data_file, nx1,nx2,nx3,n,asim,hslope, &
    mks_smooth,poly_xt,poly_alpha,startx1,is_mmks,eheat,x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr
  use class_four_vector, only: four_vector
  implicit none
  integer, parameter :: indices(*)=[1,2,17,63,64,65,127,128,129,180,255,256]
  character(len=100) :: name='iharm_snapshot.bin'
  character(len=1200) :: line
  integer :: mode,heat,cols,i,k,j,out
  real :: fields(14)
  real(8), allocatable :: rho(:),p(:),entropy(:)
  type(four_vector), allocatable :: u(:),b(:)
  nx1=2; nx2=2; nx3=64; n=nx1*nx2*nx3
  asim=0.875; hslope=0.375d0; mks_smooth=0.5d0
  poly_xt=0.75d0; poly_alpha=4d0; startx1=0.5d0
  open(newunit=out,file='iharm_snapshot.txt',status='replace')
  do mode=0,1
    is_mmks=mode
    do heat=0,1
      eheat=heat; cols=13+heat
      open(unit=8,file=name,form='unformatted',access='stream',status='replace')
      do i=1,n
        fields=[(real(i-5*k)/64,k=1,14)]
        fields(1)=1.+real(i)/256
        fields(2)=real(1+mod(i,15))/16
        fields(3)=real(i-127)/32
        write(8)fields(:cols)
      enddo
      write(8)123.0
      close(8)
      call read_iharm_data_file(name,rho,p,u,b,entropy)
      if(allocated(entropy).neqv.(heat==1))error stop 'entropy allocation'
      do j=1,size(indices)
        i=indices(j)
        write(line,'(3(i4,1x),*(1x,es25.17e3))')mode,heat,i, &
          dble(x1_arr(i)),dble(x2_arr(i)),dble(x3_arr(i)),dble(r_arr(i)),dble(th_arr(i)),dble(ph_arr(i)), &
          rho(i),p(i),u(i)%data,b(i)%data,u(i)%metric,b(i)%metric
        if(heat==1)then
          write(out,'(a,1x,es25.17e3)')trim(line),entropy(i)
        else
          write(out,'(a)')trim(line)
        endif
      enddo
    enddo
  enddo
  close(out)
end program
