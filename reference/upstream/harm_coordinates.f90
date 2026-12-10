program harm_coordinates
  use fluid_model_harm, only: findx2harm, transformbl2mksh, umksh2uks
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: n=9
  real,parameter :: slopes(*)=[0.,0.3,0.8,1.,1.75]
  real :: th(n),r(n),x1(n),x2(n),h
  real(8) :: residual(n),probe(n)
  type(four_vector) :: input(n),explicit(n),default(n)
  integer :: i,j,k,out
  character(20) :: arg
  call get_command_argument(1,arg)
  if(arg=='--south-pole')then
    call transformbl2mksh([1.],[acos(-1.)],x1(:1),x2(:1),0.3)
    write(*,*)'returned pole',x2(1)
    stop
  endif
  th=[0.,1.e-6,0.03,0.7,1.570795,1.570798,2.9,3.14,nearest(acos(-1.),-1.)]
  r=[0.03,1.,1.000001,1.65,6.25,15.3,45.,1200.,1.e6]
  do i=1,n
    input(i)%data=[(dble(i*3-j*7)/13d0,j=1,4)]
    input(i)%metric=[(dble(i*8-j*3)/11d0,j=1,10)]
    probe(i)=(i-2)/7.375d0
  enddo
  open(newunit=out,file='harm_coordinates.txt',status='replace')
  do k=1,size(slopes)
    h=slopes(k)
    call transformbl2mksh(r,th,x1,x2,h)
    explicit=umksh2uks(input,r,x2,h)
    default=umksh2uks(input,r,x2)
    do i=1,n
      if(any(explicit(i)%metric/=input(i)%metric).or.any(default(i)%metric/=input(i)%metric))error stop 'metric changed'
      residual(i)=findx2harm(probe(i),[dble(th(i)),dble(h)])
      write(out,'(*(es25.17e3,1x))')dble(h),dble(r(i)),dble(th(i)),probe(i),residual(i), &
         dble(x1(i)),dble(x2(i)),input(i)%data,input(i)%metric,explicit(i)%data,default(i)%data
    enddo
  enddo
  close(out)
end program
