program harmpi_coordinates
  use fluid_model_harmpi, only: findx2harmpi,transformbl2mksh,umksh2uks,hslope
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: n=10
  real(8),parameter :: slopes(*)=[0d0,0.300000048d0,0.817654321d0,1d0,1.75d0]
  real :: th(n),r(n),ph(n),x1(n),x2(n),x3(n)
  real(8) :: probe(n),args(n,2),residual(n)
  type(four_vector) :: v(n),u(n)
  integer :: i,j,k,out
  th=[0.,1.e-6,0.03,0.7,1.570795,1.570798,2.06,2.9,3.14,nearest(acos(-1.),-1.)]
  r=[0.03,1.,1.000001,1.65,4.5,6.25,15.3,45.,1200.,1.e6]
  probe=[-1.2d0,-1d0,-.95d0,-.81d0,-.1d0,0d0,.25d0,.58d0,.998d0,1.1d0]
  do i=1,n
    ph(i)=(i-4)*0.79
    v(i)%data=[(dble(i*3-j*7)/13d0,j=1,4)]
    v(i)%metric=[(dble(i*8-j*3)/11d0,j=1,10)]
  enddo
  open(newunit=out,file='harmpi_coordinates.txt',status='replace')
  do k=1,size(slopes)
    hslope=slopes(k)
    args(:,1)=dble(th);args(:,2)=[(hslope+(i-1)*0.035d0,i=1,n)]
    residual=findx2harmpi(probe,args)
    call transformbl2mksh(r,th,ph,x1,x2,x3)
    u=umksh2uks(v,r,x2)
    do i=1,n
      if(any(u(i)%metric/=v(i)%metric))error stop 'metric changed'
      write(out,'(*(es25.17e3,1x))')hslope,args(i,2),dble(r(i)),dble(th(i)),dble(ph(i)),probe(i), &
        findx2harmpi(probe(i),args(i,:)),residual(i),dble(x1(i)),dble(x2(i)),dble(x3(i)), &
        v(i)%data,v(i)%metric,u(i)%data
    enddo
  enddo
  close(out)
end program
