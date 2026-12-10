program iharm_coordinates
  use fluid_model_iharm, only: hslope,poly_xt,poly_alpha,mks_smooth,startx1, &
    calcthmksh,calcthmmks,findx2iharm_array,findx2mksh,findx2mmks, &
    transformbl2mksh,transformbl2mmks,umksh2uks,ummks2uks
  use class_four_vector, only: four_vector
  implicit none
  integer, parameter :: n=10
  real(8), parameter :: slopes(*)=[0.3d0,0.75d0,1.5d0]
  real :: r(n),th(n),ph(n),x1(n),x2(n),x3(n)
  real(8) :: radial(n),polar(n),args(n,2),shifted(n),res(n),forward(n)
  type(four_vector) :: v(n),ks(n)
  integer :: mode,j,i,k,out
  open(newunit=out,file='iharm_coordinates.txt',status='replace')
  r=[1.5,2.,3.7,6.,11.,20.,42.,120.,1.e3,1.e5]
  th=[0.,0.001,0.035,0.65,1.5,1.570797,2.1,2.9,3.13,nearest(acos(-1.),-1.)]
  do i=1,n
    ph(i)=real(i-4)*0.82
    radial(i)=dble(log(r(i)))+1.2345678d-8
    polar(i)=(i-1.3d0)/9.1d0
    v(i)%data=[(dble(i*3-k*7)/13d0,k=1,4)]
  enddo
  do j=1,3
    hslope=slopes(j)
    mks_smooth=0.2d0*j
    poly_xt=0.75d0+0.05d0*j
    poly_alpha=2*j
    startx1=log(1.3d0)
    args(:,1)=dble(th)
    args(:,2)=hslope+[(i-1,i=1,n)]
    shifted=findx2iharm_array(polar,args)
    do mode=0,1
      if(mode==0)then
        forward=calcthmksh(polar)
        args(:,1)=dble(th)
        res=findx2mksh(polar,args)
        call transformbl2mksh(r,th,ph,x1,x2,x3)
        ks=umksh2uks(v,r,real(polar))
      else
        forward=calcthmmks(real(polar),real(radial))
        args(:,1)=radial
        args(:,2)=dble(th)
        res=findx2mmks(polar,args)
        call transformbl2mmks(r,th,ph,x1,x2,x3)
        ks=ummks2uks(v,radial,polar)
      endif
      do i=1,n
        write(out,'(i1,1x,*(es25.17e3,1x))')mode,hslope,mks_smooth,poly_xt,poly_alpha,startx1, &
          dble(r(i)),dble(th(i)),dble(ph(i)),radial(i),polar(i),forward(i),shifted(i),res(i), &
          dble(x1(i)),dble(x2(i)),dble(x3(i)),v(i)%data,ks(i)%data
      enddo
    enddo
  enddo
  close(out)
end program
