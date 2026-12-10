! Link against the HARMPI module at c76cb11. No numerical corrections required.
program harmpi_bl3_kernels
  use fluid_model_harmpi, only: read_bl3_vars,calcrmks,calcrmks_single,global_x10,global_x20,to1stquadrant,Ftr,Ftrgen,Fangle, &
    limlin,limlin_array,mins,mins_single,maxs,minmaxs,thetaofx2,func1,sinth0,th2in,sinth1in,func2,calcthmksbl3,calcth_cylindrified
  implicit none
  integer, parameter :: ncase=21
  real(8) :: x(ncase),y(ncase),width(ncase),level(ncase),dir(ncase),r(ncase),folded(ncase),nu(ncase)
  real(8) :: values(ncase,22),rbase,ybase
  integer :: mirrored(ncase),i
  call read_bl3_vars()
  x=[-4.5d0,-3d0,-2.25d0,-2d0,-1.5d0,-1d0,-.999999d0,-.5d0,-.25d0,-.01d0,0d0,.2d0,.25d0,.5d0,&
     .999999d0,1d0,1.000001d0,1.5d0,2d0,3.25d0,4.5d0]
  rbase=calcrmks_single(global_x10)
  ybase=global_x20
  do i=1,ncase
    y(i)=(i-10)*.125d0
    width(i)=.25d0+.125d0*mod(i,4)
    level(i)=.5d0-.125d0*i
    dir(i)=mod(i,3)-1
    nu(i)=.25d0*mod(i,7)+.125d0
    r(i)=rbase*2d0**((i-11)/3d0)
  enddo
  call to1stquadrant(x,folded,mirrored)
  values(:,1)=Ftr(x)
  values(:,2)=Ftrgen(x,-.5d0,.5d0,2d0,-3d0)
  values(:,3)=Fangle(x)
  values(:,4)=limlin(x,.5d0,.25d0,-.75d0)
  values(:,5)=limlin_array(x,y,width,level)
  values(:,6)=mins(x,y,width)
  values(:,7)=mins_single(x,.5d0,.25d0)
  values(:,8)=maxs(x,y,width)
  values(:,9)=minmaxs(x,y,width,dir)
  values(:,10)=folded
  values(:,11)=mirrored
  values(:,12)=thetaofx2(x,nu)
  values(:,13)=func1(r,folded)
  values(:,14)=sinth0(ybase+0*x,rbase+0*x,r)
  values(:,15)=th2in(rbase,r,ybase,folded)
  values(:,16)=sinth1in(rbase,r,ybase,folded)
  values(:,17)=func2(rbase,r,ybase,folded)
  values(:,18)=calcthmksbl3(x,r)
  values(:,19)=calcth_cylindrified(x,r)
  values(:,20)=calcrmks(log(r))
  values(:,21)=rbase
  values(:,22)=ybase
  do i=1,ncase
    write(*,'(*(es25.17e3,1x))')x(i),y(i),width(i),level(i),dir(i),nu(i),r(i),values(i,:)
  enddo
end program
