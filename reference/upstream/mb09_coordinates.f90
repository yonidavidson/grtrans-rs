program mb09_coordinates
  use fluid_model_mb09, only: calcrmks,calcthmks,findx2mks6,findx2mks,findx1mks, &
    transformbl2mks,umks2uks,xbr,calcrmks_single,calcthmks8_single,calcthmks_single, &
    calcthmks6,calcthmks6_single,calcthmks6_8,calcthmks6_8single
  use class_four_vector, only: four_vector
  implicit none
  integer, parameter :: n=12
  real(8), parameter :: breaks(*)=[dble(log(500.)),8.875000134d0,9.375d0,dble(log(1.e5)),25d0]
  real(8) :: base_x(n),x(n),y(n),rad(n),angle(n),test_r(n),alt(n)
  real :: r(n),th(n),ph(n),single(n),alt_single(n),xs(n),ys(n),zs(n)
  type(four_vector) :: v(n),u(n)
  integer :: i,j,k,out
  base_x=[.05d0,.25d0,.5d0,.75d0,1.25d0,2.75d0,4d0,6d0,8.75d0,9d0,9.375d0,9.85d0]
  y=[.001d0,.025d0,.125d0,.25d0,.4d0,.499999d0,.5d0,.500001d0,.75d0,.85d0,.975d0,.999d0]
  r=[1.,1.0001,1.25,2.5,4.75,5.,8.,15.,40.,82.,1200.,17000.]
  test_r=dble(r)+1.7d-8
  th=[0.01,.05,.125,.95,1.52,1.570795,1.570798,1.88,2.55,2.8,3.08,3.13]
  do i=1,n
    ph(i)=real(i-4)*.79
    v(i)%data=[(dble(i*3-4*j)/13d0,j=1,4)]
  enddo
  open(newunit=out,file='mb09_coordinates.txt',status='replace')
  do k=1,size(breaks)
    xbr=breaks(k)
    x=base_x*min(1d0,(xbr+0.975d0)/maxval(base_x))
    rad=calcrmks(x,xbr)
    angle=calcthmks(y,test_r)
    single=calcthmks(real(y),real(test_r))
    alt=calcthmks6_8(y,test_r)
    alt_single=calcthmks6(real(y),real(test_r))
    call transformbl2mks(r,th,ph,xs,ys,zs)
    u=umks2uks(v,x,y,xbr)
    do i=1,n
      write(out,'(*(es25.17e3,1x))')xbr,x(i),y(i),test_r(i),dble(r(i)),dble(th(i)),dble(ph(i)), &
        rad(i),calcrmks_single(x(i),xbr),angle(i),calcthmks8_single(y(i),test_r(i)),dble(single(i)), &
        dble(calcthmks_single(real(y(i)),real(test_r(i)))),alt(i),calcthmks6_8single(y(i),test_r(i)), &
        dble(alt_single(i)),dble(calcthmks6_single(real(y(i)),real(test_r(i)))),findx1mks(x(i),[test_r(i),xbr]), &
        findx2mks6(y(i),[test_r(i),dble(th(i))]),findx2mks(y(i),[test_r(i),dble(th(i))]), &
        dble(xs(i)),dble(ys(i)),dble(zs(i)),v(i)%data,u(i)%data
    enddo
  enddo
  close(out)
end program
