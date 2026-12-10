program koral_coordinates
  use fluid_model_koral, only: theta2=>transformmksh32bl,polar2=>transformbl2mksh3
  use fluid_model_koral3d, only: theta3=>transformmksh32bl,polar3=>transformbl2mksh3
  implicit none
  integer,parameter :: n=12
  real :: r(n),x(n),th(n),t2(n),t3(n),p2(n),p3(n),back2(n),back3(n),h,a,b,p
  integer :: i,k,out
  x=[0.,.0001,.02,.1,.25,.499999,.5,.500001,.72,.86,.99,1.]
  r=[1.01,1.5,2.,4.25,9.,15.,22.,33.5,68.,120.,710.,1600.]
  th=[0.,1.e-6,.03,.12,.4,1.570795,1.570798,1.85,2.5,3.02,3.13,3.1415925]
  open(newunit=out,file='koral_coordinates.txt',status='replace')
  do k=1,6
    select case(k)
    case(1)
      h=.3;a=0.;b=0.;p=1.
    case(2)
      h=.72;a=.1;b=.175;p=.75
    case(3)
      h=.91;a=-.125;b=.042;p=1.5
    case(4)
      h=.24;a=.09;b=.125;p=-.25
    case(5)
      h=.618;a=.0625;b=.078125;p=0.
    case(6)
      h=.5;a=.5;b=.5;p=1.
    end select
    call theta2(x,r,t2,h,a,b,p);call theta3(x,r,t3,h,a,b,p)
    call polar2(th,r,p2,h,a,b,p);call polar3(th,r,p3,h,a,b,p)
    call polar2(t2,r,back2,h,a,b,p);call polar3(t3,r,back3,h,a,b,p)
    do i=1,n
      write(out,'(*(es25.17e3,1x))')dble(h),dble(a),dble(b),dble(p),dble(r(i)),dble(x(i)),dble(th(i)), &
          dble(t2(i)),dble(t3(i)),dble(p2(i)),dble(p3(i)),dble(back2(i)),dble(back3(i))
    enddo
  enddo
  close(out)
end program
