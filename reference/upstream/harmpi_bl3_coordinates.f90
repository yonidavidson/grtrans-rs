program harmpi_bl3_coordinates
  use fluid_model_harmpi, only: read_bl3_vars, calcrmks, calcrmks_single, findx1mks, calcthmksbl3, findx2mksbl3, &
    calcth_cylindrified,transformbl2mksbl3,umks2uksbl3,drdx, &
    rbr,xbr,R0,npow2,cpow2,startx1,global_x10,global_x20,global_fracdisk,global_fracjet, &
    global_r0disk,global_rdiskend,global_r0jet,global_rjetend,global_jetnu2,global_r0grid, &
    global_jetnu1,global_disknu1,global_disknu2
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: n=12
  integer :: i,j,k,out
  real(8) :: x(n),y(n),rad(n),h(70),args(n,5),a(n,2),rr(n),theta(n),cc(n),tr(n),vdata(4),scalar_r,scalar_diff
  real :: r(n),th(n),ph(n),x1(n),x2(n),x3(n)
  type(four_vector) :: v(n),u(n)
  character(10) :: mode
  call get_command_argument(1,mode)
  if(mode/='grid'.and.mode/='numeric')error stop 'choose grid or numeric'
  if(mode=='grid')then
    allocate(drdx(16,n));drdx=0
    do i=1,n
      drdx(6,i)=i*0.77;drdx(10,i)=(i-4)*(-.19);drdx(11,i)=(i+2)*.42
    enddo
  endif
  x=[.03d0,.125d0,.25d0,.75d0,1.05d0,1.25d0,1.4d0,1.7d0,2.8d0,3.45d0,4.4d0,4.85d0]
  y=[-.999d0,-.9d0,-.625d0,-.5d0,-.25d0,-.001d0,.001d0,.25d0,.5d0,.625d0,.85d0,.999d0]
  th=[.005,.123,.32,.9,1.2,1.57079,1.57080,1.88,2.22,2.7,3.02,3.138]
  do i=1,n
    ph(i)=real(i-4)*.79
    v(i)%data=[(dble(i*3-j*7)/13d0,j=1,4)]
  enddo
  open(newunit=out,file='harmpi_bl3_'//trim(mode)//'.txt',status='replace')
  do k=1,2
    call read_bl3_vars()
    if(k==2)then
      rbr=24d0;R0=.2d0;xbr=log(rbr-R0);npow2=3d0;cpow2=.12d0
      startx1=log(2.55d0-R0);global_x10=log(1.5d0);global_x20=-.96d0
      global_r0disk=5d0;global_rdiskend=22d0;global_r0jet=6d0;global_rjetend=120d0;global_r0grid=2.55d0
      global_disknu1=-1.1d0;global_disknu2=.6d0;global_jetnu1=-1.4d0;global_jetnu2=.8d0
    endif
    h=0;h(11)=startx1;h(37)=R0;h(47:61)=[rbr,npow2,cpow2,global_x10,global_x20,global_fracdisk,global_fracjet,&
       global_r0disk,global_rdiskend,global_r0jet,global_rjetend,global_jetnu2,0d0,global_r0grid,3d0]
    h(63:65)=[global_jetnu1,global_disknu1,global_disknu2]
    rad=calcrmks(x);r=real(rad*1.025d0)
    args(:,1)=dble(r);args(:,2)=R0;args(:,3)=xbr;args(:,4)=npow2;args(:,5)=cpow2
    a(:,1)=rad;a(:,2)=dble(th)
    rr=findx1mks(x,args);theta=calcthmksbl3(y,rad);cc=calcth_cylindrified(y,rad);tr=findx2mksbl3(y,a)
    call transformbl2mksbl3(r,th,ph,x1,x2,x3)
    u=umks2uksbl3(v,x,y)
    write(out,'(a,1x,*(es25.17e3,1x))')'header',h
    do i=1,n
      vdata=u(i)%data
      scalar_r=calcrmks_single(x(i))
      scalar_diff=findx1mks(x(i),args(i,:))
      write(out,'(*(es25.17e3,1x))')x(i),y(i),dble(r(i)),dble(th(i)),dble(ph(i)), &
        rad(i),scalar_r,rr(i),scalar_diff,theta(i),cc(i),tr(i), &
        dble(x1(i)),dble(x2(i)),dble(x3(i)),v(i)%data,vdata
    enddo
  enddo
  close(out)
end program
