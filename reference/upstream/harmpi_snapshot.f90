! Run once per layout, coordinate family and electron-entropy option.
program harmpi_snapshot
  use fluid_model_harmpi
  implicit none
  character(8) :: arg
  character(100) :: dump,geom
  integer :: compact,geometry_mode,heating,i,j,ix,iy,iz,out
  real :: row(64),g(58),xyz(6),h(70)
  real(8),allocatable :: rho(:),energy(:),ea(:),eb(:),ec(:),ed(:)
  type(four_vector),allocatable :: vel(:),field(:)
  integer,parameter :: samples(*)=[1,2,40,41,80,129,231,320]
  call get_command_argument(1,arg);read(arg,*)compact
  call get_command_argument(2,arg);read(arg,*)geometry_mode
  call get_command_argument(3,arg);read(arg,*)heating
  nx1=4;nx2=2;nx3=40;n=nx1*nx2*nx3
  asim=.75;call read_bl3_vars();hslope=.375d0
  BL=merge(3,1,geometry_mode==1);SDUMP=compact;DOKTOT=geometry_mode
  eHEAT=merge(1,0,heating==1);eCOND=merge(1,0,heating==2)
  dlen=merge(merge(17,8,heating>0),merge(53,42,heating>0),compact==1)
  h=0;h(2:7)=[nx1,nx2,nx3,nx1,nx2,nx3];h(11)=startx1;h(19)=asim;h(20)=1.5;h(36)=hslope
  h(38:41)=[merge(14,8,heating>0),DOKTOT,eHEAT,eCOND]
  h(47:61)=real([rbr,npow2,cpow2,global_x10,global_x20,global_fracdisk,global_fracjet,global_r0disk, &
   global_rdiskend,global_r0jet,global_rjetend,global_jetnu2,0d0,global_r0grid,BL])
  h(63:65)=real([global_jetnu1,global_disknu1,global_disknu2]);h(68)=compact
  ! Use exactly the extended-header geometry written to the fixture.
  startx1=h(11);global_r0disk=h(54);global_rdiskend=h(55);global_r0jet=h(56);global_rjetend=h(57);global_r0grid=h(60)
  dump='native-dump';geom='native-grid'
  open(77,file=dump,access='stream',form='unformatted',status='replace');write(77)'dump'//achar(10)
  open(78,file=geom,access='stream',form='unformatted',status='replace');write(78)'grid'//achar(10)
  do i=1,n
    ix=(i-1)/80;iy=mod((i-1)/40,2);iz=mod(i-1,40)
    xyz=[1.25+ix*.25,-.375+iy*.75,iz*.125,4.+ix,0.875+iy,iz*.125]
    row=[(real(i+3*j)/128.,j=1,64)]
    g=0;g(4:9)=xyz;g(10)=-1;g(11)=.0625;g(14)=.0625;g(15)=1.25;g(20)=1.5;g(25)=2.
    g(26)=-1.;g(27)=.03125;g(42)=1.125;g(48)=1.5+ix*.25;g(52)=-.0625;g(53)=1.+iy*.25
    if(compact==0)row(4:9)=xyz
    if(mod(i,2)==0)row(merge(2,11,compact==1))=-0.25
    write(77)row(:dlen);write(78)g
  enddo
  close(77);close(78)
  if(compact==1)call read_harmpi_grid_file(geom)
  call read_harmpi_data_file(dump,rho,energy,vel,field,ea,eb,ec,ed)
  open(newunit=out,file='snapshot.txt',status='replace')
  write(out,'(a,1x,3(i0,1x),*(es25.17e3,1x))')'header',compact,geometry_mode,heating,dble(h)
  do j=1,size(samples)
    i=samples(j)
    write(out,'(i0,1x,*(es25.17e3,1x))',advance='no')i,dble(x1_arr(i)),dble(x2_arr(i)),dble(x3_arr(i)), &
        dble(r_arr(i)),dble(th_arr(i)),dble(ph_arr(i)),rho(i),energy(i),vel(i)%data,field(i)%data,vel(i)%metric
    if(any(vel(i)%metric/=field(i)%metric))error stop 'metric differs'
    if(heating>0)write(out,'(*(es25.17e3,1x))',advance='no')ea(i),eb(i),ec(i),ed(i)
    write(out,*)
  enddo
  close(out)
end program
