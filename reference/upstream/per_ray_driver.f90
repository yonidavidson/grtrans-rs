! Run with powerlaw_heating.in copied to inputs.in in the working directory.
program per_ray_driver
  use grtrans_inputs
  use grtrans, only: grtrans_driver
  use fluid_model, only: fluid_args,source_params,load_fluid_model,unload_fluid_model,assign_source_params_type
  use emissivity, only: emis_params
  use geodesics, only: geokerr_args,initialize_geokerr_args,initialize_pixels,del_geokerr_args
  use ray_trace, only: ray_set,initialize_raytrace_camera,del_raytrace_camera
  implicit none
  type(fluid_args) :: fa
  type(source_params) :: sp(2)
  type(emis_params) :: ep
  type(geokerr_args) :: g
  type(ray_set) :: cameras(8)
  integer, parameter :: picks(*)=[2,5,11]
  integer :: i,p,m,k,j,unit,ix
  real(8) :: frequencies(2)
  character(20) :: file='inputs.in'
  character(100) :: fluidname,emisname,integrator
  call read_inputs(file)
  fluidname=fname;emisname=ename;integrator=iname
  fa%nscl=fnscl;fa%tscl=ftscl;fa%nnthscl=fnnthscl;fa%nnthp=fnnthp;fa%beta=fbeta;fa%np=fnp;fa%tp=ftp
  fa%rin=frin;fa%rout=frout;fa%thin=fthin;fa%thout=fthout;fa%phiin=fphiin;fa%phiout=fphiout
  call load_fluid_model(fluidname,spin,fa)
  frequencies=[fmin,1.7d0*fmin]
  ep%coefindx=coefindx;ep%otherargs=epotherargs(1:nepotherargs);ep%p1=p1;ep%p2=p2;ep%gmax=gmax
  do m=1,2
    sp(m)%mdot=mdotmin;sp(m)%mbh=mbh;sp(m)%muval=muval;sp(m)%gminval=gmin*m
    sp(m)%jetalphaval=jetalpha;sp(m)%nfac=ftscl;sp(m)%bfac=frscl;sp(m)%sigcut=sigcut
    sp(m)%p1=p1;sp(m)%p2=p2;sp(m)%gmax=gmax
    call assign_source_params_type(sp(m),stype)
  enddo
  call initialize_geokerr_args(g,nro*nphi)
  call initialize_pixels(g,use_geokerr,standard,mumin,phi0,spin,uout,uin,rcut,nrotype,a1,a2,b1,b2,nro,nphi,nup)
  g%t0=0d0
  do j=1,8
    call initialize_raytrace_camera(cameras(j),nro,nphi,nvals,19)
    cameras(j)%pixloc=-99.;cameras(j)%pixvals=-99.
  enddo
  open(newunit=unit,file='per_ray_driver.txt',status='replace')
  do p=1,size(picks)
    i=picks(p)
    call grtrans_driver(g,12,cameras,i,2,integrator,emisname,fluidname,sp,ep,2,2,frequencies,nup,1,0)
    do m=1,2
      do k=1,2
        ix=4+(m-1)*2+k
        write(unit,'(3(i0,1x),*(es26.17e3,1x))') i,m,k,cameras(ix)%pixloc(:,i),cameras(ix)%pixvals(:,i)
      enddo
    enddo
  enddo
  do j=1,8
    do i=1,nro*nphi
      if(j<=4.or..not.any(i==picks))then
        if(any(cameras(j)%pixloc(:,i)/=-99.).or.any(cameras(j)%pixvals(:,i)/=-99.)) error stop 'wrong camera or pixel'
      endif
    enddo
    call del_raytrace_camera(cameras(j))
  enddo
  call del_geokerr_args(g)
  call unload_fluid_model(fluidname)
  call delete_inputs()
  close(unit)
end program
