program hotspot_fluid
  use fluid_model, only: fluid,advance_fluid_timestep,get_hotspot_fluidvars,get_schnittman_hotspot_fluidvars
  use fluid_model_hotspot, only: init_hotspot,advance_hotspot_timestep,hotspot_vals
  use fluid_model_hotspot_schnittman, only: init_schnittman_hotspot,advance_schnittman_hotspot_timestep, &
     schnittman_hotspot_vals,rspot,r0spot,n0spot,tspot
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: n=12
  real,parameter :: steps(*)=[.375,12.345679,-.125]
  real,parameter :: spins(*)=[-.8901234,.50001234,.9375432]
  type(four_vector) :: x(n),k(n),local_x(n),local_u(n),local_b(n)
  real(8) :: local_n(n), result(24)
  type(fluid) :: f
  real :: a,rs,r0,n0,cut,dens(n)
  integer :: config,stage,i,model,out
  character(20),parameter :: bl_model='HOTSPOT',sc_model='SCHNITTMAN'
  character(12) :: mode
  call get_command_argument(1,mode)
  allocate(f%rho(n),f%bmag(n),f%u(n),f%b(n))
  open(newunit=out,file='hotspot_fluid.txt',status='replace')
  do config=1,3
    a=spins(config);rs=.31256789*config;r0=6.0156789+config/4.;n0=1.314159e4/config
    call init_schnittman_hotspot(rs=rs,r0=r0,n0=n0)
    call init_hotspot(rs=rs,r0=r0,n0=n0,bl=config-2)
    cut=r0+4*rs
    do i=1,n
      x(i)%data=[dble(i-5)*.357891d0,2.3d0+i*.555655d0,.55d0+i*.13579d0,-.90d0+i*.12123d0]
      k(i)%data=[1d0,.015d0,-.01d0,.03d0]
    enddo
    x(1)%data=[0d0,dble(r0),acos(0d0),0d0]
    x(2)%data=[0d0,dble(nearest(cut,-1.)),acos(0d0),0d0]
    x(3)%data=[0d0,dble(cut)-1d-9,acos(0d0),0d0]
    x(4)%data=[0d0,dble(nearest(cut,1.)),acos(0d0),0d0]
    x(5)%data=[-123456.78125d0,dble(r0),acos(0d0),-123456.78125d0/(dble(r0)**1.5d0+a)]
    x(6)%data=[1d0,2.05d0,.92d0,-1.49d0]
    x(7)%data=[.375d0,dble(r0)+.2d0,acos(0d0)-.025d0,-acos(0d0)+.1d0]
    x(8)%data=[1d0,dble(r0),acos(0d0),-acos(0d0)]
    do stage=0,size(steps)
      if(stage>0)then
        if(mode=='dispatch')then
          call advance_fluid_timestep(sc_model,dble(steps(max(1,stage))))
          call advance_fluid_timestep(bl_model,dble(steps(max(1,stage))))
        else
          call advance_schnittman_hotspot_timestep(steps(max(1,stage)))
          call advance_hotspot_timestep(steps(max(1,stage)))
        endif
      endif
      write(out,'(a,2(1x,i0),1x,*(es25.17e3,1x))')'state',config,stage,dble(a),dble(rspot),dble(r0spot), &
        dble(n0spot),dble(tspot),dble(merge(steps(max(1,stage)),0.,stage>0))
      call schnittman_hotspot_vals(x,a,dens)
      do model=1,2
        if(model==1)then
          call get_schnittman_hotspot_fluidvars(x,a,f)
          if(any(f%rho/=dens))error stop 'standalone density mismatch'
        else
          call get_hotspot_fluidvars(x,k,a,f)
          call hotspot_vals(x,k,dble(a),local_n,local_b,local_u,local_x)
        endif
        do i=1,n
          if(any(f%u(i)%metric/=f%b(i)%metric))error stop 'inconsistent metric'
          result(1:20)=[dble(f%rho(i)),dble(f%bmag(i)),f%u(i)%data,f%b(i)%data,f%u(i)%metric]
          if(model==2)then
            if(any(local_x(i)%metric/=f%u(i)%metric))error stop 'spot-frame metric'
            result(21:24)=local_x(i)%data
          endif
          write(out,'(a,i1,1x,*(es25.17e3,1x))')'spot',model,x(i)%data,result(:merge(24,20,model==2))
        enddo
      enddo
    enddo
  enddo
  close(out)
end program
