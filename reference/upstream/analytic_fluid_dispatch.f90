program analytic_fluid_dispatch
  use fluid_model, only: fluid,fluid_args,load_fluid_model,unload_fluid_model,initialize_fluid_model,del_fluid_model, &
    get_fluid_vars,get_thindisk_fluidvars,get_powerlaw_fluidvars,get_sariaf_fluidvars,get_toy_fluidvars,get_sphacc_fluidvars
  use class_four_vector, only: four_vector
  use fluid_model_powerlaw, only: del_powerlaw
  use fluid_model_toy, only: del_toy
  use fluid_model_sphacc, only: uvals,vvals,tvals,rvals
  implicit none
  integer,parameter :: n=6
  character(20), parameter :: names(*)=[character(20)::'THINDISK','POWERLAW','SARIAF','TOY','SPHACC']
  real(8), parameter :: spins(*)=[-.375d0,0d0,.65625d0]
  real(8), parameter :: radii(*)=[3.125d0,5.75d0,8.125d0,12.77d0,39.8d0,83.5d0]
  real(8), parameter :: angles(*)=[.3d0,1.17d0,1.57d0,1.87d0,2.77d0,1.02d0]
  type(fluid_args)::fa
  type(fluid)::f
  type(four_vector)::x(n),k(n)
  real(8)::spin,values(32),expected(32,n)
  integer::m,s,i,j,u,pass
  open(newunit=u,file='analytic_fluid_dispatch.txt',status='replace')
  fa%nscl=2.75d6;fa%nnthscl=7.25d4;fa%nnthp=2.9d0;fa%beta=1.25d0
  fa%np=-.125d0;fa%tp=.375d0;fa%rin=3.5d0;fa%rout=80d0;fa%thin=-1.25d0;fa%thout=1.25d0
  fa%phiin=.15d0;fa%phiout=2.25d0;fa%mbh=10d0;fa%mdot=.1d0;fa%bl06=0
  do i=1,n
    x(i)%data=[-dble(i),radii(i),angles(i),.37d0*i-1.45d0]
    k(i)%data=[1.5d0,.3d0,.01d0*i,-.032d0]
    x(i)%metric=0d0;k(i)%metric=0d0
  enddo
  do s=1,size(spins)
    spin=spins(s)
    do m=1,size(names)
      fa%tscl=1.125d11
      if(m==4)fa%tscl=.8d0
      fa%bl06=mod(s,2)
      call load_fluid_model(names(m),spin,fa)
      do pass=1,2
        call initialize_fluid_model(f,names(m),spin,n)
        do i=1,n
          f%u(i)%data=[1d0,0d0,0d0,.1d0]
          f%b(i)%data=0d0
          f%u(i)%metric=37d0;f%b(i)%metric=37d0
        enddo
        ! This scalar overload leaves every sampled field unchanged.
        f%rho=-89.
        call get_fluid_vars(x(1),k(1),spin,f)
        if(any(f%rho/=-89.))error stop 'scalar overload wrote density'
        if(pass==1)then
          call get_fluid_vars(x,k,spin,f)
        else
          select case(m)
          case(1)
            call get_thindisk_fluidvars(x,k,real(spin),f)
          case(2)
            call del_powerlaw()
            call get_powerlaw_fluidvars(x,real(spin),f)
          case(3)
            call get_sariaf_fluidvars(x,real(spin),f)
          case(4)
            call del_toy()
            call get_toy_fluidvars(x,spin,f)
          case(5)
            call get_sphacc_fluidvars(x,f)
          end select
        endif
        if(pass==1)write(u,'(a,1x,i0,1x,es26.17e3)')trim(names(m)),f%model,spin
        do i=1,n
          values=0
          values(1)=f%rho(i)
          if(m==2.or.m==3.or.m==5)values(2)=f%p(i)
          if(m/=1)values(3)=f%bmag(i)
          if(m==2.or.m==3)values(4)=f%rho2(i)
          values(5:8)=f%u(i)%data
          if(m/=4)values(9:12)=f%b(i)%data
          values(13:22)=f%u(i)%metric; values(23:32)=f%b(i)%metric
          if(pass==1)then
            expected(:,i)=values
            write(u,'(*(es26.17e3,1x))') x(i)%data,values
          else
            if(any(values/=expected(:,i)))error stop 'array dispatch differs from standalone sampler'
          endif
        enddo
        call del_fluid_model(f)
        if(allocated(f%u).or.allocated(f%b).or.allocated(f%rho))error stop 'ray arrays not released'
      enddo
      call unload_fluid_model(names(m))
      if(m==5.and.(allocated(uvals).or.allocated(vvals).or.allocated(rvals).or.allocated(tvals)))error stop 'SPHACC table release'
    enddo
  enddo
  close(u)
end program
