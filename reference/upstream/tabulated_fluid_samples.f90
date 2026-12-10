! Sample both disk surfaces and one jet grid through the camera's fluid interface.
program tabulated_fluid_samples
  use fluid_model, only: fluid,fluid_args,load_fluid_model,unload_fluid_model,initialize_fluid_model,del_fluid_model, &
    get_fluid_vars,get_numdisk_fluidvars,get_phat_fluidvars,get_ffjet_fluidvars
  use fluid_model_ffjet, only: p_arr
  use fluid_model_thindisk, only: init_thindisk
  use fluid_model_phatdisk, only: init_phatdisk
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: n=6,nf=5
  character(20),parameter :: names(*)=[character(20)::'NUMDISK','PHATDISK','FFJET']
  real(8),parameter :: spins(*)=[-.375d0,0d0,.65625d0],radii(*)=[6.871234567d0,8.123456789d0,12.77d0,18.23d0,39.8d0,53.5d0]
  real(8),parameter :: angles(*)=[.3d0,1.17d0,1.57d0,1.87d0,2.77d0,1.02d0]
  character(20) :: disk_input='phat.in'
  type(fluid_args)::fa
  type(fluid)::f
  type(four_vector)::x(n),k(n)
  real(8)::spin,values(31+nf),expected(31+nf,n)
  integer::m,s,i,u,pass
  open(newunit=u,file='tabulated_fluid_samples.txt',status='replace')
  fa%mbh=12.5d0;fa%mdot=.072d0;fa%rin=-1d0;fa%rout=1d8
  fa%tscl=1.23d0;fa%rscl=.875d0;fa%nw=23;fa%nfreq_tab=nf;fa%nr=20;fa%rmax=170d0
  fa%wmin=.002d0;fa%wmax=600d0;fa%fmin=2.4d14;fa%fmax=8.8d17;fa%sigt=.32d0;fa%fcol=1.8d0
  do i=1,n
    x(i)%data=[-dble(i),radii(i),angles(i),.37d0*i-1.45d0]
    k(i)%data=[1.5d0,.3d0,.01d0*i,-.032d0]
    x(i)%metric=0d0;k(i)%metric=0d0
  enddo
  do s=1,size(spins)
    spin=spins(s)
    do m=1,size(names)
      fa%dfile='disk.bin'
      if(m==3)fa%dfile='jet.dat'
      if(m==2)then
        ! The original optional-argument camera path passes an undefined ifile
        ! and does not allocate the frequency grid. Use its file-based initializer.
        open(20,file=disk_input,status='replace')
        write(20,'(a)') '&thindisk mbh=12.5, mdot=.072 /', &
          '&phatdisk nw=23, nfreq_tab=5, nr=20, rmax=170, wmin=.002, wmax=600, fmin=2.4e14, fmax=8.8e17, sigt=.32, fcol=1.8 /'
        close(20)
        call init_thindisk(real(spin),mdott=real(fa%mdot),mbht=real(fa%mbh),rint=real(fa%rin),routt=real(fa%rout))
        call init_phatdisk(real(spin),disk_input)
      else
        call load_fluid_model(names(m),spin,fa)
      endif
      ! The FFJET file has no pressure column. The Rust camera uses zero.
      if(m==3)p_arr=0.
      do pass=1,2
        call initialize_fluid_model(f,names(m),spin,n)
        if(pass==1)then
          call get_fluid_vars(x,k,spin,f)
          write(u,'(a,1x,i0,1x,es26.17e3)')trim(names(m)),f%model,spin
        else
          select case(m)
          case(1)
            call get_numdisk_fluidvars(x,k,real(spin),f)
          case(2)
            call get_phat_fluidvars(x,k,real(spin),f)
          case(3)
            call get_ffjet_fluidvars(x,real(spin),f)
          end select
        endif
        do i=1,n
          values=0
          if(m/=2)values(1)=f%rho(i)
          if(m==3)then
            values(2)=f%p(i)
            values(3)=f%bmag(i)
          endif
          values(4:7)=f%u(i)%data; values(8:11)=f%b(i)%data
          values(12:21)=f%u(i)%metric; values(22:31)=f%b(i)%metric
          if(m==2)values(32:)=f%fnu(i,:)
          if(pass==1)then
            expected(:,i)=values
            write(u,'(*(es26.17e3,1x))') x(i)%data,values
          else
            if(any(values/=expected(:,i)))error stop 'standalone differs from array sampler'
          endif
        enddo
        call del_fluid_model(f)
      enddo
      call unload_fluid_model(names(m))
    enddo
  enddo
  close(u)
end program
