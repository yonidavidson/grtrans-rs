! Build one executable per model against the corresponding corrected upstream object.
program grmhd_window
  use fluid_model, only: fluid,fluid_args,load_fluid_model,initialize_fluid_model,advance_fluid_timestep, &
    get_fluid_vars_arr,del_fluid_model,unload_fluid_model
#ifdef IHARM_CASE
  use fluid_model_iharm, sample=>iharm_vals
#elif defined(HARM3D_CASE)
  use fluid_model_harm3d, sample=>harm3d_vals
#elif defined(THICKDISK_CASE)
  use fluid_model_thickdisk, sample=>thickdisk_vals
#elif defined(MB09_CASE)
  use fluid_model_mb09, sample=>mb09_vals
#else
#error Select an upstream model.
#endif
  implicit none
  integer,parameter :: points=8
  real(8),parameter :: radii(points)=[8d0,8d0,9d0,10d0,11d0,12d0,14d0,16d0]
  real(8),parameter :: angles(points)=[1.1d0,1.2d0,1.3d0,1.4d0,1.5d0,1.7d0,1.9d0,2.1d0]
  real(8),parameter :: spin=.9375d0, steps(*)=[.375d0,.625d0,2d0,3d0]
  integer :: out,stage,i
  real(8) :: interval,elapsed
  type(fluid_args) :: args
  type(fluid) :: f
  type(four_vector) :: ray(points),wave(points)
  character(20) :: model,mode
  call get_command_argument(1,model)
  call get_command_argument(2,mode)
  args%dfile='dump'; args%hfile='header'; args%gfile='grid'; args%sim=''
  args%nt=2; args%indf=40; args%nfiles=1; args%jonfix=1; args%offset=0; args%dindf=1; args%magcrit=0
  if(model=='THICKDISK')then
    call get_command_argument(3,args%gfile)
    if(args%gfile=='')args%gfile='grid'
  endif
  call load_fluid_model(model,spin,args)
  if(any([size(rho_arr),size(p_arr),size(u0_arr),size(vrl_arr),size(vtl_arr),size(vpl_arr), &
    size(b0_arr),size(br_arr),size(bth_arr),size(bph_arr)]/=n*nt))error stop 'stored field extent'
  if(any([size(x1_arr),size(x2_arr),size(x3_arr),size(r_arr),size(th_arr),size(ph_arr)]/=n).or.size(t)/=nt)error stop 'grid extent'
#ifdef IHARM_CASE
  if(allocated(kela_arr).neqv.(eheat==1))error stop 'entropy storage'
  if(eheat==1)then
    if(size(kela_arr)/=n*nt)error stop 'entropy extent'
  endif
#endif
  call initialize_fluid_model(f,model,spin,points)
  interval=tstep
  open(newunit=out,file='samples.txt',status='replace')
  do i=1,points
    ray(i)%data=[-interval*(i-1)/3,radii(i),angles(i),.6d0*i]
    wave(i)%data=0
  enddo
  do stage=0,size(steps)
    elapsed=0
    if(stage>0)then
      elapsed=interval*steps(max(1,stage))
      call advance_fluid_timestep(model,elapsed)
    endif
    if(mode=='wrapper')then
      call get_fluid_vars_arr(ray,wave,spin,f)
    else
#ifdef IHARM_CASE
      call sample(ray,real(spin),f%rho,f%p,f%b,f%u,f%bmag,f%kela,f%gamma)
#else
      call sample(ray,real(spin),f%rho,f%p,f%b,f%u,f%bmag)
#endif
    endif
    write(out,'(i0,1x,i0,1x,es25.17e3)')stage,indf,elapsed
    do i=1,points
      if(any(f%u(i)%metric/=f%b(i)%metric))error stop 'different sample metrics'
      write(out,'(*(es25.17e3,:,1x))',advance='no')ray(i)%data,f%rho(i),f%p(i),f%bmag(i), &
        f%u(i)%data,f%b(i)%data,f%u(i)%metric
#ifdef IHARM_CASE
      write(out,'(1x,es25.17e3)',advance='no')f%gamma
      if(eheat==1)write(out,'(1x,es25.17e3)',advance='no')f%kela(i)
#endif
      write(out,'()')
    enddo
  enddo
  close(out)
  call del_fluid_model(f)
  call unload_fluid_model(model)
  if(any([allocated(rho_arr),allocated(p_arr),allocated(u0_arr),allocated(vrl_arr),allocated(vtl_arr),allocated(vpl_arr), &
    allocated(b0_arr),allocated(br_arr),allocated(bth_arr),allocated(bph_arr),allocated(x1_arr),allocated(x2_arr), &
    allocated(x3_arr),allocated(r_arr),allocated(th_arr),allocated(ph_arr),allocated(t)]))error stop 'storage survived teardown'
#ifdef IHARM_CASE
  if(allocated(kela_arr))error stop 'retained electron entropy'
#endif
end program
