! Seed inputs so that both changes and untouched values are observable.
program emis_model_setup
  use emissivity
  implicit none
  integer, parameter :: n=3
  character(100), parameter :: names(*)=[character(100):: &
    'POLSYNCHTH','SYNCHTHAV','SYNCHTHAVNOABS','POLSYNCHPL','SYNCHPL','lambda', &
    'BB','FBB','RHO','BBPOL','INTERP','INTERPPOL', &
    'POLSYNCHSYMTH','HYBRIDTHPL','HYBRIDTH','HYBRIDPL','MAXJUTT','MAXCOMP','BINS','HYBRIDTHBINS','BREMS','SYNCHTHBREMS']
  integer :: m,step
  type(emis) :: e
  type(emis_params) :: ep
  real(8) :: v(n)
  v=[1d0,2d0,3d0]
#ifdef HISTORICAL
  do m=1,12
#else
  do m=1,size(names)
#endif
    call select_emissivity_values(e,names(m))
    e%npts=n; e%tcgs=v*128; e%p=-v; e%gmin=-10-v; e%gmax=-8
    e%freqarr=v+100; e%fnu=v+400
    allocate(e%j(n,e%neq),e%K(n,e%nk));e%j=-17; e%K=11
#ifndef HISTORICAL
    e%nrelbin=2; e%relel_gammas=[-1d0,-4d0]; e%delta_relel_gammas=[-2d0,-8d0]
#endif
    do step=1,2
      ep%gmin=real(v)+real(step)/7; ep%gmax=481.3*step;ep%p1=2.73*step
      ep%mu=[.5,.25,.125]*step; ep%nfreq_tab=n; ep%freq_tab=real(v)*step
#ifndef HISTORICAL
      e%bingammamin=2d0*step; e%bingammamax=32d0*step
#endif
      call emis_model(e,ep)
      call record('dispatch')
      ! Probe the public placeholders directly on their respective models.
      select case(names(m))
        case('INTERP','INTERPPOL')
          call emis_model_interp(e,ep%nfreq_tab,ep%freq_tab)
          call record('interp')
        case('lambda')
          call emis_model_lambda(e)
          call record('lambda')
#ifndef HISTORICAL
        case('POLSYNCHTH')
          call emis_model_synchth(e,ep%mu)
          call record('thermal')
#endif
      end select
    enddo
  enddo
contains
  subroutine record(stage)
    character(*) :: stage
    if(any(e%j/=-17d0).or.any(e%K/=11d0))error stop "configuration changed transfer coefficients"
    write(*,'(a,1x,i0,1x,a,*(:,1x,g0.17))',advance='no') trim(names(m)),step,stage, &
      e%tcgs,e%p,e%gmin,e%gmax,e%freqarr,e%fnu,sum(e%j),sum(e%K)
#ifndef HISTORICAL
    write(*,'(4(1x,g0.17))',advance='no') e%relel_gammas,e%delta_relel_gammas
#endif
    write(*,'()')
  end subroutine
end program
