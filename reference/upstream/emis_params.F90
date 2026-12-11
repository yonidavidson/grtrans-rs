! The old module has no coefficient mask. Its polarized routine always writes all seven columns.
program emis_params_lifecycle
  use emissivity
  use chandra_tab24, only: load_chandra_tab24, del_chandra_tab24
  implicit none
  type(emis_params) :: ep
  type(emis) :: e
  real(8) :: g(1), nu(1)
  integer :: n,mask,i,pass,stored,ray,ray_size,selected
  character(100) :: name
  g=1d0; nu=2d10; name='BBPOL'
  call load_chandra_tab24()
  call select_emissivity_values(e,name)
  call initialize_emissivity(e,1,0,g,g,g)
  e%tcgs=1d8; e%fcol=1.8d0
  ep%nfreq_tab=2; ep%freq_tab=[10.,20.]
#ifndef HISTORICAL
  ep%otherargs=[7d0,11d0]
#endif
  do mask=0,127
#ifdef HISTORICAL
    if(mask>3)exit
#else
    ep%coefindx=[(ibits(mask,i,1),i=0,6)]
#endif
    n=mod(mask,4)
    call initialize_emis_params(ep,n)
    ep%gmin=1.;ep%mu=.5
    do pass=1,2
      if(pass==2)call del_emis_params(ep)
      ray=merge(1,0,allocated(ep%gmin))+2*merge(1,0,allocated(ep%mu))
      ray_size=0
      if(allocated(ep%gmin))ray_size=size(ep%gmin)+size(ep%mu)
      e%K=-71d0
#ifdef HISTORICAL
      selected=127
      call calc_emissivity(nu,e)
      stored=nint(sum(ep%freq_tab))+ep%nfreq_tab
#else
      selected=0
      if(allocated(ep%usecoefs))then
        do i=1,size(ep%usecoefs)
          selected=ibset(selected,ep%usecoefs(i)-1)
        enddo
      endif
      ! Compute from the same selected list even if the input flags have changed.
      ep%coefindx=1-ep%coefindx
      call calc_emissivity(nu,e,ep)
      stored=nint(sum(ep%freq_tab)+sum(ep%otherargs))+ep%nfreq_tab
#endif
      write(*,'(i0,7(1x,i0))') mask,pass,n,ray,ray_size,selected, &
        sum([(merge(2**(i-1),0,e%K(1,i)/=-71d0),i=1,7)]),stored
    enddo
  enddo
  call del_emissivity(e)
  call del_chandra_tab24()
end program
