! Compile against emis.f90, or define HISTORICAL and link emis_old.f90 instead.
program emis_plasma
  use emissivity
  implicit none
  integer, parameter :: n=3, nf=2, nb=4
  character(100), parameter :: names(*)=[character(100):: &
    'POLSYNCHTH','SYNCHTHAV','SYNCHTHAVNOABS','POLSYNCHPL','SYNCHPL','lambda', &
    'BB','FBB','RHO','BBPOL','INTERP','INTERPPOL', &
    'POLSYNCHSYMTH','HYBRIDTHPL','HYBRIDTH','HYBRIDPL','MAXJUTT','MAXCOMP','BINS','HYBRIDTHBINS','BREMS','SYNCHTHBREMS']
  integer :: model,step,i,j
  real(8) :: dens(n),nth(n),field(n),temp(n),freq(nf),flux(n,nf),bins(n,nb)
  type(emis) :: e
#ifdef HISTORICAL
  do model=1,12
#else
  do model=1,size(names)
#endif
    call select_emissivity_values(e,names(model))
    ! Seed every possible destination to expose writes to unrelated fields.
    e%npts=n
    e%ncgs=[-1d0,-2d0,-3d0]; e%ncgsnth=e%ncgs-10; e%bcgs=e%ncgs-20; e%tcgs=e%ncgs-30
    e%fnu=[(-40d0-i,i=1,n*nf)]; e%freqarr=[-51d0,-52d0]
#ifndef HISTORICAL
    ! The public assignment uses nnthcgs(point,bin).
    e%nnthcgs=reshape([(-60d0-i,i=1,n*nb)],[n,nb],order=[2,1])
#endif
    do step=1,2
      dens=[(real(100*step+i,8),i=1,n)]; nth=dens+10; field=dens+20; temp=dens+30
      freq=[(real(100*step+40+j,8),j=1,nf)]
      do i=1,n
        flux(i,:)=[(real(1000*step+10*i+j,8),j=1,nf)]
        bins(i,:)=[(real(2000*step+10*i+j,8),j=1,nb)]
      enddo
#ifdef HISTORICAL
      call assign_emis_params(e,dens,nth,field,temp,flux,freq,nf)
      write(*,'(a,1x,i0,*(1x,i0))') trim(names(model)),step,nint(e%ncgs),nint(e%ncgsnth),nint(e%bcgs), &
        nint(e%tcgs),nint(e%fnu),nint(e%freqarr)
#else
      call assign_emis_params(e,dens,nth,bins,field,temp,flux,freq,nf)
      write(*,'(a,1x,i0,*(1x,i0))') trim(names(model)),step,nint(e%ncgs),nint(e%ncgsnth),nint(e%bcgs), &
        nint(e%tcgs),nint(e%fnu),nint(e%freqarr),nint(transpose(e%nnthcgs))
#endif
    enddo
  enddo
end program
