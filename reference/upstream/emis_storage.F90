! Ray buffers in the active module or the historical build (-DHISTORICAL).
program emis_storage
  use emissivity
  implicit none
  character(100), parameter :: names(*)=[character(100):: &
    'POLSYNCHTH','SYNCHTHAV','SYNCHTHAVNOABS','POLSYNCHPL','SYNCHPL','lambda', &
    'BB','FBB','RHO','BBPOL','INTERP','INTERPPOL', &
    'POLSYNCHSYMTH','HYBRIDTHPL','HYBRIDTH','HYBRIDPL','MAXJUTT','MAXCOMP','BINS','HYBRIDTHBINS','BREMS','SYNCHTHBREMS']
  integer :: model,case_id,n,nf,nb,i
  type(emis) :: e
  real(8), dimension(:), allocatable :: v,nu
  real(8), dimension(:,:), allocatable :: flux,bins
#ifdef HISTORICAL
  do model=1,12
#else
  do model=1,size(names)
#endif
    do case_id=1,3
      select case(case_id)
        case(1)
          n=3; nf=2; nb=4
        case(2)
          n=1; nf=4; nb=2
        case(3)
          n=0; nf=2; nb=1
      end select
      call select_emissivity_values(e,names(model))
      v=[(real(i,8),i=1,n)];nu=[(real(40+i,8),i=1,nf)]
      flux=reshape([(real(i,8),i=1,n*nf)],[n,nf])
      bins=reshape([(real(i,8),i=1,n*nb)],[n,nb])
#ifdef HISTORICAL
      call initialize_emissivity(e,n,nf,v,2*v,3*v)
#else
      call initialize_emissivity(e,n,nf,v,2*v,3*v,nb,2.,32.)
      if(any(e%j/=0d0).or.any(e%K/=0d0))error stop 'uncleared active coefficient buffer'
#endif
      call sizes('init')
      write(*,'(a,*(:,1x,i0))') 'frame',nint(e%rshift),nint(e%incang),nint(e%cosne)
#ifdef HISTORICAL
      call assign_emis_params(e,v,5*v,3*v,4*v,flux,nu,nf)
#else
      call assign_emis_params(e,v,5*v,bins,3*v,4*v,flux,nu,nf)
      if(e%type==ebins.or.e%type==ehybridthbins)call emis_model_bins(e,e%bingammamin,e%bingammamax,e%nrelbin)
#endif
      call del_emissivity(e)
      call sizes('released')
      write(*,'(a)',advance='no') 'kept'
      if(allocated(e%incang))write(*,'(*(:,1x,g0.17))',advance='no')e%incang
      if(allocated(e%freqarr))write(*,'(*(:,1x,g0.17))',advance='no')e%freqarr
      if(allocated(e%ncgsnth))write(*,'(*(:,1x,g0.17))',advance='no')e%ncgsnth
#ifndef HISTORICAL
      if(allocated(e%relel_gammas))write(*,'(*(:,1x,g0.17))',advance='no')e%relel_gammas,e%delta_relel_gammas
#endif
      write(*,'()')
    enddo
  enddo
contains
  integer function length1(arr)
    real(8), allocatable :: arr(:)
    length1=0
    if(allocated(arr))length1=size(arr)
  end function
  integer function length2(arr)
    real(8), allocatable :: arr(:,:)
    length2=0
    if(allocated(arr))length2=size(arr)
  end function
  subroutine sizes(stage)
    character(*) :: stage
    write(*,'(a,1x,i0,1x,a,*(:,1x,i0))',advance='no') trim(names(model)),case_id,stage, &
      e%npts,e%nfreq,e%neq,e%nk,length2(e%j),length2(e%K), &
      length1(e%rshift),length1(e%gmin),length1(e%incang),length1(e%cosne), &
      length1(e%ncgs),length1(e%ncgsnth),length1(e%bcgs),length1(e%tcgs),length1(e%p),length1(e%fnu),length1(e%freqarr)
#ifndef HISTORICAL
    write(*,'(3(1x,i0))',advance='no')length2(e%nnthcgs),length1(e%relel_gammas),length1(e%delta_relel_gammas)
#endif
    write(*,'()')
  end subroutine
end program
