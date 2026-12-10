program fluid_emission_conversion
  use grtrans, only: f,e,convert_model
  use fluid_model, only: source_params,POWERLAW,SARIAF,FFJET,PHATDISK, &
    initialize_source_params,del_source_params,assign_source_params_type,convert_fluid_vars_arr,convert_fluidvars_phatdisk
  use fluid_model_phatdisk, only: freq_tab
  use emissivity, only: select_emissivity_values,initialize_emissivity
  implicit none
  integer, parameter :: n=4,nf=3
  type(source_params) :: sp
  integer :: a,b,i,unit
  real(8) :: density(n),nonthermal(n),field(n),temperature(n),empty_bins(n,0)
  real(8),allocatable :: flux(:,:),frequency(:)
  character(100) :: name
  character(20) :: stype
  open(newunit=unit,file='fluid_emission_conversion.txt',status='replace')
  allocate(f%rho(n),f%rho2(n),f%p(n),f%bmag(n),f%fnu(n,nf),freq_tab(nf))
  f%rho=[1e6,3.1e6,5.5e6,1e8]; f%rho2=[2e5,4e5,8e5,3e6]
  f%p=[1e8,3e10,8e11,3e12];f%bmag=[.7,13.33,33.,100.]
  f%nrelbin=0;f%nfreq=nf
  freq_tab=[3.11e9,1.33e10,2.45e11]
  do i=1,n
    f%fnu(i,:)=[1.1e-11,2.7e-9,8.11e-10]*i
  enddo
  do a=1,4
    select case(a)
    case(1)
       f%model=POWERLAW; name='HYBRIDTHPL'
    case(2)
       f%model=SARIAF; name='POLSYNCHPL'
    case(3)
       f%model=FFJET; name='SYNCHPL'
    case(4)
       f%model=PHATDISK; name='INTERP'
    end select
    do b=1,2
      if(b==2.and.a>=3)cycle
      stype='const'
      if(b==2)stype='tail'
      sp%type=-1
      sp%muval=.25d0;sp%jetalphaval=.03d0;sp%gminval=3.125d0
      sp%p2=3d0;sp%gmax=31d0;sp%nfac=2.7d0;sp%bfac=.375d0
      call assign_source_params_type(sp,stype)
      call initialize_source_params(sp,n)
      if(size(sp%gmin)/=n.or.size(sp%mu)/=n.or.size(sp%jetalpha)/=n)error stop 'wrong source size'
      call select_emissivity_values(e,name)
      call initialize_emissivity(e,n,nf,[(1d0,i=1,n)],[(.5d0,i=1,n)],[(0d0,i=1,n)])
      call convert_model(sp)
      write(unit,'(2(a,1x),i0)') trim(name),trim(stype),sp%type
      do i=1,n
        if(a==4)then
          write(unit,'(*(es26.17e3,1x))') sp%gmin(i),sp%mu(i),sp%jetalpha(i),e%freqarr,e%fnu((i-1)*nf+1:i*nf)
        else
          write(unit,'(*(es26.17e3,1x))') sp%gmin(i),sp%mu(i),sp%jetalpha(i),e%ncgs(i),e%ncgsnth(i),e%bcgs(i),e%tcgs(i)
        endif
      enddo
      call convert_fluid_vars_arr(f,density,nonthermal,empty_bins,field,temperature,flux,frequency,sp)
      do i=1,n
        write(unit,'(*(es26.17e3,1x))') density(i),nonthermal(i),field(i),temperature(i)
      enddo
      if(a==4)then
        call convert_fluidvars_phatdisk(f,flux,frequency)
        do i=1,n
          write(unit,'(*(es26.17e3,1x))') frequency,flux(i,:)
        enddo
      endif
      call del_source_params(sp)
      if(allocated(sp%gmin).or.allocated(sp%mu).or.allocated(sp%jetalpha))error stop 'unreleased source'
      block
        use emissivity, only: del_emissivity
        call del_emissivity(e)
      end block
    enddo
  enddo
  close(unit)
end program
