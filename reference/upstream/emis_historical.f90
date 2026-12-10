! Compile with the historical emissivity module instead of emis.o.
program historical
  use emissivity
  use chandra_tab24, only: load_chandra_tab24, del_chandra_tab24
  implicit none
  integer, parameter :: n=3,nf=3
  character(20), parameter :: names(*)=[character(20)::'POLSYNCHTH','SYNCHTHAV','SYNCHTHAVNOABS', &
       'POLSYNCHPL','SYNCHPL','lambda','BB','FBB','RHO','BBPOL','INTERP','INTERPPOL']
  type(emis) :: e
  type(emis_params) :: ep
  real(8) :: freq(nf),nu(n),g(n),ang(n),mu(n),dens(n),nth(n),field(n),temp(n),flux(n,nf)
  real(8) :: coef(n,11),a(n*nf),table(n*nf),s(n),tau(n)
  integer :: i,m,unit
  open(newunit=unit,file='emis_historical.txt',status='replace')
  freq=[1d10,1d11,1d12]; nu=[2d10,1d11,3d11]; g=[0.5d0,0.875d0,1.3d0]
  ang=[0.3d0,0.9d0,1.2d0]; mu=[0.2d0,0.5d0,0.8d0]
  dens=[1d6,3d6,5d6]; nth=dens*0.12d0; field=[5d0,20d0,40d0]; temp=[8d10,2d11,3d11]
  s=[0d0,.2d0,.7d0]
  do i=1,n
     flux(i,:)=[1d0,2d0,6d0]*i
  enddo
  call initialize_emis_params(ep,n)
  ep%gmin=[3.,4.,5.]; ep%mu=[.3,.6,.8]; ep%gmax=1e5; ep%p1=3.
  ep%nfreq_tab=nf; ep%freq_tab=real(freq)
  call load_chandra_tab24()
  do m=1,size(names)
     call select_emissivity_values(e,names(m))
     write(unit,'(a,3(1x,i0))') trim(names(m)),e%type,e%neq,e%nk
     call initialize_emissivity(e,n,nf,g,ang,mu)
     call assign_emis_params(e,dens,nth,field,temp,flux,freq,nf)
     call emis_model(e,ep)
     ! These two named branches have no case in the historical generic dispatcher.
     select case(names(m))
     case('lambda')
        call lambda(e)
     case('FBB')
        coef=0d0
        e%fcol=1.8d0
        call fbbemis(nu,temp,e%fcol,coef)
        e%j(:,1)=coef(:,1); e%K(:,1)=coef(:,5)
     case default
        call calc_emissivity(nu,e)
     end select
     do i=1,n
        if (e%type==EINTERP) then
           write(unit,'(*(es26.17e3,1x))') e%j(i,1)
        else
           write(unit,'(*(es26.17e3,1x))') e%j(i,:),e%K(i,:)
        endif
     enddo
     if (any(names(m)==[character(20)::'POLSYNCHTH','POLSYNCHPL','SYNCHPL'])) then
        e%j=-12d0; e%K=-17d0
        call polsynchemis_wrapper(nu,e)
        do i=1,n
           write(unit,'(*(es26.17e3,1x))') e%j(i,:),e%K(i,:)
        enddo
     endif
     if (names(m)=='POLSYNCHTH') then
        call rotate_emis(e,[.6d0,-.6d0,0d0],[.8d0,.8d0,1d0])
        call invariant_emis(e,g)
        call invariant_emis(e,g,3)
        call calc_opt_depth(s,e,tau,1)
        do i=1,n
           write(unit,'(*(es26.17e3,1x))') e%j(i,:),e%K(i,:),tau(i)
        enddo
     endif
     e%j=-3d0; e%K=7d0
     call emis_model_lambda(e)
     if(any(e%j/=-3d0).or.any(e%K/=7d0))error stop 'lambda configuration changed coefficients'
     call lambda(e)
     do i=1,n
        write(unit,'(*(es26.17e3,1x))') e%j(i,:),e%K(i,:)
     enddo
     call del_emissivity(e)
  enddo
  table=reshape(transpose(flux),[n*nf]); a=table**2*1d-4
  coef=42.d0
  call interpemis(nu,freq,table,a,coef)
  do i=1,n
     write(unit,'(*(es26.17e3,1x))') coef(i,:)
  enddo
  call del_chandra_tab24()
  call del_emis_params(ep)
  close(unit)
end program
