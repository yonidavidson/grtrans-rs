! Exercise the public model dispatch with a coefficient buffer reused across frequencies.
program emis_dispatch
  use emissivity
  use chandra_tab24, only: load_chandra_tab24, del_chandra_tab24
  implicit none
  character(100), parameter :: names(*)=[character(100)::'POLSYNCHTH','MAXJUTT','MAXCOMP','HYBRIDTH','HYBRIDPL', &
       'HYBRIDTHPL','BREMS','SYNCHTHAV','SYNCHTHBREMS','SYNCHTHAVNOABS','POLSYNCHPL','SYNCHPL','BINS', &
       'HYBRIDTHBINS','lambda','BB','FBB','RHO','BBPOL','INTERP','INTERPPOL','POLSYNCHSYMTH']
  type(emis) :: e
  type(emis_params) :: ep
  integer,parameter :: n=3,nf=3,nb=4
  integer :: i,m,k,unit
  real(8) :: g(n),ang(n),cosne(n),nc(n),nth(n),bc(n),tc(n),flux(n,nf),freq(nf),nu(n),spec(n,nb),coef(n,11)
  open(newunit=unit,file='emis_dispatch.txt',status='replace')
  g=[.5d0,.875d0,1.3d0];ang=[.3d0,.9d0,1.2d0];cosne=[.2d0,.5d0,.8d0]
  nc=[1d6,3d6,5d6];nth=nc*.12d0;bc=[5d0,20d0,40d0];tc=[8d10,2d11,3d11];freq=[1d10,1d11,1d12]
  do i=1,n
     flux(i,:)=[1d0,2d0,6d0]*i
     spec(i,:)=[.1d0,.2d0,.03d0,.004d0]*nc(i)
  enddo
  call load_chandra_tab24()
  do m=1,size(names)
    call select_emissivity_values(e,names(m))
    call initialize_emissivity(e,n,nf,g,ang,cosne,nb,1.25,2048.)
    call assign_emis_params(e,nc,nth,spec,bc,tc,flux,freq,nf)
    e%fcol=1.8d0
    e%K=-31d0
    write(unit,'(a,1x,a,3(1x,i0),1x,*(g0.17,1x))') 'model',trim(names(m)),e%type,e%neq,e%nk,e%incang
    do k=1,3
      select case(k)
      case(1)
        ep%coefindx=[1,0,1,0,1,0,1]
      case(2)
        ep%coefindx=0
      case(3)
        ep%coefindx=1
      end select
      call initialize_emis_params(ep,n)
      ep%gmin=[3.,4.,5.]; ep%mu=[.3,.6,.8]; ep%gmax=1e5;ep%p1=3.;ep%nfreq_tab=nf;ep%freq_tab=real(freq)
      if(e%type==emaxcomp)then
        ep%otherargs=[2d0,real(k,8),.2d0,.5d0,.3d0]
      else
        ep%otherargs=[2d0,.2d0,.5d0,.3d0]
      endif
      call emis_model(e,ep)
      nu=[2d10,1d11,3d11]*real(k,8)
      select case(e%type)
      case(elambda)
        call lambda(e)
      case(efbb)
        call fbbemis(nu,tc,e%fcol,coef)
        e%j(:,1)=coef(:,1);e%K(:,1)=coef(:,5)
      case default
        call calc_emissivity(nu,e,ep)
      end select
      do i=1,n
         if(e%type==einterp) then
            ! Only the intensity column of the internal work array is defined here.
            write(unit,'(a,1x,*(es26.17e3,1x))') 'sample',e%j(i,1)
         else
            write(unit,'(a,1x,*(es26.17e3,1x))') 'sample',e%j(i,:),e%K(i,:)
         endif
      enddo
      call del_emis_params(ep)
      if(allocated(ep%usecoefs).or.allocated(ep%gmin).or.allocated(ep%mu))error stop 'per-ray arrays still allocated'
    enddo
    select case(e%type)
    case(ehybridthpl,ehybridth,ehybridpl,epolsynchth,epolsynchpl,esynchpl)
      call polsynchemis_wrapper(nu,e)
      do i=1,n
        write(unit,'(a,1x,*(es26.17e3,1x))') 'synchrotron',e%j(i,:),e%K(i,:)
      enddo
    end select
    call lambda(e)
    do i=1,n
      write(unit,'(a,1x,*(g0.17,1x))') 'lambda',e%j(i,:),e%K(i,:)
    enddo
    call del_emissivity(e)
    if(e%npts/=0)error stop 'failed to release ray'
  enddo
  close(unit)
  call del_chandra_tab24()
end program
