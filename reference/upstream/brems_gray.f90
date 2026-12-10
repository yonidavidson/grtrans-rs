program gray_reference
  use emissivity, only: brememisGRay, emis, select_emissivity_values
  use phys_constants, only: k,h
  implicit none
  real(8), parameter :: ry=2.178741d-11
  real(8) :: t(6),ne(6),nu(6),x(6),y(6),coeff(6,11)
  character(100), parameter :: names(*)=[character(100)::'POLSYNCHTH','POLSYNCHPL','SYNCHPL','SYNCHTHAV','SYNCHTHAVNOABS', &
       'lambda','BB','FBB','RHO','BBPOL','INTERP','INTERPPOL','POLSYNCHSYMTH','BREMS','HYBRIDTHPL','HYBRIDTH','HYBRIDPL', &
       'MAXJUTT','MAXCOMP','BINS','HYBRIDTHBINS','SYNCHTHBREMS']
  type(emis) :: e
  integer :: i
  x=[2d0,2d0,.6d0,.6d0,.6d0,.6d0]
  y=[1.2d0,.3d0,2d0,.8d0,.2d0,2000d0]
  t=x*ry/k-100d0; nu=y*k*(t+100d0)/h; ne=[1d4,2d6,4d7,6d8,8d9,1d8]
  coeff=42d0
  call brememisGRay(nu,ne,t,coeff)
  do i=1,size(t)
     write(*,'(*(es26.17e3,1x))') nu(i),ne(i),t(i),coeff(i,:)
  enddo
  do i=1,size(names)
     call select_emissivity_values(e,names(i))
     write(*,'(a,3(1x,i0))') trim(names(i)),e%type,e%neq,e%nk
  enddo
end program
