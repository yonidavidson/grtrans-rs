! Run against emis.f90 and emis_old.f90 separately. Both use the same driver.
program powerlaw_parameters
  use emissivity, only: emis,emis_params,emis_model,EPOLSYNCHPL,ESYNCHPL
  implicit none
  integer,parameter :: n=7
  real(8),parameter :: gmins(n)=[1d0,1d0+2d0**(-24),1d0+3d0*2d0**(-24), &
       2.718281828459045d0,63.9999988d0,1.0023456789d4,1.234567891d5]
  real(8),parameter :: slopes(*)=[2.000000089d0,2.7123456789d0,3.99999992d0]
  type(emis) :: e
  type(emis_params) :: ep
  real(8) :: upper
  integer :: j,i,kind
  allocate(e%p(n),e%gmin(n),ep%gmin(n))
  do kind=1,2
     e%type=merge(EPOLSYNCHPL,ESYNCHPL,kind==1)
     do j=1,size(slopes)
        upper=1.23456789d6*j
        ep%gmin=gmins
        ep%p1=slopes(j)
        ep%gmax=upper
        call emis_model(e,ep)
        do i=1,n
           write(*,'(i1,1x,*(es25.17e3,1x))')kind,slopes(j),gmins(i),upper,e%p(i),e%gmin(i),e%gmax
        enddo
     enddo
  enddo
end program
