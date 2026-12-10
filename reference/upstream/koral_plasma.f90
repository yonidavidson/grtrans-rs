program koral_plasma
  use fluid_model, only: fluid,source_params,convert_fluidvars_koral
  implicit none
  integer, parameter :: n=5,nb=3
  type(fluid) :: f
  type(source_params) :: sp
  real(8) :: den(n),nth(n),field(n),temp(n),bins(n,nb)
  real(8),parameter :: scales(*)=[.37d0,2.63d0],gmins(*)=[-1d0,1d0,4.7d0]
  integer :: kind,scale,heat,i,b,unit
  f%nrelbin=nb
  allocate(f%rho(n),f%p(n),f%bmag(n),f%Be(n),f%nnth(n,nb))
  f%rho=[1e-22,2.3e-19,3.4e-18,1e-20,5.45e-15]
  f%p=[1.2e8,2e9,3.21e10,4e11,5.34e7]
  f%bmag=[-1.,0.,2.3,45.,199.]
  do b=1,nb
     do i=1,n
        f%nnth(i,b)=(10*i+b)/3.
     enddo
  enddo
  sp%sigcut=2.35d0
  open(newunit=unit,file='koral_plasma.txt',status='replace')
  do kind=0,3
     f%Be=[-.08,.049,.05,.0501,1e9]
     ! With Be above the threshold, jet results do not depend on the original
     ! routine's unassigned sigmacgs array.
     if(kind>=2)f%Be=[.051,.071,.11,.19,1e9]
     do scale=1,size(scales)
        sp%nfac=scales(scale)
        do heat=1,size(gmins)
           sp%gminval=gmins(heat)
           call convert_fluidvars_koral(f,den,nth,field,temp,bins,sp,kind)
           do i=1,n
              write(unit,'(i1,1x,*(es25.17e3,1x))')kind,sp%nfac,sp%gminval,sp%sigcut,dble(f%rho(i)), &
                   dble(f%p(i)),dble(f%bmag(i)),dble(f%Be(i)),dble(f%nnth(i,:)),den(i),nth(i),field(i),temp(i),bins(i,:)
           enddo
        enddo
     enddo
  enddo
  close(unit)
end program
