program analytic_conversions
  use fluid_model, only: fluid,source_params,convert_fluidvars_ffjet,convert_fluidvars_hotspot, &
     convert_fluidvars_schnittman_hotspot,convert_fluidvars_thindisk,convert_fluidvars_numdisk, &
     convert_fluidvars_sphacc,convert_fluidvars_sariaf,convert_fluidvars_toy,convert_fluidvars_powerlaw
  implicit none
  integer,parameter :: n=12
  type(fluid) :: f
  type(source_params) :: sp
  real(8) :: density(n),nonthermal(n),field(n),temp(n)
  integer :: j,config,model,out,mask
  allocate(f%rho(n),f%rho2(n),f%p(n),f%bmag(n))
  do j=1,n
     f%rho(j)=real(j-3)/4.
     f%rho2(j)=real(j*j+3)/16.
     f%p(j)=real(2**j)/8.
     f%bmag(j)=real(j-4)/2.
  enddo
  open(newunit=out,file='analytic_conversions.txt',status='replace')
  do config=1,3
     sp%nfac=.25d0*config
     sp%bfac=3.5d0-config
     sp%muval=1d0/(config+1)
     sp%gminval=real(1+(config-1)*7,8)
     do model=1,9
        mask=15
        select case(model)
        case(1)
           call convert_fluidvars_ffjet(f,density,nonthermal,field,temp,sp)
        case(2)
           call convert_fluidvars_thindisk(f,temp,density)
           mask=9
        case(3)
           call convert_fluidvars_numdisk(f,temp,density)
           mask=9
        case(4)
           call convert_fluidvars_sphacc(f,density,nonthermal,field,temp,sp)
        case(5)
           call convert_fluidvars_sariaf(f,density,nonthermal,field,temp,sp)
        case(6)
           call convert_fluidvars_hotspot(f,density,nonthermal,field,temp,sp)
           mask=7
        case(7)
           call convert_fluidvars_schnittman_hotspot(f,density,nonthermal,field,temp,sp)
           mask=5
        case(8)
           call convert_fluidvars_toy(f,density,nonthermal,field,temp,sp)
           mask=13
        case(9)
           call convert_fluidvars_powerlaw(f,density,nonthermal,field,temp,sp)
        end select
        ! Never read fields the standalone Fortran routine leaves undefined.
        if(.not.btest(mask,1))nonthermal=0d0
        if(.not.btest(mask,2))field=0d0
        if(.not.btest(mask,3))temp=0d0
        do j=1,n
           write(out,'(4i4,4es25.16e3)') config,model,j,mask,density(j),nonthermal(j),field(j),temp(j)
        enddo
     enddo
  enddo
  close(out)
end program
