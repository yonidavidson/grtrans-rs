program harm_plasma
  use fluid_model, only: fluid,source_params,scale_sim_units,andrew_sigcut,convert_fluidvars_harm, &
       convert_fluidvars_harm3d,convert_fluidvars_harmpi,convert_fluidvars_iharm
  use phys_constants, only: pi
  implicit none
  integer, parameter :: n=6
  type(fluid) :: f
  type(source_params) :: sp
  real(8) :: density(n),nth(n),field(n),temp(n),rho(n),cut,mdot
  real(8), parameter :: gmins(*)=[2.31d0,0.42d0,-1d0,-2d0,-3d0,-4d0]
  integer :: model,j,i,pass
  allocate(f%rho(n),f%p(n),f%bmag(n),f%kela(n),f%kelb(n),f%kelc(n),f%keld(n))
  f%rho=[0.,.012345,1.,2.71358,10.345,1.00025]
  f%p=[0.,3.45,.02,1.1,222.,-0.731]
  f%bmag=[0.,-.04,1.,1.8045,0.,24.21]
  f%gamma=1.412345
  do i=1,n
     f%kela(i)=.011*i
     f%kelb(i)=.022*i
     f%kelc(i)=.033*i
     f%keld(i)=.044*i
  enddo
  sp%jetalphaval=.021d0;sp%p1=3.15d0;sp%p2=3.72d0;sp%muval=.27d0
  do pass=1,2
     sp%mbh=4.15d6*pass;sp%mdot=1.31d17/pass
     mdot=.004321d0*pass
     sp%sigcut=merge(1d5,.75d0,pass==1)
     call scale_sim_units(sp%mbh,sp%mdot,mdot,f%rho,f%p,f%bmag,density,field,temp)
     do i=1,n
        write(*,'(a,1x,*(es25.17e3,1x))')'scale',sp%mbh,sp%mdot,mdot,dble(f%rho(i)),dble(f%p(i)), &
             dble(f%bmag(i)),density(i),field(i),temp(i)
     enddo
     do model=1,4
        do j=1,size(gmins)
           sp%gminval=gmins(j)
           select case(model)
           case(1)
              call convert_fluidvars_harm(f,density,nth,field,temp,sp)
           case(2)
              call convert_fluidvars_harm3d(f,density,nth,field,temp,sp)
           case(3)
              call convert_fluidvars_harmpi(f,density,nth,field,temp,sp)
           case(4)
              call convert_fluidvars_iharm(f,density,nth,field,temp,sp)
           end select
           do i=1,n
              write(*,'(a,1x,i1,1x,*(es25.17e3,1x))')'model',model,sp%mbh,sp%mdot,sp%gminval,dble(sp%sigcut), &
                   dble(f%rho(i)),dble(f%p(i)),dble(f%bmag(i)),dble(f%gamma),dble(f%kela(i)),dble(f%kelb(i)), &
                   dble(f%kelc(i)),dble(f%keld(i)),density(i),nth(i),field(i),temp(i)
           enddo
        enddo
     enddo
  enddo
  field=[1d0,2d0,3d0,4d0,0d0,-3d0]
  rho=[1d-21,2d-21,3d-21,4d-21,0d0,3d-21]
  cut=field(3)**2/(rho(3)*8.988d20*4d0*pi)
  density=2d0;temp=3d0
  call andrew_sigcut(field,rho,temp,density,cut)
  do i=1,n
     write(*,'(a,1x,i1,1x,*(es25.17e3,1x))')'cut',i,cut,field(i),rho(i),temp(i),density(i)
  enddo
end program
