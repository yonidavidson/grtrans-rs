! The six scalar electron prescriptions exported by the native fluid module.
program electron_heating
  use fluid_model, only: monika_e,monika_e_orig,charles_e,ressler_e,werner_e,nonthermale_b2
  use fluid_model, only: fluid, source_params, convert_fluidvars_thickdisk, convert_fluidvars_mb09
  implicit none
  integer,parameter :: n=18
  type(fluid) :: f
  type(source_params) :: sp
  integer :: i,k,out,model,conversions
  real(8) :: nc(n),nn(n),bc(n),te(n)
  real :: rho(n),p(n),u(n),b(n),kel(n)
  real(8) :: ratio(n),cgs(n),tc(n),ent(n),delta(n),nth(n),mag(n),bcgs(n)
  real(8) :: trans,low,high,alpha,gmin,p1,p2
  open(newunit=out,file='electron_heating.txt',status='replace')
  rho=[0.,0.,1e-24,1e-12,1.e-8,1.,1.,1.,2.,2.,2.,1e-18,1e-15,1e-9,2.,-1.,1.,1.]
  p=[0.,1.,1e-4,1e10,1e4,0.,1.,.5,1.,2.,-2.,1e11,1e12,1e8,2e8,1.,1.,1.]
  b=[0.,2.,1.,100.,1.,1.,1.,1.,-.5,0.,5.,.5,3.,100.,1.e-24,2.,1.e20,1.e-19]
  u=p+10;kel=[(real(i-2)*.25,i=1,n)]
  mag=[0d0,-2d0,nearest(1d0,-1d0),1d0,nearest(1d0,1d0),2d0,8d0,128d0,1d9,1d-9,3d0,4d0,0d0,2d0,1d0,7d0,1d0,2d0]
  bcgs=[(dble(i-3)/4d0,i=1,n)]
  open(newunit=conversions,file='thickdisk_mb09_conversion.txt',status='replace')
  f%rho=rho;f%p=p;f%bmag=b
  do k=1,4
    trans=real(k)*.5d0;low=real(k-2)*2d0;high=real(k)*10d0
    alpha=.125d0*k;gmin=2d0*k;p1=1.5d0+.5d0*k;p2=2d0+k
    call monika_e(rho,p,b,trans,low,high,ratio)
    call monika_e_orig(rho,p,b,trans,low,high,cgs)
    call charles_e(rho,p,u,b,trans,low,high,tc)
    call ressler_e(rho,kel,ent)
    call werner_e(rho,b,delta)
    call nonthermale_b2(alpha,gmin,p1,p2,mag,bcgs,nth)
    do i=1,n
      write(out,'(2(i0,1x),*(es25.17e3,1x))') k,i,trans,low,high,alpha,gmin,p1,p2, &
        dble(rho(i)),dble(p(i)),dble(u(i)),dble(b(i)),dble(kel(i)),mag(i),bcgs(i), &
        ratio(i),cgs(i),tc(i),ent(i),delta(i),nth(i)
    enddo
    sp%mbh=4d6;sp%mdot=2d18*k;sp%muval=.25d0*k;sp%gminval=gmin
    sp%jetalphaval=alpha;sp%p1=p1;sp%p2=p2
    do model=1,2
      if(model==1)then
        call convert_fluidvars_thickdisk(f,nc,nn,bc,te,sp)
      else
        call convert_fluidvars_mb09(f,nc,nn,bc,te,sp)
      endif
      do i=1,n
        write(conversions,'(3(i0,1x),*(es25.17e3,1x))') model,k,i,sp%mbh,sp%mdot,sp%muval,gmin,alpha,p1,p2, &
          dble(rho(i)),dble(p(i)),dble(b(i)),nc(i),nn(i),bc(i),te(i)
      enddo
    enddo
  enddo
  close(out);close(conversions)
end program
