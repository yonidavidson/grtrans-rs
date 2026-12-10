! Native Fortran calls preserve the distinction between absent optional
! arguments and arguments explicitly set to zero.
program analytic_profiles
  use fluid_model_powerlaw
  use fluid_model_sariaf
  implicit none
  integer,parameter :: points=16
  real :: u(points),mu(points),a,values(points,7),radius(points)
  integer :: model,config,spin,bl,i,out
  open(newunit=out,file='analytic_profiles.txt',status='replace')
  radius=[1.5,2.,4.,4.,4.,4.,8.,8.,8.,8.,16.,16.,16.,32.,64.,128.]
  mu=[-1.,0.,-.5,nearest(-.5,-1.),.5,nearest(.5,1.),0.,.99,-.99,1.,.25,-.5,.5,-1.,1.,0.]
  u=1./radius
  do model=1,2
    do config=1,5
      if(model==1)then
        select case(config)
        case(1,5)
          call init_powerlaw()
        case(2)
          call init_powerlaw(12.,16.,20.,.75,18.,1.5,-.5,4.,16.,-.5,.5,.25,-2.)
        case(3)
          call init_powerlaw(n0=0.,pnth=-1.5,phiin=-.4,thin=.25)
        case(4)
          call init_powerlaw(pn=-1.,pt=.5,rin=16.,rout=8.,phiin=.4)
        end select
        write(out,'(a,2(1x,i0),13(1x,es16.8e3))') 'state',model,config,pl_n0,pl_t0,pl_nnth0,pl_pnth, &
          pl_beta,pl_pn,pl_pt,pl_rin,pl_rout,pl_thin,pl_thout,pl_phiin,pl_phiout
        ! The native destructor has no resource or state effects.
        call del_powerlaw()
      else
        select case(config)
        case(1,5)
          call init_sariaf()
        case(2)
          call init_sariaf(12.,16.,20.,.75,18.,1)
        case(3)
          call init_sariaf(n0=0.,bl06=2)
        case(4)
          call init_sariaf(pnth=-1.5,beta=4.,bl06=1)
        end select
        write(out,'(a,2(1x,i0),5(1x,es16.8e3),1x,i0)') 'state',model,config,riaf_n0,riaf_t0, &
          riaf_nnth0,riaf_pnth,riaf_beta,riaf_bl06
        call del_sariaf()
      endif
      do spin=-1,1
        a=.875*spin
        if(model==1)then
          bl=0
          call powerlaw_vals(a,mu,u,values(:,1),values(:,2),values(:,3),values(:,4),values(:,5),values(:,6),values(:,7))
        else
          call sariaf_vals(a,mu,u,values(:,1),values(:,2),values(:,3),values(:,4),values(:,5),values(:,6),values(:,7),bl)
        endif
        do i=1,points
          write(out,'(a,4(1x,i0),10(1x,es16.8e3))')'sample',model,config,i,bl,a,u(i),mu(i),values(i,:)
        enddo
      enddo
    enddo
  enddo
  close(out)
end program
