program test_harmpi_bl3_grid
  use fluid_model_harmpi, only: calcrmks,calcth_cylindrified,rbr,xbr,R0,npow2,cpow2, &
       startx1,global_x10,global_x20,global_fracdisk,global_fracjet,global_r0disk, &
       global_rdiskend,global_r0jet,global_rjetend,global_jetnu2,global_r0grid, &
       global_jetnu1,global_disknu1,global_disknu2
  implicit none
  integer :: i,j
  real(8),dimension(1)::x,y,r,dx,dy,lo,hi,th,dr,tx,ty
  rbr=24d0; R0=0.2d0; xbr=log(rbr-R0); npow2=3d0; cpow2=.12d0
  startx1=log(2.55d0-R0); global_x10=log(1.5d0); global_x20=-.96d0
  global_fracdisk=.25d0; global_fracjet=.4d0; global_r0disk=5d0; global_rdiskend=22d0
  global_r0jet=6d0; global_rjetend=120d0; global_r0grid=2.55d0
  global_disknu1=-1.1d0; global_disknu2=.6d0; global_jetnu1=-1.4d0; global_jetnu2=.8d0
  do i=0,11
     x=dble(real(startx1+i*(log(120d0)-startx1)/11d0))
     do j=0,15
        y=-1d0+(j+.5d0)*2d0/16d0
        r=calcrmks(x); th=calcth_cylindrified(y,r)
        dx=1d-4*x; dy=1d-6*y
        hi=calcrmks(x+.5d0*dx); lo=calcrmks(x-.5d0*dx)
        dr=(hi-lo)/dx
        tx=(calcth_cylindrified(y,hi)-calcth_cylindrified(y,lo))/dx
        ty=(calcth_cylindrified(y+.5d0*dy,r)-calcth_cylindrified(y-.5d0*dy,r))/dy
        write(*,'(7ES25.16)') x,y,r,th,dr,tx,ty
     enddo
  enddo
end program
