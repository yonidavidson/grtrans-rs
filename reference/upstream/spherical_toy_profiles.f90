program spherical_toy_profiles
  use fluid_model_sphacc, only: init_sphacc,del_sphacc,sphacc_vals,uvals,vvals,rvals,tvals
  use fluid_model_toy, only: init_toy,del_toy,toy_vals,toy_n0,toy_h,toy_l0,toy_which
  implicit none
  integer :: out,i,j,k,config
  integer,parameter :: samples=165
  real :: u(samples),density(samples),b(samples),temp(samples),ur(samples)
  real(8) :: r(12),mu(12),n(12),l(12)
  open(newunit=out,file='spherical_toy_profiles.txt',status='replace')
  do config=1,2
    call init_sphacc()
    if(config==1)then
      do i=1,size(uvals)
        write(out,'(a,1x,i0,2(1x,es16.8e3))')'velocity',i,uvals(i),vvals(i)
      enddo
      do i=1,size(rvals)
        write(out,'(a,1x,i0,2(1x,es16.8e3))')'temperature',i,rvals(i),tvals(i)
      enddo
    endif
    do i=1,80
      j=1+mod(137*i,size(uvals)-1)
      k=2+mod(113*i,size(rvals)-3)
      u(2*i-1)=uvals(j)
      u(2*i)=.5*(1./rvals(k)+1./rvals(k+1))
    enddo
    ! Compare only the common domain where the original brackets both tables.
    u(161:165)=[uvals(1),nearest(uvals(1),1.),.25,nearest(uvals(size(uvals)),-1.),uvals(size(uvals))]
    if(config==2)u=u(size(u):1:-1)
    call sphacc_vals(u,density,b,temp,ur)
    do i=1,size(u)
      write(out,'(a,2(1x,i0),5(1x,es16.8e3))')'sphacc',config,i,u(i),density(i),b(i),temp(i),ur(i)
    enddo
    call del_sphacc()
    if(allocated(uvals).or.allocated(vvals).or.allocated(rvals).or.allocated(tvals))error stop 'release'
  enddo
  r=[0d0,1d0,4d0,10d0,20d0,40d0,nearest(40d0,-1d0),nearest(40d0,1d0),40d0,50d0,-2d0,3d0]
  mu=[0d0,1d0,-1d0,.25d0,-.25d0,.5d0,.5d0,.5d0,-.5d0,0d0,0d0,1.01d0]
  do config=1,3
    call init_toy(5d0-config,4d0,2d0-config,config-2)
    call del_toy()
    write(out,'(a,1x,i0,3(1x,es25.17e3),1x,i0)')'toy_state',config,toy_n0,toy_h,toy_l0,toy_which
    call toy_vals(.875d0*(config-2),mu,r,n,l)
    do i=1,size(r)
      write(out,'(a,2(1x,i0),4(1x,es25.17e3))')'toy',config,i,mu(i),r(i),n(i),l(i)
    enddo
  enddo
  close(out)
end program
