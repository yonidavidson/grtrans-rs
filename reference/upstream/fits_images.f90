! Link against the pinned fits.f90 module and CFITSIO.
program fits_images
  use fits
  use ieee_arithmetic
  implicit none
  integer :: u,s,anynull,k,bits,dims(3),nd,np,ng
  integer :: iv(3,2),sample(3)
  real :: single(3,2)
  real(8) :: double(3,2)
  logical :: simple,extend
  character(len=100) :: filename='images.fits'
  character(len=20) :: key,comment='reference',value
  dims(:2)=[3,2]; simple=.true.; extend=.true.
  s=0
  call create_fits(u,filename,s)
  call write_fits_header(u,simple,32,2,dims(:2),0,1,extend,s)
  key='BLANK'
  call write_fits_extra_keyword(u,key,-999,0,comment,s)
  iv=reshape([11,-2,-999,14,15,16],[3,2])
  call write_fits_array(u,1,1,6,iv,s)
  call write_fits_array(u,1,4,2,[101,102],s)
  call new_fits_extension(u,s)
  call write_fits_header(u,-32,2,dims(:2),s)
  key='WEIGHT'
  call write_fits_extra_keyword(u,key,0.125,4,comment,s)
  single=reshape([0.125,-2.5,4.25,10.,20.,30.],[3,2])
  call write_fits_array(u,1,1,6,single,s)
  call write_fits_array(u,1,5,1,[ieee_value(0.,ieee_quiet_nan)],s)
  call new_fits_extension(u,s)
  call write_fits_header(u,-64,2,dims(:2),s)
  key='FREQ'
  call write_fits_extra_keyword(u,key,230d9,8,comment,s)
  key='MODEL';value="Dexter's test"
#ifdef HISTORICAL
  call ftpkys(u,key,value,comment,s)
#else
  call aftpkys(u,key,value,comment,s)
#endif
  double=reshape([(dble(k)/7d0,k=1,6)],[3,2])
  call write_fits_array(u,1,1,6,double,s)
  call write_fits_array(u,1,6,1,[0.75d0],s)
  call close_fits(u,s)
  if(s/=0)stop 1
  call open_fits(u,filename,0,s)
  call read_fits_header(u,3,simple,bits,nd,dims,np,ng,extend,s)
  if(.not.simple.or.bits/=32.or.nd/=2.or.any(dims(:2)/=[3,2]))stop 2
  call read_fits_array(u,1,2,3,-123,sample,anynull,s)
  if(anynull==0.or.any(sample/=[-2,-123,101]))stop 3
  call close_fits(u,s)
  if(s/=0)stop 4
end program
