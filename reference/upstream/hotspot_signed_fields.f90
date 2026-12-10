program hotspot_signed_fields
  use class_four_vector
  use fluid_model_hotspot, only: init_hotspot, advance_hotspot_timestep, hotspot_vals, tspot
  implicit none
  integer::u, model, i
  real(8)::n(4)
  type(four_vector)::x(4),k(4),b(4),v(4),spot(4)
  open(newunit=u,file='hotspot_signed_fields.txt',status='replace')
  do i=1,4
    x(i)%data=[.2d0*i,1.3d0+1.5d0*(i-1),.77d0+.18d0*i,.1d0*(i-1)]
    k(i)%data=[1d0,.1d0,-.03d0,.02d0]
  enddo
  do model=-3,3
    call init_hotspot(rs=.87654321,r0=5.98765432,n0=1234.56789,bl=model)
    call advance_hotspot_timestep(2.1876543)
    call hotspot_vals(x,k,.998d0,n,b,v,spot)
    write(u,'(a,i3,1x,es25.16e3)') 'model ',model,tspot
    do i=1,4
      write(u,'(*(es25.16e3,1x))') n(i),b(i)%data,v(i)%data,spot(i)%data
    enddo
  enddo
  close(u)
end program
