program koral_headers
  use fluid_model_koral, only: h2=>hfile,b2=>doingkoralnth,read_koral_data_header,nr=>nx1,ntheta=>nx2, &
    spin2=>asim,r2=>r0,s2=>h,a2=>aa,c2=>bb,p2=>pp,n2=>nrelbin,min2=>relgammamin,max2=>relgammamax
  use fluid_model_koral3d, only: h3=>hfile,b3=>doingkoralnth,read_koral3d_data_header,nr3=>nx1,ntheta3=>nx2,np=>nx3, &
    spin3=>asim,r3=>r0,s3=>h,a3=>aa,c3=>bb,p3=>pp,n3=>nrelbin,min3=>relgammamin,max3=>relgammamax
  implicit none
  integer :: layout,binned,u,out
  open(newunit=out,file='koral_headers.txt',status='replace')
  do layout=2,3
    do binned=0,1
      open(newunit=u,file='koral.hdr',status='replace')
      write(u,'(a)') '1.75D1,13,21,'
      if(layout==3) write(u,'(a)') '7,'
      write(u,'(a)') '-0.923456789D0, 3e6, 0.123456789, 0.87, 2*0.375, 1.875'
      if(binned==1) write(u,'(a)') '8, 1.89D0, 9.61D4'
      close(u)
      if(layout==2) then
        h2='koral.hdr'; b2=binned==1; n2=0; min2=1; max2=1
        call read_koral_data_header(10)
        write(out,'(6i5,8es25.16e3)') layout,binned,nr,ntheta,1,n2,spin2,r2,s2,a2,c2,p2,min2,max2
      else
        h3='koral.hdr'; b3=binned==1; n3=0; min3=1; max3=1
        call read_koral3d_data_header(11)
        write(out,'(6i5,8es25.16e3)') layout,binned,nr3,ntheta3,np,n3,spin3,r3,s3,a3,c3,p3,min3,max3
      end if
    end do
  end do
  close(out)
end program
