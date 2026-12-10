program geodesic_records
  use geodesics
  implicit none
  type(geo) :: g
  integer :: unit,ref,ray,i
  real(8) :: t0(1),tks(1),lam(4)
  open(newunit=unit,file='geodesic_records.in',status='old')
  open(newunit=ref,file='geodesic_records.txt',status='replace')
  do ray=1,2
     call initialize_geokerr_args(g%gk,1)
     g%gk%a=.6d0
     call construct_geodesic(g,unit)
     write(ref,'(*(es26.17e3,1x))') g%gk%alpha,g%gk%beta,dble(g%npts)
     do i=1,g%npts
        write(ref,'(*(es26.17e3,1x))') g%x(i)%data,g%lambda(i),g%tpmarr(i),g%tprarr(i)
        ! The file stores no wave vectors. Supply a known vector for interpolation.
        g%k(i)%data=dble(i)*[1d0,-.2d0,.03d0,.5d0]
     enddo
     ! The timing helper expects a ray with one sample.
     block
       type(geo) :: first
       first%npts=1; first%gk%a=g%gk%a
       allocate(first%x(1));first%x(1)=g%x(1)
       call get_geo_tabs(first,t0)
       call get_geo_tabs(first,tks,1)
       deallocate(first%x)
     end block
     write(ref,'(*(es26.17e3,1x))') t0,tks
     lam=[g%lambda(1),.15d0,.55d0,g%lambda(g%npts)]
     do i=1,4
        call interp_geo_point(lam(i),g)
        write(ref,'(*(es26.17e3,1x))') lam(i),dble(g%lindx),g%x0%data,g%k0%data
     enddo
     call del_geodesic(g)
  enddo
  close(ref);close(unit)
end program
