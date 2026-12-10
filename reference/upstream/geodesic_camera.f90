! Compare the high-level pixel-to-four-vector interface, including repeated allocations.
program geodesic_camera
  use geodesics
  implicit none
  integer :: mode,grid,it,nup,pixel,status,k,unit,records
  integer,parameter :: counts(*)=[1,12],nx=2,ny=3
  type(geokerr_args) :: cam
  type(geo) :: ray
  real(8) :: spin,mu,phi,a1,a2
  open(newunit=unit,file='geodesic_camera.txt',status='replace')
  do mode=1,2
    do grid=1,2
      do it=1,2
        nup=counts(it)
        ! Circular initialization with NRO>NUP is undefined in the pinned source.
        if(grid==1.and.nup==1)cycle
        spin=.8d0;mu=.5d0;phi=.083d0
        a1=merge(1d0,-7d0,grid==1);a2=7d0
        call initialize_geokerr_args(cam,nx*ny)
        if(size(cam%t0)/=nx*ny.or.size(cam%l)/=nx*ny)error stop 'pixel allocation'
        cam%uf=1d0/(1d0+sqrt(1d0-spin**2));cam%muf=0;cam%tpm=0;cam%tpr=0;cam%t0=0;cam%uin=.2d0
        call initialize_pixels(cam,.true.,mode,mu,phi,spin,.01d0,.2d0,16d0,grid,a1,a2,-4.5d0,4.5d0,nx,ny,nup)
        write(unit,'(a,1x,*(g0.17,1x))') 'camera',mode,grid,nup,cam%u0,cam%offset,cam%usegeor,cam%phit, &
            cam%mufill,cam%kext,cam%next
        do pixel=1,nx*ny
          cam%t0(pixel)=.125d0*pixel
          if(nup==1)call initialize_geo_tabs(cam,pixel)
          call initialize_geodesic(ray,cam,pixel,status)
          write(unit,'(a,1x,*(g0.17,1x))') 'pixel',pixel,status,ray%npts,cam%t0(pixel),ray%gk%phi0, &
            ray%gk%alpha(1),ray%gk%beta(1),ray%gk%l(1),ray%gk%q2(1),ray%gk%su(1),ray%gk%sm(1)
          do k=1,ray%npts
            write(unit,'(a,1x,*(es26.17e3,1x))') 'sample',ray%x(k)%data,ray%k(k)%data,ray%x(k)%metric, &
                 ray%k(k)%metric,ray%lambda(k),ray%tpmarr(k),ray%tprarr(k)
          enddo
          call del_geodesic(ray)
          if(allocated(ray%x).or.allocated(ray%k).or.allocated(ray%lambda).or.allocated(ray%tpmarr).or.allocated(ray%tprarr) &
             .or.allocated(ray%gk%uf).or.allocated(ray%gk%alpha))error stop 'per-ray storage still allocated'
        enddo
        call del_geokerr_args(cam)
        if(allocated(cam%uf).or.allocated(cam%muf).or.allocated(cam%alpha).or.allocated(cam%beta).or.allocated(cam%su) &
           .or.allocated(cam%sm).or.allocated(cam%tpm).or.allocated(cam%tpr).or.allocated(cam%t0).or.allocated(cam%l) &
           .or.allocated(cam%q2))error stop 'pixel storage still allocated'
      enddo
    enddo
  enddo
  open(newunit=records,status='scratch',form='formatted')
  write(records,'(a)') '12 -2 3', '.1 .3 -2 .4 0 0 .25', '.2 .2 3 .5 .4 1 1.5', '.3 .1 4 .6 1 1 2'
  write(records,'(a)') '-8 4 1', '-.25 .2 3 .5 0 1 0'
  rewind(records)
  call initialize_geokerr_args(cam,2)
  call initialize_pixels(cam,.false.,2,.5d0,.083d0,.8d0,.01d0,.2d0,16d0,2,-7d0,7d0,-4.5d0,4.5d0,2,1,1)
  cam%t0=0;cam%uf=.12d0;cam%muf=0;cam%alpha=0;cam%beta=0;cam%su=1;cam%sm=-1;cam%tpm=0;cam%tpr=0
  cam%mu0=.5d0;cam%u0=.01d0;cam%uin=.2d0;cam%q2=4;cam%l=2;cam%usegeor=1;cam%mufill=0
  cam%kext=0;cam%next=0;cam%phit=1;cam%offset=0
  do pixel=1,2
    call initialize_geodesic(ray,cam,pixel,status,records)
    write(unit,'(a,1x,*(g0.17,1x))') 'file',status,ray%npts,ray%gk%alpha(1),ray%gk%beta(1)
    do k=1,ray%npts
      write(unit,'(a,1x,*(g0.17,1x))') 'record',ray%x(k)%data,ray%lambda(k),ray%tpmarr(k),ray%tprarr(k)
    enddo
    call del_geodesic(ray)
  enddo
  call del_geokerr_args(cam)
  close(records)
  close(unit)
end program
