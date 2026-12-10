program test_thickdisk_profiles
  use fluid_model_thickdisk, only: initialize_thickdisk_model,load_thickdisk_data, &
      calc_thickdisk_mdot,calc_thickdisk_jet_power,calc_thickdisk_shellavg_properties,nx1,nx2,magcrit
  implicit none
  character(len=300) :: grid='grid',prefix='dump'
  real(8),allocatable :: v(:,:),m(:,:,:)
  integer :: i,crit,unit
  character(len=30) :: filename
  character(len=15),parameter :: radial_names(*)=[character(len=15)::'mdot','jet_power','wind_power','therm','kinetic', &
     'jet_magenergy','jet_vel','jetmom','jet_totpower','wind_therm','wind_kinetic','vr','ur','smri','pmag','pmagnowt', &
     'pgas','pgasnowt','beta','thetad','bz','rhoint','vr2','alphamag','omega','bzcov','bphi','bphicov']
  character(len=15),parameter :: map_names(*)=[character(len=15)::'gaminf_az','jetpower2d','therm2d','thermout2d', &
     'jetvel2d','jetmom2d','totpower2d','jetpower2dth','therm2dth','thermout2dth','totpower2dth','pgas2d','pmag2d']
  call initialize_thickdisk_model(.9375d0,1,gf=grid,df=prefix,ntt=1,nft=1,indft=40,jf=0)
  call load_thickdisk_data(1,0)
  allocate(v(nx1,size(radial_names)),m(nx1,nx2,size(map_names)))
  do crit=0,1
    magcrit=crit
    call calc_thickdisk_mdot(v(:,1))
    call calc_thickdisk_jet_power(v(:,2),v(:,3),v(:,4),v(:,5),v(:,6),v(:,7),v(:,8),v(:,9),m(:,:,1),v(:,10),v(:,11), &
       m(:,:,2),m(:,:,3),m(:,:,4),m(:,:,5),m(:,:,6),m(:,:,7),m(:,:,8),m(:,:,9),m(:,:,10),m(:,:,11))
    call calc_thickdisk_shellavg_properties(v(:,12),v(:,13),v(:,14),v(:,15),v(:,16),v(:,17),v(:,18),v(:,19), &
       v(:,20),v(:,21),v(:,22),v(:,23),v(:,24),v(:,25),v(:,26),v(:,27),v(:,28),m(:,:,12),m(:,:,13))
    write(filename,'("thickdisk_profiles_",i1,".txt")')crit
    open(newunit=unit,file=filename,status='replace')
    do i=1,size(radial_names)
       write(unit,'(A)')trim(radial_names(i))
       write(unit,'(*(ES16.8,1X))')v(:,i)
    enddo
    do i=1,size(map_names)
       write(unit,'(A)')trim(map_names(i))
       write(unit,'(*(ES16.8,1X))')transpose(m(:,:,i))
    enddo
    close(unit)
  enddo
end program
