program geokerr_module
  use class_geokerr
  implicit none
  integer :: mode,i,j,k,nup,fill,use_r,points,kext,extra,phit,turn,ray_extra
  real(8) :: mu0,spin,uf,muf,base_u,base_offset
  nup=24
  spin=.9375d0
  do mode=1,3
    call init_pix_data(9)
    ! STANDARD=2 leaves the trial UF unassigned. Seed the same horizon as Rust.
    ufarr=1d0/(1d0+sqrt(1d0-spin*spin))
    mufarr=0; tpmarr=0; tprarr=0
    mu0=.5d0
    if (mode==1) then
      call pixel(2,-9d0,9d0,-9d0,9d0,100d0,2,3,3,nup,.01d0,mu0,spin)
    else
      call pixel(1,3d0,10d0,-9d0,9d0,15d0,1,3,3,nup,.01d0,mu0,spin)
    endif
    do i=1,9
      write(*,'(A,3I4,12ES26.16E3)') 'P',mode,i,0,aarr(i),barr(i),q2arr(i),larr(i),ufarr(i),mufarr(i), &
        suarr(i),smarr(i),dble(tpmarr(i)),dble(tprarr(i)),u0,offset
    enddo
    fill=0; use_r=0; kext=0; extra=0; phit=1
    if(mode==1) use_r=1
    if(mode==2) then
      fill=1; kext=2; extra=18
    endif
    if(mode==3) phit=0
    points=nup+extra-2*kext
    do i=1,9,4
      ! The original MUFILL can write kext elements beyond its nominal array.
      call init_geokerr_data(points+kext)
      u=0; mu=0; dphi=0; dt=0; lam=0; tpmi=0; tpri=0; ncase=0
      uf=ufarr(i); muf=mufarr(i); base_u=u0; base_offset=offset
      turn=tprarr(i); k=nup; ray_extra=extra
      call call_geokerr(base_u,uf,.01d0,mu0,muf,spin,larr(i),q2arr(i),aarr(i),barr(i),tpmarr(i),turn, &
        suarr(i),smarr(i),k,base_offset,phit,use_r,fill,kext,ray_extra)
      ! PHIT=0 leaves all three integration outputs undefined in the original.
      if (phit==0) then
        dt=0; dphi=0; lam=0
      endif
      do j=1,points
        if (j>nup.and.tpri(nup)==0) exit
        write(*,'(A,3I4,8ES26.16E3)') 'R',mode,i,j,u(j),mu(j),dt(j),dphi(j),lam(j),dble(tpmi(j)),dble(tpri(j)),dble(ncase)
      enddo
      call del_geokerr_data()
    enddo
    call del_pix_data()
  enddo
end program
