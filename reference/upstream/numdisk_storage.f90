program numdisk_storage
  use fluid_model_numdisk, only: nr,nphi,rc_arr,phc_arr,t_arr,init_numdisk_data,del_numdisk_data
  implicit none
  integer,parameter :: radii(*)=[0,4,3,1,7],phis(*)=[3,3,0,5,2]
  integer :: k,i
  do k=1,size(radii)
    nr=radii(k);nphi=phis(k)
    call init_numdisk_data()
    write(*,'(5(i0,1x))')nr,nphi,size(rc_arr),size(phc_arr),size(t_arr)
    do i=1,nr*nphi
      rc_arr(i)=7.*k+i*.0625
      phc_arr(i)=(-1)**i*.25*i
      t_arr(i)=(k-i)*.75
      write(*,'(*(es17.9e3,1x))')rc_arr(i),phc_arr(i),t_arr(i)
    enddo
    call del_numdisk_data()
    if(allocated(rc_arr).or.allocated(phc_arr).or.allocated(t_arr))error stop 'stale NUMDISK table'
  enddo
end program
