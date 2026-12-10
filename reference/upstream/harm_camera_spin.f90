! Run next to the distributed dump040. The initializer returns before
! allocating the fluid arrays if the header spin and camera spin disagree.
program harm_camera_spin
  use fluid_model_harm, only: initialize_harm_model, del_harm_data, rho_arr
  implicit none
  real(8), parameter :: a = .9375d0, limit = real(1e-4, 8)
  real(8) :: spins(5)
  character(len=40) :: prefix = 'dump', header = 'dump040'
  integer :: j, out
  spins = [nearest(a-limit,-1d0), a-limit, a, a+limit, nearest(a+limit,1d0)]
  open(newunit=out,file='harm_camera_spin.txt',status='replace')
  do j=1,size(spins)
    call initialize_harm_model(spins(j),df=prefix,hf=header,ntt=1,indft=40)
    write(out,'(es25.17e3,1x,i0)') spins(j),merge(1,0,allocated(rho_arr))
    if (allocated(rho_arr)) call del_harm_data()
  enddo
  close(out)
end program
