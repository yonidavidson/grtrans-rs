program iharm_grid_storage
  use fluid_model_iharm, only: n,gdet,metric_cov,metric_con,drdx,init_iharm_grid_data,del_iharm_grid_data
  implicit none
  integer,parameter :: determinants(*)=[0,4,7,2],tensors(*)=[0,4,2,5]
  integer :: i,j,k,out
  open(newunit=out,file='iharm_grid_storage.txt',status='replace')
  do k=1,size(tensors)
    n=tensors(k)
    call init_iharm_grid_data(determinants(k))
    write(out,'(7(i0,:,1x))')size(gdet),shape(metric_cov),shape(metric_con),shape(drdx)
    do i=1,size(gdet)
      gdet(i)=i/8.
    enddo
    do i=1,n
      do j=1,10
        metric_cov(j,i)=32*i+j
        metric_con(j,i)=-16*i-j/2.
      enddo
      do j=1,16
        drdx(j,i)=64*i+j/4.
      enddo
    enddo
    write(out,'(*(f10.3,:,1x))')sum(gdet),sum(metric_cov),sum(metric_con),sum(drdx)
    call del_iharm_grid_data()
    if(any([allocated(gdet),allocated(metric_cov),allocated(metric_con),allocated(drdx)]))error stop 'retained tensor buffers'
  enddo
  close(out)
end program
