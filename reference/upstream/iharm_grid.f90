! Standalone IHARM header and grid. Pad native arrays for the one-based offset.
program iharm_grid
  use fluid_model_iharm, only: hfile, read_iharm_data_header, read_iharm_grid_file, &
    tcur,nx1,nx2,nx3,asim,hslope,gam,mks_smooth,poly_xt,poly_alpha,startx1, &
    metric,eheat,erad,n_prim,rin,rout,lunit,munit,startx2,startx3,dx1,dx2,dx3, &
    x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr
  implicit none
  integer :: mode,unit,i,skip,count,head
  character(len=100) :: unused='unused'
  character(len=100) :: first,second
  open(newunit=unit,file='iharm_grid.txt',status='replace')
  hfile='header'
  do mode=0,1
    first='8D2, 3, 2, 4, .9375, .454321, 1.33333333333, .52, .817, 6, .582,'
    second='0, 2*0, 8, 1.8, 250 /'
    if(mode==1) second='3*1, 9, 1.8, 250, 2.54D12, 9.86D20 /'
    open(newunit=head,file=hfile,status='replace')
    write(head,'(a)') trim(first)
    write(head,'(a)') trim(second)
    close(head)
    write(unit,'(a,1x,i0)') 'case',mode
    write(unit,'(2a)') 'deck ',trim(first)
    write(unit,'(2a)') 'deck ',trim(second)
    call read_iharm_data_header()
    write(unit,'(a,*(1x,es24.16e3))') 'header',tcur,dble(nx1),dble(nx2),dble(nx3), &
      dble(asim),hslope,gam,mks_smooth,poly_xt,poly_alpha,startx1,dble(metric),dble(eheat), &
      dble(erad),dble(n_prim),rin,rout
    if(erad==1) write(unit,'(a,*(1x,es24.16e3))') 'units',lunit,munit
    startx2=-.1123456789d0
    startx3=-.0321d0
    dx1=.27d0
    dx2=.345678912d0
    dx3=.20345678d0
    write(unit,'(a,*(1x,es24.16e3))') 'grid',startx2,startx3,dx1,dx2,dx3
    count=nx1*nx2*nx3
    skip=nx2*nx3+nx3
    allocate(x1_arr(count+skip),x2_arr(count+skip),x3_arr(count+skip))
    allocate(r_arr(count+skip),th_arr(count+skip),ph_arr(count+skip))
    x1_arr=0
    x2_arr=0
    x3_arr=0
    call read_iharm_grid_file(unused)
    do i=skip+1,skip+count
      write(unit,'(a,*(1x,es24.16e3))') 'point',x1_arr(i),x2_arr(i),x3_arr(i),r_arr(i),th_arr(i),ph_arr(i)
    enddo
    deallocate(x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr)
  enddo
  close(unit)
end program
