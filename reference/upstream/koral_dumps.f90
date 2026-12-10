! Read independent formatted rows with distinctive values for every returned field.
program koral_dumps
  use class_four_vector, only: four_vector
  use fluid_model_koral, only: read_koral_data_file, nx1,nx2,x1_arr,x2_arr,r_arr,th_arr,nrelbin,doingkoralnth
  use fluid_model_koral3d, only: read_koral3d_data_file, nr=>nx1,ntheta=>nx2,nphi=>nx3, &
       x1=>x1_arr,x2=>x2_arr,x3=>x3_arr,r=>r_arr,th=>th_arr,ph=>ph_arr,bins=>nrelbin,nth=>doingkoralnth,shortfile
  implicit none
  integer :: layout,nb,width,cells,u,out,i,k
  character(len=100) :: path
  real(8) :: vals(45),t
  real(8),allocatable :: rho(:),p(:),be(:),electrons(:,:)
  type(four_vector),allocatable :: velocity(:),field(:)
  path='koral_dump.txt'
  open(newunit=out,file='koral_dumps.txt',status='replace')
  do layout=1,5
    cells=8;nb=0;width=38
    if(layout>=3)cells=16
    if(layout==3)width=23
    if(layout==2.or.layout==5)then
      nb=3;width=42+nb
    endif
    open(newunit=u,file=path,status='replace')
    if(layout<=2)then
      write(u,*) 17.5,2,4,.5,1,0,.35,.04,.12,1.25
    else
      write(u,*) 17.5,2,4,2,.5,1,0,.35,.04,.12,1.25
    endif
    if(nb>0)write(u,*) nb,2,4096
    do i=1,cells
      do k=1,width
        vals(k)=dble(100*i+k)/7d0
      enddo
      ! Two cells per physical line, polar columns grouped by the native READ.
      if(mod(i,2)==1)then
        write(u,'(*(es25.17e3,1x))',advance='no') vals(:width)
        write(u,'(a)',advance='no') ' '
      else
        write(u,'(*(es25.17e3,1x))') vals(:width)
      endif
    enddo
    close(u)
    if(layout<=2)then
      nx1=2;nx2=4;nrelbin=nb;doingkoralnth=nb>0
      if(.not.allocated(x1_arr))allocate(x1_arr(cells),x2_arr(cells),r_arr(cells),th_arr(cells))
      call read_koral_data_file(path,t,rho,p,velocity,field,electrons)
      do i=1,cells
        write(out,'(2i4,*(1x,es25.17e3))') layout,i,t,x1_arr(i),x2_arr(i),r_arr(i),th_arr(i),rho(i),p(i), &
           velocity(i)%data,field(i)%data,electrons(i,:)
      enddo
    else
      nr=2;ntheta=4;nphi=2;bins=nb;nth=nb>0;shortfile=layout==3
      call read_koral3d_data_file(path,t,rho,p,velocity,field,be,electrons)
      do i=1,cells
        write(out,'(2i4,*(1x,es25.17e3))') layout,i,t,x1(i),x2(i),x3(i),r(i),th(i),ph(i),rho(i),p(i),be(i), &
           velocity(i)%data,field(i)%data,electrons(i,:)
      enddo
    endif
  enddo
  close(out)
end program
