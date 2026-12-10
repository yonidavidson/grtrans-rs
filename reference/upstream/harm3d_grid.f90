! Use -fmax-subrecord-length=13 for the chained record reference.
program harm3d_grid
  use fluid_model_harm3d, only: gfile, hfile, nx1, nx2, nx3, startx1, startx2, startx3, &
    dx1, dx2, dx3, asim, gam, h, x1_arr, x2_arr, x3_arr, read_harm3d_data_header, &
    read_harm3d_grid_file, findx2harm, transformbl2mksh, umksh2uks
  use class_four_vector
  use iso_fortran_env, only: int8
  implicit none
  integer :: i, nbytes, u, f, columns
  real :: axis(6), x(1), y(1), z(1)
  type(four_vector) :: v(1), converted(1)
  integer(int8), allocatable :: bytes(:)
  open(newunit=u,file='harm3d_grid.txt',status='replace')
  hfile='grid_header.in'
  do columns=15,29,14
    open(newunit=f,file=hfile,status='replace')
    write(f,'(a)') '2.3d1, 1,2,3, 2*0.5, -4.25,'
    if (columns==15) then
      write(f,'(a)') '2.3-2, .1, .25, .625, 1.4, 0, .75, 0, unused'
    else
      write(f,'(a)') '2.3-2, .1, .25, 2*0, -.375, 1.333, 13*0, .45, 0'
    endif
    close(f)
    call read_harm3d_data_header(columns)
    write(u,'(a,3(1x,i0),9(1x,es24.16e3))') 'header',nx1,nx2,nx3,startx1,startx2,startx3,dx1,dx2,dx3,asim,gam,h
  enddo
  axis=[-3.25, 1e-8, 2.75, 0., 5.125, -7.375]
  gfile='coordinates.bin'
  open(newunit=f,file=gfile,form='unformatted',status='replace')
  write(f) axis
  write(f) axis+2., 55.
  write(f) -axis
  close(f)
  allocate(x1_arr(6),x2_arr(6),x3_arr(6))
  call read_harm3d_grid_file()
  write(u,'(a,18(1x,es24.16e3))') 'coordinates',x1_arr,x2_arr,x3_arr
  inquire(file=gfile,size=nbytes)
  allocate(bytes(nbytes))
  open(newunit=f,file=gfile,access='stream',form='unformatted',status='old')
  read(f) bytes
  close(f)
  write(u,'(a,1x,*(z2.2))') 'bytes',bytes
  call transformbl2mksh([9.1],[.88],[-2.3],x,y,z,.2)
  write(u,'(a,4(1x,es24.16e3))') 'map',x,y,z,findx2harm(.17d0,[.88d0,.2d0])
  v(1)=make_four_vector([.3d0,.25d0,-.111d0,.003d0])
  converted=umksh2uks(v,[9.1],y)
  write(u,'(a,4(1x,es24.16e3))') 'vector',converted(1)%data
  converted=umksh2uks(v,[9.1],y,.8)
  write(u,'(a,4(1x,es24.16e3))') 'vector',converted(1)%data
  close(u)
end program
