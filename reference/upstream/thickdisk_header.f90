program thickdisk_headers
  use fluid_model_thickdisk, only: read_thickdisk_data_header, nx1,nx2,nx3,startx1,startx2,startx3, &
      dx1,dx2,dx3,asim,gam,r0,rin,rout,h,dt,defcoord,dlen,file_len
  implicit none
  character(len=file_len) :: path='header.in'
  character(len=600) :: lines(2)
  integer :: i,j,count,header_len,unit,out
  open(newunit=out,file='thickdisk_headers.txt',status='replace')
  do i=1,5
    lines='';count=1
    select case(i)
    case(1)
      lines(1)='80 14 16 8 0.2993635772256188 0.03125 0.0625 0.37643025182035317 0.0625 0.125 0 '// &
           '1.3333333333333333 0.9375 0 1.349 180.0 0.3 2 1401 1 0 8*0 11'
    case(2)
      lines(1)='-1.2D+2, 1,2,3, 3*-0.125, 3*0.03125, 0,1.4,-0.5,-3,1.35,1001,0.2,7,42,2,0.125,8*0,3'
    case(3)
      lines(1)='   4 11 13 15 3*0 3*1.25D-2 0 1.6 0.999999999123456'
      lines(2)='-2 0.75 4010 0.25 8.125 7 1 0 8*0 127'
      count=2
    case(4)
      lines(1)='-2 2 4 6 3*0 3*0.125 0 1.333333 -0.99 0 1.001 32000 0.01 1.25 11 1 0 8*0 53  53'
    case(5)
      lines(1)='0 3*2 3*0 3*1.25D-2 0 1.4 -0.75 0 1.5 500 0.5 4 2 1 0 8*0 '//repeat(' ',465)//'11'
    end select
    open(newunit=unit,file=path,status='replace')
    do j=1,count
      write(unit,'(A)')trim(lines(j))
    enddo
    close(unit)
    call read_thickdisk_data_header(path,header_len)
    write(out,'(A,I0)')'@',count
    do j=1,count
      write(out,'(A)')trim(lines(j))
    enddo
    write(out,'(3(i0,1x),13(es25.17e3,1x),3(i0,1x))') nx1,nx2,nx3,startx1,startx2,startx3, &
        dx1,dx2,dx3,asim,gam,r0,rin,rout,h,dt,defcoord,dlen,header_len
  enddo
  close(out)
end program
