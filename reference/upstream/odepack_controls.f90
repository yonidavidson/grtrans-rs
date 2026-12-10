program controls
  use iso_fortran_env, only: int64
  implicit none
  integer,external::ixsav,iumach
  real(8),external::dumach
  integer::u,i,j,unit,flag,old,level,rc,ios,bytes,lines
  integer,parameter:: settings(*)=[-1,0,1,2,6,37,-3,1,0]
  real(8)::eps,a,b,c
  character(64)::arg,command,line
  if(command_argument_count()>0)then
    call get_command_argument(1,arg)
    read(arg,*)level
    call get_command_argument(2,arg)
    read(arg,*)flag
    call xsetf(flag)
    open(unit=37,file='message-output.txt',status='replace')
    call xsetun(37)
    print '(a)','entered'
    call xerrwd('This text is suppressed',23,91,level,2,7,-3,2,1.25d0,-4d0)
    print '(a)','returned'
    close(37)
    stop
  endif
  open(newunit=u,file='odepack_controls.txt',status='replace')
  eps=dumach()
  write(u,'(a,1x,z16.16,3(1x,i0))') 'defaults',transfer(eps,0_int64),iumach(),ixsav(1,0,.false.),ixsav(2,0,.false.)
  do i=1,18
    select case(mod(i-1,6))
    case(0)
      a=1d0;b=eps*real(i,8)/2d0
    case(1)
      a=-1d0;b=-eps*real(i,8)/4d0
    case(2)
      a=scale(1d0,1000);b=-a
    case(3)
      a=nearest(0d0,1d0);b=a*i
    case(4)
      a=-0d0;b=-0d0
    case(5)
      a=huge(a);b=a
    end select
    call dumsum(a,b,c)
    write(u,'(a,3(1x,z16.16))') 'sum',transfer(a,0_int64),transfer(b,0_int64),transfer(c,0_int64)
  enddo
  do i=1,size(settings)
    j=settings(i);call xsetun(j)
    write(u,'(a,3(1x,i0))') 'unit',j,ixsav(1,0,.false.),ixsav(2,0,.false.)
    call xsetf(j)
    write(u,'(a,3(1x,i0))') 'flag',j,ixsav(1,0,.false.),ixsav(2,0,.false.)
    old=ixsav(1,j,.true.)
    write(u,'(a,4(1x,i0))') 'raw-unit',j,old,ixsav(1,91,.false.),ixsav(2,91,.false.)
    old=ixsav(2,j,.true.)
    write(u,'(a,4(1x,i0))') 'raw-flag',j,old,ixsav(1,91,.false.),ixsav(2,91,.false.)
  enddo
  do level=-1,3
    do flag=0,1
      write(command,'(a,i0,1x,i0,a)') './controls ',level,flag,' > probe.txt'
      call execute_command_line(trim(command),exitstat=rc)
      if(rc/=0)error stop 'probe failed'
      open(newunit=unit,file='probe.txt',status='old')
      lines=0
      do
        read(unit,'(a)',iostat=ios)line
        if(ios/=0)exit
        lines=lines+1
        if(lines==1.and.line/='entered')error stop 'unexpected text'
        if(lines==2.and.line/='returned')error stop 'unexpected text'
        if(lines>2)error stop 'unexpected output'
      enddo
      close(unit)
      inquire(file='message-output.txt',size=bytes)
      write(u,'(a,4(1x,i0))') 'report',level,flag,lines,bytes
    enddo
  enddo
  close(u)
end program
