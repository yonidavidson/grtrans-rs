program ode_root_brackets
  implicit none
  integer :: kind,dir,flag,roots(3),out,k
  real(8) :: left,right,gl(3),gr(3),gx(3),x,hmin
  open(newunit=out,file='ode_root_brackets.txt',status='replace')
  do kind=0,9
    do dir=-1,1,2
      left=0d0
      right=dble(dir)
      hmin=1d-10
      if(kind==6)hmin=.24d0
      if(kind==7)hmin=.04d0
      call value(left,gl)
      call value(right,gr)
      flag=0
      roots=0
      write(out,'(a,2(1x,i0),9(1x,es25.17e3))') 'case',kind,dir,hmin,left,right,gl,gr
      do k=1,200
        call droots(3,hmin,flag,left,right,gl,gr,gx,x,roots)
        write(out,'(a,1x,i0,9(1x,es25.17e3))') 'step',flag,x,left,right,gl,gr
        if(flag/=1)exit
        call value(x,gx)
      enddo
      if(flag==1) error stop 'DROOTS failed to converge'
      write(out,'(a,3(1x,i0),3(1x,es25.17e3))') 'result',roots,gx
    enddo
  enddo
contains
  subroutine value(time,g)
    real(8),intent(in)::time
    real(8),intent(out)::g(3)
    real(8)::z
    z=dir*time
    select case(kind)
    case(0)
      g=[1d0+z*z,3d0,2d0-z]
    case(1)
      g=[z-1d0,2d0*z-2d0,3d0]
    case(2)
      g=[z-.25d0,2d0*(z-.25d0),z-1d0]
    case(3)
      g=[z**5-.1d0,z**2-.09d0,z-.7d0]
    case(4)
      g=[z-.75d0,z**3-0.25d0,1d0]
    case(5)
      g=[1d0-(1d0-z)**6-.8d0,z-.95d0,z-.99d0]
    case(6)
      g=[z-0.001d0,1d0,2d0]
    case(7)
      g=[z-.999d0,z-.9995d0,1d0]
    case(8)
      g=[(z-.5d0)**3,z-.51d0,z-.5d0]
    case(9)
      g=[z*z*z-.015625d0,z-.25d0,z-.85d0]
    end select
  end subroutine
end program
