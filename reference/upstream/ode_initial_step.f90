! Direct DLHIN calls. Record the actual RHS evaluations as well as the result.
module trial_equations
  implicit none
  integer :: mode, out
  real(8) :: start
contains
  subroutine rhs(neq,t,y,dy)
    integer,intent(in)::neq(*)
    real(8),intent(in)::t,y(*)
    real(8),intent(out)::dy(*)
    real(8)::dt
    dt=t-start
    select case(mode)
    case(0)
      dy(:2)=[1d0,-2d0]
    case(1)
      dy(:2)=[2d0*y(2)+dt, -3d0*y(1)]
    case(2)
      dy(:2)=[1d0+1d8*dt*dt, -2d0+1d6*dt]
    case(3)
      dy(:2)=[1d0+1d7*sqrt(abs(dt)), 1d0-1d6*dt]
    case(4)
      dy(:2)=[1d12*y(2), -1d12*y(1)]
    end select
  end subroutine
  subroutine traced(neq,t,y,dy)
    integer,intent(in)::neq(*)
    real(8),intent(in)::t,y(*)
    real(8),intent(out)::dy(*)
    write(out,'(a,3(1x,es25.17e3))') 'trial',t,y(:2)
    call rhs(neq,t,y,dy)
  end subroutine
end module
program ode_initial_step
  use trial_equations
  implicit none
  integer :: kind, itol, neq(1), iterations, flag
  real(8) :: y0(2), yd(2), y(2), temp(2), w(2), atol(2), target, roundoff, h
  open(newunit=out,file='ode_initial_step.txt',status='replace')
  neq=2
  do mode=0,4
    do kind=0,7
      do itol=1,4
        y0=[0.125d0,-0.375d0]
        start=0.5d0
        target=10d0
        roundoff=epsilon(1d0)
        w=[1d5,1d2]
        atol=[1d-6,1d-2]
        select case(kind)
        case(1)
          target=-3d0
        case(2)
          start=0d0
          target=0.125d0
          roundoff=1d-9
          w=[1d12,1d8]
        case(3)
          start=1d0
          target=nearest(start,1d0)
        case(4)
          target=start+8d0*epsilon(start)
        case(5)
          y0(2)=0d0
          atol=[1d-12,2d-4]
          w=[1d8,1d10]
        case(6)
          roundoff=1d-26
          start=-8d0
          target=-38d0
        case(7)
          target=start
        end select
        call rhs(neq,start,y0,yd)
        write(out,'(a,3(1x,i0),11(1x,es25.17e3))') 'case',mode,kind,itol,start,target,roundoff,y0,yd,w,atol
        y=-999d0
        h=-999d0
        call dlhin(neq,neq(1),start,y0,yd,traced,target,roundoff,w,itol,atol,y,temp,h,iterations,flag)
        if (flag==0 .and. any(y/=y0)) error stop 'DLHIN did not restore Y'
        write(out,'(a,2(1x,i0),1x,es25.17e3)') 'result',flag,iterations,h
      enddo
    enddo
  enddo
end program
