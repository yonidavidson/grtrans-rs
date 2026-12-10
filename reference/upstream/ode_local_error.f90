module local_error_problem
  implicit none
  integer :: driver,dir,variant
contains
  real(8) function rate(i)
    integer :: i
    rate=dir*i/2d0
    if((driver==3.or.driver==4).and.variant==2.and.i==4)rate=dir*1200d0
  end function
  subroutine rhs(n,t,y,f)
    integer :: n,i
    real(8) :: t,y(n),f(n)
    do i=1,n
      f(i)=-rate(i)*y(i)
    enddo
  end subroutine
  subroutine residual(n,t,y,s,r,ires)
    integer :: n,ires
    real(8) :: t,y(n),s(n),r(n)
    call rhs(n,t,y,r)
    r=r-s
  end subroutine
  subroutine dense_mass(n,t,y,ml,mu,a,ld)
    integer :: n,ml,mu,ld,i
    real(8) :: t,y(n),a(ld,n)
    do i=1,n
      a(i,i)=a(i,i)+1
    enddo
  end subroutine
  subroutine block_mass(n,t,y,m,nb,pa,pb,pc)
    integer :: n,m,nb,i
    real(8) :: t,y(n),pa(m,m,nb),pb(m,m,nb),pc(m,m,nb)
    do i=1,nb
      pa(1,1,i)=pa(1,1,i)+1
    enddo
  end subroutine
  subroutine sparse_mass(n,t,y,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    real(8) :: t,y(n),col(n)
    col(j)=col(j)+1
  end subroutine
  subroutine event(n,t,y,ng,g)
    integer :: n,ng
    real(8) :: t,y(n),g(ng)
    g(1)=t-dir*.27d0
  end subroutine
  subroutine unused()
    error stop 'unexpected callback'
  end subroutine
end module
program local_error
  use local_error_problem
  implicit none
  integer, parameter :: n=4, lr=2000,li=100
  integer :: iw(li),jr(1),k,mf,task,state,out,offset
  real(8) :: y(n),s(n),t,target,rw(lr),rt,at
  real(8), parameter :: times(*)=[.05d0,.25d0,.25d0,.6d0,.95d0,1.2d0]
  ! In DLS001, LACOR is integer 22 for each driver. DLSODA can relocate
  ! ACOR when changing between Adams and BDF within an oversized workspace.
  real(8) :: common_real(218)
  integer :: common_int(37)
  common /dls001/ common_real,common_int
!$omp threadprivate(/dls001/)
  open(newunit=out,file='ode_local_error.txt',status='replace')
  do driver=1,9
    do dir=-1,1,2
      do variant=1,2
        t=0;y=[1d0,-2d0,3d0,-4d0];rw=0;iw=0;state=1;jr=0
        rt=1d-6;at=1d-8;rw(5)=dir*.0001d0;rw(6)=.2d0;iw(6)=5000
        if(driver==8)then
          iw(1)=1;iw(2)=n
        endif
        call rhs(n,t,y,s)
        do k=1,size(times)
          task=1;target=dir*times(k)
          if(k==1)task=2
          if(k==6)then
            task=4;rw(1)=target
          endif
          do
            mf=10*variant
            select case(driver)
            case(1)
              call dlsode(rhs,n,y,t,target,1,rt,at,task,state,1,rw,lr,iw,li,unused,mf)
            case(2)
              call dlsodes(rhs,n,y,t,target,1,rt,at,task,state,1,rw,lr,iw,li,unused,mf+202)
            case(3)
              call dlsoda(rhs,n,y,t,target,1,rt,at,task,state,1,rw,lr,iw,li,unused,2)
            case(4)
              call dlsodar(rhs,n,y,t,target,1,rt,at,task,state,1,rw,lr,iw,li,unused,2,event,1,jr)
            case(5)
              call dlsodpk(rhs,n,y,t,target,1,rt,at,task,state,1,rw,lr,iw,li,unused,unused,mf)
            case(6)
              call dlsodkr(rhs,n,y,t,target,1,rt,at,task,state,1,rw,lr,iw,li,unused,unused,mf,event,1,jr)
            case(7)
              call dlsodi(residual,dense_mass,unused,n,y,s,t,target,1,rt,at,task,state,1,rw,lr,iw,li,mf+2)
            case(8)
              call dlsoibt(residual,block_mass,unused,n,y,s,t,target,1,rt,at,task,state,1,rw,lr,iw,li,mf+2)
            case(9)
              call dlsodis(residual,sparse_mass,unused,n,y,s,t,target,1,rt,at,task,state,1,rw,lr,iw,li,mf+202)
            end select
            if(state<2)error stop 'local error reference failed'
            offset=common_int(22)
            if(offset<21.or.offset+n-1>lr)error stop 'invalid correction offset'
            write(out,'(9(i0,1x),8(es25.17e3,1x))') driver,dir,variant,k,task,state,iw(11),iw(14),iw(15), &
               t,rw(11:13),rw(offset:offset+n-1)
            if(state==2)exit
            state=2
          enddo
        enddo
      enddo
    enddo
  enddo
  close(out)
end program
