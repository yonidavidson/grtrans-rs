module chord_problem
  implicit none
  integer,parameter :: n=5
  integer :: mode,scenario
contains
  real(8) function coefficient(i,j) result(a)
    integer :: i,j
    a=0d0
    if(scenario==2)then
      if(i==j)a=8d0
    else
      if(i==j)a=-0.5d0*i
      if(i==j+1)a=0.25d0
      if(i==j-1)a=-0.125d0
      if(mode<4.and.i==n.and.j==1)a=0.375d0
    endif
  end function
  subroutine rhs(neq,t,y,f)
    integer :: neq(*),i,j
    real(8)::t,y(*),f(*)
    do i=1,n
      f(i)=0d0
      if(scenario/=2)f(i)=i*t
      do j=1,n
        f(i)=f(i)+coefficient(i,j)*y(j)
      enddo
    enddo
  end subroutine
  subroutine jac(neq,t,y,ml,mu,p,ld)
    integer::neq(*),ml,mu,ld,i,j
    real(8)::t,y(*),p(ld,*)
    do j=1,n
      if(mode==4)then
        do i=max(1,j-mu),min(n,j+ml)
          p(mu+1+i-j,j)=coefficient(i,j)
        enddo
      else
        do i=1,n
          p(i,j)=coefficient(i,j)
        enddo
      endif
    enddo
  end subroutine
end module
program ode_chord_matrices
  use chord_problem
  implicit none
  real(8)::r(218),ra(22),y(n),yh(n,2),fy(n),w(n),temp(n),wm(64),x(n),h,el
  integer::ic(37),ia(9),iw(32),neq(1),driver,i,j,u
  common /dls001/ r,ic
  common /dlsa01/ ra,ia
!$omp threadprivate(/dls001/,/dlsa01/)
  neq=n
  open(newunit=u,file='ode_chord_matrices.txt',status='replace')
  do driver=1,2
    do mode=1,5
      if(driver==2.and.mode==3)cycle
      do scenario=0,3
        r=0d0;ic=0;ra=0d0;ia=0
        wm=0d0;iw=0
        h=.25d0
        if(scenario==1)h=-.125d0
        el=0.5d0
        r(211)=el;r(212)=h;r(217)=0.375d0;r(218)=epsilon(1d0)
        ic(27)=mode;ic(32)=n
        wm(1)=sqrt(r(218));iw(1:2)=[1,1]
        w=[3d0,5d0,2d0,8d0,4d0]
        y=[0d0,-0.5d0,0.75d0,0.125d0,1.5d0]
        if(scenario==3)y=0d0
        call rhs(neq,r(217),y,fy)
        yh(:,1)=y
        yh(:,2)=h*fy-10d0
        if(scenario==3)yh(1,2)=h*fy(1)
        if(driver==1)then
          call dprepj(neq,y,yh,n,w,temp,fy,wm,iw,rhs,jac)
        else
          call dprja(neq,y,yh,n,w,temp,fy,wm,iw,rhs,jac)
        endif
        write(u,'(a,3(1x,i0))')'case',driver,mode,scenario
        write(u,'(a,4(1x,i0),1x,es25.17e3)')'prepare',ic(14),ic(16),ic(35),ic(36),ra(22)
        if(ic(14)/=0)cycle
        do j=1,n+2
          x=0d0
          if(j<=n)then
            x(j)=1d0
          else
            r(212)=h*0.625d0
            if(j==n+2) r(212)=h
            x=[(0.25d0*i-j,i=1,n)]
          endif
          call dsolsy(wm,iw,x,temp)
          write(u,'(a,1x,i0,5(1x,es25.17e3))')'solve',ic(15),x
        enddo
      enddo
    enddo
  enddo
  ! A step change can make a previously invertible diagonal matrix singular.
  mode=3;ic(27)=mode;ic(32)=n;r(211)=1d0;r(212)=0.25d0
  wm(2)=0.125d0;wm(3:7)=[0.5d0,2d0,1d0,1d0,1d0]
  x=[1d0,2d0,3d0,4d0,5d0]
  call dsolsy(wm,iw,x,temp)
  write(u,'(a,1x,i0,11(1x,es25.17e3))')'singular',ic(15),x,wm(2:7)
end program
