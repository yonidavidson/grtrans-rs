! DLSODI and DLSOIBT before the first step. The standalone initializer exposes
! the LINPACK pivot or block number printed by the public driver's XERRWD.
module initial_probe
  implicit none
  integer :: scenario, miter, edge, residuals, masses
contains
  subroutine res(n,t,y,s,r,ires)
    integer :: n,ires,i
    real(8) :: t,y(n),s(n),r(n)
    residuals=residuals+1
    if(ires/=1.or.any(s/=0).or.any(y/=[(dble(i),i=1,n)]))error stop 'residual input'
    r=-y
    if(scenario>=6)ires=scenario-4
  end subroutine
  real(8) function diagonal(i,n)
    integer :: i,n
    logical :: zero
    zero=(scenario==1.and.i==1).or.(scenario==2.and.i==n/2).or.(scenario==3.and.i==n)
    if(scenario==4)zero=i==2.or.i==n-1
    diagonal=merge(0d0,1d0,zero)
    if(scenario==0)diagonal=2d0+dble(i)/8
  end function
  subroutine add(n,t,y,ml,mu,p,ld)
    integer :: n,ml,mu,ld,i,row
    real(8) :: t,y(n),p(ld,*)
    masses=masses+1
    do i=1,n
      row=merge(mu+1,i,miter>=4)
      p(row,i)=p(row,i)+diagonal(i,n)
    enddo
    if(scenario==5.or.scenario==0)then
      row=merge(mu+1,edge,miter>=4)
      p(row+1,edge)=1
      row=merge(mu+1,edge+1,miter>=4)
      p(row-1,edge+1)=1
    endif
  end subroutine
  subroutine badd(n,t,y,mb,nb,pa,pb,pc)
    integer :: n,mb,nb,i,j,k
    real(8) :: t,y(n),pa(mb,mb,nb),pb(mb,mb,nb),pc(mb,mb,nb)
    masses=masses+1
    do k=1,nb
      do j=1,mb
        i=(k-1)*mb+j
        pa(j,j,k)=pa(j,j,k)+diagonal(i,n)
      enddo
    enddo
    if(scenario==5.or.scenario==0)then
      pb(mb,1,1)=1
      pc(1,mb,2)=1
    endif
  end subroutine
  subroutine unexpected_jac()
    error stop 'jacobian requested before initialization'
  end subroutine
end module
program implicit_initial_mass
  use initial_probe
  implicit none
  integer :: n,layout,mf,method,iter,cap,route,mb,nb,ml,mu,ier,iw(128),piv(12)
  integer :: i,state,needr,needi,lr,li,out,solutions
  real(8) :: y(12),s(12),pw(768),rw(1024),t
  call xsetf(0)
  open(newunit=out,file='implicit_initial_mass.txt',status='replace')
  open(newunit=solutions,file='implicit_initial_solutions.txt',status='replace')
  do n=8,12,4
    do layout=1,6
      ! Dense, symmetric/unequal band, and block widths 1, 2, 3.
      if(layout==6.and.n/=12)cycle
      mb=max(1,layout-3);nb=n/mb
      ml=merge(2,1,layout==3);mu=1
      edge=merge(mb,n/2,layout>=4)
      scenario=0;miter=merge(4,1,layout==2.or.layout==3);residuals=0;masses=0
      y(:n)=[(dble(i),i=1,n)];s=0;t=0
      if(layout<=3)then
        call dainvg(res,add,n,t,y,s,miter,ml,mu,pw,piv,ier)
      else
        call daigbt(res,badd,n,t,y,s,mb,nb,pw,piv,ier)
      endif
      if(ier/=0.or.residuals/=1.or.masses/=1)error stop 'nonsingular mass matrix'
      write(solutions,'(2(i0,1x),*(es25.17e3,1x))') n,layout,s(:n)
      do method=1,2
        do iter=1,2
          miter=iter
          if(layout==2.or.layout==3)miter=miter+3
          mf=10*method+miter
          do cap=0,2,2
            do scenario=1,7
              y(:n)=[(dble(i),i=1,n)];s=0;t=0;residuals=0;masses=0
              if(layout<=3)then
                call dainvg(res,add,n,t,y,s,miter,ml,mu,pw,piv,ier)
              else
                call daigbt(res,badd,n,t,y,s,mb,nb,pw,piv,ier)
              endif
              if(ier==0.or.residuals/=1.or.masses/=merge(1,0,scenario<6))error stop 'initializer'
              do route=0,3
                s=0;t=0;rw=0;iw=0;state=0;residuals=0;masses=0
                iw(5)=cap
                lr=size(rw);li=size(iw)
                if(route>=1)then
                  lr=needr;li=needi
                  if(route==2)lr=lr-1
                  if(route==3)li=li-1
                endif
                if(layout<=3)then
                  iw(1)=ml;iw(2)=mu
                  call dlsodi(res,add,unexpected_jac,n,y,s,t,.25d0,1,1d-6,1d-8,1,state,1,rw,lr,iw,li,mf)
                else
                  iw(1)=mb;iw(2)=nb
                  call dlsoibt(res,badd,unexpected_jac,n,y,s,t,.25d0,1,1d-6,1d-8,1,state,1,rw,lr,iw,li,mf)
                endif
                if(state/=merge(-8,-3,route<2).or.residuals/=merge(1,0,route<2))error stop 'driver'
                if(route==0)then
                  needr=iw(17);needi=iw(18)
                endif
                write(out,'(*(i0,1x))') n,layout,mf,cap,scenario,route,state,iw(17:18),merge(ier,0,route<2),residuals,masses
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  close(out);close(solutions)
end program
