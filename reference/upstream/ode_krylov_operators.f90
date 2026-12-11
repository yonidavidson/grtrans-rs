module operator_case
  implicit none
  integer,parameter :: n=4
  real(8)::base(218),pk(4)
  integer::ib(37),ik(13)
  common /dls001/ base,ib
  common /dlpk01/ pk,ik
!$omp threadprivate(/dls001/,/dlpk01/)
  integer::fail_code,ncalls,sides(32),setup_flag
contains
  subroutine rhs(neq,t,y,dy)
    integer::neq(*),i
    real(8)::t,y(*),dy(*)
    do i=1,n
      dy(i)=t*0.25d0-i*y(i)
      if(i>1)dy(i)=dy(i)+0.125d0*y(i-1)
      if(i<n)dy(i)=dy(i)+0.125d0*y(i+1)
    enddo
  end subroutine
  subroutine pre(neq,t,y,fy,wk,hl,wp,iwp,b,lr,ier)
    integer :: neq(*),lr,iwp(*),ier,i
    real(8)::t,y(*),fy(*),wk(*),hl,wp(*),b(*)
    ncalls=ncalls+1
    sides(ncalls)=lr
    ier=fail_code
    if(ier/=0)return
    do i=1,n
      b(i)=b(i)/(1d0+(lr+1)*i*abs(hl))
    enddo
  end subroutine
  subroutine jac(f,neq,t,y,ysv,w,fy,ft,hl,wp,iwp,ier)
    external f
    integer :: neq(*),iwp(*),ier
    real(8)::t,y(*),ysv(*),w(*),fy(*),ft(*),hl,wp(*)
    setup_flag=0
    if(t/=.375d0.or.hl/=.125d0.or.any(w(:n)/=[3d0,5d0,7d0,11d0])) error stop 'setup inputs'
    ier=fail_code
  end subroutine
  subroutine jac_reuse(f,neq,t,y,ysv,w,fy,ft,hl,jok,wp,iwp,ier)
    external f
    integer :: neq(*),jok,iwp(*),ier
    real(8)::t,y(*),ysv(*),w(*),fy(*),ft(*),hl,wp(*)
    call jac(f,neq,t,y,ysv,w,fy,ft,hl,wp,iwp,ier)
    setup_flag=jok
  end subroutine
end module
program ode_krylov_operators
  use operator_case
  implicit none
  integer::u,method,side,scenario,iw(256),neq(1),limit,window,m,flag,iter,ps,k
  integer::ip(n),iwp(64),method_list(5)=[1,2,3,4,9]
  real(8)::wm(512),y(n),saved(n),fy(n),b(n),x(n),w(n),work(n),vtemp(n),z(n),delta,hl
  real(8)::raw(n+1),weights(n),result(n),v(n*(n+1)),hes(n*(n+1)),q(2*n),dl(n),wp(64),p(n),wk(n),scratch(n)
  neq=n
  open(newunit=u,file='ode_krylov_operators.txt',status='replace')
  base=0d0
  base(211)=0.5d0
  base(212)=0.25d0
  base(217)=0.375d0
  hl=0.125d0
  saved=[1d0,-0.5d0,0.25d0,0.75d0]
  y=saved
  w=[3d0,5d0,7d0,11d0]
  call rhs(neq,base(217),y,fy)
  do k=1,size(method_list)
    method=method_list(k)
    do side=0,3
      do scenario=0,7
        b=[0.75d0,-0.5d0,0.375d0,1.25d0]
        limit=n
        window=limit
        m=0
        delta=1d-8
        fail_code=0
        select case(scenario)
        case(1)
          limit=3;window=1
        case(2,3)
          delta=1d3;m=scenario-2
        case(4)
          limit=1;window=1;m=1;b=100d0*b
        case(5)
          fail_code=1
        case(6)
          fail_code=-1
        case(7)
          delta=1d-4;m=1;window=2
        end select
        if(fail_code/=0.and.side==0.and.method/=9)cycle
        ib=0;ik=0;pk=[delta,1d0,2d0,0.5d0]
        ib(27)=method;ib(32)=n
        ik(1:8)=[side,0,256,128,0,window,limit,m]
        wm=0d0;iw=0
        x=b
        ncalls=0
        call dsolpk(neq,y,fy,x,w,wm,iw,rhs,pre)
        if(any(y/=saved).or.any(w/=[3d0,5d0,7d0,11d0]))error stop 'DSOLPK failed to restore its inputs'
        write(u,'(a,8(1x,i0),1x,es25.17e3)') 'solve',method,side,scenario,limit,window,m,fail_code,ib(15),delta
        write(u,'(a,5(1x,i0))') 'stats',ib(35),ik(9:11),ik(13)
        write(u,'(a,*(1x,i0))') 'sides',sides(:ncalls)
        if(ib(15)==0)write(u,'(a,4(1x,es25.17e3))') 'x',x
        ! Repeat with a direct call to the iterative kernel.
        raw=0d0;raw(:n)=b;weights=w;ncalls=0;iter=0;result=0d0
        select case(method)
        case(1)
          weights=weights*0.5d0
          call dspiom(neq,base(217),y,fy,raw,weights,n,limit,window,delta,hl,side,m,rhs,pre,ps,result,v,hes,ip,iter,wp,iwp,wk,flag)
        case(2)
          weights=weights*0.5d0
          call dspigmr(neq,base(217),y,fy,raw,weights,n,limit,limit+1,window,delta,hl,side,m,rhs,pre,ps,result,v,hes,q,iter,wp,iwp,wk,dl,flag)
        case(3)
          call dpcg(neq,base(217),y,fy,raw,weights,n,limit,delta,hl,side,m,rhs,pre,ps,result,p,wk,z,iter,wp,iwp,scratch,flag)
        case(4)
          call dpcgs(neq,base(217),y,fy,raw,weights,n,limit,delta,hl,side,m,rhs,pre,ps,result,p,wk,z,iter,wp,iwp,scratch,flag)
        case(9)
          call dusol(neq,base(217),y,fy,raw,weights,n,delta,hl,m,pre,ps,result,wp,iwp,wk,flag)
        end select
        if(ps/=ik(11).or.iter/=ik(10))error stop 'native counter discrepancy'
        if(ib(15)==0.and.any(result/=x))error stop 'native correction discrepancy'
        write(u,'(a,1x,i0)') 'flag',flag
      enddo
    enddo
  enddo
  do side=0,3
    do fail_code=-1,1
      ncalls=0;ib(35)=0;ps=0
      v(:n)=[0.5d0,-0.25d0,0.125d0,0.375d0]
      call datv(neq,y,fy,v,w,work,rhs,pre,z,vtemp,wp,iwp,hl,side,flag,ps)
      write(u,'(a,5(1x,i0))') 'atv',side,fail_code,flag,ib(35),ps
      if(flag==0)write(u,'(a,4(1x,es25.17e3))')'x',z
    enddo
  enddo
  call datp(neq,y,fy,v,w,hl,work,rhs,z)
  write(u,'(a,4(1x,es25.17e3))') 'atp',z
  do m=-1,1
    do fail_code=-1,1
      setup_flag=99;ib(36)=0
      if(m==0)then
        call dpkset(neq,y,raw,w,work,fy,wm,iw,rhs,jac)
      else
        call dsetpk(neq,y,raw,w,work,fy,m,wm,iw,rhs,jac_reuse)
      endif
      write(u,'(a,6(1x,i0))') 'setup',m,fail_code,ib(14),ib(16),ib(36),setup_flag
    enddo
  enddo
end program
