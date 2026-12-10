! Link with the pinned upstream kerr, class_four_vector and math modules.
program kerr_operations
  use kerr
  implicit none
  integer :: i, unit
  real(8) :: r(1), th(1), a, alpha, beta, mus, mu(1), su(1), sm(1), metric(1,10)
  real(8) :: v(1), w(1), z(1), s(1), t(1), ang(1), red(1), ne(1), proj(1,3), debug(1,12)
  real(8) :: rms, ems, lms
  real :: vs(1), ws(1), zs(1)
  complex :: kap(1)
  type(four_vector) :: u(1), b(1), k(1), f(1), aa(1), bh(1), kh(1), lowered
  open(newunit=unit,file='kerr_operations.txt',status='replace')
  do i=1,4
     a=(i-2)*.3d0
     r=2.3d0*i+1d0
     th=.65d0+i*.14d0
     alpha=1.2d0
     beta=-.73d0
     if (i==2) then
        alpha=0
        beta=0
     endif
     mus=.35d0
     mu=cos(th)
     su=(-1d0)**i
     sm=-su
     write(unit,'(a,8(1x,es25.16e3))') 'case',r,th,a,alpha,beta,mus,su,sm
     metric=blmetric_cov(r,th,a)
     call row('cov',metric(1,:))
     call row('con',reshape(blmetric_con(r,th,a,1),[10]))
     call row('cov_real',dble(reshape(blmetric_cov_real(real(r),real(th),real(a)),[10])))
     call row('con_real',dble(reshape(blmetric_con_real(real(r),real(th),real(a),1),[10])))
     call row('ks',reshape(ksmetric_cov(r,th,[.4d0],a),[10]))
     call row('shift',[bl2ks_time(r,th,a,1),bl2ks_time_single(r(1),th(1),a,1), &
                       bl2ks_phi(r,th,a),bl2ks_phi_single(r(1),th(1),a)])
     call calc_rms_constants(a,ems,lms,rms)
     call row('isco',[dble(calc_rms(real(a))),ems,lms,rms])
     call row('flux',[ledd(real(r(1))),dble(krolikc(real(r),real(a)))])
     f=calc_plunging_vel(a,r)
     call row('plunge',f(1)%data)
     f=rms_vel(a,th,r)
     call row('rms_vel',f(1)%data)
     call lnrf_frame([.01d0],[.002d0],[.01d0],r,a,th,v,w,z)
     call row('lnrf',[v,w,z])
     call lnrf_frame_inv([.01d0],[.002d0],[.01d0],r,a,th,v,w,z,1)
     call row('lnrf_inv',[v,w,z])
     call lnrf_frame_real([.01],[.002],[.01],real(r),real(a),real(th),vs,ws,zs)
     call row('lnrf_real',dble([vs,ws,zs]))
     call lnrf_frame_inv_real([.01],[.002],[.01],real(r),real(a),real(th),vs,ws,zs,1)
     call row('lnrf_inv_real',dble([vs,ws,zs]))
     k=calc_nullp(4d0,1.1d0,a,r,mu,su,sm)
     call row('momentum_u_mu',k(1)%data)
     k=calc_nullp(4d0,1.1d0,a,r,mu,su,sm,1,1)
     call row('momentum_r_theta',k(1)%data)
     call assign_metric(k,transpose(metric))
     v=calc_u0(metric,[.01d0],[.002d0],[.01d0])
     call row('u0',v)
     u(1)=make_four_vector(v(1)*[1d0,.01d0,.002d0,.01d0],metric(1,:))
     f=uks2ubl(u,r,a)
     call row('velocity_bl',f(1)%data)
     lowered=lower(u(1))
     b(1)=make_four_vector([0d0,.3d0,.02d0,-.07d0],metric(1,:))
     b(1)%data(1)=-sum(lowered%data(2:4)*b(1)%data(2:4))/lowered%data(1)
     if (i==3) b(1)%data=0d0
     if (i==4) b(1)%data=k(1)%data+(k(1)*u(1))*u(1)%data+1d-3*b(1)%data
     call row('field',b(1)%data)
     call row('kb_angle',calc_kb_ang(k,b,u,r,th,a))
     call row('calcg',calcg(1/r,mu,[4d0],[1.1d0],a,[1d0],[0d0],su,sm,[.01d0],[.002d0],[.01d0]))
     call transport_perpk(k,r,th,a,metric,.7d0,-.3d0,v,w,z)
     call row('transport',[v,w,z])
     f=calc_polvec(r,mu,k,a,.32d0)
     call row('polvec',f(1)%data)
     kap=calc_kappapw(a,r,mu,k,f)
     call row('kappa',[dble(real(kap)),dble(aimag(kap))])
     call calc_polar_psi(r,mu,[4d0],a,[alpha],[beta],[.8d0],mus,k,t,s,ne)
     call row('polar_psi',[s,t,ne])
     call comoving_ortho(r,th,a,alpha,beta,mus,u,b,k,s,t,ang,red,ne)
     call row('frame',[s,t,ang,red,ne])
     call comoving_ortho_debug(r,th,a,alpha,beta,mus,u,b,k,s,t,ang,red,ne,proj, &
          debug(:,1),debug(:,2),debug(:,3),debug(:,4),debug(:,5),debug(:,6),debug(:,7),debug(:,8), &
          debug(:,9),debug(:,10),debug(:,11),debug(:,12))
     call row('debug',[s,t,ang,red,ne,proj(1,:),debug(1,:)])
     call comoving_ortho_core(r,th,a,alpha,beta,mus,u,b,k,s,t,ang,red,ne,aa,proj,bh,kh)
     call row('core',[s,t,ang,red,ne,proj(1,:),aa(1)%data,kh(1)%data,bh(1)%data])
     call comoving_ortho_debug_old(r,th,a,alpha,beta,mus,u,b,k,s,t,ang,red,aa,proj,bh,kh)
     if (i/=3) call row('old_polarization',[s,t])
     call row('old',[ang,red,proj(1,:),aa(1)%data,kh(1)%data,bh(1)%data])
  enddo
  close(unit)
contains
  subroutine row(label,values)
    character(*), intent(in) :: label
    real(8), intent(in) :: values(:)
    write(unit,'(a,*(1x,es25.16e3))') label, values
  end subroutine
end program
