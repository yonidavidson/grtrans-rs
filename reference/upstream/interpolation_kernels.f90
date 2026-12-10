program interpolation_kernels
  ! The compiled external POLINT/POLYVL use default REAL; call those symbols directly.
  use interpolate, only: interp, get_weight, locate, hunt
  implicit none
  integer :: u, n, k, j, d, ierr, seed, bracket, idx(6)
  real :: x(7), y(7), c(7), yp(10), work(14), point, fit, axis(6), q(6), w(6), pos
  real(8) :: vals(1,16), t(1), h(1), v(1), z(1), weight, axd(6), qd(6)
  external :: polint, polyvl
  open(newunit=u,file='interpolation_kernels.txt',status='replace')
  x=[1.25,-.33,2.875,-1.75,.002,1.5,-3.]
  y=[.335,1.75,-.09,2.5,.125,-.813,-1.81]
  write(u,'(a,*(1x,es24.16e3))') 'x',x
  write(u,'(a,*(1x,es24.16e3))') 'y',y
  do n=1,7
    c=-100.
    call polint(n,x,y,c)
    write(u,'(a,*(1x,es24.16e3))') 'coefficients',c
    do j=0,2
      point=merge(x(n),-1.471+2.1*j,j==0)
      do d=0,9
        yp=0
        call polyvl(d,point,fit,yp,n,x,c,work,ierr)
        if(ierr/=1)stop 1
        write(u,'(a,*(1x,es24.16e3))') 'eval',point,fit,yp(:d)
      enddo
    enddo
  enddo
  x(4)=x(2)
  c=-100.
  call polint(7,x,y,c)
  write(u,'(a,*(1x,es24.16e3))') 'repeated',c
  do seed=1,2
    axis=[-.8,-.35,.01,.23,.46,2.1]
    if (seed==2) axis=axis(6:1:-1)
    q=[axis(1),.21,axis(6),-.321,.0123,axis(4)]
    axd=dble(axis)
    qd=dble(q)
    write(u,'(a,*(1x,es24.16e3))') 'axis',axis
    write(u,'(a,*(1x,es24.16e3))') 'queries',q
    do j=1,6
      call locate(axis,q(j),bracket)
      write(u,'(a,1x,i0)') 'locate32',bracket
      call locate(axd,qd(j),bracket)
      write(u,'(a,1x,i0)') 'locate64',bracket
      bracket=7-j
      call hunt(axis,q(j),bracket)
      write(u,'(a,1x,i0)') 'hunt32',bracket
      bracket=7-j
      call hunt(axd,qd(j),bracket)
      write(u,'(a,1x,i0)') 'hunt64',bracket
      call get_weight(axis,q(j),bracket,pos)
      write(u,'(a,1x,i0,1x,es24.16e3)') 'weight32',bracket,pos
      call get_weight(axd,qd(j),bracket,weight)
      write(u,'(a,1x,i0,1x,es24.16e3)') 'weight64',bracket,weight
      call get_weight(axis,q(j),pos)
      write(u,'(a,1x,es24.16e3)') 'index',pos
    enddo
    call get_weight(axis,q,idx,w)
    write(u,'(a,*(1x,i0))') 'indices',idx
    write(u,'(a,*(1x,es24.16e3))') 'weights',w
  enddo
  do seed=1,5
    vals(1,:)=[(dble(mod(37*k*seed+3*k*k,71)-23)/13d0,k=1,16)]
    t=.33d0*seed-.61d0
    h=.27d0*seed-.32d0
    v=.48d0-.18d0*seed
    z=.13d0*seed
    write(u,'(a,*(1x,es24.16e3))') 'corners',vals(1,:)
    write(u,'(a,*(1x,es24.16e3))') 'weights4',t,h,v,z
    write(u,'(a,*(1x,es24.16e3))') 'multi64',interp(vals(:,:4),h,v),interp(vals(:,:8),h,v,z),interp(vals,t,h,v,z)
    write(u,'(a,*(1x,es24.16e3))') 'multi32',interp(real(vals(:,:4)),real(h),real(v)), &
      interp(real(vals(:,:8)),real(h),real(v),real(z)),interp(real(vals),real(t),real(h),real(v),real(z))
  enddo
  close(u)
end program
