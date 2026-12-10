program synchrotron_fits
  use fits_polsynchth, only: shffunc,jffunc,shgmfunc,iqx,ivx,iix
  use fits_sympolemisth, only: sf=>shffunc,jf=>jffunc,sg=>shgmfunc
  use fits_synchemis, only: ipx
  use fits_synchbinemis, only: fx,k53x
  use fits_polsynchpl, only: get_polsynchpl_facs
  use fits_synchpl, only: get_synchpl_facs
  use polsynchemis, only: initialize_polsynchpl,polsynchth,sympolemisth
  use phys_constants, only: me=>m,kb=>k,c
  implicit none
  integer,parameter :: n=41,m=24
  real(8) :: x(n),vals(n,12),xmin(m),xmax(m),p(m),power(m,8),cut
  real(8) :: lo,hi,freq,temp,density,field,pitch,thermal(1,11),pandya(1,11)
  real(8),parameter :: offsets(*)=[-.001d0,-.00001d0,.00001d0,.001d0]
  integer :: i,j,iter
  cut=dble(1.e-6)
  x(:24)=[0d0,1d-25,1d-16,1d-10,nearest(cut,-1d0),cut,nearest(cut,1d0),1d-6,.01d0,.125d0,.5d0,1d0, &
    5d0,25d0,100d0,nearest(120d0,-1d0),120d0,nearest(120d0,1d0),150d0,700d0,nearest(1000d0,-1d0),1000d0, &
    nearest(1000d0,1d0),1d8]
  do i=25,n
    x(i)=10d0**((i-31)/2d0)
  enddo
  vals(:,1)=shffunc(x);vals(:,2)=jffunc(x);vals(:,3)=shgmfunc(x)
  vals(:,4)=iqx(x);vals(:,5)=ivx(x);vals(:,6)=iix(x)
  vals(:,7)=sf(x);vals(:,8)=jf(x);vals(:,9)=sg(x)
  vals(:,10)=ipx(x);vals(:,11)=fx(x);vals(:,12)=k53x(x)
  do i=1,n
    write(*,'(a,1x,*(es25.17e3,1x))')'fit',x(i),vals(i,:)
  enddo
  call initialize_polsynchpl(4)
  do i=1,m
    xmin(i)=10d0**((i-11)/2d0)
    xmax(i)=xmin(i)*10d0**(mod(i,4)-2)
    select case(mod(i-1,6))
    case(0);p(i)=2d0
    case(1);p(i)=3.2d0
    case(2);p(i)=nearest(3.2d0,1d0)
    case(3);p(i)=nearest(5d0,-1d0)
    case(4);p(i)=5d0
    case(5);p(i)=7d0
    end select
  enddo
  call get_polsynchpl_facs(xmin,xmax,p,power(:,1),power(:,2),power(:,3),power(:,4),power(:,5),power(:,6))
  call get_synchpl_facs(xmin,xmax,p,power(:,7),power(:,8))
  do i=1,m
    write(*,'(a,1x,*(es25.17e3,1x))')'power',xmin(i),xmax(i),p(i),power(i,:)
  enddo
  ! Sample both signs of rho_V at two distances from its native zero.
  density=1d6;field=31d0;pitch=.67d0
  do i=1,4
    temp=2d0**(i-1)*me*c*c/kb
    lo=10d0;hi=1d15
    do iter=1,64
      freq=sqrt(lo*hi)
      call polsynchth([freq],[density],[field],[temp],[pitch],thermal)
      if(thermal(1,11)>0d0)then
        hi=freq
      else
        lo=freq
      endif
    enddo
    do j=1,size(offsets)
      freq=sqrt(lo*hi)*(1d0+offsets(j))
      call polsynchth([freq],[density],[field],[temp],[pitch],thermal)
      call sympolemisth([freq],[density],[field],[temp],[pitch],pandya)
      if(thermal(1,11)*offsets(j)<=0.or.pandya(1,11)*offsets(j)<=0)error stop 'root not bracketed'
      write(*,'(a,1x,*(es25.17e3,1x))')'rotation',freq,density,field,temp,pitch,thermal(1,:),pandya(1,:)
    enddo
  enddo
end program
