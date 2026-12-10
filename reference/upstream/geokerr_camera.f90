program geokerr_camera
  implicit none
  integer, parameter :: maxpix=12
  real(8),parameter :: spins(*)=[-.7d0,9.9d-6,1d-5,.97d0]
  real(8),parameter :: inclinations(*)=[-1d0,-0d0,0d0,.3125d0,1d0]
  real(8) :: spin,mu0,u0,uout,offset,a1,a2,b1,b2,rcut
  real(8) :: uf(maxpix),muf(maxpix),alpha(maxpix),beta(maxpix),q2(maxpix),lz(maxpix),sm(maxpix),su(maxpix)
  character(12) :: selection
  integer :: mode,grid,nx,ny,nup,i,j,ip,tpm(maxpix),tpr(maxpix)
  real(8) :: uray(10),muray(10),dt(10),dphi(10),lambda(10),ufray,mufray
  integer :: tr(10),tm(10),samples,ncase,tpr_in,tpm_in,k
  call get_command_argument(1,selection)
  rcut=32d0
  do mode=1,2
     do grid=1,2
        if(grid==1)then
           a1=.375d0;a2=8.5d0;b1=-2.75d0;b2=2.75d0
        else
           a1=-4.5d0;a2=4.5d0;b1=-3d0;b2=3d0
        endif
        do ny=1,4,3
           do nup=1,10,9
              nx=3
              if(selection=='extra')then
                 if(grid/=1.or.nup/=1)cycle
              else if(grid==1.and.nup==1)then
                 nx=1
              endif
              do i=1,size(spins)
                 do j=1,size(inclinations)
                    if(i>=2.and.j/=2.and.j/=4.and.j/=5)cycle
                    spin=spins(i)
                    mu0=inclinations(j)
                    u0=-1d0;uout=1d-2;offset=42d0
                    uf=-123d0;muf=-124d0;tpm=-125;tpr=-126
                    call initialize_camera_geokerr(mode,a1,a2,b1,b2,rcut,grid,nx,ny,nup,u0,uout,mu0,spin, &
                         offset,uf,muf,alpha,beta,q2,lz,sm,su,tpm,tpr)
                    write(*,'(a,5(1x,i0),1x,*(g0.17,1x))')'camera',mode,grid,nx,ny,nup,spins(i),mu0,a1,a2,b1,b2,rcut,u0,offset
                    do ip=1,nx*ny
                       write(*,'(a,1x,*(g0.17,1x))')'pixel',alpha(ip),beta(ip),q2(ip),lz(ip),su(ip),sm(ip), &
                            uf(ip),muf(ip),tpm(ip),tpr(ip)
                       if(mode==2.and.grid==2.and.ny==4.and.nup==10.and.i==1.and.(j==2.or.j==3).and.ip==2)then
                          samples=nup
                          ncase=0
                          ufray=1d0/(1d0+sqrt(1d0-spin**2))
                          mufray=muf(ip)
                          tpm_in=tpm(ip)
                          tpr_in=0
                          uray=0d0;muray=0d0;dt=0d0;dphi=0d0;lambda=0d0;tm=0;tr=0
                          call geokerr(u0,ufray,uout,mu0,mufray,spin,lz(ip),q2(ip),alpha(ip),beta(ip), &
                               tpm_in,tpr_in,su(ip),sm(ip),samples,offset,.true.,.true.,.false.,ncase,0,0, &
                               uray,muray,dt,dphi,tm,tr,lambda)
                          write(*,'(a,2(1x,i0))')'ray',ncase,samples
                          do k=1,samples
                             write(*,'(a,1x,*(g0.17,1x))')'raypoint',uray(k),muray(k),dt(k),dphi(k),tm(k),tr(k),lambda(k)
                          enddo
                       endif
                    enddo
                 enddo
              enddo
           enddo
        enddo
     enddo
  enddo
end program
