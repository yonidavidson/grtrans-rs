program koral_volume_electrons
  use fluid_model_koral3d, only: shortfile,initialize_koral3d_model,koral3d_vals,del_koral3d_data
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: points=12,nr=4,nth=8,nphi=4,nb=3
  integer :: j,i,k,l,f,unit,out,returned
  real(8),parameter :: pi=acos(-1d0)
  real(8) :: row(42+nb),radius,x2,theta,phi
  real :: low,high,rho(points),te(points),bmag(points),be(points),bins(points,nb)
  type(four_vector) :: ray(points),b(points),u(points)
  character(100) :: prefix='dump',header='header',filename
  real(8), parameter :: phi_values(points)=[-2d0,-1.9d0,-0.5d0,0.1d0,1d0,2.5d0,-2d0,1d0,2.1d0,0d0,.7d0,1.6d0]
  real(8), parameter :: angles(points)=[1d0,1d0,1.2d0,1.4d0,1.6d0,1.8d0,2d0,.12d0,3d0,1.3d0,1.7d0,1.3d0]
  real(8), parameter :: radii(points)=[6d0,6d0,7d0,10d0,6d0,8.3d0,4.8d0,7d0,7d0,2d0,3d0,9d0]
  do f=39,40
    write(filename,'(a,i4.4)') trim(prefix),f
    open(newunit=unit,file=filename,status='replace')
    write(unit,*) f*20,nr,nth,nphi,0.5,1,0,0.5,0,0,1
    write(unit,*) nb,2,4096
    do k=1,nphi
      phi=-pi+(k-.5d0)*2*pi/nphi
      do i=1,nr
        radius=2d0**i
        do j=1,nth
          x2=(j-.5d0)/nth
          theta=0.5d0*pi*(1+tan(0.5d0*pi*(x2-.5d0)))
          row=0
          row(4:9)=[log(radius),x2,phi,radius,theta,phi]
          row(10)=2+0.1d0*j;row(12:15)=[1.2d0,-0.01d0*i,0.0001d0*j,0.002d0*k];row(16)=1
          row(25:28)=[0.01d0,0.1d0*i,0.006d0*j,0.002d0*k];row(32)=2;row(33)=1d10
          do l=1,nb
            row(42+l)=1000*(f-38)+300*k+20*i+3*j+l*l
          enddo
          write(unit,'(*(es25.17e3,1x))')row
        enddo
      enddo
    enddo
    close(unit)
  enddo
  open(newunit=unit,file=header,status='replace')
  write(unit,*) 800,nr,nth,nphi,.5,1,0,.5,0,0,1
  write(unit,*) nb,2,4096
  close(unit)
  shortfile=.false.
  call initialize_koral3d_model(.5d0,doingnth=.true.,df=prefix,hf=header,ntt=2,indft=40,sfac=1.75d0, &
    nrelbin_bk=returned,relgammamin_bk=low,relgammamax_bk=high)
  do i=1,points
    ray(i)%data=[merge(0d0,-25d0,i<7),radii(i),angles(i),phi_values(i)]
    if(i>1.and.i<7)ray(i)%data(1)=-8d0
  enddo
  call koral3d_vals(ray,0.5,rho,te,b,u,bmag,be,bins,0)
  open(newunit=out,file='koral_volume_electrons.txt',status='replace')
  write(out,'(i3,2es25.17e3)')returned,low,high
  do i=1,points
    write(out,'(*(es25.17e3,1x))')ray(i)%data,rho(i),te(i),be(i),bins(i,:),bmag(i), &
      u(i)%data,b(i)%data,u(i)%metric,b(i)%metric
  enddo
  close(out)
  call del_koral3d_data()
end program
