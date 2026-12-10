program geokerr_prompt
  implicit none
  integer :: mode=99,nrotype=2,nro=3,nphi=3,nup=24,i
  real(8) :: a1=3,a2=10,b1=-9,b2=9,rcut=100,u0=0,mu0=0.5d0,spin=0,offset=0,uout=0.01d0
  real(8), dimension(9) :: uf,muf,alpha,beta,q2,l,sm,su
  integer, dimension(9) :: tpm,tpr
  muf=0; tpm=0
  call initialize_camera_geokerr(mode,a1,a2,b1,b2,rcut,nrotype,nro,nphi,nup,u0,uout,mu0,spin, &
                               offset,uf,muf,alpha,beta,q2,l,sm,su,tpm,tpr)
  open(unit=42,file='pixels.txt')
  do i=1,9
     write(42,'(12ES26.16E3)') alpha(i),beta(i),q2(i),l(i),uf(i),muf(i),su(i),sm(i),dble(tpm(i)),dble(tpr(i)),u0,offset
  enddo
  close(42)
end program
