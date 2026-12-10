program blackbody_coefficients
  use emissivity, only: rhoemis,bbemis,fbbemis,fbbpolemis
  use chandra_tab24, only: load_chandra_tab24,del_chandra_tab24
  use phys_constants, only: h,k
  implicit none
  integer,parameter :: n=15
  integer :: model,config,i,out
  double precision :: nu(n),temp(n),rho(n),shift(n),cosine(n),coeff(n,11),factor,start
  open(newunit=out,file='blackbody_coefficients.txt',status='replace')
  call load_chandra_tab24()
  temp=[0d0,1d4,1d7,2d9,1d9,1d9,1d9,8d5,1d5,1d5,-1d2,1d6,1d7,1d3,0d0]
  nu=[1d9,0d0,1d9,1d12,1d0,1d0,1d0,3d14,1d18,1d22,1d5,-1d5,1d15,1d16,0d0]
  nu(5)=1d-6*k*temp(5)/h
  nu(6)=nearest(nu(5),-1d0);nu(7)=nearest(nu(5),1d0)
  do i=1,n
    rho(i)=dble(i-2)*1.25d0
    shift(i)=dble(i-3)/8
    cosine(i)=dble(i-1)/(n-1)
  enddo
  do model=1,4
    do config=1,3
      start=0.5d0*config;factor=start;coeff=-777d0
      select case(model)
      case(1)
        call rhoemis(rho,shift,coeff)
      case(2)
        call bbemis(nu,temp,coeff)
      case(3)
        call fbbemis(nu,temp,factor,coeff)
      case(4)
        call fbbpolemis(nu,temp,factor,cosine,coeff)
      end select
      do i=1,n
        write(out,'(3(i0,1x),*(es25.17e3,1x))')model,config,i,start,factor,nu(i),temp(i),rho(i),shift(i),cosine(i),coeff(i,:)
      enddo
    enddo
  enddo
  factor=-1d0
  call fbbpolemis(nu(:0),temp(:0),factor,cosine(:0),coeff(:0,:))
  if(factor/=1.8d0)error stop 'empty polarized batch must still update color factor'
  call del_chandra_tab24()
  close(out)
end program
