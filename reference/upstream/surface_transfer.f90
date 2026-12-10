program surface_transfer
  use grtrans, only: g,r,e,transpol,grtrans_compute_intensity
  use chandra_tab24, only: load_chandra_tab24,del_chandra_tab24
  implicit none
  real(8) :: redshift(4),ss(4),cc(4),mu(4)
  integer :: mode,j,k,out
  open(newunit=out,file='surface_transfer.txt',status='replace')
  call load_chandra_tab24()
  g%npts=4
  allocate(g%x(4),g%k(4),g%gk%alpha(4),g%gk%beta(4),g%gk%q2(4))
  g%gk%a=-0.4d0
  g%gk%mu0=0.61d0
  do j=1,4
     g%x(j)%data=[0d0,3.5d0*j,.25d0+.21d0*j,0d0]
     g%k(j)%data=[1.5d0,.06d0*j,-.042d0,.033d0*j]
     g%gk%alpha(j)=.125d0*j-1d0
     g%gk%beta(j)=(-1d0)**j*.875d0
     g%gk%q2(j)=(.5d0*j)**2
     redshift(j)=.75d0+.125d0*j
  enddo
  do mode=1,4,3
     e%neq=mode; e%npts=4
     allocate(e%j(4,mode),r%I(mode+1,5));r%I=-101d0
     do j=1,4
        do k=1,mode
           e%j(j,k)=(-1d0)**(j+k)*(j*16+k)/8d0
        enddo
     enddo
     call grtrans_compute_intensity()
     do k=1,mode+1
        write(out,'(a,2i4,5es25.16e3)') 'I',mode,k,r%I(k,:)
     enddo
     if(mode==4)then
        call transpol(redshift,ss,cc,mu)
        do j=1,4
           write(out,'(a,i4,7es25.16e3)') 'P',j,ss(j),cc(j),mu(j),e%j(j,:)
        enddo
     endif
     deallocate(e%j,r%I)
  enddo
  call del_chandra_tab24()
  close(out)
end program
