program phatdisk_profile
  use fluid_model_phatdisk, only: init_phatdisk, phatdisk_vals, del_phatdisk, w, freq_tab, r_tab, om_tab, fnu_tab
  use fluid_model_thindisk, only: init_thindisk,thindisk_vals,mbh,mdot,rin,rout
  use kerr, only: krolikc
  implicit none
  integer :: j,k,p,config,nf,nw,nr,out
  character(len=20) :: input='disk.in'
  real :: spin,weight,tt(1),om(1),kc(1)
  real, allocatable :: radius(:), flux(:,:), omega(:)
  open(newunit=out,file='phatdisk_profiles.txt',status='replace')
  do config=1,3
     spin=real(config-2)*0.875
     nw=16+config*3; nf=merge(1,config+6,config==3); nr=8+config*4
     open(20,file=input,status='replace')
     write(20,'(a)') '&thindisk mbh=12.5, mdot=0.072 /'
     write(20,'(a,i0,a,i0,a,i0,a)') '&phatdisk nw=',nw,', nfreq_tab=',nf,', nr=',nr, &
           ', wmin=0.002,wmax=600., fmin=2.4e14,fmax=8.8e17, rmax=170.,sigt=0.32,fcol=1.8 /'
     close(20)
     call init_thindisk(spin,mdott=.072,mbht=12.5,rint=-1.,routt=1.e8)
     write(out,'(a,i4,4es25.16e3)') 'D',config,mbh,mdot,rin,rout
     call init_phatdisk(spin,input)
     do j=1,nw
        write(out,'(a,2i4,es25.16e3)') 'W',config,j,w(j)
     enddo
     do k=1,nf
        write(out,'(a,2i4,es25.16e3)') 'F',config,k,freq_tab(k)
     enddo
     do j=1,nr
        call thindisk_vals(r_tab(j:j),[0.],spin,tt,om)
        kc=krolikc(r_tab(j:j),spin)
        write(out,'(a,2i4,4es25.16e3)') 'R',config,j,r_tab(j),om_tab(j),tt(1),kc(1)
        do k=1,nf
           write(out,'(a,3i4,es25.16e3)') 'T',config,j,k,fnu_tab(j,k)
        enddo
     enddo
     allocate(radius(2*(nr-1)),omega(2*(nr-1)),flux(2*(nr-1),nf))
     do j=1,nr-1
        radius(2*j-1)=r_tab(j)
        weight=0.375
        radius(2*j)=(1.-weight)*r_tab(j)+weight*r_tab(j+1)
     enddo
     call phatdisk_vals(radius,spin,flux,omega)
     do p=1,size(radius)
        write(out,'(a,2i4,2es25.16e3)') 'P',config,p,radius(p),omega(p)
        do k=1,nf
           write(out,'(a,3i4,es25.16e3)') 'I',config,p,k,flux(p,k)
        enddo
     enddo
     deallocate(radius,omega,flux)
     call del_phatdisk()
     if(allocated(r_tab).or.allocated(w).or.allocated(freq_tab).or.allocated(fnu_tab).or.allocated(om_tab))error stop 'cleanup'
  enddo
  close(out)
end program
