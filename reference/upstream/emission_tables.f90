! The interpolation calls work with both the active and the historical modules.
program emission_tables
  use emissivity, only: interpemis,interpemis_noabs
  implicit none
  integer, parameter :: n=7,nf=4
  real(8) :: nu(n),freq(nf),j(n*nf),a(n*nf),coef(n,11)
  integer :: i,m,k,unit
  freq=[2d0,20d0,200d0,2000d0]
  nu=[2d0,3d0,20d0,199d0,200d0,2000d0,4000d0]
  do i=1,n*nf
     j(i)=dble(mod(i*i,13)-2)*1d-17
     a(i)=dble(mod(i*11,17)-3)*3d-22
  enddo
  open(newunit=unit,file='emission_tables.txt',status='replace')
  do m=1,2
     do i=1,11
        coef(:,i)=-100d0*i-[(dble(k),k=1,n)]
     enddo
     if(m==1) then
        call interpemis(nu,freq,j,a,coef)
     else
        call interpemis_noabs(nu,freq,j,coef)
     endif
     do i=1,n
        write(unit,'(*(es26.17e3,1x))') coef(i,:)
     enddo
  enddo
  close(unit)
end program
