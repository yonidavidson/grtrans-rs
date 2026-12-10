! Exercise the native public, extended and minimum HARMPI header reader.
program reference
  use fluid_model_harmpi
  implicit none
  integer :: unit,tmp,k,i,length
  integer, parameter :: lengths(11)=[37,38,42,43,44,46,60,61,62,68,70]
  real(8) :: input(70)
  open(newunit=unit,file='harmpi_header.txt',status='replace')
  do k=1,size(lengths)
    length=lengths(k)
    input=[(dble(i)*.0625d0,i=1,70)]
    input(2:10)=[3,4,5,6,8,10,1,1,1]; input(19)=0.9375d0
    input(38:43)=[14,1,1,0,0,0]
    if(length==46) then
      input(40:46)=[1,1,100,4,1,1,0]
    else
      input(44:49)=[0,1,1,40,3,1]
      input(61:70)=[3,0,-2,-2,1,8,16,1,1,10]
    endif
    open(newunit=tmp,file='header.in',status='replace')
    do i=1,length
      write(tmp,'(d25.16,",")') input(i)
    enddo
    close(tmp)
    hfile='header.in'
    ! Some header variants leave these module variables unassigned.
    BL=-99; SDUMP=0
    call read_harmpi_data_header()
    write(unit,'(a,1x,i0)') 'header',nhead
    write(unit,'(*(es24.16e3,1x))') input(:length)
    write(unit,'(*(i0,1x))') N1,N2,N3,nx1,nx2,nx3,N1G,N2G,N3G,NPR,DOKTOT,eHEAT,eCOND,SDUMP,dlen
    write(unit,'(*(es24.16e3,1x))') tcur,startx1,startx2,startx3,dx1,dx2,dx3,dble(asim),gam,Rin,Rout,hslope,R0,BL
  enddo
  close(unit)
end program
