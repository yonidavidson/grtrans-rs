! Run after fits_images in the same directory, with the same version of fits.
program fits_readback
  use fits
  implicit none
#ifdef HISTORICAL
  character(len=40) :: filename
#else
  character(len=100) :: filename
#endif
  character(len=20) :: key,comment
  character(len=80) :: card
  integer :: unit,status,anynull,kind,out,rank
  integer :: ints(6),image_int(3,2),float_null,double_null(2),axes(1)
  real :: singles(6),image_single(3,2)
  real(8) :: doubles(6),image_double(3,2)
  logical :: exists
  filename='images.fits'
  open(newunit=out,file='fits_readback.txt',status='replace')
  status=0
  call open_fits(unit,filename,0,status)
  do rank=1,2
    call ftmahd(unit,1,kind,status)
    if(rank==1)then
      call read_fits_array(unit,1,1,6,-123,ints,anynull,status)
    else
      call read_fits_array(unit,1,1,6,-123,image_int,anynull,status)
      ints=reshape(image_int,[6])
    endif
    write(out,'(*(i0,1x))')32,rank,status,anynull,ints
    call ftmahd(unit,2,kind,status)
    ! The original wrapper declares an integer while CFITSIO reads real.
    float_null=transfer(-100.,float_null)
    if(rank==1)then
      call read_fits_array(unit,1,1,6,float_null,singles,anynull,status)
    else
      call read_fits_array(unit,1,1,6,float_null,image_single,anynull,status)
      singles=reshape(image_single,[6])
    endif
    write(out,'(4(i0,1x),*(es25.17e3,1x))')-32,rank,status,anynull,singles
    call ftmahd(unit,3,kind,status)
    ! Keep the whole double in adjacent storage for the mismatched wrapper.
    double_null=transfer(-999d0,double_null)
    if(rank==1)then
      call read_fits_array(unit,1,1,6,double_null(1),doubles,anynull,status)
    else
      call read_fits_array(unit,1,1,6,double_null(1),image_double,anynull,status)
      doubles=reshape(image_double,[6])
    endif
    write(out,'(4(i0,1x),*(es25.17e3,1x))')-64,rank,status,anynull,doubles
    if(status/=0)error stop 'readback'
  enddo
  call close_fits(unit,status)
  flush(out)
  filename='keyword_test.fits'
  call create_fits(unit,filename,status)
  if(status/=0)error stop 'could not create scratch FITS'
  axes(1)=1
  call write_fits_header(unit,.true.,8,1,axes,0,1,.true.,status)
  comment='readback'
  key='COUNT'
#ifdef HISTORICAL
  call write_fits_extra_keyword(unit,key,37,0,comment,status)
#else
  call aftpkyj(unit,key,37,comment,status)
#endif
  key='SCALE'
#ifdef HISTORICAL
  call write_fits_extra_keyword(unit,key,1.25d0,4,comment,status)
#else
  call aftpkyd(unit,key,1.25d0,4,comment,status)
#endif
  call close_fits(unit,status)
  call open_fits(unit,filename,0,status)
  do rank=1,2
    if(rank==1)then
      key='COUNT'
    else
      key='SCALE'
    endif
    call ftgcrd(unit,key,card,status)
    write(out,'(a)')trim(card)
  enddo
  call close_fits(unit,status)
  if(status/=0)error stop 'keyword output'
  call delete_fits(filename,status)
  inquire(file=filename,exist=exists)
  write(out,'(2(i0,1x))')status,merge(1,0,exists)
  close(out)
end program
