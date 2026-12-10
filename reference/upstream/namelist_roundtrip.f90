! Link with the grtrans_inputs module from the pinned checkout.
program namelist_roundtrip
  use grtrans_inputs
  implicit none
  character(len=20) :: deck='inputs.in'
  call read_inputs(deck)
  open(unit=41,file='canonical.in',delim='apostrophe')
  write(41,nml=geodata)
  write(41,nml=fluiddata)
  write(41,nml=emisdata)
  write(41,nml=general)
  write(41,nml=harm)
  write(41,nml=analytic)
  close(41)
  call delete_inputs()
end program
