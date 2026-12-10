! Run from a temporary directory. Reusing the module checks allocation and release.
program namelist_grids
  use grtrans_inputs
  implicit none
  integer :: k, unit
  character(20) :: deck = 'grids.in'
  integer, parameter :: nf(7) = [0,1,2,5,4,1,-2], nm(7) = [1,0,3,4,5,-2,2], &
                        ni(7) = [2,1,0,5,-2,3,4]
  do k=1,7
    open(newunit=unit,file=deck,status='replace')
    write(unit,'(a,i0,a)') '&geodata nmu=', ni(k), ', mumin=.9, mumax=-.7, nn=3,5,9, gridvals=-1,2,-3,4 /'
    write(unit,'(a,i0,a)') '&fluiddata nmdot=', nm(k), ', mdotmin=381.25, mdotmax=1.125 /'
    write(unit,'(a,i0,a,i0,a)') '&emisdata nfreq=', nf(k), ', fmin=2.125, fmax=9.77e19, delta=2.25, nweights=',k-1,' /'
    write(unit,'(a)') '&general /', '&harm /', '&analytic /'
    close(unit)
    call read_inputs(deck)
    write(*,'(7(i0,1x))') nweights,nfreq,nmdot,nmu,nro,nphi,nup
    write(*,'(*(es25.17e3,1x))') a1,a2,b1,b2,freqs,mdots,mu0
    call arguments(nepotherargs,epotherargs)
    call delete_inputs()
    if (allocated(freqs).or.allocated(mdots).or.allocated(mu0).or.allocated(epotherargs)) error stop 1
  enddo
contains
  subroutine arguments(n, args)
    integer, intent(in) :: n
    real(8), intent(in) :: args(n)
    write(*,'(*(es25.17e3,1x))') args
  end subroutine
end program
