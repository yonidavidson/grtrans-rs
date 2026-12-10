! Run from reference/fixtures/sariaf/pixel using the original GRTRANS objects.
program test_lsoda_pixel
    use radtrans_integrate, only: init_radtrans_integrate_data, del_radtrans_integrate_data, integrate, intensity
    implicit none
    integer, parameter :: n=400
    real(8) :: s(n), tau(n), j(n,4), k(n,7)
    integer :: neq, ncoef, nout, i, unit
    open(newunit=unit,file='s.f64.bin',access='stream',form='unformatted',status='old')
    read(unit) s
    close(unit)
    open(newunit=unit,file='j.f64.bin',access='stream',form='unformatted',status='old')
    read(unit) j
    close(unit)
    open(newunit=unit,file='K.f64.bin',access='stream',form='unformatted',status='old')
    read(unit) k
    close(unit)
    open(newunit=unit,file='tau.f64.bin',access='stream',form='unformatted',status='old')
    read(unit) tau
    close(unit)
    do neq=1,4,3
        ncoef=1+neq*(neq-1)/2
        call init_radtrans_integrate_data(0,neq,n,n,hm=10d0)
        call integrate(s,j(:,1:neq),k(:,1:ncoef),tau,nout)
        do i=1,nout
            if (i==1.or.i==nout.or.mod(i,20)==0) write(*,'(3(I4,1X),4(ES24.16E3,1X))') neq,nout,i,intensity(:,i)
        end do
        call del_radtrans_integrate_data()
    end do
end program
