program test_lsoda_transfer
    use radtrans_integrate, only: init_radtrans_integrate_data, del_radtrans_integrate_data, integrate, intensity
    implicit none
    integer, parameter :: n=15
    real(8) :: s(n), tau(n), j(n,4), k(n,7), x, stiff
    integer :: i, model, neq, ncoef, nout
    do model=1,8
        neq=1
        if (mod(model,2)==0) neq=4
        ncoef=1+neq*(neq-1)/2
        stiff=0.25d0
        if(mod(model-1,4)>=2) stiff=400d0
        do i=1,n
            x=real(n-i,8)/real(n-1,8)
            s(i)=2d0*x+x*x
            j(i,:)=[1d0+0.75d0*x,0.1d0*x,-0.2d0*x,0.03d0*(1-x)]
            k(i,:)=stiff*[1d0+x,0.04d0,-0.02d0,0.03d0,0.11d0,-0.21d0,0.42d0]
            tau(i)=12d0*(1d0-x)
        end do
        j(1,:)=0d0
        call init_radtrans_integrate_data(merge(3,0,model>4),neq,n,n,hm=0.1d0)
        call integrate(s,j(:,1:neq),k(:,1:ncoef),tau,nout)
        do i=1,n
            write(*,'(3(I3,1X),4(ES24.16E3,1X))') model,nout,i,intensity(:,i)
        end do
        call del_radtrans_integrate_data()
    end do
end program
