program test_binned
    use emissivity, only: emis, emis_model_bins
    use polsynchemis, only: synchbinemis
    implicit none
    integer, parameter :: rows=8, bins=4
    type(emis) :: model
    real(8) :: nu(rows), b(rows), pitch(rows), n(rows,bins), coeff(rows,11)
    integer :: i, j
    allocate(model%relel_gammas(bins), model%delta_relel_gammas(bins))
    call emis_model_bins(model, 2d0, 4096d0, bins)
    nu=[1d-2, 1d2, 1d6, 1d9, 2.3d11, 1d21, 2.3d11, 2.3d11]
    b=10d0
    b(7)=0d0
    do i=1,rows
        pitch(i)=0.1d0+0.2d0*i
        do j=1,bins
            n(i,j)=2d4*i/(j**4)
        end do
    end do
    n(8,:)=0d0
    call synchbinemis(nu,n,b,pitch,model%relel_gammas,model%delta_relel_gammas,coeff)
    do i=1,rows
        write(*,'(9(ES24.16E3,1X))') nu(i),b(i),pitch(i),n(i,:),coeff(i,1),coeff(i,5)
    end do
end program
