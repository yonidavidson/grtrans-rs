! Arguments are the shipped SARIAF input deck and numeric output path.
program test_pgrtrans_api
    use grtrans_inputs
    use pgrtrans, only: grtrans_main, positions=>ab, values=>ivals, nu=>freqs, del_pgrtrans_data
    implicit none
    character(len=300) :: deck, array_file, output=''
    integer :: pix, frame
    call get_command_argument(1,deck)
    call get_command_argument(2,array_file)
    if (allocated(positions).or.allocated(values).or.allocated(nu)) error stop "outputs initially allocated"
    call read_inputs(deck)
    nn=[3,3,120]; gridvals=[5d0,15d0,5d0,15d0]; i2=9; nvals=4
    nmu=2; mumin=0.45d0; mumax=0.55d0
    nfreq=2; fmax=4.6d11
    ename='MAXCOMP'; iname='delo'
       call grtrans_main(standard,mumin,mumax,nmu,phi0,spin,&
            uout,uin, rcut, nrotype, gridvals, nn,i1,i2,fname, dt, nt, nload, &
            nmdot, mdotmin, mdotmax,ename, mbh, nfreq, fmin, fmax, muval,&
            gmin, gmax,p1, p2, jetalpha, stype,use_geokerr, nvals, iname,&
            cflag, extra, debug,output,fdfile,fhfile,fgfile,fsim,fnt,findf,fnfiles,fjonfix, &
            fnw,fnfreq_tab,fnr,foffset,fdindf,fmagcrit,frspot,fr0spot,fn0spot,ftscl,frscl, &
            fwmin,fwmax,ffmin,ffmax,frmax,fsigt,ffcol,fmdot,fnscl,fnnthscl,fnnthp,fbeta, &
            fbl06,fnp,ftp,frin,frout,fthin,fthout,fphiin,fphiout,fscalefac,sigcut,coefindx, &
            [1.7d0, 2d0, 0.23d0, 0.77d0],4)
    if (any(shape(values)/=[4,9,4]).or.any(shape(positions)/=[2,9]).or.size(nu)/=2) error stop "camera shape"
    open(82,file=array_file,status='replace')
    do frame=1,size(values,3)
        do pix=1,size(values,2)
            write(82,'(2(I3,1X),7(ES24.16E3,1X))') frame,pix,nu(1+mod(frame-1,nfreq)),positions(:,pix),values(:,pix,frame)
        end do
    end do
    close(82)
    call del_pgrtrans_data()
    if (allocated(positions).or.allocated(values).or.allocated(nu)) error stop "outputs still allocated"
end program
