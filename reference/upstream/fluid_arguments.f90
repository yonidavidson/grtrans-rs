! Run beside fluid_arguments.in after linking against GRTRANS c76cb11.
program fluid_arguments
  use grtrans_inputs
  use fluid_model, only: fluid_args, assign_fluid_args
  implicit none
  type(fluid_args) :: a
  character(len=20) :: file='fluid_arguments.in'
  integer :: u
  call read_inputs(file)
  call assign_fluid_args(a,fdfile,fhfile,fgfile,fsim,fnt,findf,fnfiles,fjonfix, &
    fnw,fnfreq_tab,fnr,foffset,fdindf,fmagcrit,frspot,fr0spot,fn0spot,ftscl,frscl, &
    fwmin,fwmax,ffmin,ffmax,frmax,fsigt,ffcol,fmdot,mbh,fnscl,fnnthscl,fnnthp,fbeta, &
    fbl06,fnp,ftp,frin,frout,fthin,fthout,fphiin,fphiout,fscalefac,sigcut)
  open(newunit=u,file='fluid_arguments.txt',status='replace')
  write(u,'(a)') trim(a%dfile),trim(a%hfile),trim(a%gfile),trim(a%sim)
  write(u,'(*(i0,1x))') a%nt,a%indf,a%nfiles,a%jonfix,a%nw,a%nfreq_tab,a%nr,a%offset,a%dindf,a%magcrit,a%bl06
  write(u,'(*(es25.17e3,1x))') a%rspot,a%r0spot,a%n0spot,a%tscl,a%rscl,a%wmin,a%wmax,a%fmin,a%fmax,a%rmax, &
    a%sigt,a%fcol,a%mdot,a%mbh,a%nscl,a%nnthscl,a%nnthp,a%beta,a%np,a%tp,a%rin,a%rout,a%thin,a%thout, &
    a%phiin,a%phiout,a%scalefac,a%sigcut
  close(u)
  call delete_inputs()
end program
