! Run in the directory containing models.in and extended.in.
program model_input_reference
  implicit none
  integer :: out
  open(newunit=out,file="canonical.txt",status="replace")
  block
    use fluid_model_thindisk, only: read_thindisk_inputs, thindisk
    character(len=20) :: input
    input="models.in"
    call read_thindisk_inputs(input)
    write(out,"(A)") "@THINDISK"
    write(out,nml=thindisk)
  end block
  block
    use fluid_model_phatdisk, only: read_phatdisk_inputs, phatdisk
    character(len=20) :: input
    input="models.in"
    call read_phatdisk_inputs(input)
    write(out,"(A)") "@PHATDISK"
    write(out,nml=phatdisk)
  end block
  block
    use fluid_model_ffjet, only: read_ffjet_inputs, ffjet
    character(len=20) :: input
    input="models.in"
    call read_ffjet_inputs(input)
    write(out,"(A)") "@FFJET"
    write(out,nml=ffjet)
  end block
  block
    use fluid_model_numdisk, only: read_numdisk_inputs, numdisk
    character(len=20) :: input
    input="models.in"
    call read_numdisk_inputs(input)
    write(out,"(A)") "@NUMDISK"
    write(out,nml=numdisk)
  end block
  block
    use fluid_model_hotspot, only: read_hotspot_inputs, hotspot
    character(len=20) :: input
    input="extended.in"
    call read_hotspot_inputs(input)
    write(out,"(A)") "@HOTSPOT"
    write(out,nml=hotspot)
  end block
  block
    use fluid_model_hotspot_schnittman, only: read_schnittman_hotspot_inputs, hotspot
    character(len=20) :: input
    input="models.in"
    call read_schnittman_hotspot_inputs(input)
    write(out,"(A)") "@SCHNITTMAN"
    write(out,nml=hotspot)
  end block
  block
    use fluid_model_harm, only: read_harm_inputs, harm
    character(len=20) :: input
    input="models.in"
    call read_harm_inputs(input)
    write(out,"(A)") "@HARM"
    write(out,nml=harm)
  end block
  block
    use fluid_model_harm3d, only: read_harm3d_inputs, harm
    character(len=20) :: input
    input="extended.in"
    call read_harm3d_inputs(input)
    write(out,"(A)") "@HARM3D"
    write(out,nml=harm)
  end block
  block
    use fluid_model_harmpi, only: read_harmpi_inputs, harm
    character(len=20) :: input
    input="extended.in"
    call read_harmpi_inputs(input)
    write(out,"(A)") "@HARMPI"
    write(out,nml=harm)
  end block
  block
    use fluid_model_iharm, only: read_iharm_inputs, harm
    character(len=20) :: input
    input="extended.in"
    call read_iharm_inputs(input)
    write(out,"(A)") "@IHARM"
    write(out,nml=harm)
  end block
  block
    use fluid_model_koral, only: read_koral_inputs, harm
    character(len=20) :: input
    input="models.in"
    call read_koral_inputs(input)
    write(out,"(A)") "@KORAL"
    write(out,nml=harm)
  end block
  block
    use fluid_model_koral3d, only: read_koral3d_inputs, harm
    character(len=20) :: input
    input="models.in"
    call read_koral3d_inputs(input)
    write(out,"(A)") "@KORAL3D"
    write(out,nml=harm)
  end block
  block
    use fluid_model_mb09, only: read_mb09_inputs, mb09
    character(len=20) :: input
    input="models.in"
    call read_mb09_inputs(input)
    write(out,"(A)") "@MB09"
    write(out,nml=mb09)
  end block
  block
    use fluid_model_thickdisk, only: read_thickdisk_inputs, thickdisk
    character(len=20) :: input
    input="models.in"
    call read_thickdisk_inputs(input)
    write(out,"(A)") "@THICKDISK"
    write(out,nml=thickdisk)
  end block
  block
    use fluid_model_phatdisk, only: init_phatdisk, phatdisk_vals, del_phatdisk
    use fluid_model_thindisk, only: rin,rout
    real :: radii(4), flux(4,4), omega(4)
    integer :: i, samples
    character(len=20) :: input
    call del_phatdisk()
    ! The standalone thin-disk namelist has no radius bounds.
    rin=-1.; rout=1.e8; input="models.in"; radii=[4.,10.,32.,75.]
    call init_phatdisk(.5,input)
    call phatdisk_vals(radii,.5,flux,omega)
    open(newunit=samples,file="disk_samples.txt",status="replace")
    do i=1,4
      write(samples,'(6ES24.15E3)')radii(i),omega(i),flux(i,:)
    enddo
    close(samples)
    call del_phatdisk()
  end block
  close(out)
end program
