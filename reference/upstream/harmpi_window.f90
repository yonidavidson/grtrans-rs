! Run against fluid_model_harmpi with the documented harmpi-series.patch.
program harmpi_window
  use fluid_model, only: advance_fluid_timestep,fluid,initialize_fluid_model,get_harmpi_fluidvars,del_fluid_model
  use fluid_model_harmpi, only: initialize_harmpi_model,advance_harmpi_timestep,harmpi_vals,del_harmpi_data, &
       rho_arr,kela_arr,metric_cov,metric_con,drdx,gdet,x1_arr,toffset,indf
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: points=6
  real(8),parameter :: dt(*)=[1d0-2d0**(-26),2d0**(-27),2d0**(-27),.75d0,.25d0,4d0,2d0]
  real(8) :: header(70)
  real :: geom(58),row(17),dens(points),pres(points),mag(points),ent(points,4)
  type(four_vector) :: pos(points),u(points),b(points)
  type(fluid) :: sampled
  character(100) :: df='dump',hf='header',gf='grid',filename
  integer :: hot,unit,out,frame,ix,iy,iz,i,j,stage
  character(20),parameter :: model='HARMPI'
  character(12) :: mode
  call get_command_argument(1,mode)
  open(newunit=out,file='window.txt',status='replace')
  do hot=0,1
    header=0
    header(2:7)=[3,3,40,3,3,40]; header(19)=.5d0; header(20)=1.5d0; header(36)=1d0
    header(38)=merge(14,8,hot==1); header(40)=hot; header(47)=100;header(61)=1;header(68)=1
    open(newunit=unit,file=hf,status='replace');write(unit,*)header;close(unit)
    open(newunit=unit,file=gf,status='replace',access='stream',form='unformatted')
    write(unit)'grid'//achar(10)
    do ix=0,2
      do iy=0,2
        do iz=0,39
          geom=0
          geom(4:9)=[1.+.5*ix,-.75+.75*iy,.125*iz,3.+2*ix,.5+iy,.125*iz]
          geom(10)=-1;geom(15)=1;geom(20)=1;geom(25)=1
          geom(26)=-1;geom(31)=1;geom(36)=1;geom(41)=1;geom(42)=1
          write(unit)geom
        enddo
      enddo
    enddo
    close(unit)
    do frame=39,48
      write(filename,'(a,i3.3)')'dump',frame
      open(newunit=unit,file=filename,status='replace',access='stream',form='unformatted')
      write(unit)'dump'//achar(10)
      do i=1,360
        row=0
        row(1:2)=[real(frame)+i/512.,frame/32.+i/2048.]
        row(3:8)=[frame/4096.,-i/65536.,.001, .125,frame/128.,i/512.]
        row(11:14)=[((frame+j)/64.+i/2048.,j=1,4)]
        write(unit)row(:merge(17,8,hot==1))
      enddo
      close(unit)
    enddo
    ! The upstream module retains the fractional offset after deallocation.
    toffset=0
    call initialize_harmpi_model(.5d0,df=df,hf=hf,gf=gf,ntt=2,indft=40)
    if(allocated(metric_con).or.allocated(metric_cov).or.allocated(gdet).or.allocated(drdx))error stop 'grid retained'
    do i=1,points
      pos(i)%data=[-.375d0*(i-1),5.5d0,.35d0*i,.55d0*i]
    enddo
    call initialize_fluid_model(sampled,model,.5d0,points)
    do stage=0,size(dt)
      if(stage>0)then
        if(mode=='dispatch')then
          call advance_fluid_timestep(model,dt(max(1,stage)))
        else
          call advance_harmpi_timestep(dt(max(1,stage)))
        endif
      endif
      if(mode=='dispatch')then
        call get_harmpi_fluidvars(pos,.5,sampled)
        dens=sampled%rho;pres=sampled%p;mag=sampled%bmag;b=sampled%b;u=sampled%u
        ent(:,1)=sampled%kela;ent(:,2)=sampled%kelb;ent(:,3)=sampled%kelc;ent(:,4)=sampled%keld
      else
        call harmpi_vals(pos,.5,dens,pres,b,u,mag,ent(:,1),ent(:,2),ent(:,3),ent(:,4))
      endif
      write(out,'(a,3(1x,i0),2(1x,es25.17e3))')'step',hot,stage,indf,merge(dt(max(1,stage)),0d0,stage>0),toffset
      do i=1,points
        write(out,'(*(es25.17e3,1x))')pos(i)%data,dble(dens(i)),dble(pres(i)),dble(mag(i)),dble(ent(i,:)), &
          u(i)%data,b(i)%data,u(i)%metric
        if(any(b(i)%metric/=u(i)%metric))error stop 'metric mismatch'
      enddo
    enddo
    call del_fluid_model(sampled)
    call del_harmpi_data()
    if(allocated(rho_arr).or.allocated(kela_arr).or.allocated(x1_arr))error stop 'data retained'
  enddo
  close(out)
end program
