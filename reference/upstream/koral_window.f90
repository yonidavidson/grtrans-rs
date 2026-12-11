program koral_window
  use fluid_model_koral
  use fluid_model, only: fluid,initialize_fluid_model,get_koral_fluidvars,del_fluid_model, &
    count_bk=>nrelbin, min_bk=>bingammamin,max_bk=>bingammamax
  implicit none
  integer,parameter :: points=8,nr=4,nth=16
  real(8),parameter :: dt(*)=[10.125d0,9.875d0,40d0,60d0],pi_d=acos(-1d0)
  real(8),parameter :: radii(points)=[6d0,6d0,7d0,12d0,9d0,7d0,3.25d0,2d0]
  real(8),parameter :: angles(points)=[1.3d0,1.4d0,1.7d0,2d0,.24d0,2.9d0,1.5d0,1.5d0]
  integer :: out,unit,variant,nb,frame,i,j,k,stage,width
  real(8) :: row(45),r,x,theta
  type(four_vector) :: ray(points),u(points),b(points)
  type(fluid) :: sampled
  real :: density(points),temp(points),mag(points)
  real,allocatable :: bins(:,:)
  character(100) :: prefix='dump',header='header',filename
  character(20) :: model,mode
  call get_command_argument(1,mode)
  open(newunit=out,file='koral_window.txt',status='replace')
  do variant=0,1
    nb=3*variant
    width=merge(45,38,nb>0)
    model='KORAL'
    if(nb>0)model='KORALNTH'
    do frame=39,46
      write(filename,'(a,i3.3)')trim(prefix),frame
      open(newunit=unit,file=filename,status='replace')
      write(unit,*)20*frame,nr,nth,.5,1,0,.5,0,0,1
      if(nb>0)write(unit,*)nb,2,4096
      do i=1,nr
        r=2d0**i
        do j=1,nth
          x=(j-.5d0)/nth
          theta=.5d0*pi_d*(1d0+tan(.5d0*pi_d*(x-.5d0)))
          row=0
          row(4:7)=[log(r),x,r,theta]
          row(10)=frame+i/8d0+j/64d0
          row(12:15)=[1d0+frame/128d0,-i/256d0,j/65536d0,frame/32768d0]
          row(16)=1
          row(25:28)=[frame/1024d0,i/8d0,j/256d0,frame/2048d0]
          row(33)=frame*1024+16*i+j
          do k=1,nb
            row(42+k)=frame*128+12*i+j+k*k
          enddo
          write(unit,'(*(es25.17e3,1x))')row(:width)
        enddo
      enddo
      close(unit)
    enddo
    open(newunit=unit,file=header,status='replace')
    write(unit,*)800,nr,nth,.5,1,0,.5,0,0,1
    if(nb>0)write(unit,*)nb,2,4096
    close(unit)
    toffset=0.
    call initialize_koral_model(.5d0,doingnth=nb>0,df=prefix,hf=header,ntt=2,indft=40,sfac=1.75d0, &
      nrelbin_bk=count_bk,relgammamin_bk=min_bk,relgammamax_bk=max_bk)
    if(any([size(x1_arr),size(x2_arr),size(r_arr),size(th_arr)]/=n).or.size(t)/=nt)error stop 'grid extent'
    if(any([size(rho_arr),size(p_arr),size(u0_arr),size(vrl_arr),size(vtl_arr),size(vpl_arr), &
      size(b0_arr),size(br_arr),size(bth_arr),size(bph_arr)]/=n*nt))error stop 'field extent'
    if(allocated(nth_arr).neqv.(nb>0))error stop 'electron allocation'
    if(nb>0)then
      if(any(shape(nth_arr)/=[n*nt,nb]))error stop 'electron extent'
    endif
    allocate(bins(points,nb))
    call initialize_fluid_model(sampled,model,.5d0,points)
    if(nb>0)then
      if(any(shape(sampled%nnth)/=[points,nb]))error stop 'per-ray electron extent'
      write(out,'(i0,2(1x,es17.9e3))')sampled%nrelbin,sampled%bingammamin,sampled%bingammamax
    else
      ! The thermal wrapper passes this array even when the native bin count is zero.
      if(mode=='wrapper')allocate(sampled%nnth(points,0))
      write(out,'(i0,2(1x,es17.9e3))')count_bk,min_bk,max_bk
    endif
    do i=1,points
      ray(i)%data=[-6.25d0*(i-1),radii(i),angles(i),.25d0*i]
    enddo
    do stage=0,size(dt)
      if(stage>0)call advance_koral_timestep(dt(max(1,stage)))
      if(mode=='wrapper')then
        call get_koral_fluidvars(ray,.5,sampled)
        density=sampled%rho;temp=sampled%p;mag=sampled%bmag;b=sampled%b;u=sampled%u
        if(nb>0)bins=sampled%nnth
      else
        call koral_vals(ray,.5,density,temp,b,u,mag,bins)
      endif
      write(out,'(2(i0,1x),f7.3)')stage,indf,merge(dt(max(1,stage)),0d0,stage>0)
      do i=1,points
        if(any(u(i)%metric/=b(i)%metric))error stop 'sample metrics differ'
        write(out,'(*(es25.17e3,:,1x))')ray(i)%data,density(i),temp(i),mag(i),bins(i,:),u(i)%data,b(i)%data,u(i)%metric
      enddo
    enddo
    if(mode=='wrapper'.and.nb==0)deallocate(sampled%nnth)
    call del_fluid_model(sampled)
    call del_koral_data()
    if(any([allocated(x1_arr),allocated(x2_arr),allocated(r_arr),allocated(th_arr),allocated(t),allocated(rho_arr), &
      allocated(p_arr),allocated(u0_arr),allocated(vrl_arr),allocated(vtl_arr),allocated(vpl_arr),allocated(b0_arr), &
      allocated(br_arr),allocated(bth_arr),allocated(bph_arr),allocated(nth_arr)]))error stop 'retained fluid data'
    deallocate(bins)
  enddo
  close(out)
end program
