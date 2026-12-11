program koral_volume_electrons
  use fluid_model_koral3d, only: shortfile,initialize_koral3d_model,koral3d_vals,del_koral3d_data, &
    advance_koral3d_timestep,indf,n,nt,nth_arr,t,x1_arr,x2_arr,x3_arr,r_arr,th_arr,ph_arr, &
    rho_arr,p_arr,Be_arr,u0_arr,vrl_arr,vtl_arr,vpl_arr,b0_arr,br_arr,bth_arr,bph_arr
  use fluid_model, only: fluid,initialize_fluid_model,get_koral3d_fluidvars,del_fluid_model
  use class_four_vector, only: four_vector
  implicit none
  integer,parameter :: points=12,nr=4,nth=8,nphi=4,nb=3
  integer :: j,i,k,l,f,unit,out,returned
  real(8),parameter :: pi=acos(-1d0)
  real(8) :: row(42+nb),radius,x2,theta,phi
  real :: low,high,rho(points),te(points),bmag(points),be(points),bins(points,nb)
  type(four_vector) :: ray(points),b(points),u(points)
  character(100) :: prefix='dump',header='header',filename
  real(8), parameter :: phi_values(points)=[-2d0,-1.9d0,-0.5d0,0.1d0,1d0,2.5d0,-2d0,1d0,2.1d0,0d0,.7d0,1.6d0]
  real(8), parameter :: angles(points)=[1d0,1d0,1.2d0,1.4d0,1.6d0,1.8d0,2d0,.12d0,3d0,1.3d0,1.7d0,1.3d0]
  real(8), parameter :: radii(points)=[6d0,6d0,7d0,10d0,6d0,8.3d0,4.8d0,7d0,7d0,2d0,3d0,9d0]
  real(8),parameter :: intervals(*)=[10.125d0,9.875d0,40d0,60d0]
  integer :: stage,last
  real(8) :: delta
  character(12) :: mode
  character(20),parameter :: model='KORAL3D'
  type(fluid) :: sample
  call get_command_argument(1,mode)
  last=merge(size(intervals),0,mode=='window'.or.mode=='wrapper')
  do f=39,merge(46,40,last>0)
    write(filename,'(a,i4.4)') trim(prefix),f
    open(newunit=unit,file=filename,status='replace')
    write(unit,*) f*20,nr,nth,nphi,0.5,1,0,0.5,0,0,1
    write(unit,*) nb,2,4096
    do k=1,nphi
      phi=-pi+(k-.5d0)*2*pi/nphi
      do i=1,nr
        radius=2d0**i
        do j=1,nth
          x2=(j-.5d0)/nth
          theta=0.5d0*pi*(1+tan(0.5d0*pi*(x2-.5d0)))
          row=0
          row(4:9)=[log(radius),x2,phi,radius,theta,phi]
          row(10)=2+0.1d0*j;row(12:15)=[1.2d0,-0.01d0*i,0.0001d0*j,0.002d0*k];row(16)=1
          row(25:28)=[0.01d0,0.1d0*i,0.006d0*j,0.002d0*k];row(32)=2;row(33)=1d10
          delta=max(f-40,0)
          row(10)=row(10)+delta/2
          row(12)=row(12)+delta/32
          row(25:28)=row(25:28)*(1d0+delta/16)
          row(32)=row(32)+delta/4
          row(33)=row(33)*(1d0+delta/8)
          do l=1,nb
            row(42+l)=1000*(f-38)+300*k+20*i+3*j+l*l
          enddo
          write(unit,'(*(es25.17e3,1x))')row
        enddo
      enddo
    enddo
    close(unit)
  enddo
  open(newunit=unit,file=header,status='replace')
  write(unit,*) 800,nr,nth,nphi,.5,1,0,.5,0,0,1
  write(unit,*) nb,2,4096
  close(unit)
  shortfile=.false.
  call initialize_koral3d_model(.5d0,doingnth=.true.,df=prefix,hf=header,ntt=2,indft=40,sfac=1.75d0, &
    nrelbin_bk=returned,relgammamin_bk=low,relgammamax_bk=high)
  do i=1,points
    ray(i)%data=[merge(0d0,-25d0,i<7),radii(i),angles(i),phi_values(i)]
    if(i>1.and.i<7)ray(i)%data(1)=-8d0
  enddo
  if (last>0) then
    if(any([size(x1_arr),size(x2_arr),size(x3_arr),size(r_arr),size(th_arr),size(ph_arr)]/=n))error stop 'grid extent'
    if(any([size(rho_arr),size(p_arr),size(Be_arr),size(u0_arr),size(vrl_arr),size(vtl_arr),size(vpl_arr), &
      size(b0_arr),size(br_arr),size(bth_arr),size(bph_arr)]/=n*nt))error stop 'field extent'
    if(any(shape(nth_arr)/=[n*nt,nb]).or.size(t)/=nt)error stop 'electron or clock extent'
    open(newunit=out,file='koral_volume_window.txt',status='replace')
  else
    open(newunit=out,file='koral_volume_electrons.txt',status='replace')
  endif
  if (mode=='wrapper') then
    call initialize_fluid_model(sample,model,.5d0,points)
    ! The standalone nonthermal volume uses a caller-supplied electron-bin array.
    allocate(sample%nnth(points,nb))
  endif
  write(out,'(i3,2es25.17e3)')returned,low,high
  do stage=0,last
    if(stage>0)call advance_koral3d_timestep(intervals(max(1,stage)))
    if(last>0)write(out,'(2(i0,1x),f7.3)')stage,indf,merge(intervals(max(1,stage)),0d0,stage>0)
    if(mode=='wrapper')then
      call get_koral3d_fluidvars(ray,.5,sample,0)
      rho=sample%rho;te=sample%p;be=sample%Be;bins=sample%nnth;bmag=sample%bmag;u=sample%u;b=sample%b
    else
      call koral3d_vals(ray,0.5,rho,te,b,u,bmag,be,bins,0)
    endif
    do i=1,points
      write(out,'(*(es25.17e3,1x))')ray(i)%data,rho(i),te(i),be(i),bins(i,:),bmag(i), &
        u(i)%data,b(i)%data,u(i)%metric,b(i)%metric
    enddo
  enddo
  close(out)
  if(mode=='wrapper')then
    deallocate(sample%nnth)
    call del_fluid_model(sample)
  endif
  call del_koral3d_data()
  if(any([allocated(x1_arr),allocated(x2_arr),allocated(x3_arr),allocated(r_arr),allocated(th_arr),allocated(ph_arr), &
    allocated(rho_arr),allocated(p_arr),allocated(Be_arr),allocated(u0_arr),allocated(vrl_arr),allocated(vtl_arr), &
    allocated(vpl_arr),allocated(b0_arr),allocated(br_arr),allocated(bth_arr),allocated(bph_arr),allocated(t), &
    allocated(nth_arr)]))error stop 'storage survived teardown'
end program
