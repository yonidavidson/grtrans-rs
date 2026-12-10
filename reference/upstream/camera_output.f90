program camera_output
  use ray_trace, only: ray_set,initialize_raytrace_camera,save_raytrace_camera_pixel,write_raytrace_camera, &
       kwrite_raytrace_camera,del_raytrace_camera
  implicit none
  type(ray_set) :: cam
  character(len=100) :: binary,fits
  character(len=20) :: names(3),comments(3)
  character(len=300) :: keyed_binary='keyword_camera.dat',keyed_fits='keyword_camera.fits'
  character(len=100) :: fluid='THINDISK',emission='BBPOL',integrator='delo',source='const'
  real :: keys(3),position(2),v(5)
  integer :: frame,nx,ny,ns,ne,i,j,flag,nkeys
  character(len=300) :: outfile
  binary='standalone_camera.dat';fits='standalone_camera.fits'
  names(1)='FREQ';names(2)='EXPOSURE';names(3)='view angle'
  comments(1)='observing frequency';comments(2)='exposure seconds';comments(3)='inclination'
  do frame=1,3
    nx=4-frame;ny=frame+1;ns=merge(1,4,frame==2);ne=mod(frame,2)
    call initialize_raytrace_camera(cam,nx,ny,ns,ne)
    if(any(cam%pixvals/=0.).or.any(shape(cam%pixvals)/=[ns+ne,nx*ny]))error stop 'allocation'
    do i=nx*ny,1,-1
      position=[real(i)/8+frame,-real(i)/4]
      do j=1,ns+ne
        v(j)=real(frame*100+i*10+j)/4
      enddo
      call save_raytrace_camera_pixel(cam,position,v(:ns+ne),i)
    enddo
    i=2;v=-real(frame);position=[-real(frame),.125]
    call save_raytrace_camera_pixel(cam,position,v(:ns+ne),i)
    if(any(cam%pixloc(:,2)/=position).or.any(cam%pixvals(:,2)/=v(:ns+ne)))error stop 'overwrite'
    keys=[real(frame)*230e9,.125*frame,-.078125]
    if(frame==3)keys(2)=-0.0
    if(frame==1)then
      call write_raytrace_camera(cam,21,binary,0,frame,3)
      call write_raytrace_camera(cam,21,fits,1,frame,3)
    else
      call write_raytrace_camera(cam,21,binary,0,frame,3,merge(1,3,frame==2),names,comments,keys)
      call write_raytrace_camera(cam,21,fits,1,frame,3,merge(1,3,frame==2),names,comments,keys)
    endif
    do flag=0,1
      nkeys=merge(0,merge(1,3,frame==2),frame==1)
      outfile=merge(keyed_binary,keyed_fits,flag==0)
      call kwrite_raytrace_camera(cam,21,outfile,flag,frame,3,nkeys,names,comments,keys,&
        1,-.5d0,.75d0,2,-.25d0,.875d0,.01d0,.5d0,80d0,2,[-8d0,8d0,-9d0,9d0],[nx,ny,30],&
        fluid,.125d0,3,2,1,3d13,6d13,emission,4d6,3,1d8,2d12,.25d0,1d0,100d0,2d0,3d0,.1d0,source,&
        frame/=2,ns,integrator,ne)
    enddo
    call del_raytrace_camera(cam)
    if(allocated(cam%pixvals).or.allocated(cam%pixloc))error stop 'release'
  enddo
end program
