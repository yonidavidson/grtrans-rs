! Scalar and polarized redshift transformations, frame rotations, optical depths.
program emis_frames
  use emissivity
  implicit none
  integer, parameter :: n=5
  real(8), parameter :: g(n)=[.25d0,-1.75d0,1d0,3.3d0,.72d0]
  real(8), parameter :: sn(n)=[0d0,.6d0,-.8d0,1d0,0d0],cs(n)=[1d0,-.8d0,.6d0,0d0,-1d0]
  real(8), parameter :: s(n)=[.5d0,.1d0,.1d0,-.7d0,-1.5d0]
  real(8) :: tau(n), z(1)
  type(emis) :: e
  integer :: i,j,m,p
  do m=1,4,3
    e%neq=m;e%nk=1
    if(m==4)e%nk=7
    e%npts=n
    allocate(e%j(n,e%neq),e%K(n,e%nk))
    do i=1,n
      do j=1,e%neq
        e%j(i,j)=(-1d0)**(i+j)*(i*8+j)/7d0
      enddo
      do j=1,e%nk
        e%K(i,j)=(-1d0)**i*(j*4-i)/11d0
      enddo
    enddo
    if(m==4)then
      call rotate_emis(e,sn,cs)
      call emit('rotate')
    endif
    do j=1,e%nk
      call calc_opt_depth(s,e,tau,j)
      write(*,'(a,1x,i0,1x,*(g0.17,1x))') 'depth',j,tau
    enddo
    call invariant_emis(e,g)
    call emit('invariant')
    do p=-3,3,3
      call invariant_emis(e,g,p)
      call emit('intensity')
    enddo
    deallocate(e%j,e%K)
  enddo
  e%neq=1;e%nk=1;e%npts=1
  allocate(e%j(1,1),e%K(1,1))
  do i=1,2
    if(i==1)then
      e%j=1d-290;z=1d200
    else
      e%j=1d290;z=1d-200
    endif
    e%K=2
    call invariant_emis(e,z)
    write(*,'(a,1x,*(g0.17,1x))') 'extreme',e%j,e%K
  enddo
contains
  subroutine emit(label)
    character(*), intent(in) :: label
    integer :: k
    do k=1,n
      write(*,'(a,1x,*(g0.17,1x))') label,e%j(k,:),e%K(k,:)
    enddo
  end subroutine
end program
