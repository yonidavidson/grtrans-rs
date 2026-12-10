program rad_trans_state
  use class_rad_trans, only: rad_trans,initialize_rad_trans,del_rad_trans
  implicit none
  type(rad_trans) :: r
  character(20), parameter :: names(*)=[character(20)::'lsoda','delo','formal','lsodasph']
  integer :: k,n,q,x,j,nt
  do k=1,size(names)
    do n=0,4
      do q=1,4,3
        do x=0,1
          call initialize_rad_trans(r,names(k),n,q,x)
          nt=0
          if(allocated(r%tau)) nt=size(r%tau)
          write(*,'(a,12(1x,i0))') trim(names(k)),n,q,x,r%iflag,r%ename,r%npts,r%onpts,r%neq, &
            size(r%I,1),size(r%I,2),merge(1,0,allocated(r%tau)),nt
          if(any(r%I/=0d0))error stop 'intensity initialization'
          if(allocated(r%tau))then
            if(any(r%tau/=0d0))error stop 'diagnostic initialization'
            r%tau=91d0
          endif
          r%I=37d0
          r%npts=max(0,n-1)
          call del_rad_trans(r)
          write(*,'(7(i0,1x))') merge(1,0,allocated(r%I)),merge(1,0,allocated(r%tau)), &
            r%iflag,r%ename,r%neq,r%onpts,r%npts
        enddo
      enddo
    enddo
  enddo
end program
