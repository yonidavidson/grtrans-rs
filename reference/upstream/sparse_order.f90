program sparse_order
  implicit none
  integer, parameter :: n=6
  integer :: ia(n+1),ja(20),p(n),ip(n),work(160),flag,path,words,i,j,seed,nz,unit
  real(8) :: a(20)
  open(newunit=unit,file='sparse_order.txt',status='replace')
  do seed=1,3
    do path=0,6
      do words=0,75
        ia(1)=1
        nz=0
        do i=1,n
          do j=n,i,-1
            if (mod(3*i+j+seed,4)==0 .or. (i==n .and. seed==3)) cycle
            nz=nz+1
            ja(nz)=j
            a(nz)=i*2.5d0-j/8d0
          enddo
          ia(i+1)=nz+1
        enddo
        p=[3,5,2,6,1,4]
        do i=1,n
          ip(p(i))=i
        enddo
        call odrv(n,ia,ja,a,p,ip,words,work,path,flag)
        write(unit,'(5(i0,1x))') seed,path,words,flag,nz
        ! Structures are identical once the workspace requirement is met.
        if (flag==0.and.words==75) then
          write(unit,'(*(i0,1x))') p
          write(unit,'(*(i0,1x))') ip
          write(unit,'(*(i0,1x))') ia
          write(unit,'(*(i0,1x))') ja(:nz)
          write(unit,'(*(f8.3,1x))') a(:nz)
        endif
      enddo
    enddo
  enddo
  close(unit)
end program
