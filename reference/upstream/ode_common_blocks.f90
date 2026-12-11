! Call both native save and restore jobs, including untouched words and blocks.
program ode_common_blocks
  implicit none
  real(8) :: base(218),sparse(6),automatic(22),roots(5),krylov(4),switch(1),rsav(247)
  integer :: ibase(37),isparse(34),iauto(9),iroots(9),ikrylov(13),iswitch(4),isav(73),kind,u
  common /dls001/ base,ibase
  common /dlss01/ sparse,isparse
  common /dlsa01/ automatic,iauto
  common /dlsr01/ roots,iroots
  common /dlpk01/ krylov,ikrylov
  common /dls002/ switch,iswitch
!$omp threadprivate(/dls001/,/dlss01/,/dlsa01/,/dlsr01/,/dlpk01/,/dls002/)
  open(newunit=u,file='ode_common_blocks.txt',status='replace')
  do kind=1,6
    call fill(0)
    rsav=-101d0
    isav=-202
    call run(1)
    write(u,'(a,1x,i0)')'case',kind
    write(u,'(a,*(1x,f0.3))') 'rsav',rsav
    write(u,'(a,*(1x,i0))') 'isav',isav
    call fill(50000)
    call run(2)
    write(u,'(a,*(1x,f0.3))') 'real',base,sparse,automatic,roots,krylov,switch
    write(u,'(a,*(1x,i0))') 'integer',ibase,isparse,iauto,iroots,ikrylov,iswitch
  enddo
contains
  subroutine fill(offset)
    integer :: offset
    call values(base,ibase,1000+offset)
    call values(sparse,isparse,2000+offset)
    call values(automatic,iauto,3000+offset)
    call values(roots,iroots,4000+offset)
    call values(krylov,ikrylov,5000+offset)
    call values(switch,iswitch,6000+offset)
  end subroutine
  subroutine values(r,i,offset)
    real(8)::r(:)
    integer :: i(:),offset,j
    do j=1,size(r)
      r(j)=offset+j*0.125d0
    enddo
    do j=1,size(i)
      i(j)=-offset-j
    enddo
  end subroutine
  subroutine run(job)
    integer::job
    select case(kind)
    case(1)
      call dsrcom(rsav,isav,job)
    case(2)
      call dsrcms(rsav,isav,job)
    case(3)
      call dsrcma(rsav,isav,job)
    case(4)
      call dsrcar(rsav,isav,job)
    case(5)
      call dsrcpk(rsav,isav,job)
    case(6)
      call dsrckr(rsav,isav,job)
    end select
  end subroutine
end program
