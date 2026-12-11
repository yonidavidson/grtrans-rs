! Capture each Yale minimum-degree phase, and call the unmodified MD separately.
program minimum_degree
  implicit none
  integer, parameter :: mx=12, cap=mx*mx
  integer :: n, seed, i, j, nz, used, tag, k, dmin, e, tail, flag, limit, out
  integer :: ia(mx+1), ja(cap), v(cap), l(cap), head(mx), last(mx), next(mx), mark(mx), flags(0:cap)
  logical :: edge
  open(newunit=out,file='minimum_degree.txt',status='replace')
  do seed=0,11
    n=4+mod(seed,9)
    nz=0
    do i=1,n
      ia(i)=nz+1
      do j=n,1,-1
        select case(seed)
        case(0)
          edge=i==j
        case(1)
          edge=j==i+1
        case(2)
          edge=i==1
        case(3)
          edge=j==mod(i,n)+1
        case(4)
          edge=.true.
        case default
          edge=mod(7*i+11*j+3*i*j+seed,17)<seed-2
        end select
        if (.not.edge) cycle
        nz=nz+1
        ja(nz)=j
      enddo
    enddo
    ia(n+1)=nz+1
    call row('case',[seed,n])
    call row('ia',ia(:n+1))
    call row('ja',ja(:nz))
    do limit=0,n*n
      flag=0
      call md(n,ia,ja,limit,v,l,head,last,next,mark,flag)
      flags(limit)=flag
    enddo
    if (flag/=0) error stop 'unexpected insufficient storage'
    call row('flags',flags(:n*n))
    call row('order',last(:n))
    call row('inverse',next(:n))
    v=0
    l=0
    tag=0
    k=0
    dmin=1
    call mdi(n,ia,ja,cap,v,l,head,last,next,mark,tag,flag)
    used=n
    do i=n+1,cap
      if (v(i)/=0) used=i
    enddo
    call state('mdi')
    do while(k<n)
      do while(head(dmin)==0)
        dmin=dmin+1
      enddo
      e=head(dmin)
      head(dmin)=next(e)
      if (head(dmin)>0) last(head(dmin))=-dmin
      k=k+1
      next(e)=-k
      last(e)=dmin-1
      tag=tag+last(e)
      mark(e)=tag
      call row('select',[e,dmin,k,tag])
      call mdm(e,tail,v,l,last,next,mark)
      call row('tail',[tail])
      call state('mdm')
      call mdp(k,e,tail,v,l,head,last,next,mark)
      call row('purge',[k,tail])
      call state('mdp')
      call mdu(e,dmin,v,l,head,last,next,mark)
      call row('minimum',[dmin])
      call state('mdu')
    enddo
  enddo
contains
  subroutine state(phase)
    character(*),intent(in)::phase
    call row(phase,[v(:used),l(:used),head(:n),last(:n),next(:n),mark(:n)])
  end subroutine
  subroutine row(label,values)
    character(*),intent(in)::label
    integer,intent(in)::values(:)
    write(out,'(a,*(1x,i0))') label,values
  end subroutine
end program
