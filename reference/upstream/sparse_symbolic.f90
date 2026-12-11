! Generate NSFC's complete compressed integer arrays and bounded-storage flags.
program sparse_symbolic
  implicit none
  integer,parameter :: mx=14, cap=mx*mx
  integer :: n,ia(mx+1),ja(cap),r(mx),ic(mx),col(mx),rp,cp
  integer :: il(mx+1),ijl(mx),jl(cap),iu(mx+1),iju(mx),ju(cap)
  integer :: seed,k,j,i,nz,flag,jlmax,jumax,limit,unit,ldif
  open(newunit=unit,file='sparse_symbolic.txt',status='replace')
  do seed=0,35
    n=3+mod(seed,10)
    do k=1,n
      r(k)=1+mod(n-k+seed,n)
      col(k)=1+mod(k-1+seed/3,n)
      ic(col(k))=k
    enddo
    nz=0
    do i=1,n
      ia(i)=nz+1
      do k=1,n
        if(r(k)==i) rp=k
      enddo
      do cp=1,n
        if(seed==31.and.rp==2) cycle
        if(seed==32.and.rp==1.and.cp==1) cycle
        if(cp/=rp.and.mod(7*rp+13*cp+rp*cp+seed,11)>mod(seed,9)) cycle
        nz=nz+1
        ja(nz)=col(cp)
        if(seed==33.and.rp==1.and.cp==1) then
          nz=nz+1
          ja(nz)=col(cp)
        endif
      enddo
    enddo
    ia(n+1)=nz+1
    call row('case',[seed,n])
    call row('order',r(:n))
    call row('inverse',ic(:n))
    call row('ia',ia(:n+1))
    call row('ja',ja(:nz))
    jlmax=cap
    jumax=cap
    call factor()
    call row('status',[flag])
    if(flag/=0) cycle
    call row('il',il(:n+1))
    call row('jl',jl(:ijl(n)))
    call row('ijl',ijl(:n))
    call row('iu',iu(:n+1))
    call row('ju',ju(:iju(n)))
    call row('iju',iju(:n))
    call adjlr(n,[il(:n+1),ijl(:n),iu(:n+1),iju(:n)],ldif)
    call row('adjlr',[ldif])
    limit=max(ijl(n),iju(n))
    do j=0,limit
      jlmax=j
      jumax=cap
      call factor()
      call row('limit',[jlmax,jumax,flag])
      jlmax=cap
      jumax=j
      call factor()
      call row('limit',[jlmax,jumax,flag])
    enddo
  enddo
  close(unit)
contains
  subroutine factor()
    integer :: rr(mx),q(mx+1),ira(mx),jra(mx),irac(mx),irl(mx),jrl(mx),iru(mx),jru(mx)
    rr(:n)=r(:n)
    call nsfc(n,rr,ic,ia,ja,jlmax,il,jl,ijl,jumax,iu,ju,iju,q,ira,jra,irac,irl,jrl,iru,jru,flag)
  end subroutine
  subroutine row(label,values)
    character(*),intent(in)::label
    integer,intent(in)::values(:)
    write(unit,'(a,*(1x,i0))') label,values
  end subroutine
end program
