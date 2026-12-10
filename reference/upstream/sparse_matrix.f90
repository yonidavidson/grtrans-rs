! Exercise ODRV, JGROUP and both CDRV substitution directions.
program sparse_reference
  implicit none
  integer,parameter::mx=25,nsp=8000
  integer::n,seed,i,j,k,nnz,flag,esp,ngp,nzl,nzu
  integer::ia(mx+1),ja(mx*mx),p(mx),ip(mx),tmp(2*nsp),iw(2*nsp),ig(mx+1),jg(mx),inc(mx),done(mx)
  real(8)::work(nsp),a(mx*mx),rhs(mx),x(mx),xt(mx)
  equivalence(work,iw)
  do seed=1,36
    n=1+mod(13*seed,mx);ia(1)=1;nnz=0
    do j=1,n
      do i=1,n
        if(i/=j .and. mod(i*17+j*11+seed*(i+j)+3*i*j,23)>=mod(seed,12))cycle
        nnz=nnz+1;ja(nnz)=i;a(nnz)=dble(mod(i*7-j*3+4*seed+300,19)-9)/32d0
        if(i==j)a(nnz)=a(nnz)+6d0
      enddo
      ia(j+1)=nnz+1;rhs(j)=dble(j-3)/7d0
    enddo
    call jgroup(n,ia,ja,n+1,ngp,ig,jg,inc,done,flag)
    if(flag/=0)stop 1
    call odrv(n,ia,ja,a,p,ip,2*nsp,tmp,1,flag)
    if(flag/=0)stop 2
    call cdrv(n,p,p,ip,ia,ja,a,rhs,xt,nsp,iw,work,esp,1,flag)
    if(flag/=0)stop 3
    nzu=iw(1+n)-iw(1);nzl=iw(2*n+2+n)-iw(2*n+2)
    call cdrv(n,p,p,ip,ia,ja,a,rhs,xt,nsp,iw,work,esp,3,flag)
    if(flag/=0)stop 4
    call cdrv(n,p,p,ip,ia,ja,a,rhs,x,nsp,iw,work,esp,4,flag)
    if(flag/=0)stop 5
    write(*,'(*(I5))')seed,n,nnz,nzl,nzu,ngp
    write(*,'(*(I5))')p(:n)
    write(*,'(*(I5))')ig(:ngp+1),jg(:n)
    write(*,'(*(ES25.16E3))')x(:n)
    write(*,'(*(ES25.16E3))')xt(:n)
  enddo
end program
