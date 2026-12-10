module mass_probe
  implicit none
  integer :: mode,calls,mass_columns,purpose
  double precision :: last_s,last_y
contains
  subroutine res(n,t,y,s,r,ires)
    integer :: n,ires,i
    double precision :: t,y(n),s(n),r(n)
    calls=calls+1
    r=-y-s
    last_s=maxval(abs(s))
    last_y=maxval(abs(y-[(dble(i),i=1,n)]))
    if(last_s==0d0.and.last_y==0d0)then
      purpose=ires
      if(mode==2.or.mode==3)ires=mode
    endif
  end subroutine
  subroutine add(n,t,y,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    double precision :: t,y(n),col(n)
    mass_columns=mass_columns+1
    if(mode/=1.or.j/=n)col(j)=col(j)+1
  end subroutine
  subroutine jac(n,t,y,s,j,ia,ja,col)
    integer :: n,j,ia(*),ja(*)
    double precision :: t,y(n),s(n),col(n)
    col(j)=-1
  end subroutine
end module
program dlsodis_initial_mass
  use mass_probe
  implicit none
  integer,parameter :: dims(*)=[1,4,9]
  integer :: d,n,iw(120),int_view(2400),moss,meth,iter,mf,cap,state,j,k,first,out
  double precision :: rw(1200),y(9),s(9),t
  equivalence(rw,int_view)
  open(newunit=out,file='dlsodis_initial_mass.txt',status='replace')
  do d=1,size(dims)
    n=dims(d)
    do moss=0,4
      do meth=1,2
        do iter=1,2
          mf=100*moss+10*meth+iter
          do cap=0,2,2
            do mode=1,3
              iw=0;rw=0;t=0;state=0;calls=0;mass_columns=0;purpose=0
              y(:n)=[(dble(j),j=1,n)];s=0
              first=31
              do k=1,2
                iw(first:first+n)=[(j,j=1,n+1)]
                iw(first+n+1:first+2*n)=[(j,j=1,n)]
                first=first+2*n+1
              enddo
              iw(5)=cap
              call dlsodis(res,add,jac,n,y,s,t,.3d0,1,1d-6,1d-8,1,state,1,rw,size(rw),iw,size(iw),mf)
              if(state/=-8.or.last_y/=0d0.or.last_s/=0d0.or.purpose/=1)error stop 'unexpected failure state'
              write(out,'(*(i0,1x))')n,mf,cap,mode,state,iw(17:18),iw(22:24),calls,mass_columns, &
                   int_view(40+iw(23):40+iw(23)+n),int_view(40+iw(24):40+iw(24)+n-1)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  close(out)
end program
