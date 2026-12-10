! Compile with c76cb11 opkda2.f using -O0 -std=legacy -fcheck=bounds.
program odepack_blas
  use,intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  integer,parameter :: strides(*)=[-3,-1,0,1,2,3],sizes(*)=[0,1,4,5,7,8]
  real(8),external :: ddot,dnrm2
  integer,external :: idamax
  real(8) :: x(24),y(24),ax(24),copy(24),scaled(24),v(16),alpha
  integer :: i,j,k,n,ix,iy,q
  do i=1,24
    x(i)=mod(7*i,11)-5; y(i)=(mod(5*i,13)-6)/4d0
  enddo
  do k=1,size(sizes)
    n=sizes(k)
    do i=1,size(strides)
      ix=strides(i)
      do j=1,size(strides)
        iy=strides(j)
        if(n/=8.and..not.((ix==1.and.iy==1).or.(ix==0.and.iy==-1).or. &
            (ix==-3.and.iy==2).or.(ix==2.and.iy==2)))cycle
        ax=y;copy=y;scaled=x
        alpha=-.375d0
        call daxpy(n,alpha,x,ix,ax,iy)
        call dcopy(n,x,ix,copy,iy)
        call dscal(n,alpha,scaled,ix)
        write(*,'(a,4(1x,i0),1x,g0.17)') 'vector',n,ix,iy,idamax(n,x,ix),ddot(n,x,ix,y,iy)
        call write_words([ax,copy,scaled])
      enddo
    enddo
  enddo
  do q=1,9
    select case(q)
    case(1);v=0
    case(2);v=[(i*1d-300,i=1,16)]
    case(3);v=[((i-8)*.123456789d0,i=1,16)]
    case(4);v=[(i*1d298,i=1,16)]
    case(5);v=[1d-300,0d0,-8.232d-11,8.233d-11,1d-100,1d-4,1d0,1.304d18,1d250,-1d275,(i*1d-250,i=1,6)]
    case(6);v=[(1.304d19/16d0+(i-8)*128d0,i=1,16)]
    case(7);v=[(8.232d-11+(i-8)*1d-26,i=1,16)]
    case(8);v=0;v(1)=ieee_value(0d0,ieee_quiet_nan)
    case(9);v=0;v(1)=ieee_value(0d0,ieee_positive_inf)
    end select
    do ix=1,3
      n=1+(size(v)-1)/ix
      write(*,'(a,2(1x,i0),1x,*(g0.17,1x))')'norm',n,ix,dnrm2(n,v,ix),v
    enddo
  enddo
contains
  subroutine write_words(words)
    real(8),intent(in) :: words(:)
    character(44) :: word
    integer :: m,last
    do m=1,size(words)
      ! All vector inputs and multipliers are dyadic with at most 24 fraction bits.
      write(word,'(f0.24)')words(m)
      last=verify(trim(word),'0',back=.true.)
      if(word(last:last)=='.')then
        last=last-1
        if(last==0 .or. word(:last)=='-')then
          word='0';last=1
        endif
      endif
      if(m>1)write(*,'(a)',advance='no')' '
      write(*,'(a)',advance='no')word(:last)
    enddo
    write(*,*)
  end subroutine
end program
