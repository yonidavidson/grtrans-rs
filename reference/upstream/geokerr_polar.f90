program geokerr_polar
  implicit none
  real(8), parameter :: spins(*)=[-.9375d0,.375d0,.9375d0], phases(*)=[0d0,.125d0,.5d0,.875d0,1d0]
  real(8), parameter :: initial(*)=[-.97d0,-.25d0,-0d0,0d0,.25d0,.97d0]
  real(8), parameter :: carter(*)=[-.0078125d0,.000001d0,.125d0,8d0]
  real(8), parameter :: momenta(*)=[-.0625d0,.125d0]
  real(8), parameter :: ends(*)=[-.5d0,.3d0,.9375d0]
  integer, parameter :: counts(*)=[1,17,16777217], orders(*)=[1,2,7,16,33]
  real(8), parameter :: moduli(*)=[-3d0,-.125d0,0d0,1d-12,.1875d0,1d0,3d0]
  real(8), parameter :: arguments(*)=[-9d0,-1.125d0,-0d0,.1875d0,1.2d0,7.31d0,1d3]
  real(8), parameter :: secants(*)=[-1d0,0d0,1d-300,.3d0,.999999999999d0,1d0,1.1d0]
  real(8) :: r1,r2,x(36),w(36),sn,cn,dn,asech,mneg,mpos,muplus,mu,im0,imum,rf0,rfc,imf,rff,om,op
  real(8) :: offsets(2)=[0d0,.5d0],sm
  integer :: i,j,k,h,s,side,iq,l,root,n,first,last,idx,sz
  do i=1,size(spins)
     do iq=1,size(carter)
        do l=1,size(momenta)
           do j=1,size(initial)
              call findmroots(carter(iq),momenta(l),spins(i),initial(j),om,op)
              write(*,'(a,1x,*(g0.17,1x))')'roots',carter(iq),momenta(l),spins(i),initial(j),om,op
           enddo
        enddo
     enddo
     do side=-1,1,2
        muplus=side*.75d0
        mpos=muplus**2
        do root=1,2
           mneg=merge(.0625d0,-.3125d0,root==1)
           do j=1,size(phases)
              if(root==1)then
                 mu=side*(.25d0+.5d0*phases(j))
                 call calcimuasym(spins(i),mneg,mpos,mu,muplus,im0,imum,rf0,rfc)
                 call calcimuasymf(spins(i),mneg,mpos,mu,muplus,imf,imum,rff)
              else
                 mu=muplus*(2*phases(j)-1)
                 call calcimusym(spins(i),mneg,mpos,mu,muplus,im0,imum,rf0,rfc)
                 call calcimusymf(spins(i),mneg,mpos,mu,muplus,imf,imum,rff)
              endif
              write(*,'(a,1x,i0,1x,*(g0.17,1x))')'integral',root,spins(i),mneg,mpos,mu,muplus,im0,imum,rf0,rfc,imf,rff
           enddo
        enddo
     enddo
  enddo
  do first=0,1
     do last=first,first+3
        do s=-1,1,2
           sm=dble(s)
           do j=1,size(ends)
              do h=1,size(counts)
                 n=counts(h)
                 do k=1,3
                    idx=merge(1,merge((n+1)/2,n,k==2),k==1)
                    do i=1,size(offsets)
                       call sample(.1234d0,ends(j),first,last,sm,idx,n,offsets(i))
                    enddo
                 enddo
              enddo
           enddo
        enddo
     enddo
  enddo
  do side=-1,1,2
     do idx=1,5
        call sample(side*.75d0,side*.25d0,0,1,dble(side),idx,5,1d0)
        call sample(.1234d0,.25d0,0,16777217,dble(side),idx,5,.5d0)
     enddo
  enddo
  do i=1,size(moduli)
     do j=1,size(arguments)
        call sncndn(arguments(j),moduli(i),sn,cn,dn)
        write(*,'(a,1x,*(g0.17,1x))')'jacobi',arguments(j),moduli(i),sn,cn,dn
     enddo
  enddo
  do i=1,size(secants)
     write(*,'(a,1x,*(g0.17,1x))')'asech',secants(i),asech(secants(i))
  enddo
  do j=1,3
     r1=merge(-1.25d0,3.375d0,j==1);r2=merge(2.75d0,merge(-.125d0,r1,j==2),j==1)
     do h=1,size(orders)
        n=orders(h)
        sz=n+3
        x=-81.25d0; w=-91.5d0
        call gauleg(r1,r2,x,w,n,sz)
        write(*,'(a,1x,i0,1x,*(g0.17,1x))')'grid',n,r1,r2
        do k=1,sz
           write(*,'(a,1x,*(g0.17,1x))')'point',x(k),w(k)
        enddo
     enddo
  enddo
contains
  subroutine sample(start,finish,first,last,direction,idx,n,offset)
    real(8),intent(in) :: start,finish,direction,offset
    integer,intent(in) :: first,last,idx,n
    real(8) :: mun
    integer :: tpm
    call indep_muf(-.75d0,.75d0,start,finish,first,last,direction,idx,n,offset,mun,tpm)
    write(*,'(a,1x,*(g0.17,1x))')'sample',start,finish,first,last,direction,idx,n,offset,mun,tpm
  end subroutine
end program
