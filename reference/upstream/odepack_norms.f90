program odepack_norms
  implicit none
  integer :: n,i,j,mode,lower,upper,leading,padding,preset
  double precision :: dvnorm,dmnorm,dfnorm,dbnorm
  double precision,allocatable :: y(:),rtol(:),atol(:),ewt(:),w(:),dense(:,:),band(:,:)
  do n=1,9,2
     allocate(y(n),rtol(n),atol(n),ewt(n),w(n),dense(n,n))
     do i=1,n
        y(i)=(-1d0)**i*(i*i-1)/7d0
        rtol(i)=i*2.7d-7
        atol(i)=3.1d-12/i
        do j=1,n
           dense(i,j)=(-1d0)**(i+j)*(i*i+3*j)/(2*j+i+0.29d0)
        enddo
     enddo
     write(*,'(a,1x,i0)')'size',n
     write(*,'(*(g0.17,1x))')y
     write(*,'(*(g0.17,1x))')rtol
     write(*,'(*(g0.17,1x))')atol
     write(*,'(*(g0.17,1x))')dense
     do mode=1,4
        call dewset(n,mode,rtol,atol,y,ewt)
        write(*,'(a,1x,i0,1x,*(g0.17,1x))')'weight',mode,ewt
     enddo
     do preset=1,3
        do i=1,n
           select case (preset)
           case(1)
              w(i)=1d0/ewt(i)
           case(2)
              w(i)=2d0**(10*i-50)
           case(3)
              w(i)=1d156
           end select
        enddo
        write(*,'(a,1x,*(g0.17,1x))')'norm',w,dvnorm(n,y,w),dmnorm(n,y,w),dfnorm(n,dense,w)
        do lower=0,n-1
           do upper=0,n-1
              do padding=0,2,2
                 leading=1+lower+upper+padding
                 allocate(band(leading,n))
                 band=1d300
                 do j=1,n
                    do i=max(1,j-upper),min(n,j+lower)
                       band(i+upper+1-j,j)=dense(i,j)
                    enddo
                 enddo
                 write(*,'(a,3(1x,i0),1x,g0.17)')'band',lower,upper,leading,dbnorm(n,band,leading,lower,upper,w)
                 deallocate(band)
              enddo
           enddo
        enddo
     enddo
     deallocate(y,rtol,atol,ewt,w,dense)
  enddo
end program
