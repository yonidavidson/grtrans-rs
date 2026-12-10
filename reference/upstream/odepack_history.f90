! Link against the pinned GRTRANS ODEPACK sources. Output goes to stdout.
program ope_history
  implicit none
  double precision :: rs(218), el(13,12), test(3,12), yh(4,13), out(3)
  double precision :: h, hu, tn, t, tp, targets(9), dumach
  integer :: iw(37), mode, pass, q, j, i, k, target, flag, direction
  common /dls001/ rs, iw
  !$omp threadprivate(/dls001/)
  el=-81.25d0
  test=-91.5d0
  do pass=1,3
     mode=merge(1,2,pass==2)
     call dcfode(mode,el,test)
     write(*,'(a,1x,i0)')'method',mode
     do j=1,12
        write(*,'(a,1x,*(g0.17,1x))')'coef',el(:,j),test(:,j)
     enddo
  enddo
  do j=1,13
     do i=1,4
        yh(i,j)=(-1d0)**(i+j)*(11*i+3*j)/(7d0*j)
     enddo
     write(*,'(a,1x,*(g0.17,1x))')'column',yh(:,j)
  enddo
  rs=0d0
  iw=0
  rs(218)=dumach()
  iw(32)=2
  do direction=-1,1,2
     h=direction*.2718281828459d0
     hu=direction*.375d0
     tn=direction*7.314159265d0
     rs(212)=h
     rs(215)=hu
     rs(217)=tn
     tp=tn-hu-100d0*rs(218)*sign(abs(tn)+abs(hu),hu)
     targets=[tn,tn-hu/2,tn-hu,tn-.2d0*hu,tp,nearest(tp,hu),nearest(tp,-hu),nearest(tn,hu),tn+hu]
     do q=1,12
        iw(33)=q
        iw(19)=q+1
        write(*,'(a,1x,i0,1x,*(g0.17,1x))')'step',q,tn,h,hu
        do target=1,size(targets)
           t=targets(target)
           do k=-1,q+1
              out=-127.5d0
              call dintdy(t,k,yh,4,out,flag)
              write(*,'(a,2(1x,i0),1x,*(g0.17,1x))')'value',k,flag,t,out
           enddo
        enddo
     enddo
  enddo
end program
