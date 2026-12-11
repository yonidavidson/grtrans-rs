module test_equations
  implicit none
  integer,parameter::n=8
  real(8)::a(n,n),jmat(n,n)
  integer :: family,fail_res
contains
  subroutine rhs(neq,t,y,f)
    integer :: neq
    real(8)::t,y(neq),f(neq)
    integer::i,j
    do i=1,neq
      f(i)=t*i
      do j=1,neq
        f(i)=f(i)+jmat(i,j)*y(j)
      enddo
    enddo
  end subroutine
  subroutine res(neq,t,y,s,f,ires)
    integer::neq,ires,i,j
    real(8)::t,y(neq),s(neq),f(neq)
    if(fail_res/=0)then
      ires=fail_res
      return
    endif
    call rhs(neq,t,y,f)
    do i=1,neq
      do j=1,neq
        f(i)=f(i)-a(i,j)*s(j)
      enddo
    enddo
  end subroutine
  subroutine fill_dense(mat,p,ld,mu)
    integer::ld,mu,i,j
    real(8)::mat(n,n),p(ld,*)
    do j=1,n
      do i=1,n
        if(mat(i,j)==0d0)cycle
        if(family==2)then
          p(mu+1+i-j,j)=p(mu+1+i-j,j)+mat(i,j)
        else
          p(i,j)=p(i,j)+mat(i,j)
        endif
      enddo
    enddo
  end subroutine
  subroutine mass(neq,t,y,ml,mu,p,ld)
    integer::neq,ml,mu,ld
    real(8)::t,y(*),p(ld,*)
    call fill_dense(a,p,ld,mu)
  end subroutine
  subroutine jac(neq,t,y,s,ml,mu,p,ld)
    integer::neq,ml,mu,ld
    real(8)::t,y(*),s(*),p(ld,*)
    call fill_dense(jmat,p,ld,mu)
  end subroutine
  subroutine fill_blocks(mat,mb,nb,pa,pb,pc)
    integer::mb,nb,i,j,k,l
    real(8)::mat(n,n),pa(mb,mb,nb),pb(mb,mb,nb),pc(mb,mb,nb)
    do k=1,nb
      do j=1,mb
        do i=1,mb
          pa(i,j,k)=pa(i,j,k)+mat((k-1)*mb+i,(k-1)*mb+j)
          l=k+1
          if(k==nb)l=k-2
          pb(i,j,k)=pb(i,j,k)+mat((k-1)*mb+i,(l-1)*mb+j)
          l=k-1
          if(k==1)l=k+2
          pc(i,j,k)=pc(i,j,k)+mat((k-1)*mb+i,(l-1)*mb+j)
        enddo
      enddo
    enddo
  end subroutine
  subroutine block_mass(neq,t,y,mb,nb,pa,pb,pc)
    integer::neq,mb,nb
    real(8)::t,y(*),pa(mb,mb,*),pb(mb,mb,*),pc(mb,mb,*)
    call fill_blocks(a,mb,nb,pa,pb,pc)
  end subroutine
  subroutine block_jac(neq,t,y,s,mb,nb,pa,pb,pc)
    integer::neq,mb,nb
    real(8)::t,y(*),s(*),pa(mb,mb,*),pb(mb,mb,*),pc(mb,mb,*)
    call fill_blocks(jmat,mb,nb,pa,pb,pc)
  end subroutine
  subroutine mass_col(neq,t,y,j,ia,ja,col)
    integer::neq,j,ia(*),ja(*)
    real(8)::t,y(*),col(neq)
    col=col+a(:,j)
  end subroutine
  subroutine jac_col(neq,t,y,s,j,ia,ja,col)
    integer::neq,j,ia(*),ja(*)
    real(8)::t,y(*),s(*),col(neq)
    col=jmat(:,j)
  end subroutine
  subroutine explicit_col(neq,t,y,j,ia,ja,col)
    integer::neq,j,ia(*),ja(*)
    real(8)::t,y(*),col(neq)
    col=jmat(:,j)
  end subroutine
end module
program matrix_preparation
  use test_equations
  implicit none
  real(8)::r(218),sparse(6),rw(1800),y(n),s(n),yh(n,2),w(n),f(n),tmp(n),x(n),t,h,target
  integer::ib(37),isp(34),iw(500),u,mode,stage,scenario,i,j,mit,ier,state,lwm,nlu,oldlu
  common /dls001/ r,ib
  common /dlss01/ sparse,isp
!$omp threadprivate(/dls001/,/dlss01/)
  open(newunit=u,file='ode_matrix_preparation.txt',status='replace')
  do family=1,5  ! implicit dense, band, block, sparse; then explicit sparse
    do mode=1,2
      do scenario=0,3
        if(family==5.and.scenario>=2)cycle
        a=0d0;jmat=0d0
        do i=1,n
          a(i,i)=1d0+i*.25d0
          jmat(i,i)=-0.5d0*i
          if(i>1)then
            a(i,i-1)=0.0625d0
            jmat(i,i-1)=0.25d0
          endif
          if(i<n)then
            a(i,i+1)=-0.125d0
            jmat(i,i+1)=0.125d0
          endif
        enddo
        if(family==3)then
          a(2,5)=0.125d0;jmat(7,4)=-0.375d0
        endif
        mit=mode
        if(family==2)mit=mode+3
        iw=0;rw=0d0;fail_res=0;lwm=1
        if(family>=4)then
          ! Let the driver construct its actual packed Yale workspace.
          t=0d0;target=.005d0;y=1d0;s=0d0;state=1
          if(family==4)then
            state=0
            call dlsodis(res,mass_col,jac_col,n,y,s,t,target,1,1d-7,1d-9,2,state,0,rw,1800,iw,500,220+mode)
          else
            call dlsodes(rhs,n,y,t,target,1,1d-7,1d-9,2,state,0,rw,1800,iw,500,explicit_col,220+mode)
          endif
          if(state/=2)error stop 'workspace initialization failed'
          lwm=ib(24)
        else
          r=0d0;ib=0;isp=0;rw(1)=sqrt(epsilon(1d0))
          if(family==2)iw(1:2)=[1,1]
          if(family==3)iw(1:2)=[2,4]
        endif
        r(211)=0.5d0;r(217)=0.375d0;r(218)=epsilon(1d0)
        ib(27)=mit;ib(32)=n
        if(scenario==1)then
          a=0d0;jmat=0d0
          if(family==5)then
            do i=1,n
              jmat(i,i)=16d0
            enddo
          endif
        endif
        if(scenario>=2)fail_res=scenario
        y=[(0.125d0*i-0.375d0,i=1,n)]
        s=[(0.25d0-0.125d0*i,i=1,n)]
        yh(:,1)=y;yh(:,2)=0d0
        w=[(1d0+0.125d0*i,i=1,n)]
        write(u,'(a,3(1x,i0))') 'case',family,mode,scenario
        if(family==4)then
          call dainvgs(n,r(217),y,rw(lwm),rw(lwm),tmp,x,ier,res,mass_col)
          write(u,'(a,1x,i0)')'initial',ier
          if(ier==0)call row('dy',x)
        endif
        do stage=1,3
          h=.125d0
          if(stage==2)h=-.25d0
          r(212)=h
          ib(34)=stage-1
          ib(13)=0
          if(stage==3)ib(13)=2
          r(216)=1d0
          ib(35:36)=0
          oldlu=isp(30)
          if(family==5)call rhs(n,r(217),y,f)
          select case(family)
          case(1,2)
            call dprepji(n,y,yh,n,w,tmp,f,s,rw,iw,res,jac,mass)
          case(3)
            call dpjibt(n,y,yh,n,w,tmp,f,s,rw,iw,res,block_jac,block_mass)
          case(4)
            call dprjis(n,y,yh,n,w,tmp,f,s,rw(lwm),rw(lwm),res,jac_col,mass_col)
          case(5)
            call dprjs(n,y,yh,n,w,tmp,f,rw(lwm),rw(lwm),rhs,explicit_col)
          end select
          nlu=0
          if(family>=4)nlu=isp(30)-oldlu
          write(u,'(a,6(1x,i0))') 'stage',stage,ib(14),ib(16),ib(35),ib(36),nlu
          if(ib(14)/=0)exit
          if(family<5)call row('residual',f)
          do j=1,n
            x=0d0;x(j)=1d0
            select case(family)
            case(1,2)
              call dsolsy(rw,iw,x,tmp)
            case(3)
              call dslsbt(rw,iw,x,tmp)
            case default
              call dsolss(rw(lwm),rw(lwm),x,tmp)
              if(ib(15)/=0)error stop 'sparse solve failed'
            end select
            call row('column',x)
          enddo
        enddo
      enddo
    enddo
  enddo
contains
  subroutine row(label,v)
    character(*),intent(in)::label
    real(8),intent(in)::v(:)
    write(u,'(a,*(1x,es25.17e3))')label,v
  end subroutine
end program
