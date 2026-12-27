!> R5a: cf_beta2 (eq. cf_beta) against the real(16) 2x2 exponential on the draws of the sets of test_cf_closed3 (same seed and order), and against the diagonal
!> of the unit-vector weights of cf_closed2. No EOS. Usage: test_cf_beta5 [quick]
program test_cf_beta5
   use precision, only: WP
   use cf_tools,  only: cf_closed2,cf_beta2,cf_ref16E,QPk
   implicit none
   integer, parameter :: NB=23
   logical :: quick,allok,ok
   integer :: nrun
   character(len=16) :: arg

   quick=command_argument_count().ge.1
   nrun=merge(10000,200000,quick)
   call seed_rng()
   print '(a,i0,a)','##### R5a cf_beta2 vs real(16) 2x2 exponential and vs the unit-vector weights of cf_closed2; ',nrun,' draws per set (draws of test_cf_closed3)'
   allok=.true.
   call runset('A',nrun,ok); allok=allok.and.ok
   call runset('B',nrun,ok); allok=allok.and.ok
   call runset('C',nrun,ok); allok=allok.and.ok
   call runset('R',nrun,ok); allok=allok.and.ok
   call runset('D1',nrun,ok); allok=allok.and.ok
   call runset('D2',nrun,ok); allok=allok.and.ok
   call runset('D3',nrun,ok); allok=allok.and.ok
   print '(/,a,l1)','VERDICT R5a all sets pass (rel. error < 1e-10 where beta_ref>1e-280, both < 1e-280 elsewhere; weights diagonal 1e-13 abs) = ',allok

contains

   subroutine seed_rng()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=20261223
      call random_seed(put=seed)
   end subroutine seed_rng

   real(WP) function unif(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: r
      call random_number(r)
      unif=a+(b-a)*r
   end function unif

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   real(WP) function sgn()
      sgn=merge(1.0_WP,-1.0_WP,unif(0.0_WP,1.0_WP).lt.0.5_WP)
   end function sgn

   !> Generators below: verbatim copies of test_cf_closed3 (sets A, B, C, R, D1-D3)
   subroutine drawA(a,b,c,d,detS,ST,Cl,Cg)
      real(WP), intent(out) :: a,b,c,d,detS,ST,Cl,Cg
      Cl=lunif(-8.0_WP,4.0_WP); Cg=lunif(-8.0_WP,4.0_WP)
      a=1.0_WP/Cl; d=1.0_WP/Cg; b=0.0_WP; c=0.0_WP; detS=a*d; ST=a+d
   end subroutine drawA

   subroutine drawB(a,b,c,d,detS,ST,Cl,Cg)
      real(WP), intent(out) :: a,b,c,d,detS,ST,Cl,Cg
      real(WP) :: kl,kg,KMM,el,eg,Tl,Tg
      Cl=lunif(-6.0_WP,4.0_WP); Cg=lunif(-6.0_WP,4.0_WP)
      kl=lunif(2.0_WP,12.0_WP); kg=lunif(2.0_WP,12.0_WP)
      el=unif(0.0_WP,0.99_WP); eg=unif(0.0_WP,0.99_WP)
      Tl=unif(280.0_WP,600.0_WP); Tg=unif(280.0_WP,600.0_WP)
      KMM=kl+kg
      a=(kg+kl*(1.0_WP-el))/(KMM*Cl)
      d=(kl+kg*(1.0_WP-eg))/(KMM*Cg)
      b=sqrt(el*kl*eg*kg*Tl/Tg)/(KMM*sqrt(Cl*Cg))
      c=b*Tg/Tl
      detS=(kl*(1.0_WP-el)+kg*(1.0_WP-eg))/(KMM*Cl*Cg)
      ST=a+d-b-c
   end subroutine drawB

   subroutine draw(tag,a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,skip)
      character(len=*), intent(in)  :: tag
      real(WP), intent(out) :: a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0
      logical,  intent(out) :: skip
      real(WP) :: xT,xl,xg,Cc,x,d1,d2,d3,Cl,Cg,s(3)
      logical :: isA
      skip=.false.
      Tl0=unif(280.0_WP,400.0_WP); Tg0=unif(280.0_WP,400.0_WP); TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
      select case (tag)
      case ('A')
         call drawA(a,b,c,d,detS,ST,Cl,Cg)
         xT=lunif(-8.0_WP,14.0_WP); xl=lunif(-8.0_WP,14.0_WP); xg=lunif(-8.0_WP,14.0_WP)
         rT=xT*min(Cl,Cg); rBl=xl*Cl; rBg=xg*Cg
         if (unif(0.0_WP,1.0_WP).lt.0.1_WP) rT=0.0_WP
         if (unif(0.0_WP,1.0_WP).lt.0.1_WP) rBl=0.0_WP
         if (unif(0.0_WP,1.0_WP).lt.0.1_WP) rBg=0.0_WP
      case ('B')
         call drawB(a,b,c,d,detS,ST,Cl,Cg)
         s(1)=lunif(-3.0_WP,13.0_WP); s(2)=lunif(-3.0_WP,13.0_WP); s(3)=lunif(-3.0_WP,13.0_WP)
         rBl=s(1)*Cl; rBg=s(2)*Cg; rT=s(3)*min(1.0_WP/a,1.0_WP/d)
         if (unif(0.0_WP,1.0_WP).lt.0.08_WP) rBl=0.0_WP
         if (unif(0.0_WP,1.0_WP).lt.0.08_WP) rBg=0.0_WP
         if (unif(0.0_WP,1.0_WP).lt.0.05_WP) rT=0.0_WP
         if (rBl.eq.0.0_WP.and.rBg.eq.0.0_WP.and.rT.eq.0.0_WP) skip=.true.
      case ('C','R')
         Cc=lunif(-2.0_WP,3.0_WP)
         x=lunif(-3.0_WP,6.0_WP)
         d1=0.0_WP; d2=0.0_WP; d3=0.0_WP
         if (tag.eq.'C') then
            d1=sgn()*lunif(-14.0_WP,-2.0_WP); d2=sgn()*lunif(-14.0_WP,-2.0_WP); d3=lunif(-14.0_WP,-2.0_WP)
         end if
         a=(1.0_WP+d1)/Cc; d=(1.0_WP+d2)/Cc; b=d3/Cc; c=b
         detS=a*d-b*c; ST=a+d-b-c
         rBl=x*Cc; rBg=x*Cc
         rT=merge(0.0_WP,x*Cc,tag.eq.'R'.or.unif(0.0_WP,1.0_WP).lt.0.5_WP)
      case default
         isA=(unif(0.0_WP,1.0_WP).lt.0.5_WP)
         if (isA) then
            call drawA(a,b,c,d,detS,ST,Cl,Cg)
         else
            call drawB(a,b,c,d,detS,ST,Cl,Cg)
         end if
         xT=lunif(-8.0_WP,14.0_WP); xl=lunif(-8.0_WP,14.0_WP); xg=lunif(-8.0_WP,14.0_WP)
         rT=xT*min(Cl,Cg); rBl=xl*Cl; rBg=xg*Cg
         if (unif(0.0_WP,1.0_WP).lt.0.1_WP) rT=0.0_WP
         if (unif(0.0_WP,1.0_WP).lt.0.1_WP) rBl=0.0_WP
         if (unif(0.0_WP,1.0_WP).lt.0.1_WP) rBg=0.0_WP
         select case (tag)
         case ('D1')
            rBl=0.0_WP; rBg=0.0_WP; rT=xT*min(Cl,Cg)
         case ('D2')
            rT=0.0_WP
         case ('D3')
            rT=0.0_WP; rBl=0.0_WP; rBg=0.0_WP
         end select
      end select
   end subroutine draw

   subroutine runset(tag,n,ok)
      character(len=*), intent(in)  :: tag
      integer,          intent(in)  :: n
      logical,          intent(out) :: ok
      real(WP) :: a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,beta(2),Tl1,Tg1,Tlm,Tgm,Ql,Qg,sig,d2,mx,eb,ew,dw,eabs
      real(QPk) :: E(2,2),br
      real(WP) :: errm(0:NB),abm(0:NB),wm(0:NB),erra
      integer :: i,ib,k,cnt(0:NB),nfail(0:NB),nnf(0:NB),nleft,nvalid,nwfail,nneg,nbig,nlt,ngt1
      logical :: skip
      errm=0.0_WP; abm=0.0_WP; wm=0.0_WP; cnt=0; nfail=0; nnf=0; nleft=0; nvalid=0; nwfail=0; nneg=0; nbig=0; nlt=0; ngt1=0
      do i=1,n
         call draw(tag,a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,skip)
         if (skip) cycle
         call cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,1.0_WP,Tlm,Tgm,Tl1,Tg1,Ql,Qg,d2o=d2,sigo=sig)
         if (sig.lt.0.0_WP) then
            nleft=nleft+1
            cycle
         end if
         nvalid=nvalid+1
         mx=merge(sig+sqrt(d2),sqrt(sig*sig-d2),d2.ge.0.0_WP)
         ib=0
         if (mx.gt.0.0_WP) ib=max(0,min(NB,floor(log10(mx))+9))
         cnt(ib)=cnt(ib)+1
         call cf_beta2(a,b,c,d,detS,ST,rT,rBl,rBg,1.0_WP,beta)
         call cf_ref16E(a,b,c,d,rT,rBl,rBg,1.0_WP,E)
         ! Error of both diagonal entries; reference tiny or negative handled by max(|beta_ref|,1e-280)
         eb=0.0_WP
         do k=1,2
            br=E(k,k)
            if (.not.(beta(k).eq.beta(k)).or.abs(beta(k)).gt.1.0e300_WP) then
               nnf(ib)=nnf(ib)+1; eb=1.0e300_WP
            else if (abs(br).gt.1.0e-280_QPk) then
               if (br.lt.0.0_QPk) nneg=nneg+1
               erra=real(abs(real(beta(k),QPk)-br)/abs(br),WP)
               eb=max(eb,erra)
            else
               if (abs(beta(k)).ge.1.0e-280_WP) eb=1.0e300_WP
            end if
         end do
         errm(ib)=max(errm(ib),eb)
         if (eb.ge.1.0e-10_WP) nfail(ib)=nfail(ib)+1
         if (beta(1).lt.0.0_WP.or.beta(2).lt.0.0_WP) nlt=nlt+1
         if (beta(1).gt.1.0_WP.or.beta(2).gt.1.0_WP) ngt1=ngt1+1
         ! Unit-vector weights of cf_closed2: T0=e_l, TB=0 gives beta_l = T_l(dt); T0=e_g gives beta_g = T_g(dt)
         call cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,0.0_WP,0.0_WP,1.0_WP,0.0_WP,1.0_WP,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
         dw=abs(Tl1-beta(1))
         call cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,0.0_WP,0.0_WP,0.0_WP,1.0_WP,1.0_WP,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
         dw=max(dw,abs(Tg1-beta(2)))
         wm(ib)=max(wm(ib),dw)
         if (dw.gt.1.0e-13_WP) nwfail=nwfail+1
      end do
      print '(/,a,a,a,i0,a,i0,a,i0)','== R5a set ',tag,': draws ',n,'  valid ',nvalid,'  left out (trace of M < 0) ',nleft
      select case (tag)
      case ('A'); print '(a)','   fixed volume: C_v 10^U(-8,4), r_Bk dt/C_vk and r_T dt/min(C_vl,C_vg) 10^U(-8,14), each off with prob 0.1'
      case ('B'); print '(a)','   coupled (prototype generator): kappa 10^U(2,12), eps U(0,0.99), C_v 10^U(-6,4), rates 10^U(-3,13)*C'
      case ('C'); print '(a)','   near-degenerate'
      case ('R'); print '(a)','   repeated eigenvalue'
      case ('D1'); print '(a)','   exchange only (r_Bk=0)'
      case ('D2'); print '(a)','   r_T=0'
      case ('D3'); print '(a)','   all rates 0'
      end select
      print '(a)','   decade of max|mu|   cases   max rel. err beta   fails(>=1e-10)   non-finite   max |beta - weight diag|'
      do ib=0,NB
         if (cnt(ib).eq.0) cycle
         print '(a,i4,i9,es16.3,i9,i9,es16.3)','   10^',ib-9,cnt(ib),errm(ib),nfail(ib),nnf(ib),wm(ib)
      end do
      print '(a,es10.3,a,i0,a,i0,a,i0,a,i0,a,i0)','   set max rel. err ',maxval(errm),'  fails ',sum(nfail),'  non-finite ',sum(nnf),'  weight-diagonal fails(>1e-13) ',nwfail, &
         '  draws with beta<0: ',nlt,'  with beta>1: ',ngt1
      print '(a,i0,a)','   reference entries below zero (|beta_ref|>1e-280): ',nneg,' entries'
      ok=(sum(nfail).eq.0.and.sum(nnf).eq.0.and.nwfail.eq.0)
      print '(a,a,a,l1)','VERDICT R5a set ',tag,' pass=',ok
   end subroutine runset

end program test_cf_beta5
