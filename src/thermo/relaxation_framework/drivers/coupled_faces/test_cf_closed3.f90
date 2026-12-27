!> R3a: unified 2x2 closed form (cf_closed2) against the real(16) reference (cf_ref16b), binned by decade of max|mu|; sets A, B, C, R, D1-D3 (frozen step) and
!> J (function level, cf_coefs against real(16)). No EOS. Usage: test_cf_closed3 [fault] [quick]
program test_cf_closed3
   use precision, only: WP
   use cf_tools,  only: cf_closed2,cf_coefs,cf_ref16b,cf_fault
   implicit none
   integer, parameter :: NB=23,QP=selected_real_kind(30)
   character(len=16) :: arg
   logical :: quick,allok,ok
   integer :: nrun

   cf_fault=0; quick=.false.
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   if (command_argument_count().ge.2) quick=.true.
   nrun=merge(10000,200000,quick)
   call seed_rng()
   print '(a,i0,a,i0,a)','##### R3a unified closed form vs real(16), planted fault index ',cf_fault,', ',nrun,' cases per set'
   allok=.true.
   call runset('A',nrun,ok); allok=allok.and.ok
   call runset('B',nrun,ok); allok=allok.and.ok
   call runset('C',nrun,ok); allok=allok.and.ok
   call runset('R',nrun,ok); allok=allok.and.ok
   call runset('D1',nrun,ok); allok=allok.and.ok
   call runset('D2',nrun,ok); allok=allok.and.ok
   call runset('D3',nrun,ok); allok=allok.and.ok
   call runJ(nrun,ok); allok=allok.and.ok
   print '(a,l1)','VERDICT R3a all sets pass=',allok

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

   !> Fixed-volume S-hat: a=1/C_l, d=1/C_g, b=c=0
   subroutine drawA(a,b,c,d,detS,ST,Cl,Cg)
      real(WP), intent(out) :: a,b,c,d,detS,ST,Cl,Cg
      Cl=lunif(-8.0_WP,4.0_WP); Cg=lunif(-8.0_WP,4.0_WP)
      a=1.0_WP/Cl; d=1.0_WP/Cg; b=0.0_WP; c=0.0_WP; detS=a*d; ST=a+d
   end subroutine drawA

   !> Coupled S-hat of the prototype generator: kappa_k 10^U(2,12), eps_k U(0,0.99), C_v 10^U(-6,4), T_k U(280,600); b,c of eq. cf_SB_entries; S_T=a+d-b-c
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

   !> One case of a set (dt=1); skip=.true. for a draw with all rates zero in set B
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
      real(WP) :: errm(0:NB,3),a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0
      real(WP) :: Tl1,Tg1,Tlm,Tgm,Ql,Qg,r1,r2,r3,r4,rng,e,es,sig,d2,Nm,mx,sc,wmax,w(14)
      integer :: i,ib,cnt(0:NB),nonf(0:NB),nan,first,nneg,nleft,nvalid,nd2neg(0:NB)
      logical :: skip
      errm=0.0_WP; cnt=0; nonf=0; nan=0; nneg=0; nleft=0; nvalid=0; wmax=-1.0_WP; w=0.0_WP; nd2neg=0
      do i=1,n
         call draw(tag,a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,skip)
         if (skip) cycle
         call cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,1.0_WP,Tlm,Tgm,Tl1,Tg1,Ql,Qg,d2o=d2,sigo=sig,Nmo=Nm)
         ! Negative trace of M (all eigenvalues with negative real part): reference overflows, draw left out
         if (sig.lt.0.0_WP) then
            nleft=nleft+1
            cycle
         end if
         nvalid=nvalid+1
         mx=merge(sig+sqrt(d2),sqrt(sig*sig-d2),d2.ge.0.0_WP)
         if (d2.lt.0.0_WP) nneg=nneg+1
         if (mx.gt.0.0_WP) then
            ib=max(0,min(NB,floor(log10(mx))+9))
         else
            ib=0
         end if
         cnt(ib)=cnt(ib)+1
         if (d2.lt.0.0_WP) nd2neg(ib)=nd2neg(ib)+1
         call cf_ref16b(a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,1.0_WP,r1,r2,r3,r4)
         rng=max(max(Tl0,Tg0),max(TBl,TBg))-min(min(Tl0,Tg0),min(TBl,TBg))
         rng=max(rng,1.0e-300_WP)
         e=max(abs(Tlm-r1),abs(Tgm-r2),abs(Tl1-r3),abs(Tg1-r4))/rng
         sc=1.0_WP
         if (sig.gt.0.0_WP) sc=max(1.0_WP,Nm/sig)
         es=e/sc
         if (.not.(e.lt.1.0e300_WP)) then
            nonf(ib)=nonf(ib)+1; nan=nan+1
         else
            errm(ib,1)=max(errm(ib,1),e)
            errm(ib,2)=max(errm(ib,2),es)
            if (ib.lt.NB.and.es.gt.wmax) then
               wmax=es; w=[a,b,c,d,detS,rT,rBl,rBg,sig,d2,Tl0,Tg0,TBl,TBg]
            end if
         end if
      end do
         print '(/,a,a,a,i0,a)','== R3a set ',tag,': ',n,' draws; error=max over means and ends |CF-ref|/range{T0,TB}, binned by decade of max|mu|, max per bin; scaled = error/max(1,max|N|/sigma)'
         select case (tag)
         case ('A'); print '(a)','   fixed volume: C_v 10^U(-8,4), r_Bk dt/C_vk and r_T dt/min(C_vl,C_vg) 10^U(-8,14), each off with prob 0.1'
         case ('B'); print '(a)','   coupled (prototype generator): kappa_k 10^U(2,12), eps_k U(0,0.99), C_v 10^U(-6,4), T_k U(280,600); rates 10^U(-3,13)*C, off with prob 0.08/0.08/0.05'
         case ('C'); print '(a)','   near-degenerate: S=diag(1+d1,1+d2)/C + off-diagonal d3/C, d 10^U(-14,-2), r_Bl dt/C=r_Bg dt/C=x 10^U(-3,6), r_T=0 or x'
         case ('R'); print '(a)','   exactly repeated eigenvalue: S=I/C, r_T=0, r_Bl dt/C=r_Bg dt/C=x 10^U(-3,6)'
         case ('D1'); print '(a)','   exchange only: r_Bl=r_Bg=0, S of set A or B at random, rates 10^U(-8,14)'
         case ('D2'); print '(a)','   r_T=0, S of set A or B at random'
         case ('D3'); print '(a)','   all rates 0, S of set A or B at random'
         end select
         print '(a)','   max|mu| bin            cases   d2<0    error        scaled error   [non-finite]'
         first=-1
         do ib=0,NB
            if (cnt(ib).eq.0) cycle
            if (first.lt.0.and.errm(ib,2).gt.1.0e-12_WP) first=ib
            if (ib.eq.0) then
               print '(a,i10,i8,2es15.3,i6)','   <1e-8       ',cnt(ib),nd2neg(ib),errm(ib,1:2),nonf(ib)
            else if (ib.eq.NB) then
               print '(a,i10,i8,2es15.3,i6)','   >=1e14      ',cnt(ib),nd2neg(ib),errm(ib,1:2),nonf(ib)
            else
               print '(a,es7.0,a,i10,i8,2es15.3,i6)','   [',10.0_WP**(ib-9),', x10)',cnt(ib),nd2neg(ib),errm(ib,1:2),nonf(ib)
            end if
         end do
         ok=(maxval(errm(0:NB-1,2)).lt.1.0e-12_WP).and.nan.eq.0
         print '(a,i0,a,i0,a,i0,a,i0)','   draws ',n,': valid ',nvalid,'; left out (negative trace) ',nleft,'; with d2<0 ',nneg
         print '(a,es10.3,a,es10.3,a,es10.3)','   max error (mu<1e14) ',maxval(errm(0:NB-1,1)),'   max scaled error ',maxval(errm(0:NB-1,2)),'   for mu>=1e14 (scaled) ',errm(NB,2)
         if (first.ge.0) then
            print '(a,i0)','   first bin where the scaled error exceeds 1e-12: index ',first
         else
            print '(a)','   scaled error below 1e-12 in every bin'
         end if
         print '(a,i0)','   NaN/non-finite results ',nan
         if (wmax.ge.0.0_WP) then
            print '(a,es9.2,a)','   worst case (mu<1e14), scaled error ',wmax,' : a,b,c,d,detS,rT,rBl,rBg,sigma,d2,T0l,T0g,TBl,TBg ='
            print '(7es13.4)',w
         end if
         print '(a,a,a,l1)','VERDICT R3a set ',tag,' (scaled error <1e-12 for max|mu|<1e14, no NaN) pass=',ok
   end subroutine runset

   !> Reference (I-exp(-M))w and (I-phi_1(-M))w in real(16) from the 3x3 matrix [[-M,w],[0,0]]
   subroutine ref3(M,w,v0,v1)
      real(WP), intent(in)  :: M(2,2),w(2)
      real(WP), intent(out) :: v0(2),v1(2)
      real(QP) :: X(3,3),E(3,3),Tk(3,3),nrm,wq(2)
      integer :: k,i,s2
      X=0.0_QP
      do i=1,2
         X(i,1:2)=-real(M(i,1:2),QP)
         X(i,3)=real(w(i),QP)
      end do
      wq=real(w,QP)
      nrm=maxval(sum(abs(X),dim=2))
      s2=0
      do while (nrm/2.0_QP**s2.ge.0.5_QP)
         s2=s2+1
      end do
      X=X/2.0_QP**s2
      E=0.0_QP; Tk=0.0_QP
      do i=1,3
         E(i,i)=1.0_QP; Tk(i,i)=1.0_QP
      end do
      do k=1,30
         Tk=matmul(Tk,X)/real(k,QP)
         E=E+Tk
      end do
      do i=1,s2
         E=matmul(E,E)
      end do
      v0=real(wq-matmul(E(1:2,1:2),wq),WP)
      v1=real(wq-E(1:2,3),WP)
   end subroutine ref3

   !> J: coefficients c0,b0,c1,b1 alone: sigma 10^U(-4,13), general / complex / Jordan / switch cases, N=[[x,y],[z,-x]] non-normal, against real(16)
   subroutine runJ(n,ok)
      integer, intent(in)  :: n
      logical, intent(out) :: ok
      character(len=7), parameter :: kname(4)=['general','complex','jordan ','switch ']
      real(WP) :: sig,d2,x,y,z,M(2,2),Nn(2,2),w(2),det,c0,b0,c1,b1,v0(2),v1(2),r0(2),r1(2),e,sc,errm(4,0:17),wmax,rel(0:17)
      integer :: i,kind,ib,cnt(4,0:17),nan,nd2neg,ik,nused
      errm=0.0_WP; cnt=0; nan=0; nd2neg=0; nused=0; wmax=-1.0_WP; rel=0.0_WP
      do i=1,n
         sig=lunif(-4.0_WP,13.0_WP)
         kind=1+min(3,int(unif(0.0_WP,4.0_WP)))
         select case (kind)
         case (1); d2=(sig*lunif(-12.0_WP,-0.01_WP))**2*sgn()
         case (2); d2=-(sig*lunif(-0.01_WP,1.5_WP))**2
         case (3); d2=0.0_WP
         case default; d2=(sig*lunif(-4.0_WP,-2.5_WP))**2*sgn()
         end select
         if (d2.ge.sig*sig) cycle
         x=sig*unif(-1.0_WP,1.0_WP)*lunif(-6.0_WP,0.0_WP); y=sig*lunif(-3.0_WP,3.0_WP)*sgn()
         z=(d2-x*x)/y
         M=reshape([sig+x,z,y,sig-x],[2,2])
         det=sig*sig-d2
         Nn=M; Nn(1,1)=Nn(1,1)-sig; Nn(2,2)=Nn(2,2)-sig
         w=[unif(-1.0_WP,1.0_WP),unif(-1.0_WP,1.0_WP)]
         call cf_coefs(sig,d2,det,c0,b0,c1,b1)
         v1=c1*w+b1*matmul(Nn,w)
         v0=c0*w+b0*matmul(Nn,w)
         call ref3(M,w,r0,r1)
         sc=maxval(abs(w))*max(1.0_WP,maxval(abs(Nn))/max(sig,1.0e-300_WP))
         e=max(maxval(abs(v1-r1)),maxval(abs(v0-r0)))/sc
         ib=floor(log10(sig))+4
         ib=max(0,min(17,ib))
         nused=nused+1
         if (d2.lt.0.0_WP) nd2neg=nd2neg+1
         cnt(kind,ib)=cnt(kind,ib)+1
         if (.not.(e.lt.1.0e300_WP)) then
            nan=nan+1
         else
            errm(kind,ib)=max(errm(kind,ib),e)
            if (maxval(abs(r0)).gt.0.0_WP) rel(ib)=max(rel(ib),maxval(abs(v0-r0))/maxval(abs(r0)))
            if (e.gt.wmax) wmax=e
         end if
      end do
      print '(/,a,i0,a,i0,a)','== R3a set J: function level, ',n,' draws (',nused,' used); scaled error of (I-phi1(-M))w and (I-exp(-M))w, scale = max|w|*max(1,max|N|/sigma)'
      print '(a)','   kinds: general (|delta|/sigma 1e-12..1, both signs), complex (omega up to 30 sigma), jordan (d2=0), switch (around d2=+-(1e-3 sigma)^2); max per sigma decade [1e-4 ..]'
      do kind=1,4
         write(*,'(3x,a,a,i8,a,18es9.1)') kname(kind),' n=',sum(cnt(kind,:)),'  ',errm(kind,:)
      end do
      ok=(wmax.lt.1.0e-12_WP).and.nan.eq.0
      print '(a,es10.3,a,i0,a,i0)','   max scaled error ',wmax,'   non-finite ',nan,'   draws with d2<0 ',nd2neg
      write(*,'(3x,a,18es9.1)') 'rel. error of (I-exp(-M))w (diagnostic, not a criterion), all kinds:     ',rel
      do ik=1,4
         if (maxval(errm(ik,:)).gt.1.0e-12_WP) print '(a,a,a,es10.3)','   kind ',kname(ik),' exceeds 1e-12: ',maxval(errm(ik,:))
      end do
      print '(a,l1)','VERDICT R3a set J (scaled error <1e-12, no NaN) pass=',ok
   end subroutine runJ

end program test_cf_closed3
