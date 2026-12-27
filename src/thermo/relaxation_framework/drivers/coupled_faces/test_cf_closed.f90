!> R2a: closed form of the frozen step (cf_closed) against the real(16) reference (cf_ref16), binned by the stiffness mu1; no EOS.
!> Sets A fixed volume, B coupled S-hat (eq. cf_cl_S), C near-degenerate, R exactly repeated eigenvalue, D1-D3 exotic. Usage: test_cf_closed [fault] [quick]
program test_cf_closed
   use precision, only: WP
   use cf_tools,  only: cf_closed,cf_mu,cf_ref16,cf_fixedV_step,cf_uscale,cf_fault
   implicit none
   integer, parameter :: NB=23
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
   print '(a,i0,a,i0,a)','##### R2a closed form vs real(16), planted fault index ',cf_fault,', ',nrun,' cases per set'
   allok=.true.
   call runset('A',nrun,ok); allok=allok.and.ok
   call runset('B',nrun,ok); allok=allok.and.ok
   call runset('C',nrun,ok); allok=allok.and.ok
   call runset('R',nrun,ok); allok=allok.and.ok
   call runset('D1',nrun,ok); allok=allok.and.ok
   call runset('D2',nrun,ok); allok=allok.and.ok
   call runset('D3',nrun,ok); allok=allok.and.ok
   print '(a,l1)','VERDICT R2a all sets pass=',allok

contains

   subroutine seed_rng()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=20261222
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

   !> Epsilon of eq. cf_cl_S: uniform in (0,0.99) or 1-10^U(-6,-1)
   real(WP) function drawe()
      if (unif(0.0_WP,1.0_WP).lt.0.5_WP) then
         drawe=unif(0.0_WP,0.99_WP)
      else
         drawe=1.0_WP-lunif(-6.0_WP,-1.0_WP)
      end if
   end function drawe

   !> Fixed-volume S-hat: a=1/C_l, d=1/C_g, b=c=0
   subroutine drawA(a,b,c,d,detS,Cl,Cg)
      real(WP), intent(out) :: a,b,c,d,detS,Cl,Cg
      Cl=lunif(-8.0_WP,4.0_WP); Cg=lunif(-8.0_WP,4.0_WP)
      a=1.0_WP/Cl; d=1.0_WP/Cg; b=0.0_WP; c=0.0_WP; detS=a*d
   end subroutine drawA

   !> Coupled S-hat from eqs. cf_cl_S and cf_SB_entries; Gamma_k derived from eps_k; ddet=|detS-(a*d-b*c)|/detS
   subroutine drawB(a,b,c,d,detS,Cl,Cg,Tl,Tg,ddet)
      real(WP), intent(in)  :: Tl,Tg
      real(WP), intent(out) :: a,b,c,d,detS,Cl,Cg,ddet
      real(WP) :: kl,kg,KMM,Vl,Vg,el,eg,Gl,Gg
      kl=lunif(2.0_WP,10.0_WP); kg=kl*lunif(-5.0_WP,5.0_WP)
      Vl=lunif(-4.0_WP,0.0_WP); Vg=lunif(-4.0_WP,0.0_WP)
      Cl=lunif(-2.0_WP,3.0_WP); Cg=lunif(-2.0_WP,3.0_WP)
      el=drawe(); eg=drawe()
      Gl=sqrt(el*Vl*kl*Vl/(Cl*Tl)); Gg=sqrt(eg*Vg*kg*Vg/(Cg*Tg))
      KMM=kl+kg
      a=(kg+kl*(1.0_WP-el))/(KMM*Cl)
      d=(kl+kg*(1.0_WP-eg))/(KMM*Cg)
      b=Gl*Tl*Gg/(Vl*Vg*KMM)
      c=b*Tg/Tl
      detS=(kl*(1.0_WP-el)+kg*(1.0_WP-eg))/(KMM*Cl*Cg)
      ddet=abs(detS-(a*d-b*c))/detS
   end subroutine drawB

   !> One case of a set: S-hat entries, det, rates (dt=1), temperatures; Cl,Cg only used by set A for the old methods
   subroutine draw(tag,a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,Cl,Cg,ddet,isA)
      character(len=*), intent(in)  :: tag
      real(WP), intent(out) :: a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,Cl,Cg,ddet
      logical,  intent(out) :: isA
      real(WP) :: xT,xl,xg,Cc,x,d1,d2,d3
      Tl0=unif(280.0_WP,400.0_WP); Tg0=unif(280.0_WP,400.0_WP); TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
      ddet=0.0_WP
      isA=.false.
      select case (tag)
      case ('A')
         isA=.true.
      case ('B')
      case ('C','R')
         Cc=lunif(-2.0_WP,3.0_WP); Cl=Cc; Cg=Cc
         x=lunif(-3.0_WP,6.0_WP)
         d1=0.0_WP; d2=0.0_WP; d3=0.0_WP
         if (tag.eq.'C') then
            d1=sgn()*lunif(-14.0_WP,-2.0_WP); d2=sgn()*lunif(-14.0_WP,-2.0_WP); d3=lunif(-14.0_WP,-2.0_WP)
         end if
         a=(1.0_WP+d1)/Cc; d=(1.0_WP+d2)/Cc; b=d3/Cc; c=b
         detS=a*d-b*c
         rBl=x*Cc; rBg=x*Cc
         rT=merge(0.0_WP,x*Cc,tag.eq.'R'.or.unif(0.0_WP,1.0_WP).lt.0.5_WP)
         return
      case default
         isA=(unif(0.0_WP,1.0_WP).lt.0.5_WP)
      end select
      if (isA) then
         call drawA(a,b,c,d,detS,Cl,Cg)
      else
         call drawB(a,b,c,d,detS,Cl,Cg,Tl0,Tg0,ddet)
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
   end subroutine draw

   subroutine runset(tag,n,ok)
      character(len=*), intent(in)  :: tag
      integer,          intent(in)  :: n
      logical,          intent(out) :: ok
      real(WP) :: errm(0:NB,3),a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,Cl,Cg,ddet,ddmax
      real(WP) :: Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg,r1,r2,rng,e,M(2,2),mu1,mu2,wmax,w(14)
      integer, parameter :: QP=selected_real_kind(30)
      real(WP) :: draw_tr,draw_disc,detQ
      integer :: i,ib,cnt(0:NB),nonf(0:NB,3),nan,nneg,first,imeth,nunst(2),nvalid
      logical :: isA,usedold
      errm=0.0_WP; cnt=0; nonf=0; nan=0; nneg=0; ddmax=0.0_WP; wmax=-1.0_WP; w=0.0_WP; nunst=0; nvalid=0
      do i=1,n
         call draw(tag,a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,Cl,Cg,ddet,isA)
         ddmax=max(ddmax,ddet)
         call cf_mu(a,b,c,d,detS,rT,rBl,rBg,1.0_WP,M,mu1,mu2)
         ! Draws whose matrix M=dt*S*L has a negative trace or a complex pair (not nonnegative real eigenvalues) are counted and left out
         draw_tr=M(1,1)+M(2,2)
         draw_disc=(M(1,1)-M(2,2))**2+4.0_WP*M(1,2)*M(2,1)
         if (draw_tr.lt.0.0_WP) then
            nunst(1)=nunst(1)+1
            cycle
         else if (draw_disc.lt.-1.0e-8_WP*draw_tr**2) then
            nunst(2)=nunst(2)+1
            cycle
         end if
         nvalid=nvalid+1
         if (.not.(mu2.ge.0.0_WP)) nneg=nneg+1
         if (mu1.gt.0.0_WP) then
            ib=max(0,min(NB,floor(log10(mu1))+9))
         else
            ib=0
         end if
         cnt(ib)=cnt(ib)+1
         call cf_ref16(a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,1.0_WP,r1,r2)
         rng=max(max(Tl0,Tg0),max(TBl,TBg))-min(min(Tl0,Tg0),min(TBl,TBg))
         rng=max(rng,1.0e-300_WP)
         call cf_closed(a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,1.0_WP,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
         e=max(abs(Tlm-r1),abs(Tgm-r2))/rng
         if (.not.(e.lt.1.0e300_WP)) then
            nonf(ib,1)=nonf(ib,1)+1; nan=nan+1
         else
            errm(ib,1)=max(errm(ib,1),e)
            if (ib.lt.NB.and.e.gt.wmax) then
               wmax=e; w=[a,b,c,d,detS,rT,rBl,rBg,mu1,mu2,Tl0,Tg0,TBl,TBg]
            end if
         end if
         if (isA.and.tag.eq.'A') then
            do imeth=2,3
               cf_uscale=(imeth.eq.3)
               call cf_fixedV_step(Cl,Cg,Tl0,Tg0,rT,rBl,rBg,TBl,TBg,1.0_WP,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
               e=max(abs(Tlm-r1),abs(Tgm-r2))/rng
               if (.not.(e.lt.1.0e300_WP)) then
                  nonf(ib,imeth)=nonf(ib,imeth)+1
               else
                  errm(ib,imeth)=max(errm(ib,imeth),e)
               end if
            end do
            cf_uscale=.false.
         else if (.not.isA) then
            ! Diagnostic: closed form with det S = a*d-b*c of the entries as given (real(16)), consistent with the reference
            detQ=real(real(a,QP)*real(d,QP)-real(b,QP)*real(c,QP),WP)
            call cf_closed(a,b,c,d,detQ,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,1.0_WP,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
            e=max(abs(Tlm-r1),abs(Tgm-r2))/rng
            if (e.lt.1.0e300_WP) errm(ib,2)=max(errm(ib,2),e)
         end if
      end do
      usedold=(tag.eq.'A')
      print '(/,a,a,a,i0,a)','== R2a set ',tag,': ',n,' cases; error=max|<T>-ref|/range{T0,TB}, binned by decade of mu1 (bin <1e-8 and >=1e14 at the ends), max per bin'
      select case (tag)
      case ('A'); print '(a)','   fixed volume: C_v 10^U(-8,4), r_Bk dt/C_vk and r_T dt/min(C_vl,C_vg) 10^U(-8,14), each off with prob 0.1; columns: closed | old class scaling | old uniform scaling (non-finite counts in brackets)'
      case ('B'); print '(a)','   coupled S-hat (eq. cf_cl_S), kappa_l 10^U(2,10), kappa_g/kappa_l 10^U(-5,5), eps_k U(0,0.99) or 1-10^U(-6,-1), C_v 10^U(-2,3), V 10^U(-4,0); rates as A'
      case ('C'); print '(a)','   near-degenerate: S=diag(1+d1,1+d2)/C + off-diagonal d3/C, d 10^U(-14,-2), r_Bl dt/C=r_Bg dt/C=x 10^U(-3,6), r_T=0 or x'
      case ('R'); print '(a)','   exactly repeated eigenvalue: S=I/C, r_T=0, r_Bl dt/C=r_Bg dt/C=x 10^U(-3,6) (mu1=mu2=x)'
      case ('D1'); print '(a)','   exchange only: r_Bl=r_Bg=0, S of set A or B at random'
      case ('D2'); print '(a)','   r_T=0, S of set A or B at random'
      case ('D3'); print '(a)','   all rates 0 (mean = T0), S of set A or B at random'
      end select
      if (tag.eq.'A') then
         print '(a)','   mu1 bin               cases   closed          old class       old uniform     [non-finite: closed, class, uniform]'
      else
         print '(a)','   mu1 bin               cases   closed          closed, detS=a*d-b*c in real(16) (diagnostic)   -     [non-finite: closed]'
      end if
      first=-1
      do ib=0,NB
         if (cnt(ib).eq.0) cycle
         if (first.lt.0.and.errm(ib,1).gt.1.0e-12_WP) first=ib
         if (ib.eq.0) then
            print '(a,i10,3es16.3,3i6)','   <1e-8       ',cnt(ib),errm(ib,:),nonf(ib,:)
         else if (ib.eq.NB) then
            print '(a,i10,3es16.3,3i6)','   >=1e14      ',cnt(ib),errm(ib,:),nonf(ib,:)
         else
            print '(a,es7.0,a,i10,3es16.3,3i6)','   [',10.0_WP**(ib-9),', x10)',cnt(ib),errm(ib,:),nonf(ib,:)
         end if
      end do
      ok=(maxval(errm(0:NB-1,1)).lt.1.0e-10_WP).and.nan.eq.0.and.nneg.eq.0
      print '(a,i0,a,i0,a,i0,a,i0,a)','   draws ',n,': valid (M has real nonnegative eigenvalues) ',nvalid,'; left out: negative trace of M ',nunst(1),', complex pair of M ',nunst(2),' (reference overflows on these)'
      print '(a,es10.3,a,es10.3)','   closed form: max error for mu1<1e14 ',maxval(errm(0:NB-1,1)),'   for mu1>=1e14 ',errm(NB,1)
      print '(a,es10.3,a,es10.3)','   closed form: max error for mu1<1 ',maxval(errm(0:8,1)),'   for mu1<1e4 ',maxval(errm(0:12,1))
      if (first.ge.0) then
         print '(a,i0)','   first bin where the closed-form error exceeds 1e-12: index ',first
      else
         print '(a)','   closed-form error below 1e-12 in every bin'
      end if
      print '(a,i0,a,i0)','   NaN/non-finite closed-form results ',nan,'   mu2<0 or NaN ',nneg
      if (tag.eq.'B'.or.tag(1:1).eq.'D') print '(a,es10.3)','   max relative difference of detS (eq. cf_cl_S) vs a*d-b*c over the coupled draws: ',ddmax
      if (wmax.ge.0.0_WP) then
         print '(a,es9.2,a)','   worst case (mu1<1e14), error ',wmax,' : a,b,c,d,detS,rT,rBl,rBg,mu1,mu2,T0l,T0g,TBl,TBg ='
         print '(7es13.4)',w
      end if
      print '(a,a,a,l1)','VERDICT R2a set ',tag,' (<1e-10 for mu1<1e14, no NaN, mu2>=0) pass=',ok
      if (usedold) print '(a,es10.3,a,es10.3)','   P1 comparison: old class-scaling max error mu1<1e14 ',maxval(errm(0:NB-1,2)),'   old uniform ',maxval(errm(0:NB-1,3))
   end subroutine runset

end program test_cf_closed
