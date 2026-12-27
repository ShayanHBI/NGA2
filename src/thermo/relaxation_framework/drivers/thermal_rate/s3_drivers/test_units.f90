!> U1: lr_exchange against a real(16) solve of eq. lr_heat; U2: lr_kface and lr_Hface against the formulas
program test_units
   use precision,       only: WP
   use heat_step_tools, only: lr_kface,lr_Hface,lr_exchange
   implicit none
   integer, parameter :: QP=selected_real_kind(30)
   integer, parameter :: NU=100000
   logical :: ok1,ok2

   call seed_rng()
   call u1(ok1)
   call u2(ok2)
   print '(/,a,l1)','VERDICT U1 pass=',ok1
   print '(a,l1)','VERDICT U2 pass=',ok2

contains

   subroutine seed_rng()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=20261217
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

   subroutine u1(ok)
      logical, intent(out) :: ok
      real(WP) :: Cl,Cg,HI,Tl,Tg,Q,Tlp,Tgp,Tmax,eT,eTs,rs,rss,rn,r1,r2,qrel,qrels,Tm,eh,s
      real(QP) :: x,y,det,Qq,q1,q2
      integer :: n
      eT=0.0_WP; eTs=0.0_WP; rs=0.0_WP; rss=0.0_WP; rn=0.0_WP; qrel=0.0_WP; qrels=0.0_WP
      do n=1,NU
         Cl=lunif(-8.0_WP,4.0_WP); Cg=lunif(-8.0_WP,4.0_WP); HI=lunif(-8.0_WP,14.0_WP)
         Tl=unif(0.0_WP,1.0_WP); Tg=unif(0.0_WP,1.0_WP)
         Tmax=max(abs(Tl),abs(Tg))
         Q=lr_exchange(Cl,Cg,Tl,Tg,HI)
         Tlp=Tl-Q/Cl; Tgp=Tg+Q/Cg
         ! Exact solve of (Cl+HI)x-HI y=Cl Tl, -HI x+(Cg+HI)y=Cg Tg
         det=real(Cl,QP)*real(Cg,QP)+real(HI,QP)*(real(Cl,QP)+real(Cg,QP))
         x=(real(Cl,QP)*real(Tl,QP)*(real(Cg,QP)+real(HI,QP))+real(HI,QP)*real(Cg,QP)*real(Tg,QP))/det
         y=(real(Cg,QP)*real(Tg,QP)*(real(Cl,QP)+real(HI,QP))+real(HI,QP)*real(Cl,QP)*real(Tl,QP))/det
         s=HI*(1.0_WP/Cl+1.0_WP/Cg)
         ! Temperature accuracy
         eh=real(max(abs(real(Tlp,QP)-x),abs(real(Tgp,QP)-y)),WP)/Tmax
         eT=max(eT,eh)
         if (s.le.1.0e8_WP) eTs=max(eTs,eh)
         ! Residuals of the two lines of eq. lr_heat on the double-precision temperatures, normalized by C_k*max|T|
         q1=real(Cl,QP)*(real(Tlp,QP)-real(Tl,QP))+real(HI,QP)*(real(Tlp,QP)-real(Tgp,QP))
         q2=real(Cg,QP)*(real(Tgp,QP)-real(Tg,QP))-real(HI,QP)*(real(Tlp,QP)-real(Tgp,QP))
         r1=real(abs(q1),WP)/(Cl*Tmax); r2=real(abs(q2),WP)/(Cg*Tmax)
         rs=max(rs,r1,r2)
         rn=max(rn,real(abs(q1),WP)/((Cl+HI)*Tmax),real(abs(q2),WP)/((Cg+HI)*Tmax))
         if (s.le.1.0e8_WP) rss=max(rss,r1,r2)
         ! Exchanged heat
         Qq=real(HI,QP)*(x-y)
         if (Qq.ne.0.0_QP) then
            eh=real(abs(real(Q,QP)-Qq)/abs(Qq),WP)
            qrel=max(qrel,eh)
            if (s.le.1.0e8_WP) qrels=max(qrels,eh)
         end if
      end do
      ! HI=huge gives the C-weighted mean
      eh=0.0_WP
      do n=1,1000
         Cl=lunif(-8.0_WP,4.0_WP); Cg=lunif(-8.0_WP,4.0_WP)
         Tl=unif(0.0_WP,1.0_WP); Tg=unif(0.0_WP,1.0_WP)
         Q=lr_exchange(Cl,Cg,Tl,Tg,huge(1.0_WP))
         Tm=(Cl*Tl+Cg*Tg)/(Cl+Cg)
         eh=max(eh,abs(Tl-Q/Cl-Tm),abs(Tg+Q/Cg-Tm))
      end do
      print '(a)','== U1: lr_exchange vs real(16) solution of eq. lr_heat (1e5 draws, C in 1e-8..1e4, HI in 1e-8..1e14, T in U(0,1))'
      print '(a,es10.3,a,es10.3)','   max |T+_dp-T+_qp|/max|T|      all: ',eT,'   HI(1/Cl+1/Cg)<=1e8: ',eTs
      print '(a,es10.3,a,es10.3)','   max line residual/(C_k max|T|) all: ',rs,'   HI(1/Cl+1/Cg)<=1e8: ',rss
      print '(a,es10.3,a)','   max line residual/((C_k+HI) max|T|) (round-off floor of the stored T+): ',rn,'  (all)'
      print '(a,es10.3,a,es10.3)','   max |Q_dp-Q_qp|/|Q_qp|        all: ',qrel,'   HI(1/Cl+1/Cg)<=1e8: ',qrels
      print '(a,es10.3)','   HI=huge: max |T+ - C-weighted mean| (1000 draws): ',eh
      ok=eT.le.1.0e-13_WP.and.qrel.le.1.0e-9_WP.and.eh.le.1.0e-14_WP
   end subroutine u1

   subroutine u2(ok)
      logical, intent(out) :: ok
      real(WP) :: k1,k2,kf,H,Hr,dt,w,d,dx,C1,C2,ek,eH,fexp
      integer :: n,dim,nzero
      logical :: okz
      ek=0.0_WP; eH=0.0_WP
      do n=1,NU
         k1=lunif(-3.0_WP,3.0_WP); k2=lunif(-3.0_WP,3.0_WP)
         kf=lr_kface(k1,k2)
         ek=max(ek,abs(kf-2.0_WP*k1*k2/(k1+k2))/kf)
         dt=lunif(-6.0_WP,6.0_WP); w=unif(0.0_WP,1.0_WP); d=lunif(-3.0_WP,1.0_WP); dx=lunif(-1.0_WP,1.0_WP)
         C1=lunif(-6.0_WP,3.0_WP); C2=lunif(-6.0_WP,3.0_WP); dim=1+mod(n,3)
         H=lr_Hface(dt,kf,w,d,dx,C1,C2,dim)
         fexp=dt*kf*w/(d*dx)
         Hr=min(fexp,min(C1,C2)/(2.0_WP*real(dim,WP)))
         eH=max(eH,abs(H-Hr)/Hr)
      end do
      ! Zero cases and hand values
      nzero=0
      if (lr_kface(0.0_WP,1.0_WP).ne.0.0_WP) nzero=nzero+1
      if (lr_kface(2.0_WP,-1.0_WP).ne.0.0_WP) nzero=nzero+1
      if (lr_kface(0.0_WP,0.0_WP).ne.0.0_WP) nzero=nzero+1
      if (lr_Hface(1.0_WP,1.0_WP,0.0_WP,1.0_WP,1.0_WP,1.0_WP,1.0_WP,2).ne.0.0_WP) nzero=nzero+1
      if (lr_Hface(1.0_WP,1.0_WP,-0.5_WP,1.0_WP,1.0_WP,1.0_WP,1.0_WP,2).ne.0.0_WP) nzero=nzero+1
      if (lr_Hface(1.0_WP,1.0_WP,1.0_WP,1.0_WP,1.0_WP,0.0_WP,1.0_WP,2).ne.0.0_WP) nzero=nzero+1
      if (lr_Hface(1.0_WP,1.0_WP,1.0_WP,1.0_WP,1.0_WP,1.0_WP,-1.0_WP,2).ne.0.0_WP) nzero=nzero+1
      okz=nzero.eq.0
      ! Hand values: uncapped 0.2; capped by min(C)/(2 dim): C=(4,10) dim=2 -> 1; dim=3 -> 2/3
      if (abs(lr_Hface(0.1_WP,2.0_WP,0.5_WP,0.5_WP,1.0_WP,10.0_WP,10.0_WP,2)-0.2_WP).gt.1.0e-15_WP) okz=.false.
      if (abs(lr_Hface(10.0_WP,2.0_WP,0.5_WP,0.5_WP,1.0_WP,4.0_WP,10.0_WP,2)-1.0_WP).gt.1.0e-15_WP) okz=.false.
      if (abs(lr_Hface(10.0_WP,2.0_WP,0.5_WP,0.5_WP,1.0_WP,4.0_WP,10.0_WP,3)-4.0_WP/6.0_WP).gt.1.0e-15_WP) okz=.false.
      print '(/,a)','== U2: lr_kface, lr_Hface against the formulas (1e5 random draws, dim=1,2,3; zero cases; hand values)'
      print '(a,es10.3,a,es10.3,a,i0,a,l1)','   max rel err lr_kface: ',ek,'   lr_Hface: ',eH,'   zero-case failures: ',nzero,'   hand values ok: ',okz
      ok=ek.le.1.0e-14_WP.and.eH.le.1.0e-14_WP.and.okz
   end subroutine u2

end program test_units
