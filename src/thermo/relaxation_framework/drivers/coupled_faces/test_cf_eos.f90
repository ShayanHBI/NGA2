!> V0 entries of K^B and S^B against the EOS, V1(a) isolated cell vs the class, V3 small gas volume next to liquid, V4 stiffness and random states.
!> EOS of examples/gas_over_liq_drop. Usage: test_cf_eos [fault 0..5] [quick]
program test_cf_eos
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use thermorelax_class,              only: RELAX_OK
   use relax_igmix_sg_class,           only: Prelax,PTrelax
   use cf_tools,                     only: cf_KB,cf_SB,cf_fault,cf_metzler,cf_uscale
   use cf_eos,                         only: liq,gas,rl,cf_setup,unif,mkstate,cell_coefs,cf_cell_step,fv_cell_step,m5_cell_step,cellc,cfres,Tcrit
   implicit none
   real(WP), parameter :: hugeWP=huge(1.0_WP)
   character(len=16) :: arg
   logical :: quick

   cf_fault=0; quick=.false.
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   if (command_argument_count().ge.2) quick=.true.
   call cf_setup()
   print '(a,i0)','##### V0, V1(a), V3, V4 (EOS), planted fault index ',cf_fault
   call v0()
   call v1a()
   call v3(.false.)
   call v3(.true.)
   call v4(.false.)
   call v4(.true.)

contains

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   !> Phasic pressures and temperatures at the extensive state (V_l,U_l,V_g,U_g) of the cell with masses m_l and (m_v,m_a)
   subroutine ptvals(cc,Q,Vl,Ul,Vg,Ug,v)
      type(cellc), intent(in)  :: cc
      real(WP),    intent(in)  :: Q(8),Vl,Ul,Vg,Ug
      real(WP),    intent(out) :: v(4)
      real(WP) :: mg,y(2)
      mg=Q(2); y=[Q(8)/mg,1.0_WP-Q(8)/mg]
      v(1)=liq%get_p_from_rho_e(rho=Q(1)/Vl,e=Ul/Q(1),y=[1.0_WP])
      v(2)=gas%get_p_from_rho_e(rho=mg/Vg,e=Ug/mg,y=y)
      v(3)=liq%get_T_from_rho_e(rho=Q(1)/Vl,e=Ul/Q(1),y=[1.0_WP])
      v(4)=gas%get_T_from_rho_e(rho=mg/Vg,e=Ug/mg,y=y)
   end subroutine ptvals

   !> V0
   subroutine v0()
      integer, parameter :: NA=20000,NB=2000
      real(WP) :: VF,VFs,pl,pg,Tl,Tg,Yv,Q(8),Qs(8),pI,K(4,4),S(3,3),Kfd(4,4),Ksc(4,4),d(4),eps,vp(4),vm(4),da(4),tmp,Cp
      real(WP) :: e1,e1s,e2c,e2r,e3,e3c,e4,eclos,ST,Sk
      real(WP) :: m1,m1s,m2,m3,m3c,mclos
      integer :: n,cls,ier,ib,ia,nin,noos,nfail,nviol,nclass,ncls(3),nerr,kk
      type(cellc) :: cc
      real(WP) :: direc(4,4),epl,epg,rhs,wmax,wKan,wKfd,wV
      integer :: wrow,wcol,wcls
      logical :: ok
      wmax=0.0_WP; wrow=0; wcol=0; wcls=0; wKan=0.0_WP; wKfd=0.0_WP; wV=0.0_WP
      m1=0.0_WP; m1s=0.0_WP; m2=0.0_WP; m3=0.0_WP; m3c=0.0_WP; mclos=0.0_WP; nviol=0; nin=0; noos=0; nfail=0; nclass=0; ncls=0
      do n=1,NA+2*NB
         if (n.le.NA) then
            cls=1; VF=unif(0.05_WP,0.95_WP)
         else if (n.le.NA+NB) then
            cls=2; VF=1.0_WP-lunif(-5.0_WP,-1.0_WP)
         else
            cls=3; VF=lunif(-5.0_WP,-1.0_WP)
         end if
         pl=lunif(log10(3.0e4_WP),log10(3.0e6_WP)); pg=lunif(log10(3.0e4_WP),log10(3.0e6_WP))
         Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,600.0_WP); Yv=unif(0.0_WP,0.2_WP)
         call mkstate(VF,pl,pg,Tl,Tg,Yv,Q)
         call rl%apply(1.0_WP,VF,Q,0.0_WP,ier)
         if (ier.ne.RELAX_OK) then
            nfail=nfail+1
            cycle
         end if
         call cell_coefs(VF,Q,0.0_WP,cc,ier)
         if (ier.ne.RELAX_OK) then
            nfail=nfail+1
            cycle
         end if
         if (max(cc%Tl,cc%Tg).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         nin=nin+1; ncls(cls)=ncls(cls)+1
         ! (i) K^B at a general p_I against central differences of the EOS
         pI=cc%pl*unif(0.5_WP,1.5_WP)
         K=cf_KB(cc%pl,cc%pg,pI,0.0_WP,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
         direc(:,1)=[1.0_WP,-pI,-1.0_WP,pI]
         direc(:,2)=[0.0_WP,-1.0_WP,0.0_WP,1.0_WP]
         direc(:,3)=[0.0_WP,1.0_WP,0.0_WP,0.0_WP]
         direc(:,4)=[0.0_WP,0.0_WP,0.0_WP,1.0_WP]
         do kk=1,4
            ! Each phase is stepped by a relative 1e-6 of its own V and C_v*T along the direction (liquid and gas respond independently)
            epl=1.0e30_WP; epg=1.0e30_WP
            if (direc(1,kk).ne.0.0_WP) epl=min(epl,1.0e-6_WP*cc%Vl/abs(direc(1,kk)))
            if (direc(2,kk).ne.0.0_WP) epl=min(epl,1.0e-6_WP*cc%Cvl*cc%Tl/abs(direc(2,kk)))
            if (direc(3,kk).ne.0.0_WP) epg=min(epg,1.0e-6_WP*cc%Vg/abs(direc(3,kk)))
            if (direc(4,kk).ne.0.0_WP) epg=min(epg,1.0e-6_WP*cc%Cvg*cc%Tg/abs(direc(4,kk)))
            if (epl.gt.1.0e29_WP) epl=1.0_WP
            if (epg.gt.1.0e29_WP) epg=1.0_WP
            call ptvals(cc,Q,cc%Vl+epl*direc(1,kk),Q(3)+epl*direc(2,kk),cc%Vg+epg*direc(3,kk),Q(4)+epg*direc(4,kk),vp)
            call ptvals(cc,Q,cc%Vl-epl*direc(1,kk),Q(3)-epl*direc(2,kk),cc%Vg-epg*direc(3,kk),Q(4)-epg*direc(4,kk),vm)
            da(1)=(vp(1)-vm(1))/(2.0_WP*epl); da(3)=(vp(3)-vm(3))/(2.0_WP*epl)
            da(2)=(vp(2)-vm(2))/(2.0_WP*epg); da(4)=(vp(4)-vm(4))/(2.0_WP*epg)
            Kfd(1,kk)=da(2)-da(1); Kfd(2,kk)=da(4)-da(3); Kfd(3,kk)=da(3); Kfd(4,kk)=da(4)
            Ksc(1,kk)=abs(da(2))+abs(da(1)); Ksc(2,kk)=abs(da(4))+abs(da(3)); Ksc(3,kk)=abs(da(3)); Ksc(4,kk)=abs(da(4))
         end do
         e1=0.0_WP; e1s=0.0_WP
         do kk=1,4
            do ib=1,4
               if (K(ib,kk).eq.0.0_WP) cycle
               e1=max(e1,abs(Kfd(ib,kk)-K(ib,kk))/abs(K(ib,kk)))
               e1s=max(e1s,abs(Kfd(ib,kk)-K(ib,kk))/max(abs(K(ib,kk)),Ksc(ib,kk)))
               if (abs(Kfd(ib,kk)-K(ib,kk))/abs(K(ib,kk)).gt.wmax) then
                  wmax=abs(Kfd(ib,kk)-K(ib,kk))/abs(K(ib,kk)); wrow=ib; wcol=kk; wKan=K(ib,kk); wKfd=Kfd(ib,kk); wcls=cls; wV=VF
               end if
            end do
         end do
         m1=max(m1,e1); m1s=max(m1s,e1s)
         ! (ii) column T = column B_g - column B_l and row T = row B_g - row B_l
         e2c=0.0_WP; e2r=0.0_WP
         do ib=1,4
            rhs=K(ib,4)-K(ib,3)
            e2c=max(e2c,abs(K(ib,2)-rhs)/max(abs(K(ib,2)),abs(K(ib,4)),abs(K(ib,3))))
            rhs=K(4,ib)-K(3,ib)
            e2r=max(e2r,abs(K(2,ib)-rhs)/max(abs(K(2,ib)),abs(K(4,ib)),abs(K(3,ib))))
         end do
         m2=max(m2,e2c,e2r)
         ! (iii) at the restored state p_I=p_l: S^B_TT against S_T and against the class KT; entries against eq. cf_SB_entries
         K=cf_KB(cc%pl,cc%pg,cc%pl,0.0_WP,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
         S=cf_SB(K)
         ST=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg-(cc%Gl*cc%Tl/cc%Vl+cc%Gg*cc%Tg/cc%Vg)*(cc%Gl/cc%Vl+cc%Gg/cc%Vg)/(cc%Ksl/cc%Vl+cc%Ksg/cc%Vg)
         e3=abs(S(1,1)-ST)/abs(ST)
         VFs=VF; Qs=Q
         rl%R_T=1.0e-3_WP; rl%model=PTrelax
         call rl%apply(1.0_WP,VFs,Qs,0.0_WP,ier)
         rl%R_T=0.0_WP; rl%model=Prelax
         e3c=0.0_WP
         if (ier.eq.RELAX_OK) then
            e3c=abs(S(1,1)-rl%KT)/abs(rl%KT)
         else
            nclass=nclass+1
         end if
         m3=max(m3,e3); m3c=max(m3c,e3c)
         tmp=cc%Gl*cc%Tl/(cc%Vl**2*(cc%Ksl/cc%Vl+cc%Ksg/cc%Vg))
         eclos=abs(S(2,2)-(1.0_WP/cc%Cvl-cc%Gl*tmp))/abs(S(2,2))
         tmp=cc%Gg*cc%Tg/(cc%Vg**2*(cc%Ksl/cc%Vl+cc%Ksg/cc%Vg))
         eclos=max(eclos,abs(S(3,3)-(1.0_WP/cc%Cvg-cc%Gg*tmp))/abs(S(3,3)))
         tmp=cc%Gl*cc%Tl*cc%Gg/(cc%Vl*cc%Vg*(cc%Ksl/cc%Vl+cc%Ksg/cc%Vg))
         eclos=max(eclos,abs(S(2,3)-tmp)/abs(S(2,3)))
         tmp=cc%Gg*cc%Tg*cc%Gl/(cc%Vg*cc%Vl*(cc%Ksl/cc%Vl+cc%Ksg/cc%Vg))
         eclos=max(eclos,abs(S(3,2)-tmp)/abs(S(3,2)))
         mclos=max(mclos,eclos)
         ! (iv) 1/C_p <= S_BB <= 1/C_v, slack 1e-12 relative
         Sk=S(2,2)
         if (Sk.lt.(1.0_WP-1.0e-12_WP)/cc%Cpl.or.Sk.gt.(1.0_WP+1.0e-12_WP)/cc%Cvl) nviol=nviol+1
         Sk=S(3,3)
         if (Sk.lt.(1.0_WP-1.0e-12_WP)/cc%Cpg.or.Sk.gt.(1.0_WP+1.0e-12_WP)/cc%Cvg) nviol=nviol+1
      end do
      print '(/,a)','== V0 entries (EOS): 20000 states VF U(0.05,0.95) + 2000 gas fraction 1e-5..1e-1 + 2000 liquid fraction 1e-5..1e-1; p_l,p_g log-uniform 3e4..3e6, T_l U(280,400), T_g U(280,600), Y_v U(0,0.2), M restored by the class'
      print '(a,i0,a,i0,a,i0,a,3i7)','   in scope ',nin,'   out of scope (T>=647.096 K after restore) ',noos,'   class/EOS failures ',nfail,'   in scope by class (mid, gas-minor, liquid-minor): ',ncls
      print '(a,es10.3,a,es10.3)','   (i) K^B vs central FD (general p_I):  max rel. error per entry ',m1,'   scaled by the magnitudes of the two phasic terms ',m1s
      print '(a,i0,a,i0,a,i0,a,es11.3,a,es11.3,a,es10.3)','       worst entry: row ',wrow,' col ',wcol,' class ',wcls,'  K ',wKan,'  FD ',wKfd,'  VF ',wV
      print '(a,es10.3)','   (ii) column T-(B_g-B_l) and row T-(B_g-B_l) of K^B: max rel. ',m2
      print '(a,es10.3,a,es10.3,a,i0)','   (iii) S^B_TT vs S_T: ',m3,'   vs class KT: ',m3c,'   (class apply not OK: ',nclass
      print '(a,es10.3)','   S^B entries (T-T excluded) vs eq. cf_SB_entries: max rel. ',mclos
      print '(a,i0,a)','   (iv) violations of 1/C_p <= S_BB <= 1/C_v (1e-12 relative slack): ',nviol,' of 2*in-scope'
      ok=(m1.lt.1.0e-5_WP).and.(m2.lt.1.0e-12_WP).and.(max(m3,m3c).lt.1.0e-10_WP).and.(nviol.eq.0)
      print '(a,l1,a,l1,a,l1,a,l1,a,l1)','VERDICT V0 (i) ',m1.lt.1.0e-5_WP,' (ii) ',m2.lt.1.0e-12_WP,' (iii) ',max(m3,m3c).lt.1.0e-10_WP,' (iv) ',nviol.eq.0,'  all pass=',ok
   end subroutine v0

   !> V1(a): CF step with r_B=0 and I={M}, F={T} against the class apply, T6 state
   subroutine v1a()
      real(WP), parameter :: x(5)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP,1.0e8_WP]
      real(WP), parameter :: VF0=0.5_WP,p0=1.0e5_WP,Tl0=300.0_WP,Tg0=350.0_WP,Yv=0.02_WP
      real(WP) :: Q0(8),Q(8),Qc(8),VF,VFc,rT,Kt,dev,dmax
      type(cellc) :: cc
      type(cfres) :: res
      integer :: i,k,ier
      logical :: ok
      call mkstate(VF0,p0,p0,Tl0,Tg0,Yv,Q0)
      call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
      Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
      print '(/,a)','== V1(a) isolated cell VF=0.5, p=1e5 Pa, T_l=300 K, T_g=350 K, Y_v=0.02, r_B=0, I={M}, F={T}: CF step vs class apply (R_M=huge, R_T=r_T, R_C=0), dt=1'
      print '(a)','   dt/tau_T^V   max rel. state difference (VF,Q1..Q4)   ierr CF   ierr class   T_l(CF)-T_l(class) [K]'
      dmax=0.0_WP
      do i=1,5
         rT=x(i)/Kt
         Q=Q0; VF=VF0
         call cf_cell_step(VF,Q,0.0_WP,rT,0.0_WP,0.0_WP,Tl0,Tg0,1.0_WP,res)
         Qc=Q0; VFc=VF0
         rl%R_T=rT; rl%model=PTrelax
         call rl%apply(1.0_WP,VFc,Qc,0.0_WP,ier)
         rl%R_T=0.0_WP; rl%model=Prelax
         dev=abs(VF-VFc)/abs(VFc)
         do k=1,4
            dev=max(dev,abs(Q(k)-Qc(k))/abs(Qc(k)))
         end do
         dmax=max(dmax,dev)
         print '(es12.1,es30.3,i10,i12,es26.3)',x(i),dev,res%ierr,ier,res%Tl-class_Tl(VFc,Qc)
      end do
      ok=dmax.lt.1.0e-12_WP
      print '(a,es10.3,a,l1)','   max over the five: ',dmax,'   VERDICT V1a (<1e-12) pass=',ok
   end subroutine v1a

   real(WP) function class_Tl(VF,Q)
      real(WP), intent(in) :: VF,Q(8)
      type(phasic_state) :: st
      integer :: ie
      call rl%get_state(VF,Q,0.0_WP,st,ie)
      class_Tl=st%Tl
   end function class_Tl

   !> Explicit-substep reference of the non-frozen system with M held (explicit face and exchange heats at the current T, then M restore)
   subroutine ref_run(VF,Q,rT,rBl,rBg,TBl,TBg,dt,nsub,Tl,Tg,ok)
      real(WP), intent(in)  :: VF,Q(8),rT,rBl,rBg,TBl,TBg,dt
      integer,  intent(in)  :: nsub
      real(WP), intent(out) :: Tl,Tg
      logical,  intent(out) :: ok
      real(WP) :: Qr(8),VFr,h,qBl,qBg,qT
      type(phasic_state) :: st
      integer :: s,ier
      Qr=Q; VFr=VF; h=dt/real(nsub,WP); ok=.true.
      do s=1,nsub
         call rl%get_state(VFr,Qr,0.0_WP,st,ier)
         qBl=rBl*h*(TBl-st%Tl); qBg=rBg*h*(TBg-st%Tg); qT=rT*h*(st%Tl-st%Tg)
         Qr(3)=Qr(3)+qBl-qT
         Qr(4)=Qr(4)+qBg+qT
         call rl%relax_M(VFr,Qr,0.0_WP,ier)
         if (ier.ne.RELAX_OK) then
            ok=.false.
            exit
         end if
      end do
      call rl%get_state(VFr,Qr,0.0_WP,st,ier)
      Tl=st%Tl; Tg=st%Tg
   end subroutine ref_run

   !> V3: one interfacial cell with a small gas volume, CF and FV+M against the explicit-substep reference
   subroutine v3(usc)
      logical, intent(in) :: usc
      real(WP), parameter :: af(5)=[1.0e-1_WP,1.0e-2_WP,1.0e-3_WP,1.0e-4_WP,1.0e-5_WP]
      real(WP), parameter :: xg(4)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP],yT(3)=[1.0e-2_WP,1.0_WP,1.0e4_WP]
      real(WP), parameter :: p0=1.0e5_WP,T0=300.0_WP,Yv=0.02_WP,TBl=300.0_WP,TBg=350.0_WP,dt=1.0_WP
      real(WP) :: Q0(8),Q(8),VF0,VF,rT,rBl,rBg,Kt,Tl4,Tg4,Tl5,Tg5,Tlo,Thi,exC,exF,Rtl,Rtg
      type(cellc) :: cc
      type(cfres) :: rc,rf
      integer :: ia,ig,iy,ier,nmetf,ncase,nbadC,nbadF
      logical :: ok4,ok5
      integer, save :: nrefbad=0
      real(WP) :: maxdC,maxdF,maxexC,maxexF,maxref,maxEC,maxEF,maxdp
      real(WP), save :: refTl(5,4,3),refTg(5,4,3),refdl(5,4,3),refdg(5,4,3)
      logical, save :: refdone=.false.
      cf_uscale=usc
      nmetf=0; ncase=0; nbadC=0; nbadF=0; maxdC=0.0_WP; maxdF=0.0_WP; maxexC=0.0_WP; maxexF=0.0_WP; maxref=0.0_WP; maxEC=0.0_WP; maxEF=0.0_WP; maxdp=0.0_WP
      print '(/,a)','== V3 small gas volume next to liquid (M instantaneous): p=1e5 Pa, T_l=T_g=300 K, Y_v=0.02, T^B_l=300 K, T^B_g=350 K, r_Bl*dt/C_vl=1e-2, dt=1'
      if (usc) then
         print '(a)','   scaling of the augmented matrix: DIAGNOSTIC uniform max|F| (not the class)'
      else
         print '(a)','   scaling of the augmented matrix: class (|F_k| per row), verbatim'
      end if
      print '(a)','   x_g=r_Bg*dt/C_vg, y=dt/tau_T^V. ref = explicit substeps with M held, ref(1e5); dref = ref(1e4)-ref(1e5). CF/FV = deviation from ref(1e5) [K]; ex = excess over [300,350] K'
      print '(a)','   a_gas  x_g   y     | ref T_l  ref T_g  dref T_l  dref T_g | CF: dT_l     dT_g       ex      metz ierr | FV+M: dT_l     dT_g       ex     ierr'
      do ia=1,5
         do ig=1,4
            do iy=1,3
               VF0=1.0_WP-af(ia)
               call mkstate(VF0,p0,p0,T0,T0,Yv,Q0)
               call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
               Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
               rT=yT(iy)/(dt*Kt); rBl=1.0e-2_WP*cc%Cvl/dt; rBg=xg(ig)*cc%Cvg/dt
               VF=VF0; Q=Q0
               call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rc)
               VF=VF0; Q=Q0
               call fv_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rf)
               if (.not.refdone) then
                  call ref_run(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,10000,Tl4,Tg4,ok4)
                  call ref_run(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,100000,Tl5,Tg5,ok5)
                  if (.not.(ok4.and.ok5)) nrefbad=nrefbad+1
                  refTl(ia,ig,iy)=Tl5; refTg(ia,ig,iy)=Tg5; refdl(ia,ig,iy)=Tl4-Tl5; refdg(ia,ig,iy)=Tg4-Tg5
               end if
               Tl5=refTl(ia,ig,iy); Tg5=refTg(ia,ig,iy); Tl4=Tl5+refdl(ia,ig,iy); Tg4=Tg5+refdg(ia,ig,iy)
               Tlo=min(T0,TBl,TBg); Thi=max(T0,TBl,TBg)
               exC=max(0.0_WP,Tlo-rc%Tl,rc%Tl-Thi,Tlo-rc%Tg,rc%Tg-Thi)
               exF=max(0.0_WP,Tlo-rf%Tl,rf%Tl-Thi,Tlo-rf%Tg,rf%Tg-Thi)
               ncase=ncase+1
               if (.not.rc%metz) nmetf=nmetf+1
               if (rc%ierr.ne.0) nbadC=nbadC+1
               if (rf%ierr.ne.0) nbadF=nbadF+1
               if (rc%ierr.eq.0) then
                  maxdC=max(maxdC,abs(rc%Tl-Tl5),abs(rc%Tg-Tg5)); maxexC=max(maxexC,exC); maxEC=max(maxEC,rc%Eerr); maxdp=max(maxdp,rc%dp)
               end if
               if (rf%ierr.eq.0) then
                  maxdF=max(maxdF,abs(rf%Tl-Tl5),abs(rf%Tg-Tg5)); maxexF=max(maxexF,exF); maxEF=max(maxEF,rf%Eerr)
               end if
               maxref=max(maxref,abs(Tl4-Tl5),abs(Tg4-Tg5))
               Rtl=Tl5; Rtg=Tg5
               print '(es7.0,es7.0,es7.0,a,2f9.3,2es10.2,a,2es11.3,es9.1,l3,i4,a,2es11.3,es9.1,i4)',af(ia),xg(ig),yT(iy),' |',Rtl,Rtg,Tl4-Tl5,Tg4-Tg5,' |', &
               &   rc%Tl-Tl5,rc%Tg-Tg5,exC,rc%metz,rc%ierr,' |',rf%Tl-Tl5,rf%Tg-Tg5,exF,rf%ierr
            end do
         end do
      end do
      refdone=.true.
      cf_uscale=.false.
      print '(a,i0,a,i0,a,i0,a,i0,a,i0)','   cases ',ncase,'   cf_metzler false in ',nmetf,'   CF ierr/=0 in ',nbadC,'   FV+M ierr/=0 in ',nbadF,'   reference runs with a failed M restore ',nrefbad
      print '(a,es10.3,a,es10.3,a,es10.3)','   max |ref(1e4)-ref(1e5)| [K] ',maxref,'   max |CF-ref| ',maxdC,'   max |FV+M-ref| ',maxdF
      print '(a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,es10.3)','   max excess over the range [K]: CF ',maxexC,'  FV+M ',maxexF,'   max energy error CF ',maxEC,' FV+M ',maxEF,'   max |p_l-p_g|/p CF ',maxdp
   end subroutine v3

   !> V4: random faces on the V1(a) state (a) and on 240000 random states (b); CF against M5 part A + M restore
   subroutine v4(usc)
      logical, intent(in) :: usc
      cf_uscale=usc
      if (usc) then
         print '(/,a)','##### V4 with the DIAGNOSTIC uniform max|F| scaling of the augmented matrix (not the class)'
      else
         print '(/,a)','##### V4 with the class scaling |F_k| per row (verbatim)'
      end if
      call v4run('a',20000)
      call v4run('b',merge(24000,240000,quick))
      cf_uscale=.false.
   end subroutine v4

   subroutine v4run(tag,ns)
      character(len=1), intent(in) :: tag
      integer,          intent(in) :: ns
      real(WP) :: VF,VF0,pl,pg,Tl,Tg,Yv,Q0(8),Q(8),Kt,rT,rBl,rBg,TBl,TBg,xdt,xl,xg,ex,Tlo,Thi,Tl00,Tg00
      type(cellc) :: cc
      type(cfres) :: rc,rm
      integer :: n,ier,m,nerr(2,0:21),noos,nin,nmet,nmetT(2),nex(2),nexm(2),k,nfp,nsub,nsubf(2),nsubx(2)
      real(WP) :: msubx(2)
      real(WP) :: maxE(2),maxex(2),maxexm(2)
      real(WP), parameter :: dt=1.0_WP
      nsub=0; nsubf=0; nsubx=0; msubx=0.0_WP
      nfp=0; nerr=0; noos=0; nin=0; nmet=0; nmetT=0; nex=0; nexm=0; maxE=0.0_WP; maxex=0.0_WP; maxexm=0.0_WP
      do n=1,ns
         if (tag.eq.'a') then
            VF0=0.5_WP; pl=1.0e5_WP; pg=1.0e5_WP; Tl=300.0_WP; Tg=350.0_WP; Yv=0.02_WP; xdt=lunif(-2.0_WP,8.0_WP)
         else
            VF0=unif(0.05_WP,0.95_WP)
            pl=lunif(log10(3.0e4_WP),log10(3.0e6_WP)); pg=lunif(log10(3.0e4_WP),log10(3.0e6_WP))
            Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,700.0_WP); Yv=unif(0.0_WP,0.2_WP); xdt=lunif(-3.0_WP,8.0_WP)
         end if
         xl=lunif(-2.0_WP,4.0_WP); xg=lunif(-2.0_WP,4.0_WP); TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
         if (tag.eq.'a') then
            xl=lunif(-2.0_WP,4.0_WP); xg=lunif(-2.0_WP,4.0_WP)
         end if
         call mkstate(VF0,pl,pg,Tl,Tg,Yv,Q0)
         if (max(Tl,Tg).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
         if (ier.ne.RELAX_OK) then
            noos=noos+1
            cycle
         end if
         Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
         rT=xdt/(dt*Kt)
         ! rates from the heat capacities of the cell as drawn (the capacities change by < 1e-3 relative in the M restore of a single cell)
         rBl=xl*cc%Cvl/dt; rBg=xg*cc%Cvg/dt
         Q=Q0; VF=VF0
         call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rc)
         Q=Q0; VF=VF0
         call m5_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rm)
         if (rc%ierr.eq.0.and.max(rc%Tl0,rc%Tg0).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         nin=nin+1
         if (rc%ierr.ne.0.and.nfp.lt.4) then
            nfp=nfp+1
            print '(a,i0,a,es9.2,a,2es10.3,a,2f8.2,a,3es9.2,a,2f8.2,a,es9.2,a,es9.2)','   CF failure ierr=',rc%ierr,'  VF ',VF0,'  p_l,p_g ',pl,pg,'  T_l,T_g ',Tl,Tg,'  x_l,x_g,dt/tau ',xl,xg,xdt,'  T^B ',TBl,TBg,'  C_vl/C_vg ',cc%Cvl/cc%Cvg
            nfp=nfp+0
         end if
         nerr(1,min(rc%ierr,21))=nerr(1,min(rc%ierr,21))+1
         nerr(2,min(rm%ierr,21))=nerr(2,min(rm%ierr,21))+1
         ! Subset consistent with the face caps (sum of H over the faces of a phase <= C_pure/(2 dim)*2 dim): x_l*alpha_l<=1, x_g*alpha_g<=1
         if (xl*VF0.le.1.0_WP.and.xg*(1.0_WP-VF0).le.1.0_WP) then
            nsub=nsub+1
            if (rc%ierr.ne.0) nsubf(1)=nsubf(1)+1
            if (rm%ierr.ne.0) nsubf(2)=nsubf(2)+1
            if (rc%ierr.eq.0) then
               Tlo=min(rc%Tl0,rc%Tg0,TBl,TBg); Thi=max(rc%Tl0,rc%Tg0,TBl,TBg)
               ex=max(0.0_WP,Tlo-rc%Tl,rc%Tl-Thi,Tlo-rc%Tg,rc%Tg-Thi)
               if (ex.gt.1.0e-3_WP) nsubx(1)=nsubx(1)+1
               msubx(1)=max(msubx(1),ex)
            end if
            if (rm%ierr.eq.0) then
               Tlo=min(rm%Tl0,rm%Tg0,TBl,TBg); Thi=max(rm%Tl0,rm%Tg0,TBl,TBg)
               ex=max(0.0_WP,Tlo-rm%Tl,rm%Tl-Thi,Tlo-rm%Tg,rm%Tg-Thi)
               if (ex.gt.1.0e-3_WP) nsubx(2)=nsubx(2)+1
               msubx(2)=max(msubx(2),ex)
            end if
         end if
         if (rc%ierr.eq.0) then
            Tl00=rc%Tl0; Tg00=rc%Tg0
            Tlo=min(Tl00,Tg00,TBl,TBg); Thi=max(Tl00,Tg00,TBl,TBg)
            ex=max(0.0_WP,Tlo-rc%Tl,rc%Tl-Thi,Tlo-rc%Tg,rc%Tg-Thi)
            maxE(1)=max(maxE(1),rc%Eerr); maxex(1)=max(maxex(1),ex)
            if (ex.gt.1.0e-3_WP) nex(1)=nex(1)+1
            nmet=nmet+1
            if (rc%metz) nmetT(1)=nmetT(1)+1
            if (ex.gt.1.0e-3_WP.and..not.rc%metz) nmetT(2)=nmetT(2)+1
         end if
         if (rm%ierr.eq.0) then
            Tl00=rm%Tl0; Tg00=rm%Tg0
            Tlo=min(Tl00,Tg00,TBl,TBg); Thi=max(Tl00,Tg00,TBl,TBg)
            ex=max(0.0_WP,Tlo-rm%Tl,rm%Tl-Thi,Tlo-rm%Tg,rm%Tg-Thi)
            maxE(2)=max(maxE(2),rm%Eerr); maxex(2)=max(maxex(2),ex)
            if (ex.gt.1.0e-3_WP) nex(2)=nex(2)+1
         end if
      end do
      if (tag.eq.'a') then
         print '(/,a,i0,a)','== V4(a) T6 state with random faces: r_Bk*dt/C_vk 10^U(-2,4), T^B_k U(280,400), dt/tau_T^V 10^U(-2,8); ',ns,' draws'
      else
         print '(/,a,i0,a)','== V4(b) random states (VF U(0.05,0.95), p_l,p_g log-uniform 3e4..3e6, T_l U(280,400), T_g U(280,700), Y_v U(0,0.2), dt/tau 10^U(-3,8)) with random faces; ',ns,' draws'
      end if
      print '(a,i0,a,i0)','   out of scope (a phase T>=647.096 K at the start or after the first restore) or no start coefficients: ',noos,'   in scope: ',nin
      print '(a,9i8,a,i0)','   ierr counts CF  codes 0..8: ',(nerr(1,k),k=0,8),'   other ',sum(nerr(1,9:21))
      print '(a,9i8,a,i0)','   ierr counts M5  codes 0..8: ',(nerr(2,k),k=0,8),'   other ',sum(nerr(2,9:21))
      print '(a,es10.3,a,es10.3,a,f9.5)','   max relative energy error: CF ',maxE(1),'  M5 ',maxE(2),'   fraction with cf_metzler true (CF, ierr=0): ',real(nmetT(1),WP)/real(max(nmet,1),WP)
      print '(a,i0,a,es10.3,a,i0,a,es10.3,a,i0)','   range excess > 1e-3 K: CF ',nex(1),' (max ',maxex(1),')   M5 ',nex(2),' (max ',maxex(2),')   CF excess>1e-3 K with cf_metzler false: ',nmetT(2)
      print '(a,i0,a,i0,a,i0,a,i0,a,es9.2,a,i0,a,es9.2,a)','   cap-consistent subset (x_l*alpha_l<=1, x_g*alpha_g<=1): ',nsub,' states; ierr/=0 CF ',nsubf(1),' M5 ',nsubf(2),'; excess>1e-3 K CF ',nsubx(1),' (max ',msubx(1),') M5 ',nsubx(2),' (max ',msubx(2),')'
   end subroutine v4run

end program test_cf_eos
