!> EOS of examples/gas_over_liq_drop (setup as ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/test_eos.f90) and one-cell steps: CF (eq. cf_step), FV+M, M5 part A + M
module cf_eos
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   use cf_tools,                              only: cf_KB,cf_SB,cf_phi1,cf_fixedV_step,cf_metzler,cf_m5_partA,cf_closed
   implicit none
   private

   public :: liq,gas,rl,cf_setup,unif,mkstate,cell_coefs,cf_cell_step,fv_cell_step,m5_cell_step,cellc,cfres,Tcrit,cf_cell_step_cl,cf_cell_step_cl3
   public :: cf_setup_case,cf_cell_coefs5,cf_cell_step_cl5

   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP
   type(nasg),  target, save :: liq
   type(igmix), target, save :: gas
   type(relax_igmix_nasg_max_ent_finite), target, save :: rl

   !> Coefficients of a cell at its state (per unit cell volume): volumes, pressures, temperatures, Gruneisen, C_v, K_s, C_p
   type :: cellc
      real(WP) :: Vl,Vg,pl,pg,Tl,Tg,Gl,Gg,Cvl,Cvg,Ksl,Ksg,Cpl,Cpg,E
      real(WP) :: rhol,el,rhog,eg,Yv
   end type cellc

   !> Result of a one-cell step
   type :: cfres
      real(WP) :: Tl,Tg,Tlm,Tgm,dUT,dUBl,dUBg,dp,Eerr,Tl0,Tg0
      logical  :: metz
      integer  :: ierr
   end type cfres

contains

   !> EOS and relaxation object of examples/gas_over_liq_drop; fixed seed
   subroutine cf_setup()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=424242
      call random_seed(put=seed)
      call gas%initialize(gamma=[1.4963_WP,1.1_WP],cv=[929.06_WP,1623.38_WP],q=[2.1442e6_WP,0.0_WP],qp=[1.9413e4_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call liq%initialize(gamma=1.05183_WP,pinf=5.9319e7_WP,b=0.0_WP,cv=3821.2_WP,q=-1.1711e6_WP,qp=0.0_WP,name='liquid')
      liq%brhomax=1.0e10_WP
      call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
      rl%model=Prelax
      rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
      rl%relax_near_pure=.true.
   end subroutine cf_setup

   real(WP) function unif(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: r
      call random_number(r)
      unif=a+(b-a)*r
   end function unif

   !> Two-phase cell from phasic (p,T), volume fraction and vapor mass fraction (Q as of amrmpcomp, per unit cell volume)
   subroutine mkstate(VF,pl,pg,Tl,Tg,Yv,Q)
      real(WP), intent(in)  :: VF,pl,pg,Tl,Tg,Yv
      real(WP), intent(out) :: Q(8)
      Q=0.0_WP
      Q(1)=VF*liq%get_rho_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      Q(3)=VF*liq%get_rhoe_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      Q(2)=(1.0_WP-VF)*gas%get_rho_from_p_T(p=pg,T=Tg,y=[Yv,1.0_WP-Yv])
      Q(4)=(1.0_WP-VF)*gas%get_rhoe_from_p_T(p=pg,T=Tg,y=[Yv,1.0_WP-Yv])
      Q(8)=Yv*Q(2)
   end subroutine mkstate

   !> Coefficients of the cell from the material API (Gamma, K_s=rho c^2, C_v=m c_v, C_p=m c_p)
   subroutine cell_coefs(VF,Q,Pjump,cc,ierr)
      real(WP),      intent(in)  :: VF,Q(8),Pjump
      type(cellc),   intent(out) :: cc
      integer,       intent(out) :: ierr
      type(phasic_state) :: st
      real(WP) :: mg,y(2),cvg
      cc%Vl=0.0_WP
      call rl%get_state(VF,Q,Pjump,st,ierr)
      if (ierr.ne.RELAX_OK) return
      cc%Vl=st%Vl; cc%Vg=st%Vg; cc%pl=st%pl; cc%pg=st%pg; cc%Tl=st%Tl; cc%Tg=st%Tg
      cc%rhol=st%ml/st%Vl; cc%el=st%El/st%ml
      cc%Gl=liq%get_gruneisen_from_rho_e(rho=cc%rhol,e=cc%el,y=[1.0_WP])
      cc%Ksl=cc%rhol*st%cl**2
      cc%Cvl=st%ml*liq%get_cv_from_rho_e(rho=cc%rhol,e=cc%el,y=[1.0_WP])
      cc%Cpl=cc%Cvl*liq%gamma
      mg=st%mv+st%ma
      y=[st%mv/mg,st%ma/mg]
      cc%Yv=y(1)
      cc%rhog=mg/st%Vg; cc%eg=st%Eg/mg
      cc%Gg=gas%get_gruneisen_from_rho_e(rho=cc%rhog,e=cc%eg,y=y)
      cc%Ksg=cc%rhog*st%cg**2
      cvg=st%mv*gas%cv(1)+st%ma*gas%cv(2)
      cc%Cvg=mg*gas%get_cv_from_rho_e(rho=cc%rhog,e=cc%eg,y=y)
      cc%Cpg=st%mv*gas%cp(1)+st%ma*gas%cp(2)
      cc%E=st%El+st%Eg
      if (abs(cc%Cvg-cvg).gt.1.0e-10_WP*cvg) ierr=-1
   end subroutine cell_coefs

   !> Final state of a step: temperatures, pressure gap, energy error against the heat received through the faces
   subroutine finish(VF,Q,Pjump,E0,dUface,res)
      real(WP),   intent(in)    :: VF,Q(8),Pjump,E0,dUface
      type(cfres), intent(inout) :: res
      type(phasic_state) :: st
      integer :: ie
      call rl%get_state(VF,Q,Pjump,st,ie)
      if (ie.ne.RELAX_OK) then
         res%ierr=ie
         return
      end if
      res%Tl=st%Tl; res%Tg=st%Tg
      res%dp=abs(st%pl-st%pg-Pjump)/max(st%pl,st%pg)
      res%Eerr=abs((Q(3)+Q(4))-E0-dUface)/(abs(Q(3))+abs(Q(4)))
   end subroutine finish

   !> CF: restore M, frozen step of {T,B_l,B_g} with S^B (eq. cf_step), update by eq. update_frozen with the B heats, restore M
   subroutine cf_cell_step(VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,res)
      real(WP),    intent(inout) :: VF,Q(8)
      real(WP),    intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      type(cfres), intent(out)   :: res
      type(cellc) :: cc
      real(WP) :: K(4,4),S(3,3),F(3),R(3),dxF(3),Fm(3),dV,pI,E0,VF0,Q0(8)
      integer :: ierr
      res=cfres(0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,.false.,0)
      VF0=VF; Q0=Q
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call cell_coefs(VF,Q,Pjump,cc,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=abs(ierr)+20; VF=VF0; Q=Q0; return; end if
      res%Tl0=cc%Tl; res%Tg0=cc%Tg
      pI=cc%pl
      E0=Q(3)+Q(4)
      K=cf_KB(cc%pl,cc%pg,pI,Pjump,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
      S=cf_SB(K)
      R=[rT,rBl,rBg]
      F=[cc%Tl-cc%Tg,TBl-cc%Tl,TBg-cc%Tg]
      res%metz=cf_metzler(S,rT,rBl,rBg)
      dxF=cf_phi1(3,S,R,dt,F)
      res%dUT=dxF(1); res%dUBl=dxF(2); res%dUBg=dxF(3)
      dV=-(K(1,2)*dxF(1)+K(1,3)*dxF(2)+K(1,4)*dxF(3))/K(1,1)
      VF=VF+dV
      Q(3)=Q(3)-pI*dV-dxF(1)+dxF(2)
      Q(4)=Q(4)+(pI-Pjump)*dV+dxF(1)+dxF(3)
      Fm=0.0_WP
      call mean_forces(S,R,dt,F,Fm)
      res%Tlm=TBl-Fm(2); res%Tgm=TBg-Fm(3)
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call rl%admissible(VF,Q,Pjump,ierr)
      res%ierr=ierr
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call finish(VF,Q,Pjump,E0,dxF(2)+dxF(3),res)
   end subroutine cf_cell_step

   !> CF with the closed form of eqs. cf_cl_* in place of the 3x3 phi1 step (a,d of eq. cf_cl_S, b,c of S^B, det S of eq. cf_cl_S); nsub equal
   !> sub-steps (default 1); novol: the heats are applied, the volume change of eq. cf_step is not (the M restore sets the volumes)
   subroutine cf_cell_step_cl(VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,res,nsub,novol)
      real(WP),    intent(inout) :: VF,Q(8)
      real(WP),    intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      type(cfres), intent(out)   :: res
      integer,     intent(in), optional :: nsub
      logical,     intent(in), optional :: novol
      type(cellc) :: cc
      real(WP) :: K(4,4),S(3,3),dV,pI,E0,VF0,Q0(8),h,kl,kg,KMM,el,eg,a,b,c,d,detS
      real(WP) :: Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg,sUT,sUBl,sUBg,sTlm,sTgm
      integer :: ierr,ns,is
      logical :: nov
      ns=1; nov=.false.
      if (present(nsub)) ns=nsub
      if (present(novol)) nov=novol
      res=cfres(0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,.false.,0)
      VF0=VF; Q0=Q; h=dt/real(ns,WP)
      sUT=0.0_WP; sUBl=0.0_WP; sUBg=0.0_WP; sTlm=0.0_WP; sTgm=0.0_WP; E0=0.0_WP
      do is=1,ns
         call rl%relax_M(VF,Q,Pjump,ierr)
         if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
         call cell_coefs(VF,Q,Pjump,cc,ierr)
         if (ierr.ne.RELAX_OK) then; res%ierr=abs(ierr)+20; VF=VF0; Q=Q0; return; end if
         pI=cc%pl
         K=cf_KB(cc%pl,cc%pg,pI,Pjump,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
         S=cf_SB(K)
         kl=cc%Ksl/cc%Vl; kg=cc%Ksg/cc%Vg; KMM=kl+kg
         el=cc%Gl**2*cc%Cvl*cc%Tl/(cc%Vl*cc%Ksl); eg=cc%Gg**2*cc%Cvg*cc%Tg/(cc%Vg*cc%Ksg)
         a=(kg+kl*(1.0_WP-el))/(KMM*cc%Cvl)
         d=(kl+kg*(1.0_WP-eg))/(KMM*cc%Cvg)
         detS=(kl*(1.0_WP-el)+kg*(1.0_WP-eg))/(KMM*cc%Cvl*cc%Cvg)
         b=S(2,3); c=S(3,2)
         if (is.eq.1) then
            res%Tl0=cc%Tl; res%Tg0=cc%Tg; E0=Q(3)+Q(4)
            res%metz=cf_metzler(S,rT,rBl,rBg)
         end if
         call cf_closed(a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,cc%Tl,cc%Tg,h,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
         dV=0.0_WP
         if (.not.nov) dV=-(K(1,2)*dUT+K(1,3)*dUBl+K(1,4)*dUBg)/K(1,1)
         VF=VF+dV
         Q(3)=Q(3)-pI*dV-dUT+dUBl
         Q(4)=Q(4)+(pI-Pjump)*dV+dUT+dUBg
         sUT=sUT+dUT; sUBl=sUBl+dUBl; sUBg=sUBg+dUBg; sTlm=sTlm+Tlm; sTgm=sTgm+Tgm
      end do
      res%dUT=sUT; res%dUBl=sUBl; res%dUBg=sUBg
      res%Tlm=sTlm/real(ns,WP); res%Tgm=sTgm/real(ns,WP)
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call rl%admissible(VF,Q,Pjump,ierr)
      res%ierr=ierr
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call finish(VF,Q,Pjump,E0,sUBl+sUBg,res)
   end subroutine cf_cell_step_cl

   !> CF with the unified closed form cf_closed2: net heats Q_l,Q_g of the step, volume change from K_{M,B_l}Q_l+K_{M,B_g}Q_g, conservation residual
   !> (face heats minus Q_l+Q_g) added to the phase of smaller S^B_kk; no exchange heat. d2o: d2=N11^2+N12*N21 of the step (diagnostic)
   subroutine cf_cell_step_cl3(VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,res,d2o)
      use cf_tools, only: cf_closed2
      real(WP),    intent(inout) :: VF,Q(8)
      real(WP),    intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      type(cfres), intent(out)   :: res
      real(WP),    intent(out), optional :: d2o
      type(cellc) :: cc
      real(WP) :: K(4,4),S(3,3),dV,pI,E0,VF0,Q0(8),kl,kg,KMM,el,eg,a,b,c,d,detS
      real(WP) :: Tl1,Tg1,Tlm,Tgm,Ql,Qg,Qlr,Qgr,dUBl,dUBg,r,d2
      integer :: ierr
      res=cfres(0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,.false.,0)
      if (present(d2o)) d2o=0.0_WP
      VF0=VF; Q0=Q
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call cell_coefs(VF,Q,Pjump,cc,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=abs(ierr)+20; VF=VF0; Q=Q0; return; end if
      pI=cc%pl
      K=cf_KB(cc%pl,cc%pg,pI,Pjump,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
      S=cf_SB(K)
      kl=cc%Ksl/cc%Vl; kg=cc%Ksg/cc%Vg; KMM=kl+kg
      el=cc%Gl**2*cc%Cvl*cc%Tl/(cc%Vl*cc%Ksl); eg=cc%Gg**2*cc%Cvg*cc%Tg/(cc%Vg*cc%Ksg)
      a=(kg+kl*(1.0_WP-el))/(KMM*cc%Cvl)
      d=(kl+kg*(1.0_WP-eg))/(KMM*cc%Cvg)
      detS=(kl*(1.0_WP-el)+kg*(1.0_WP-eg))/(KMM*cc%Cvl*cc%Cvg)
      b=S(2,3); c=S(3,2)
      res%Tl0=cc%Tl; res%Tg0=cc%Tg; E0=Q(3)+Q(4)
      res%metz=cf_metzler(S,rT,rBl,rBg)
      call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,TBl,TBg,cc%Tl,cc%Tg,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg,d2o=d2)
      if (present(d2o)) d2o=d2
      dUBl=dt*rBl*(TBl-Tlm); dUBg=dt*rBg*(TBg-Tgm)
      r=(dUBl+dUBg)-(Ql+Qg)
      Qlr=Ql; Qgr=Qg
      if (S(2,2).le.S(3,3)) then
         Qlr=Ql+r
      else
         Qgr=Qg+r
      end if
      dV=-(K(1,3)*Ql+K(1,4)*Qg)/K(1,1)
      VF=VF+dV
      Q(3)=Q(3)-pI*dV+Qlr
      Q(4)=Q(4)+(pI-Pjump)*dV+Qgr
      res%dUBl=dUBl; res%dUBg=dUBg; res%Tlm=Tlm; res%Tgm=Tgm
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call rl%admissible(VF,Q,Pjump,ierr)
      res%ierr=ierr
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call finish(VF,Q,Pjump,E0,dUBl+dUBg,res)
   end subroutine cf_cell_step_cl3

   subroutine mean_forces(S,R,dt,F,Fm)
      use cf_tools, only: cf_phi1_mean
      real(WP), intent(in)  :: S(3,3),R(3),dt,F(3)
      real(WP), intent(out) :: Fm(3)
      Fm=cf_phi1_mean(3,S,R,dt,F)
   end subroutine mean_forces

   !> FV+M: restore M, fixed-volume step cf_fixedV_step as energy transfers, restore M (heat-step order)
   subroutine fv_cell_step(VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,res)
      real(WP),    intent(inout) :: VF,Q(8)
      real(WP),    intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      type(cfres), intent(out)   :: res
      type(cellc) :: cc
      real(WP) :: Tl1,Tg1,E0,VF0,Q0(8)
      integer :: ierr
      res=cfres(0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,.true.,0)
      VF0=VF; Q0=Q
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call cell_coefs(VF,Q,Pjump,cc,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=abs(ierr)+20; VF=VF0; Q=Q0; return; end if
      res%Tl0=cc%Tl; res%Tg0=cc%Tg
      E0=Q(3)+Q(4)
      call cf_fixedV_step(cc%Cvl,cc%Cvg,cc%Tl,cc%Tg,rT,rBl,rBg,TBl,TBg,dt,Tl1,Tg1,res%Tlm,res%Tgm,res%dUT,res%dUBl,res%dUBg)
      Q(3)=Q(3)-res%dUT+res%dUBl
      Q(4)=Q(4)+res%dUT+res%dUBg
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call rl%admissible(VF,Q,Pjump,ierr)
      res%ierr=ierr
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call finish(VF,Q,Pjump,E0,res%dUBl+res%dUBg,res)
   end subroutine fv_cell_step

   !> M5 of one cell with faces: restore M, part A closed form (tr_heat_sol) with the implicit face sums, restore M
   subroutine m5_cell_step(VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,res)
      real(WP),    intent(inout) :: VF,Q(8)
      real(WP),    intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      type(cfres), intent(out)   :: res
      type(cellc) :: cc
      real(WP) :: TAl,TAg,E0,VF0,Q0(8),dUl,dUg
      integer :: ierr
      res=cfres(0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,.true.,0)
      VF0=VF; Q0=Q
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call cell_coefs(VF,Q,Pjump,cc,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=abs(ierr)+20; VF=VF0; Q=Q0; return; end if
      res%Tl0=cc%Tl; res%Tg0=cc%Tg
      E0=Q(3)+Q(4)
      call cf_m5_partA(cc%Cvl,cc%Cvg,cc%Tl,cc%Tg,rT*dt,rBl*dt,rBg*dt,TBl,TBg,TAl,TAg,res%dUT)
      dUl=cc%Cvl*(TAl-cc%Tl); dUg=cc%Cvg*(TAg-cc%Tg)
      res%dUBl=dUl+res%dUT; res%dUBg=dUg-res%dUT
      res%Tlm=TAl; res%Tgm=TAg
      Q(3)=Q(3)+dUl
      Q(4)=Q(4)+dUg
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; VF=VF0; Q=Q0; return; end if
      call rl%admissible(VF,Q,Pjump,ierr)
      res%ierr=ierr
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call finish(VF,Q,Pjump,E0,res%dUBl+res%dUBg,res)
   end subroutine m5_cell_step

   !> Round 5: EOS and relaxation object of a gas_over_liq_drop case input (SI values, vapor+air gas, NASG liquid with brhomax=1e10)
   subroutine cf_setup_case(gammaV,cvV,qV,qpV,gammaA,cvA,gammaL,pinfL,bL,cvL,qL,qpL)
      real(WP), intent(in) :: gammaV,cvV,qV,qpV,gammaA,cvA,gammaL,pinfL,bL,cvL,qL,qpL
      call gas%initialize(gamma=[gammaV,gammaA],cv=[cvV,cvA],q=[qV,0.0_WP],qp=[qpV,0.0_WP],species_names=['vapor','air  '],name='gas')
      call liq%initialize(gamma=gammaL,pinf=pinfL,b=bL,cv=cvL,q=qL,qp=qpL,name='liquid')
      liq%brhomax=1.0e10_WP
      call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
      rl%model=Prelax
      rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
      rl%relax_near_pure=.true.
   end subroutine cf_setup_case

   !> Round 5: coefficients of the cell at its restored M state (relax_M on a copy): cc, K^B, S^B, a,b,c,d,detS of S-hat. orig: 1 relax_M, 2 cell_coefs
   subroutine cf_cell_coefs5(VF0,Q0,Pjump,cc,K,S,a,b,c,d,detS,ierr,orig)
      real(WP),    intent(in)  :: VF0,Q0(8),Pjump
      type(cellc), intent(out) :: cc
      real(WP),    intent(out) :: K(4,4),S(3,3),a,b,c,d,detS
      integer,     intent(out) :: ierr,orig
      real(WP) :: VF,Q(8),kl,kg,KMM,el,eg
      VF=VF0; Q=Q0; orig=0
      K=0.0_WP; S=0.0_WP; a=0.0_WP; b=0.0_WP; c=0.0_WP; d=0.0_WP; detS=0.0_WP
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; orig=1; return; end if
      call cell_coefs(VF,Q,Pjump,cc,ierr)
      if (ierr.ne.RELAX_OK) then; ierr=abs(ierr)+20; orig=2; return; end if
      K=cf_KB(cc%pl,cc%pg,cc%pl,Pjump,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
      S=cf_SB(K)
      kl=cc%Ksl/cc%Vl; kg=cc%Ksg/cc%Vg; KMM=kl+kg
      el=cc%Gl**2*cc%Cvl*cc%Tl/(cc%Vl*cc%Ksl); eg=cc%Gg**2*cc%Cvg*cc%Tg/(cc%Vg*cc%Ksg)
      a=(kg+kl*(1.0_WP-el))/(KMM*cc%Cvl)
      d=(kl+kg*(1.0_WP-eg))/(KMM*cc%Cvg)
      detS=(kl*(1.0_WP-el)+kg*(1.0_WP-eg))/(KMM*cc%Cvl*cc%Cvg)
      b=S(2,3); c=S(3,2)
   end subroutine cf_cell_coefs5

   !> Round 5: cf_cell_step_cl3 (same arithmetic) with the origin of the failure: 1 start relax_M, 2 cell_coefs, 3 end relax_M, 4 admissible, 5 get_state
   subroutine cf_cell_step_cl5(VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,res,orig,d2o)
      use cf_tools, only: cf_closed2
      real(WP),    intent(inout) :: VF,Q(8)
      real(WP),    intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      type(cfres), intent(out)   :: res
      integer,     intent(out)   :: orig
      real(WP),    intent(out), optional :: d2o
      type(cellc) :: cc
      real(WP) :: K(4,4),S(3,3),dV,pI,E0,VF0,Q0(8),a,b,c,d,detS
      real(WP) :: Tl1,Tg1,Tlm,Tgm,Ql,Qg,Qlr,Qgr,dUBl,dUBg,r,d2
      integer :: ierr
      res=cfres(0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP,.false.,0)
      orig=0
      if (present(d2o)) d2o=0.0_WP
      VF0=VF; Q0=Q
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; orig=1; VF=VF0; Q=Q0; return; end if
      call cell_coefs(VF,Q,Pjump,cc,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=abs(ierr)+20; orig=2; VF=VF0; Q=Q0; return; end if
      pI=cc%pl
      K=cf_KB(cc%pl,cc%pg,pI,Pjump,cc%Tl,cc%Tg,cc%Vl,cc%Vg,cc%Gl,cc%Gg,cc%Cvl,cc%Cvg,cc%Ksl,cc%Ksg)
      S=cf_SB(K)
      block
         real(WP) :: kl,kg,KMM,el,eg
         kl=cc%Ksl/cc%Vl; kg=cc%Ksg/cc%Vg; KMM=kl+kg
         el=cc%Gl**2*cc%Cvl*cc%Tl/(cc%Vl*cc%Ksl); eg=cc%Gg**2*cc%Cvg*cc%Tg/(cc%Vg*cc%Ksg)
         a=(kg+kl*(1.0_WP-el))/(KMM*cc%Cvl)
         d=(kl+kg*(1.0_WP-eg))/(KMM*cc%Cvg)
         detS=(kl*(1.0_WP-el)+kg*(1.0_WP-eg))/(KMM*cc%Cvl*cc%Cvg)
      end block
      b=S(2,3); c=S(3,2)
      res%Tl0=cc%Tl; res%Tg0=cc%Tg; E0=Q(3)+Q(4)
      res%metz=cf_metzler(S,rT,rBl,rBg)
      call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,TBl,TBg,cc%Tl,cc%Tg,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg,d2o=d2)
      if (present(d2o)) d2o=d2
      dUBl=dt*rBl*(TBl-Tlm); dUBg=dt*rBg*(TBg-Tgm)
      r=(dUBl+dUBg)-(Ql+Qg)
      Qlr=Ql; Qgr=Qg
      if (S(2,2).le.S(3,3)) then
         Qlr=Ql+r
      else
         Qgr=Qg+r
      end if
      dV=-(K(1,3)*Ql+K(1,4)*Qg)/K(1,1)
      VF=VF+dV
      Q(3)=Q(3)-pI*dV+Qlr
      Q(4)=Q(4)+(pI-Pjump)*dV+Qgr
      res%dUBl=dUBl; res%dUBg=dUBg; res%Tlm=Tlm; res%Tgm=Tgm
      call rl%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; res%ierr=ierr; orig=3; VF=VF0; Q=Q0; return; end if
      call rl%admissible(VF,Q,Pjump,ierr)
      res%ierr=ierr
      if (ierr.ne.RELAX_OK) then; orig=4; VF=VF0; Q=Q0; return; end if
      call finish(VF,Q,Pjump,E0,dUBl+dUBg,res)
      if (res%ierr.ne.RELAX_OK) then; orig=5; VF=VF0; Q=Q0; end if
   end subroutine cf_cell_step_cl5

end module cf_eos
