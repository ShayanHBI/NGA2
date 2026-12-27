!> Coupled finite-rate maximum-entropy relaxation (relaxation_framework coupled.tex, algorithm.tex): rate law dx~/dt=R*F^,
!> R=diag(R_M,R_T,R_C), all finite transfers in one frozen exponential step; the leading instantaneous set is restored before and after.
module relax_igmix_max_ent_finite_class
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: relax_igmix_max_ent_inst,phasic_state,max_ent_apply
   use thermorelax_class,              only: RELAX_OK,RELAX_SINGULAR,RELAX_FAILED
   implicit none
   logical, public, save :: trc=.false.
   private

   public :: relax_igmix_max_ent_finite
   public :: face_C_input,face_C_output,FACE_C_BOTH,FACE_C_COND,FACE_C_EVAP,FACE_C_FAIL

   !> Kind of a stage: inactive (zero rate), instantaneous (rate huge) or finite
   integer, parameter :: stage_off=0,stage_inst=1,stage_finite=2

   !> Outcome of the coupled face step with C on: both phases left, gas condensed completely, liquid evaporated completely, failure
   integer, parameter :: FACE_C_BOTH=0,FACE_C_COND=1,FACE_C_EVAP=2,FACE_C_FAIL=3
   integer, parameter :: FACE_C_REFUSED=-1   !< Complete condensation not accepted (internal)

   !> Inputs of the coupled face step with C on, per unit cell volume and fixed over the step (vapor_faces.tex, sec_vf_C)
   type :: face_C_input
      real(WP) :: AUl=0.0_WP,AUg=0.0_WP,AUC=0.0_WP   !< A*Upsilon_l, A*Upsilon_g, A*Upsilon_C of the plane
      logical  :: plane=.false.                      !< True: plane solved at the end state from AUl,AUg,A,kap, AUC unused
      real(WP) :: A=0.0_WP,kap=0.0_WP                !< Interface area per volume, rho_g*D_v/d_v per unit area
      real(WP) :: rBl=0.0_WP,rBg=0.0_WP,rBv=0.0_WP   !< Face rates of the liquid heat, the gas heat and the vapor
      real(WP) :: TBl=0.0_WP,TBg=0.0_WP,YvB=0.0_WP   !< Neighbour values T_l^B, T_g^B, Y_v^B
      real(WP) :: hB=0.0_WP                          !< Energy h^B received per unit mass of vapor through the faces
      real(WP) :: Hrec=0.0_WP                        !< Sum of the vapor conductances the cell receives, after face_rec_cap_C
      real(WP) :: Yrec=-1.0_WP                       !< Y_v at which the cell gives gas to its owners (eq. ii_rec), the start Y_v if negative
   end type face_C_input

   !> Result of the coupled face step with C on
   type :: face_C_output
      integer  :: outcome=FACE_C_FAIL
      real(WP), dimension(2) :: w=0.0_WP   !< Open fraction of the step of the liquid and the gas faces
      real(WP), dimension(2) :: T=0.0_WP   !< T_l and T_g weighted by the open fraction
      real(WP) :: Yv=0.0_WP                !< Y_v weighted by the open fraction of the gas faces
      real(WP) :: dm=0.0_WP,dmBv=0.0_WP    !< Liquid evaporated and vapor received through the faces
      real(WP) :: dUT=0.0_WP               !< Heat given by the liquid to the plane
      real(WP) :: dtp=0.0_WP               !< Time at which a phase vanished, dt otherwise
      integer  :: nsub=0,nheld=0           !< Sub-steps used, and those ended at m_g,min'
   end type face_C_output

   !> Kinds of vfc_resid, residual of a trial without state, and size beyond which vfc_brent only bisects
   integer,  parameter :: RES_W=1,RES_DM=2,RES_COND=3,RES_EVAP=4,RES_CAP=5,RES_FILM=6,RES_PLANE=7
   real(WP), parameter :: big=1.0e300_WP,Fbis=1.0e100_WP
   real(WP), parameter :: Pi=acos(-1.0_WP)

   !> Start state, inputs and rate ratios of a sub-step with C on
   type :: vfc_ctx
      type(phasic_state) :: st
      type(face_C_input) :: in
      real(WP) :: v,e,Gl,cvl,Ks,mg,ev,ea
      real(WP) :: f,lam,invrC,Ah
      logical  :: chem
      real(WP) :: pj,dt,tleft,Y0,lb
      ! Plane model of get_UpsilonC and get_plane per unit area; with in%plane, AUl and AUg are per volume
      real(WP) :: AUl,AUg,kap,sig,Yv
   end type vfc_ctx

   !> End state of one trial; ok if both T_g'>0 and p_g'>0
   type :: vfc_trial
      logical  :: ok=.false.
      real(WP) :: dm=0.0_WP,dB=0.0_WP,Yv=0.0_WP,mv=0.0_WP,ma=0.0_WP
      real(WP) :: Tl=0.0_WP,Tg=0.0_WP,dTlg=0.0_WP,pg=0.0_WP,dV=0.0_WP,hl=0.0_WP
      real(WP) :: Ql=0.0_WP   !< Heat from the liquid to the plane per unit time, in%plane only
   end type vfc_trial

   type, extends(relax_igmix_max_ent_inst) :: relax_igmix_max_ent_finite
      !> Rates R_M, R_T, R_C and tauC are inherited from relax_igmix_sg; a step with tauC>0 (tau_T>0) sets R_C (R_T) to 1/(S_kk*tau)
      real(WP) :: tau_T=-1.0_WP       !< Thermal relaxation time; >0 sets R_T=1/(S_TT*tau_T) at the step start (eq. R_tau)
      integer  :: N_sub=1             !< Equal sub-steps of dt, each a full relaxation step (algorithm.tex, after step 8)
      !> p_I: inherited default pI_end, p* for the instantaneous mechanical stage (NR_stage_pI_end); the finite mechanical step
      !> holds the impedance p_I of its start state, between the pressures (tex: Choice of p_I)
      real(WP) :: accom=1.0_WP        !< Accommodation coefficient of the kinetic law at the plane (eq. cr_kin)
      logical  :: nucleate_inst=.false. !< With R_C=tauC=0 under PTgrelax, near-pure cells are still tried for instantaneous nucleation
      integer  :: n_nuc=0               !< Cells seeded by nucleate_inst, accumulated until the caller resets it
      logical  :: plane_nonlinear=.false.   !< Caller's switch: rates of the face step from get_plane instead of get_UpsilonC
   contains
      procedure :: apply
      procedure :: p_relax
      procedure :: pT_relax
      procedure :: pTg_relax
      procedure :: stage_kind
      procedure :: restore_inst
      procedure :: finite_relax
      procedure :: coupled_step
      procedure :: coupled_coefs
      procedure :: coupled_face_step
      procedure :: coupled_face_closed
      procedure :: coupled_face_beta
      procedure :: coupled_face_beta_closed
      procedure :: coupled_face_step_C
      procedure :: face_rec_cap_C
      procedure :: get_UpsilonC
      procedure :: get_plane
      procedure :: get_plane_A0
   end type relax_igmix_max_ent_finite

   !> expm1 of the C library (Fortran has no intrinsic)
   interface
      pure function expm1(x) bind(C,name='expm1')
         use, intrinsic :: iso_c_binding, only: c_double
         real(c_double), value :: x
         real(c_double) :: expm1
      end function expm1
   end interface

contains

   !> The instantaneous class's apply on this, so that it dispatches to the finite workers below
   subroutine apply(this,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,  optional,                intent(out)   :: ierr
      logical :: nuc0
      ! Instantaneous nucleation of a near-pure cell ahead of the mechanical call, kept only if a seed survived
      nucleate_first: block
         use relax_igmix_sg_class, only: PTgrelax
         real(WP), parameter :: VF_nuc=0.01_WP
         real(WP), dimension(size(Q)) :: Qn
         real(WP) :: VFn,rM,rT,rC,tT,tC
         logical :: dn,rnp
         integer :: ier
         if (.not.(this%nucleate_inst.and.this%model.eq.PTgrelax.and.this%R_C.le.0.0_WP.and.this%tauC.le.0.0_WP)) exit nucleate_first
         if (VF.ge.VF_nuc.and.VF.le.1.0_WP-VF_nuc) exit nucleate_first
         dn=this%do_nucleate; rnp=this%relax_near_pure
         rM=this%R_M; rT=this%R_T; rC=this%R_C; tT=this%tau_T; tC=this%tauC
         this%do_nucleate=.true.; this%relax_near_pure=.false.
         this%R_M=huge(1.0_WP); this%R_T=huge(1.0_WP); this%R_C=huge(1.0_WP); this%tau_T=-1.0_WP; this%tauC=-1.0_WP
         VFn=VF; Qn=Q
         call max_ent_apply(this,dt,VFn,Qn,Pjump,ier)
         this%do_nucleate=dn; this%relax_near_pure=rnp
         this%R_M=rM; this%R_T=rT; this%R_C=rC; this%tau_T=tT; this%tauC=tC
         if (this%nucleated.and.ier.eq.RELAX_OK) then
            VF=VFn; Q=Qn; this%n_nuc=this%n_nuc+1
            if (present(ierr)) ierr=ier
            return
         end if
      end block nucleate_first
      ! No nucleation at zero chemical rate: the seed is itself a phase change
      nuc0=this%do_nucleate
      if (this%R_C.le.0.0_WP.and.this%tauC.le.0.0_WP) this%do_nucleate=.false.
      call max_ent_apply(this,dt,VF,Q,Pjump,ierr)
      this%do_nucleate=nuc0
   end subroutine apply

   !> Mechanical stage at rate R_M
   subroutine p_relax(this,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,  optional,                intent(out)   :: ierr
      integer :: ier
      call this%finite_relax(1,dt,VF,Q,Pjump,ier)
      if (present(ierr)) ierr=ier
   end subroutine p_relax

   !> Mechanical and thermal stages at rates R_M, R_T
   subroutine pT_relax(this,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,  optional,                intent(out)   :: ierr
      integer :: ier
      call this%finite_relax(2,dt,VF,Q,Pjump,ier)
      if (present(ierr)) ierr=ier
   end subroutine pT_relax

   !> Mechanical, thermal and chemical stages at rates R_M, R_T, R_C
   subroutine pTg_relax(this,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,  optional,                intent(out)   :: ierr
      integer :: ier
      call this%require_unclamped()
      call this%finite_relax(3,dt,VF,Q,Pjump,ier)
      if (present(ierr)) ierr=ier
   end subroutine pTg_relax

   !> Kind of stage ns (1 M, 2 T, 3 C): finite with a relaxation time, otherwise instantaneous at rate huge and off at zero rate
   integer function stage_kind(this,ns) result(sk)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      integer,                           intent(in) :: ns
      real(WP) :: rate,tau
      select case (ns)
      case (1); rate=this%R_M; tau=-1.0_WP
      case (2); rate=this%R_T; tau=this%tau_T
      case default; rate=this%R_C; tau=this%tauC
      end select
      if (tau.gt.0.0_WP) then
         sk=stage_finite
      else if (rate.ge.huge(1.0_WP)) then
         sk=stage_inst
      else if (rate.le.0.0_WP) then
         sk=stage_off
      else
         sk=stage_finite
      end if
   end function stage_kind

   !> Equilibrium of the leading instantaneous set {M}, {M,T} or {M,T,C} with the other coordinates held (algorithm.tex step 3)
   subroutine restore_inst(this,nI,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      integer,                           intent(in)    :: nI
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,                           intent(out)   :: ierr
      ierr=RELAX_OK
      select case (nI)
      case (1); call this%relax_M(VF,Q,Pjump,ierr)
      case (2); call this%relax_MT(VF,Q,Pjump,ierr)
      case (3)
         call this%relax_MT(VF,Q,Pjump,ierr)
         if (ierr.eq.RELAX_OK) call this%relax_C(VF,Q,Pjump,ierr)
      end select
   end subroutine restore_inst

   !> First nact transfers over dt in N_sub equal sub-steps of coupled_step; the start state is returned if any sub-step fails
   subroutine finite_relax(this,nact,dt,VF,Q,Pjump,ierr)
      use messager, only: die
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      integer,                           intent(in)    :: nact
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,                           intent(out)   :: ierr
      real(WP), dimension(size(Q)) :: Q0
      real(WP) :: VF0
      integer :: ns,nI,nF,n
      ! Leading instantaneous set I and the finite set F that follows it (algorithm.tex, Transfer sets and rates)
      nI=0
      do ns=1,nact
         if (this%stage_kind(ns).ne.stage_inst) exit
         nI=ns
      end do
      nF=0
      do ns=nI+1,nact
         if (this%stage_kind(ns).eq.stage_inst) call die('[relax_igmix_max_ent_finite] an instantaneous stage (rate huge) must not follow a finite or zero-rate one')
         if (this%stage_kind(ns).eq.stage_finite) nF=nF+1
      end do
      if (this%N_sub.lt.1) call die('[relax_igmix_max_ent_finite] N_sub must be at least 1')
      ierr=RELAX_OK
      if (nI+nF.eq.0) return
      VF0=VF; Q0=Q
      do n=1,this%N_sub
         call this%coupled_step(nact,nI,dt/real(this%N_sub,WP),VF,Q,Pjump,ierr)
         if (ierr.ne.RELAX_OK) exit
      end do
      if (ierr.ne.RELAX_OK) then
         VF=VF0; Q=Q0
      end if
   end subroutine finite_relax

   !> Coefficients at a state (coupled.tex): D=[d_M,d_T,d_C] of get_dir with d_C=[-v_l,-e_l,-1] (eq. state_I), p_I of get_dir,
   !> and the stiffness K=-J^ (eq. J_cols)
   subroutine coupled_coefs(this,st,Pjump,D,K)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(phasic_state),                intent(in)  :: st
      real(WP),                          intent(in)  :: Pjump
      real(WP), dimension(3,3),          intent(out) :: D,K
      D=this%get_dir(st,Pjump)
      K=-this%get_jac(st,D,Pjump)
   end subroutine coupled_coefs

   !> Coefficients of the coupled face step at the state (VF,Q) (coupled_faces.tex): K^B (eq. cf_KB), S^B (eq. cf_SB), the 2x2 block
   !> a,b,c,d,detS of the fixed-volume phase system, the phase temperatures and the interface pressure p_I=p_l of the mechanical equilibrium
   subroutine face_coefs(this,VF,Q,Pjump,K,S,a,b,c,d,detS,Tl,Tg,pI,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      real(WP),                          intent(in)  :: VF
      real(WP), dimension(:),            intent(in)  :: Q
      real(WP),                          intent(in)  :: Pjump
      real(WP), dimension(4,4),          intent(out) :: K
      real(WP), dimension(3,3),          intent(out) :: S
      real(WP),                          intent(out) :: a,b,c,d,detS,Tl,Tg,pI
      integer,                           intent(out) :: ierr
      type(phasic_state) :: st
      real(WP), dimension(this%gas%ns) :: y
      real(WP) :: rhol,el,rhog,eg,mg,Gl,Gg,Ksl,Ksg,Cvl,Cvg,kl,kg,KMM,epl,epg
      call this%get_state(VF,Q,Pjump,st,ierr)
      if (ierr.ne.RELAX_OK) return
      rhol=st%ml/st%Vl; el=st%El/st%ml
      Gl=this%liq%get_gruneisen_from_rho_e(rho=rhol,e=el,y=[1.0_WP])
      Ksl=rhol*st%cl**2
      Cvl=st%ml*this%liq%get_cv_from_rho_e(rho=rhol,e=el,y=[1.0_WP])
      mg=st%mv+st%ma
      y=0.0_WP; y(this%indV)=st%mv/mg; y(this%indA)=st%ma/mg
      rhog=mg/st%Vg; eg=st%Eg/mg
      Gg=this%gas%get_gruneisen_from_rho_e(rho=rhog,e=eg,y=y)
      Ksg=rhog*st%cg**2
      Cvg=mg*this%gas%get_cv_from_rho_e(rho=rhog,e=eg,y=y)
      Tl=st%Tl; Tg=st%Tg; pI=st%pl
      K=cf_KB(st%pl,st%pg,pI,Pjump,st%Tl,st%Tg,st%Vl,st%Vg,Gl,Gg,Cvl,Cvg,Ksl,Ksg)
      S=cf_SB(K)
      kl=Ksl/st%Vl; kg=Ksg/st%Vg; KMM=kl+kg
      epl=Gl**2*Cvl*st%Tl/(st%Vl*Ksl); epg=Gg**2*Cvg*st%Tg/(st%Vg*Ksg)
      a=(kg+kl*(1.0_WP-epl))/(KMM*Cvl)
      d=(kl+kg*(1.0_WP-epg))/(KMM*Cvg)
      detS=(kl*(1.0_WP-epl)+kg*(1.0_WP-epg))/(KMM*Cvl*Cvg)
      b=S(2,3); c=S(3,2)
   end subroutine face_coefs

   !> Coupled step of a cell with the face conduction inside it (coupled_faces.tex, eqs. cf_cl_update): restore M, closed form of the
   !> frozen step with thermal exchange r_T and face rates r_Bl, r_Bg to the neighbour temperatures T_Bl, T_Bg, net heats to the
   !> phases, volume change from K_M,B, restore M. Q per unit volume, rates [W/m^3/K]; Tlm,Tgm mean phase temperatures over dt,
   !> dUT=dt*r_T*(Tlm-Tgm) the exchange heat from liquid to gas. On any failure the start VF,Q and the error code are returned
   !> With rI,gI: faces to interfacial neighbours of rates rI(l,g), forces gI = closed end temperatures of the neighbours minus those of the cell;
   !> TI the end temperatures of the cell, so that such a face gives H*(closed end temperature of the neighbour-TI) (eq. ii_dQ)
   subroutine coupled_face_step(this,VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,Tlm,Tgm,dUT,ierr,rI,gI,TI)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      real(WP),                          intent(out)   :: Tlm,Tgm,dUT
      integer,                           intent(out)   :: ierr
      real(WP), dimension(2), optional,  intent(in)    :: rI,gI
      real(WP), dimension(2), optional,  intent(out)   :: TI
      real(WP), dimension(4,4) :: K
      real(WP), dimension(3,3) :: S
      real(WP), dimension(size(Q)) :: Q0
      real(WP) :: VF0,a,b,c,d,detS,Tl,Tg,pI,Tl1,Tg1,Ql,Qg,Qlr,Qgr,dUBl,dUBg,r,dV
      real(WP), dimension(2,2) :: X1,X2
      real(WP), dimension(2) :: h,qI,dT1,dTm
      real(WP) :: dX,dI
      Tlm=0.0_WP; Tgm=0.0_WP; dUT=0.0_WP
      VF0=VF; Q0=Q
      call this%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call face_coefs(this,VF,Q,Pjump,K,S,a,b,c,d,detS,Tl,Tg,pI,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      ! Closed form of the frozen step and net heats Q_l, Q_g of the phases
      call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,TBl,TBg,Tl,Tg,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
      ! Heats qI of the faces to interfacial neighbours, constant over the step, from the end temperature (eqs. ii_q, ii_T)
      qI=0.0_WP
      if (present(rI)) then
         if (maxval(rI).gt.0.0_WP) then
            call cf_response(a,b,c,d,detS,S(1,1),rT,rBl,rBg,dt,X1,X2,dX)
            h=dt*rI
            dI=1.0_WP+h(1)*X1(1,1)+h(2)*X1(2,2)+h(1)*h(2)*dX
            qI(1)=h(1)*((1.0_WP+h(2)*X1(2,2))*gI(1)-X1(1,2)*h(2)*gI(2))/dI
            qI(2)=h(2)*((1.0_WP+h(1)*X1(1,1))*gI(2)-X1(2,1)*h(1)*gI(1))/dI
            dT1=matmul(X1,qI); dTm=matmul(X2,qI)
            Tl1=Tl1+dT1(1); Tg1=Tg1+dT1(2)
            Tlm=Tlm+dTm(1); Tgm=Tgm+dTm(2)
            Ql=Ql+(d*dT1(1)-b*dT1(2))/detS
            Qg=Qg+(-c*dT1(1)+a*dT1(2))/detS
            qI=h*(gI-dT1)
         end if
      end if
      if (present(TI)) TI=[Tl1,Tg1]
      ! Net-heat update: the residual to the face heats goes to the phase of smaller S^B_kk, volume change from K_{M,B}
      dUBl=dt*rBl*(TBl-Tlm)+qI(1); dUBg=dt*rBg*(TBg-Tgm)+qI(2)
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
      call this%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call this%admissible(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      dUT=dt*rT*(Tlm-Tgm)
   end subroutine coupled_face_step

   !> End temperatures Tc of the frozen step with the faces to interfacial neighbours closed (eq. ii_closed), on a copy of the state
   subroutine coupled_face_closed(this,VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,Tc,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      real(WP), dimension(2),            intent(out)   :: Tc
      integer,                           intent(out)   :: ierr
      real(WP), dimension(4,4) :: K
      real(WP), dimension(3,3) :: S
      real(WP), dimension(size(Q)) :: Qc
      real(WP) :: VFc,a,b,c,d,detS,Tl,Tg,pI,Tlm,Tgm,Ql,Qg
      Tc=0.0_WP
      VFc=VF; Qc=Q
      call this%relax_M(VFc,Qc,Pjump,ierr)
      if (ierr.ne.RELAX_OK) return
      call face_coefs(this,VFc,Qc,Pjump,K,S,a,b,c,d,detS,Tl,Tg,pI,ierr)
      if (ierr.ne.RELAX_OK) return
      call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,TBl,TBg,Tl,Tg,dt,Tlm,Tgm,Tc(1),Tc(2),Ql,Qg)
   end subroutine coupled_face_closed

   !> Weight of the start temperature of each phase in its end temperature, beta_k=[exp(-M)]_kk (eq. cf_beta), on a copy of the state
   !> after the mechanical restore; raw value, not clipped at zero. The weight of the receiver cap of the face heats (eq. cf_Hrec)
   subroutine coupled_face_beta(this,VF,Q,Pjump,rT,rBl,rBg,dt,beta,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,rT,rBl,rBg,dt
      real(WP), dimension(2),            intent(out)   :: beta
      integer,                           intent(out)   :: ierr
      real(WP), dimension(4,4) :: K
      real(WP), dimension(3,3) :: S
      real(WP), dimension(size(Q)) :: Qc
      real(WP) :: VFc,a,b,c,d,detS,Tl,Tg,pI
      beta=0.0_WP
      VFc=VF; Qc=Q
      call this%relax_M(VFc,Qc,Pjump,ierr)
      if (ierr.ne.RELAX_OK) return
      call face_coefs(this,VFc,Qc,Pjump,K,S,a,b,c,d,detS,Tl,Tg,pI,ierr)
      if (ierr.ne.RELAX_OK) return
      call cf_beta(a,b,c,d,detS,S(1,1),rT,rBl,rBg,dt,beta)
   end subroutine coupled_face_beta

   !> Receiver weight bcl=1/det(I+X*H) (eq. ii_betacl) of a cell whose faces to pure cells have the rates rBl,rBg and whose owned faces to
   !> interfacial neighbours the rates rI: part of the closed end temperatures left in the end temperatures. On a copy of the state
   subroutine coupled_face_beta_closed(this,VF,Q,Pjump,rT,rBl,rBg,rI,dt,bcl,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,rT,rBl,rBg,dt
      real(WP), dimension(2),            intent(in)    :: rI
      real(WP),                          intent(out)   :: bcl
      integer,                           intent(out)   :: ierr
      real(WP), dimension(4,4) :: K
      real(WP), dimension(3,3) :: S
      real(WP), dimension(2,2) :: X1,X2
      real(WP), dimension(size(Q)) :: Qc
      real(WP) :: VFc,a,b,c,d,detS,Tl,Tg,pI,dX
      bcl=0.0_WP
      VFc=VF; Qc=Q
      call this%relax_M(VFc,Qc,Pjump,ierr)
      if (ierr.ne.RELAX_OK) return
      call face_coefs(this,VFc,Qc,Pjump,K,S,a,b,c,d,detS,Tl,Tg,pI,ierr)
      if (ierr.ne.RELAX_OK) return
      call cf_response(a,b,c,d,detS,S(1,1),rT,rBl,rBg,dt,X1,X2,dX)
      bcl=1.0_WP/(1.0_WP+dt*rI(1)*X1(1,1)+dt*rI(2)*X1(2,2)+dt**2*rI(1)*rI(2)*dX)
   end subroutine coupled_face_beta_closed

   !> Coupled step of a cell with C on (vapor_faces.tex, sec_vf_C): thermal and chemical transfer through the interface and the face transfers of
   !> heat and vapor in one implicit step, N_sub equal sub-steps with M restored before the first and after each. in per unit volume; out: open
   !> fraction w of the faces and w-weighted T_k, Y_v, so that a neighbour at T_f across a face of conductance H gives H*(w*T_f-T). On failure the start state
   subroutine coupled_face_step_C(this,VF,Q,Pjump,in,dt,out,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump,dt
      type(face_C_input),                intent(in)    :: in
      type(face_C_output),               intent(out)   :: out
      integer,                           intent(out)   :: ierr
      type(phasic_state) :: st
      real(WP), dimension(size(Q)) :: Q0
      real(WP) :: VF0,Y0,h,trest,dtp
      integer :: N,i,outcome
      logical :: held
      VF0=VF; Q0=Q
      N=max(this%N_sub,1)
      attempt: do
         VF=VF0; Q=Q0
         out=face_C_output()
         out%nsub=N; out%dtp=dt
         h=dt/real(N,WP)
         outcome=FACE_C_FAIL
         call face_C_start(this,VF,Q,Pjump,st,Y0,ierr)
         if (trc) print '(a,i4,a,i4,a,9es14.6)','  attempt N ',N,' start ierr ',ierr,' VF,Q ',VF,Q(1:4),Q(8)
         if (ierr.eq.RELAX_OK) then
            substeps: do i=1,N
               call vfc_solve(this,VF,Q,Pjump,st,in,h,h*real(N-i,WP),dt,Y0,out,outcome,dtp,held)
               if (held) out%nheld=out%nheld+1
               select case (outcome)
               case (FACE_C_FAIL,FACE_C_REFUSED)
                  exit substeps
               case (FACE_C_COND,FACE_C_EVAP)
                  ! One phase left: its faces stay open over the time left of the whole step
                  out%dtp=h*real(i-1,WP)+dtp
                  trest=h*real(N-i,WP)+(h-dtp)
                  if (outcome.eq.FACE_C_COND) call vfc_rest_liquid(this,VF,Q,in,trest,dt,out)
                  if (outcome.eq.FACE_C_EVAP) call vfc_rest_gas(this,Q,in,trest,dt,out)
                  exit substeps
               end select
               ! Step 7 of algorithm.tex: restore M, and the state of the next sub-step
               call this%relax_M(VF,Q,Pjump,ierr)
               if (ierr.eq.RELAX_OK) call this%get_state(VF,Q,Pjump,st,ierr)
               if (trc) print '(a,i4,a,i4,a,4es14.6)','   substep ',i,' outcome ',outcome,' pg,Tg,Tl,VF ',st%pg,st%Tg,st%Tl,VF
               if (ierr.ne.RELAX_OK) then
                  outcome=FACE_C_FAIL
                  exit substeps
               end if
            end do substeps
         end if
         ! A refused complete condensation or a sub-step without a solution repeats the cell with N_sub doubled, at most 16 times the input
         if ((outcome.eq.FACE_C_REFUSED.or.outcome.eq.FACE_C_FAIL).and.2*N.le.16*max(this%N_sub,1)) then
            N=2*N
            cycle attempt
         end if
         exit attempt
      end do attempt
      out%outcome=outcome
      if (outcome.eq.FACE_C_FAIL.or.outcome.eq.FACE_C_REFUSED) then
         VF=VF0; Q=Q0
         out=face_C_output()
         out%nsub=N
         ierr=RELAX_FAILED
      else
         ierr=RELAX_OK
      end if
   end subroutine coupled_face_step_C

   !> Largest sum of vapor conductances a cell may receive with C on (eqs. vfc_FCI0, vfc_reccap), at most HFrec, on a copy of the state;
   !> AUl,AUg,rBv its own rates before the caps of its receivers. Zero in the range of complete condensation (eq. vfc_condlim as a sharp test)
   subroutine face_rec_cap_C(this,VF,Q,Pjump,AUl,AUg,rBv,dt,HFrec,Hrec,ierr,no_condlim,FCplane)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,AUl,AUg,rBv,dt,HFrec
      real(WP),                          intent(out)   :: Hrec
      integer,                           intent(out)   :: ierr
      logical, optional,                 intent(in)    :: no_condlim
      real(WP), optional,                intent(in)    :: FCplane   !< A_I at zero flux of get_plane
      type(phasic_state) :: st
      real(WP), dimension(size(Q)) :: Qc
      real(WP) :: VFc,Y0,FCI0,wl
      logical :: skip
      Hrec=0.0_WP
      VFc=VF; Qc=Q
      call face_C_start(this,VFc,Qc,Pjump,st,Y0,ierr)
      if (ierr.ne.RELAX_OK) return
      skip=.false.
      if (present(no_condlim)) skip=no_condlim
      if (.not.skip.and.st%Vg.le.(st%pl-Pjump)/(st%ml/st%Vl*st%cl**2)) return
      ! Eq. vfc_FCI0; without conductances of the plane the cell does not condense
      FCI0=0.0_WP
      if (present(FCplane)) then
         FCI0=FCplane
      else if (AUl+AUg.gt.0.0_WP) then
         wl=AUl/(AUl+AUg)
         FCI0=st%F(3)+wl*(st%sv-st%sl)*st%F(2)
      end if
      ! Eq. vfc_reccap with beta_v of eq. vf_beta
      Hrec=min(HFrec,exp(-rBv*dt/Q(2))*Q(2)*exp(min(FCI0/(this%gas%R(this%indV)*st%Tg),0.0_WP)))
   end subroutine face_rec_cap_C

   !> Mass conductance Upsilon_C of the plane (chemical_rate.tex, eqs. cr_FCm, cr_pve, cr_dif, cr_kin, cr_UC) at the state of the cell, from the heat
   !> conductances Ul,Ug and kap=rho_g*D_v/d_v per unit area; mdot the mass flux of the plane, TI its temperature
   subroutine get_UpsilonC(this,VF,Q,Pjump,Ul,Ug,kap,UC,ierr,mdot,TI)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,Ul,Ug,kap
      real(WP),                          intent(out)   :: UC
      integer,                           intent(out)   :: ierr
      real(WP), optional,                intent(out)   :: mdot,TI
      real(WP), dimension(size(Q)) :: Qc
      type(vfc_ctx) :: c
      real(WP) :: VFc,Y0,F0,FCI,m,mF,Rv,T0
      logical :: ok
      UC=0.0_WP
      if (present(mdot)) mdot=0.0_WP
      if (present(TI)) TI=0.0_WP
      VFc=VF; Qc=Q
      call face_C_start(this,VFc,Qc,Pjump,c%st,Y0,ierr)
      if (ierr.ne.RELAX_OK) return
      Rv=this%gas%R(this%indV)
      c%Yv=c%st%mv/(c%st%mv+c%st%ma)
      c%AUl=Ul; c%AUg=Ug; c%kap=kap
      c%sig=c%st%sv-c%st%sl
      ! No mass flux without heat conductance or, with air, without diffusion
      if (Ul+Ug.le.0.0_WP.or.c%sig.le.0.0_WP.or.(kap.le.0.0_WP.and.c%Yv.lt.1.0_WP)) return
      ! Eq. cr_FCm at zero flux
      F0=c%st%F(3)+Ul*c%sig/(Ul+Ug)*c%st%F(2)
      if (abs(F0).le.1.0e-7_WP*Rv*c%st%Tg) then
         ! Small force, eq. cr_series
         T0=c%st%Tg+(F0-c%st%F(3))/c%sig
         UC=sqrt(2.0_WP*Pi*Rv*c%st%Tg)*(2.0_WP-this%accom)/(2.0_WP*this%accom*c%st%xv*c%st%pg)
         if (c%Yv.lt.1.0_WP) UC=UC+(1.0_WP-c%st%xv)/(kap*c%Yv)
         UC=1.0_WP/(Rv*T0*UC)
         m=F0/(1.0_WP/UC+c%st%Tl*c%sig**2/(Ul+Ug))
         FCI=m/UC
      else
         ! Bracket between zero flux and the flux at which F_C,I=0
         mF=F0*(Ul+Ug)/(c%st%Tl*c%sig**2)
         call vfc_brent(this,RES_FILM,c,min(0.0_WP,mF),max(0.0_WP,mF),vfc_resid(this,RES_FILM,c,min(0.0_WP,mF)),vfc_resid(this,RES_FILM,c,max(0.0_WP,mF)),m,ok)
         if (.not.ok) then
            ierr=RELAX_FAILED
            return
         end if
         FCI=F0-c%st%Tl*c%sig**2/(Ul+Ug)*m
         ! Eq. cr_UC
         UC=max(m/FCI,0.0_WP)
      end if
      if (present(mdot)) mdot=m
      if (present(TI)) TI=c%st%Tg+(FCI-c%st%F(3))/c%sig
   end subroutine get_UpsilonC

   !> Kinetic factor 2*eps/(2-eps)/sqrt(2*pi*R_v)
   pure real(WP) function plane_K(this,c) result(K)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      type(vfc_ctx),                     intent(in) :: c
      K=2.0_WP*this%accom/(2.0_WP-this%accom)/sqrt(2.0_WP*Pi*this%gas%R(this%indV))
   end function plane_K

   !> z/(e^z-1)
   real(WP) function plane_bern(z) result(b)
      implicit none
      real(WP), intent(in) :: z
      if (abs(z).le.1.0e-10_WP) then
         b=1.0_WP-0.5_WP*z
      else if (z.gt.700.0_WP) then
         b=0.0_WP
      else if (z.lt.-700.0_WP) then
         b=-z
      else
         b=z/expm1(z)
      end if
   end function plane_bern

   !> Gas heat conductance with Stefan flow b=Ug*z/(e^z-1) at the flux m, and den=Ul+b+m*cp_v
   subroutine plane_cond(this,c,m,b,den)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: m
      real(WP),                          intent(out) :: b,den
      real(WP) :: cpv
      cpv=this%gas%cp(this%indV)
      if (c%AUg.gt.0.0_WP) then
         b=c%AUg*plane_bern(m*cpv/c%AUg)
         den=c%AUl+c%AUg*plane_bern(-m*cpv/c%AUg)
      else
         b=max(-m*cpv,0.0_WP)
         den=c%AUl+max(m*cpv,0.0_WP)
      end if
   end subroutine plane_cond

   !> Force A_I of the plane at the temperature T
   pure real(WP) function plane_A(this,c,T) result(AI)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      type(vfc_ctx),                     intent(in) :: c
      real(WP),                          intent(in) :: T
      associate (st=>c%st,g=>this%gas,i=>this%indV)
         AI=T*(g%cp(i)*log(T)-g%R(i)*log(max(st%xv*st%pg,tiny(1.0_WP)))+g%qp(i)-st%sl)-(g%cp(i)*T+g%q(i)-c%e-(st%pg+c%pj)*c%v)
      end associate
   end function plane_A

   !> Temperature (zero if not positive) and force of the plane at the flux m, from its heat balance
   subroutine plane_state(this,c,m,TI,AI)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: m
      real(WP),                          intent(out) :: TI,AI
      real(WP) :: b,den
      call plane_cond(this,c,m,b,den)
      TI=0.0_WP; AI=0.0_WP
      if (den.le.0.0_WP) return
      TI=(c%AUl*c%st%Tl+b*c%st%Tg-m*(this%gas%q(this%indV)-c%e-(c%st%pg+c%pj)*c%v))/den
      if (TI.le.0.0_WP) then
         TI=0.0_WP
         return
      end if
      AI=plane_A(this,c,TI)
   end subroutine plane_state

   !> Plane coefficients of the face step at the flux m per volume: al=AUl*b/den, alp=AUl*(b+m*cp_v)/den, Lam=AUl*(cp_v*Tg+q_v-h0)/den
   subroutine plane_coefs(this,c,m,al,alp,Lam,b,den)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: m
      real(WP),                          intent(out) :: al,alp,Lam,b,den
      real(WP) :: cpv
      al=0.0_WP; alp=0.0_WP; Lam=0.0_WP; b=0.0_WP; den=0.0_WP
      ! Without chemical rate the two phases conduct in series
      if (.not.c%chem) then
         if (c%AUl+c%AUg.gt.0.0_WP) al=c%AUl*c%AUg/(c%AUl+c%AUg)
         alp=al
         return
      end if
      call plane_cond(this,c,m,b,den)
      if (.not.den.gt.0.0_WP) return
      cpv=this%gas%cp(this%indV)
      al=c%AUl*b/den
      alp=c%AUl*(b+m*cpv)/den
      Lam=c%AUl*(cpv*c%st%Tg+this%gas%q(this%indV)-c%e-(c%st%pg+c%pj)*c%v)/den
   end subroutine plane_coefs

   !> Kinetic law at the plane temperature of the end state t of a trial at the flux m per volume, in J/kg, negative if m is too small
   real(WP) function plane_G(this,c,m,b,den,t,Ya) result(G)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      type(vfc_ctx),                     intent(in) :: c
      real(WP),                          intent(in) :: m,b,den,Ya
      type(vfc_trial),                   intent(in) :: t
      real(WP) :: TI,xI,YI,z,arg
      associate (gs=>this%gas,i=>this%indV)
         TI=(c%AUl*t%Tl+b*t%Tg-m*(gs%q(i)-c%e-(c%st%pg+c%pj)*c%v))/den
         if (.not.TI.gt.0.0_WP) then
            G=sign(big,m)
            return
         end if
         ! x_v at Y_I, 1-Y_I=(1-Y_v)*exp(-m/(A*kap))
         xI=1.0_WP
         if (c%kap.gt.0.0_WP.and.Ya.gt.0.0_WP) then
            z=min(-m/(c%in%A*c%kap),500.0_WP)
            YI=t%Yv-Ya*expm1(z)
            xI=0.0_WP
            if (YI.gt.0.0_WP) xI=vfc_xv(this,YI,Ya*exp(z))
         end if
         arg=xI*t%pg+m*sqrt(TI)/(c%in%A*plane_K(this,c))
         if (.not.arg.gt.0.0_WP) then
            G=-big
            return
         end if
         G=gs%R(i)*TI*log(arg)-(TI*(gs%cp(i)*log(TI)+gs%qp(i)-c%st%sl)-(gs%cp(i)*TI+gs%q(i)-c%e-(t%pg+c%pj)*c%v))
      end associate
   end function plane_G

   !> Nonlinear interface plane per unit area at the start state (drivers/hot_plane): flux mdot, temperature TI, liquid heat Ql,
   !> AI0 the force of the plane at zero flux
   subroutine get_plane(this,VF,Q,Pjump,Ul,Ug,kap,ierr,mdot,TI,Ql,AI0)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,Ul,Ug,kap
      integer,                           intent(out)   :: ierr
      real(WP),                          intent(out)   :: mdot,TI,Ql
      real(WP), optional,                intent(out)   :: AI0
      real(WP), dimension(size(Q)) :: Qc
      type(vfc_ctx) :: c
      real(WP) :: VFc,Y0,T0,A0,m,AI,b,den
      mdot=0.0_WP; TI=0.0_WP; Ql=0.0_WP
      if (present(AI0)) AI0=0.0_WP
      VFc=VF; Qc=Q
      call face_C_start(this,VFc,Qc,Pjump,c%st,Y0,ierr)
      if (ierr.ne.RELAX_OK) return
      if (Ul+Ug.le.0.0_WP) return
      c%Yv=c%st%mv/(c%st%mv+c%st%ma)
      c%AUl=Ul; c%AUg=Ug; c%kap=kap; c%pj=Pjump
      c%v=c%st%Vl/c%st%ml
      c%e=c%st%El/c%st%ml
      T0=(Ul*c%st%Tl+Ug*c%st%Tg)/(Ul+Ug)
      A0=plane_A(this,c,T0)
      if (present(AI0)) AI0=A0
      ! No mass flux with air and no diffusion, or without vapor pressure: series heat conductance only
      if (c%st%xv*c%st%pg.le.0.0_WP.or.(kap.le.0.0_WP.and.c%Yv.lt.1.0_WP)) then
         TI=T0
         Ql=Ul*(c%st%Tl-T0)
         return
      end if
      flux: block
         real(WP) :: s,a,fa,d,fd,r0
         logical :: ok
         integer :: it
         m=0.0_WP
         r0=vfc_resid(this,RES_PLANE,c,0.0_WP)
         if (r0.ne.0.0_WP) then
            ! Expand from m=0 against the sign of the residual, then bracketed iteration
            s=-sign(1.0_WP,r0)
            a=0.0_WP; fa=r0
            d=s*1.0e-12_WP
            do it=1,200
               fd=vfc_resid(this,RES_PLANE,c,d)
               if (fd*s.ge.0.0_WP) exit
               a=d; fa=fd
               d=4.0_WP*d
            end do
            ok=fd*s.ge.0.0_WP
            if (ok) call vfc_brent(this,RES_PLANE,c,a,d,fa,fd,m,ok)
            if (.not.ok) then
               ierr=RELAX_FAILED
               return
            end if
         end if
      end block flux
      call plane_state(this,c,m,TI,AI)
      if (TI.le.0.0_WP) then
         ierr=RELAX_FAILED
         return
      end if
      mdot=m
      call plane_cond(this,c,m,b,den)
      ! T_l-T_I from its own numerator
      Ql=Ul*(b*(c%st%Tl-c%st%Tg)+m*(this%gas%cp(this%indV)*c%st%Tl+this%gas%q(this%indV)-c%e-(c%st%pg+Pjump)*c%v))/den
   end subroutine get_plane

   !> Force A_I of the plane at zero mass flux, the FCplane of face_rec_cap_C (get_plane without its flux solve)
   subroutine get_plane_A0(this,VF,Q,Pjump,Ul,Ug,ierr,AI0)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(in)    :: Q
      real(WP),                          intent(in)    :: Pjump,Ul,Ug
      integer,                           intent(out)   :: ierr
      real(WP),                          intent(out)   :: AI0
      real(WP), dimension(size(Q)) :: Qc
      type(vfc_ctx) :: c
      real(WP) :: VFc,Y0
      AI0=0.0_WP
      VFc=VF; Qc=Q
      call face_C_start(this,VFc,Qc,Pjump,c%st,Y0,ierr)
      if (ierr.ne.RELAX_OK) return
      if (Ul+Ug.le.0.0_WP) return
      c%pj=Pjump
      c%v=c%st%Vl/c%st%ml
      c%e=c%st%El/c%st%ml
      AI0=plane_A(this,c,(Ul*c%st%Tl+Ug*c%st%Tg)/(Ul+Ug))
   end subroutine get_plane_A0

   !> Start of the step with C on: a negative transported vapor is zero, a dry gas is seeded along d_C, M is restored; Y0 is the start Y_v before the seed
   subroutine face_C_start(this,VF,Q,Pjump,st,Y0,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      type(phasic_state),                intent(out)   :: st
      real(WP),                          intent(out)   :: Y0
      integer,                           intent(out)   :: ierr
      integer :: iV
      iV=this%iVQ()
      Y0=0.0_WP
      Q(iV)=max(Q(iV),0.0_WP)
      ! Air at the round-off of the gas mass counts as vapor: it would keep a pure vapor from condensing completely
      if (Q(2)-Q(iV).le.16.0_WP*epsilon(1.0_WP)*Q(2)) Q(iV)=max(Q(2),0.0_WP)
      if (Q(2).gt.0.0_WP) Y0=min(Q(iV)/Q(2),1.0_WP)
      call this%get_state(VF,Q,Pjump,st,ierr)
      if (ierr.ne.RELAX_OK) return
      if (st%dry_gas) call this%transfer(this%get_dir(st,Pjump),[0.0_WP,0.0_WP,this%xv_dry_seed*st%ma*this%gas%R(this%indA)/this%gas%R(this%indV)],Pjump,VF,Q)
      call this%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) return
      call this%get_state(VF,Q,Pjump,st,ierr)
   end subroutine face_C_start

   !> One sub-step h of the step with C on from the state st of (VF,Q); tleft the time left after it, dt the whole step, Y0 the start Y_v of the call
   subroutine vfc_solve(this,VF,Q,Pjump,st,in,h,tleft,dt,Y0,out,outcome,dtp,held)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)    :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump,h,tleft,dt,Y0
      type(phasic_state),                intent(in)    :: st
      type(face_C_input),                intent(in)    :: in
      type(face_C_output),               intent(inout) :: out
      integer,                           intent(out)   :: outcome
      real(WP),                          intent(out)   :: dtp
      logical,                           intent(out)   :: held
      type(vfc_ctx) :: c
      type(vfc_trial) :: t
      real(WP) :: G0,F,root
      logical :: ok,gate
      outcome=FACE_C_FAIL
      dtp=h
      F=0.0_WP; G0=0.0_WP
      held=.false.
      c%st=st; c%in=in
      c%pj=Pjump; c%dt=h; c%tleft=tleft; c%Y0=Y0
      if (in%Yrec.ge.0.0_WP) c%Y0=in%Yrec
      call vfc_coefs(this,c)
      call vfc_end_state(this,c,c%mg,0.0_WP,h,G0,t)
      if (trc) print '(a,l2,a,3es14.6,a,8es14.6,a,l2,3es14.6)','   start chem',c%chem,' h,G0,mg ',h,G0,c%mg,' st Vl,Vg,ml,pl,pg,Tl,Tg,ma ',st%Vl,st%Vg,st%ml,st%pl,st%pg,st%Tl,st%Tg,st%ma,' G0 state ok,Tl,Tg,pg ',t%ok,t%Tl,t%Tg,t%pg
      if (.not.c%chem) then
         ! No chemical rate in this cell: end state at m_g'=m_g0
         if (.not.t%ok) then
            if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 1: h,G0,F ',1,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
            return
         end if
      else if (G0.lt.0.0_WP) then
         ! Evaporates at its start: complete evaporation if eq. vfc_evaproot still evaporates at dt'=h
         gate=in%rBl+c%Ah.gt.0.0_WP.or.c%f.le.0.0_WP
         if (in%plane) gate=in%rBl+in%AUg.gt.0.0_WP.or.in%AUl.le.0.0_WP
         if (gate) then
            call vfc_evap_state(this,c,h,F,t)
            if (t%ok.and.F.le.0.0_WP) then
               call vfc_complete_evap(this,VF,Q,c,F,dt,out,outcome,dtp)
               return
            end if
         end if
         evaporation: block
            real(WP) :: lo,flo,hi,fhi
            integer :: it
            lo=0.0_WP; flo=G0
            hi=1.0e-3_WP*c%mg
            do it=1,200
               fhi=vfc_resid(this,RES_DM,c,hi)
               if (fhi.ge.0.0_WP) exit
               lo=hi; flo=fhi
               hi=4.0_WP*hi
            end do
            if (fhi.lt.0.0_WP) then
               if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 2: h,G0,F ',2,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
               return
            end if
            call vfc_brent(this,RES_DM,c,lo,hi,flo,fhi,root,ok)
            if (.not.ok) then
               if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 3: h,G0,F ',3,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
               return
            end if
            call vfc_end_state(this,c,c%mg+root,root,h,F,t)
         end block evaporation
      else
         ! Condenses: lower bound of m_g' from the air (Y_v'=0)
         c%lb=max(0.0_WP,st%ma-h*in%rBv*in%YvB)
         if (in%Hrec.gt.0.0_WP) then
            receiver: block
               real(WP) :: mmin,Gmin
               call vfc_min_mass(this,c,mmin,ok)
               if (.not.ok) then
                  if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 4: h,G0,F ',4,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
                  return
               end if
               if (mmin.gt.c%lb) then
                  call vfc_end_state(this,c,mmin,mmin-c%mg,h,Gmin,t)
                  held=Gmin.ge.0.0_WP
                  if (.not.held) then
                     ! Root between m_g,min' and m_g0
                     call vfc_brent(this,RES_W,c,log((mmin-c%lb)/(c%mg-c%lb)),0.0_WP,Gmin,G0,root,ok)
                     if (.not.ok) then
                        if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 5: h,G0,F ',5,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
                        return
                     end if
                     root=c%lb+(c%mg-c%lb)*exp(root)
                     call vfc_end_state(this,c,root,root-c%mg,h,F,t)
                  end if
               else
                  call vfc_solve_log(this,c,G0,t,ok)
                  if (.not.ok) then
                     if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 6: h,G0,F ',6,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
                     return
                  end if
               end if
            end block receiver
         else
            F=-big
            if (c%lb.le.0.0_WP) then
               call vfc_end_state(this,c,0.0_WP,-c%mg,h,F,t)
               if (F.ge.0.0_WP.and.t%ok) then
                  call vfc_complete_cond(this,VF,Q,c,F,dt,out,outcome,dtp)
                  return
               end if
            end if
            if (F.ge.0.0_WP) then
               ! No state at m_g'=0: root nearest to m_g0
               call vfc_solve_scan(this,c,G0,t,ok)
            else
               call vfc_solve_log(this,c,G0,t,ok)
            end if
            if (.not.ok) then
               if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 7: h,G0,F ',7,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
               return
            end if
         end if
      end if
      if (.not.t%ok) then
         if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 8: h,G0,F ',8,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
         return
      end if
      update: block
         real(WP) :: dUBl,dUBg,hg,Qex
         real(WP), dimension(size(Q)) :: Qn
         real(WP) :: VFn
         integer :: iV,ier
         iV=this%iVQ()
         dUBl=h*in%rBl*(in%TBl-t%Tl)
         dUBg=h*in%rBg*(in%TBg-t%Tg)
         ! dt*h_g=dU_Bg+Q_l, Q_l from the exchange itself: dU_Bl-dt*h_l carries the round-off of the liquid heat
         if (in%plane) then
            Qex=h*t%Ql
         else
            Qex=h*c%Ah*t%dTlg+c%lam*t%dm
         end if
         hg=dUBg+Qex
         ! Eq. vfc_update
         Qn=Q
         VFn=VF+(t%dV-c%v*t%dm)
         Qn(3)=Q(3)-st%pl*t%dV+(dUBl-Qex)-c%e*t%dm
         Qn(4)=Q(4)+(st%pl-Pjump)*t%dV+hg+(c%e+Pjump*c%v)*t%dm+in%hB*t%dB
         Qn(1)=Q(1)-t%dm
         Qn(2)=Q(2)+t%dm
         Qn(iV)=Q(iV)+t%dm+t%dB
         call this%admissible(VFn,Qn,Pjump,ier)
         if (ier.ne.RELAX_OK) then
            if (trc) print '(a,i0,a,3es13.5,a,l2,4es14.6)','   vfc_solve exit 9: h,G0,F ',9,' ',h,G0,F,' t%ok,dm,Tl,Tg,pg ',t%ok,t%dm,t%Tl,t%Tg,t%pg
            return
         end if
         VF=VFn; Q=Qn
      end block update
      outcome=FACE_C_BOTH
      call vfc_accumulate(c,t,h,dt,out)
   end subroutine vfc_solve

   !> Start quantities and rate ratios of the step with C on (eq. vfc_res)
   subroutine vfc_coefs(this,c)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)    :: this
      type(vfc_ctx),                     intent(inout) :: c
      real(WP) :: rho,sig,wl
      associate (st=>c%st,in=>c%in)
         c%v=st%Vl/st%ml
         c%e=st%El/st%ml
         rho=st%ml/st%Vl
         c%Gl=this%liq%get_gruneisen_from_rho_e(rho=rho,e=c%e,y=[1.0_WP])
         c%cvl=this%liq%get_cv_from_rho_e(rho=rho,e=c%e,y=[1.0_WP])
         c%Ks=rho*st%cl**2
         c%mg=st%mv+st%ma
         c%ev=this%gas%cv(this%indV)*st%Tg+this%gas%q(this%indV)
         c%ea=this%gas%cv(this%indA)*st%Tg+this%gas%q(this%indA)
         c%chem=in%AUC.gt.0.0_WP.and.in%AUl+in%AUg.gt.0.0_WP
         wl=0.0_WP
         if (in%AUl+in%AUg.gt.0.0_WP) wl=in%AUl/(in%AUl+in%AUg)
         c%Ah=wl*in%AUg
         ! r_CT/r_C, r_TC/r_C, 1/r_C
         c%f=0.0_WP; c%lam=0.0_WP; c%invrC=0.0_WP
         if (c%chem) then
            sig=st%sv-st%sl
            c%f=wl*sig
            c%lam=st%Tl*c%f
            c%invrC=1.0_WP/in%AUC+st%Tl*sig**2/(in%AUl+in%AUg)
         end if
         ! Plane at the end state: only the conductances are fixed over the step
         if (in%plane) then
            c%AUl=in%AUl; c%AUg=in%AUg; c%kap=in%kap
            c%chem=in%AUl+in%AUg.gt.0.0_WP.and.(in%kap.gt.0.0_WP.or.st%ma.le.0.0_WP)
            c%Ah=0.0_WP; c%f=0.0_WP; c%lam=0.0_WP; c%invrC=0.0_WP
         end if
      end associate
   end subroutine vfc_coefs

   !> Mole fraction of the vapor from the mass fractions of vapor and air
   pure real(WP) function vfc_xv(this,Yv,Ya) result(xv)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      real(WP),                          intent(in) :: Yv,Ya
      xv=Yv*this%gas%R(this%indV)/(Yv*this%gas%R(this%indV)+Ya*this%gas%R(this%indA))
   end function vfc_xv

   !> Chemical potential of the vapor at its partial pressure, as in gas_state
   pure real(WP) function vfc_muv(this,pv,T) result(mu)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      real(WP),                          intent(in) :: pv,T
      associate (g=>this%gas,i=>this%indV)
         mu=g%cp(i)*T+g%q(i)-T*(g%cp(i)*log(T)-g%R(i)*log(max(pv,tiny(1.0_WP)))+g%qp(i))
      end associate
   end function vfc_muv

   !> Composition of the gas at m_g'=mg after the time dt (eq. vfc_comp): Y_v' and 1-Y_v' from their own numerators, 0/0 gives Y_v'=1
   pure subroutine vfc_comp(c,mg,dt,Yv,Ya)
      implicit none
      type(vfc_ctx), intent(in)  :: c
      real(WP),      intent(in)  :: mg,dt
      real(WP),      intent(out) :: Yv,Ya
      real(WP) :: x
      x=dt*c%in%rBv
      Ya=0.0_WP
      Yv=1.0_WP
      if (mg+x.gt.0.0_WP) then
         Ya=(c%st%ma+x*(1.0_WP-c%in%YvB))/(mg+x)
         if (x+c%st%ma.gt.0.0_WP) Yv=(mg-(c%st%ma-x*c%in%YvB))/(mg+x)
      end if
   end subroutine vfc_comp

   !> One trial (m_g',dm_l,dt), eqs. vfc_comp, vfc_heat, vfc_vol, vfc_root: G = left minus right side of vfc_root, t the end state.
   !> Sums ordered as in the tex, Evaluation in double precision
   subroutine vfc_end_state(this,c,mg,dm,dt,G,t)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: mg,dm,dt
      real(WP),                          intent(out) :: G
      type(vfc_trial),                   intent(out) :: t
      real(WP) :: bl,bg,a,Ya,ml,Cvl,Cv,Rm,W,A1,A2,det,epsB
      real(WP) :: r1,r2,s1,s2,t01,t02,t03,t11,t12,t13,H0,H1
      real(WP) :: aP,P0,dVm,Vm,Pm,Tm,B,Dq,yy,FC
      if (c%in%plane) then
         call vfc_end_plane(this,c,mg,dm,dt,G,t)
         return
      end if
      associate (st=>c%st,in=>c%in)
         t%dm=dm
         ml=st%ml-dm
         if (ml.le.0.0_WP) then
            G=big
            return
         end if
         bl=dt*in%rBl
         bg=dt*in%rBg
         a=dt*c%Ah
         ! Eq. vfc_comp, dm_Bv from the air
         call vfc_comp(c,mg,dt,t%Yv,Ya)
         if (.not.c%chem) t%Yv=max(t%Yv,0.0_WP)
         if (c%chem.and.t%Yv.le.0.0_WP) then
            G=-big
            return
         end if
         t%mv=t%Yv*mg
         t%ma=Ya*mg
         t%dB=st%ma-t%ma
         temperatures: block
            Cv=t%mv*this%gas%cv(this%indV)+t%ma*this%gas%cv(this%indA)
            Rm=t%mv*this%gas%R(this%indV)+t%ma*this%gas%R(this%indA)
            W=st%Vg+c%v*dm
            Cvl=ml*c%cvl
            epsB=in%hB-c%ev+c%ea
            ! Eq. vfc_heat, expanded determinant, unknowns T_k'-T_g0: r at dV_l=0, s per unit dV_l
            A1=Cvl+bl
            A2=Cv+bg
            det=A1*A2+a*(A1+A2)
            r1=Cvl*(st%Tl-st%Tg)+bl*(in%TBl-st%Tg)-c%lam*dm
            r2=bg*(in%TBg-st%Tg)+(c%lam+c%e+c%pj*c%v-c%ev)*dm+epsB*t%dB
            s1=-c%Gl*st%Tl*c%cvl/c%v
            s2=st%pl-c%pj
            ! Limit m_g'->0 with no conductance at the gas: T_g' grows without bound if the gas gains energy, else it reaches zero
            if (det.le.0.0_WP) then
               G=big
               if (r2+s2*W.gt.0.0_WP) G=-big
               return
            end if
            t01=((A2+a)*r1+a*r2)/det
            t02=(a*r1+(A1+a)*r2)/det
            t11=((A2+a)*s1+a*s2)/det
            t12=(a*s1+(A1+a)*s2)/det
            ! T_l'-T_g' from its own numerator
            t03=(A2*r1-A1*r2)/det
            t13=(A2*s1-A1*s2)/det
         end block temperatures
         volume: block
            ! dt*h_l=H0+H1*dV_l from the energy balance of the liquid
            H0=Cvl*(t01-(st%Tl-st%Tg))
            H1=Cvl*t11-s1
            ! Eq. vfc_vol, p_g'=P0-aP*dV_l
            aP=(c%Ks-c%Gl*H1)/(ml*c%v)
            P0=st%pl-c%pj+c%Gl*H0/(ml*c%v)
            ! dV_l relative to the value dVm at which p_g' or V_g' first reaches zero
            if (P0.ge.aP*W) then
               dVm=W
               Vm=0.0_WP
               Pm=P0-aP*W
            else
               dVm=P0/aP
               Vm=W-dVm
               Pm=0.0_WP
            end if
            Tm=st%Tg+t02+t12*dVm
            if (Tm.le.0.0_WP) then
               G=big
               return
            end if
            B=aP*Vm+Pm+Rm*t12
            Dq=sqrt(B*B+4.0_WP*aP*Rm*Tm)
            if (B.gt.0.0_WP) then
               yy=2.0_WP*Rm*Tm/(B+Dq)
            else
               yy=(Dq-B)/(2.0_WP*aP)
            end if
            t%dV=dVm-yy
            t%pg=Pm+aP*yy
            t%Tl=st%Tg+t01+t11*t%dV
            t%Tg=st%Tg+t02+t12*t%dV
            t%dTlg=t03+t13*t%dV
            t%hl=H0+H1*t%dV
         end block volume
         if (t%Tg.le.0.0_WP) then
            G=big
            return
         end if
         if (t%pg.le.0.0_WP) then
            G=-big
            return
         end if
         t%ok=.true.
         ! Eq. vfc_root
         G=0.0_WP
         if (.not.c%chem) return
         FC=st%Tg*(((t%pg+c%pj)*c%v+c%e-vfc_muv(this,vfc_xv(this,t%Yv,Ya)*t%pg,t%Tg))/t%Tg-st%sl)
         G=dm*c%invrC/dt-FC-c%f*t%dTlg
      end associate
   end subroutine vfc_end_state

   !> Limit m_l'->0 after the time dt, eqs. vfc_evap, vfc_evapTg: F = left minus right side of eq. vfc_evaproot
   subroutine vfc_evap_state(this,c,dt,F,t)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: dt
      real(WP),                          intent(out) :: F
      type(vfc_trial),                   intent(out) :: t
      real(WP) :: mg,Ya,Cv,Rm,Dl,w,k,epsB,FC
      if (c%in%plane) then
         call vfc_evap_plane(this,c,dt,F,t)
         return
      end if
      associate (st=>c%st,in=>c%in)
         mg=c%mg+st%ml
         t%dm=st%ml
         call vfc_comp(c,mg,dt,t%Yv,Ya)
         t%mv=t%Yv*mg
         t%ma=Ya*mg
         t%dB=st%ma-t%ma
         Cv=t%mv*this%gas%cv(this%indV)+t%ma*this%gas%cv(this%indA)
         Rm=t%mv*this%gas%R(this%indV)+t%ma*this%gas%R(this%indA)
         epsB=in%hB-c%ev+c%ea
         Dl=in%rBl+c%Ah
         w=0.0_WP
         k=0.0_WP
         if (Dl.gt.0.0_WP) then
            w=in%rBl/Dl
            k=in%rBl*c%Ah/Dl
         end if
         ! Eq. vfc_evapTg
         t%Tg=st%Tg+(dt*in%rBg*(in%TBg-st%Tg)+dt*k*(in%TBl-st%Tg)+epsB*t%dB+(w*c%lam+c%e+c%pj*c%v-c%ev)*st%ml)/(Cv+dt*(in%rBg+k))
         if (t%Tg.le.0.0_WP) then
            F=big
            return
         end if
         t%pg=Rm*t%Tg/(st%Vl+st%Vg)
         if (Dl.gt.0.0_WP) t%dTlg=(in%rBl*(in%TBl-t%Tg)-c%lam*st%ml/dt)/Dl
         t%Tl=t%Tg+t%dTlg
         t%ok=.true.
         ! Eq. vfc_evaproot
         FC=st%Tg*(((t%pg+c%pj)*c%v+c%e-vfc_muv(this,vfc_xv(this,t%Yv,Ya)*t%pg,t%Tg))/t%Tg-st%sl)
         if (Dl.gt.0.0_WP) then
            F=st%ml/dt*(c%invrC+st%Tl*c%f**2/Dl)-FC-c%f*w*(in%TBl-t%Tg)
         else if (c%f.gt.0.0_WP) then
            F=big
         else
            F=st%ml/dt*c%invrC-FC
         end if
      end associate
   end subroutine vfc_evap_state

   !> vfc_end_state with the plane at the end state: heat system with al,alp,Lam of the flux dm/dt, G = the kinetic law at T_I
   subroutine vfc_end_plane(this,c,mg,dm,dt,G,t)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: mg,dm,dt
      real(WP),                          intent(out) :: G
      type(vfc_trial),                   intent(out) :: t
      real(WP) :: bl,bg,Ya,ml,Cvl,Cv,Rm,W,A1,A2,det,epsB,m,al,alp,Lam,b,den,a,ap,xl
      real(WP) :: r1,r2,s1,s2,t01,t02,t03,t11,t12,t13,H0,H1,Kv,P0,dVm,Vm,Pm,Tm,Bv,Dq,yy
      associate (st=>c%st,in=>c%in)
         t%dm=dm
         ml=st%ml-dm
         if (ml.le.0.0_WP) then
            G=big
            return
         end if
         bl=dt*in%rBl
         bg=dt*in%rBg
         call vfc_comp(c,mg,dt,t%Yv,Ya)
         if (.not.c%chem) t%Yv=max(t%Yv,0.0_WP)
         if (c%chem.and.t%Yv.le.0.0_WP) then
            G=-big
            return
         end if
         t%mv=t%Yv*mg
         t%ma=Ya*mg
         t%dB=st%ma-t%ma
         m=dm/dt
         call plane_coefs(this,c,m,al,alp,Lam,b,den)
         if (c%chem.and..not.den.gt.0.0_WP) then
            G=sign(big,dm)
            return
         end if
         a=dt*al
         ap=dt*alp
         temperatures: block
            Cv=t%mv*this%gas%cv(this%indV)+t%ma*this%gas%cv(this%indA)
            Rm=t%mv*this%gas%R(this%indV)+t%ma*this%gas%R(this%indA)
            W=st%Vg+c%v*dm
            Cvl=ml*c%cvl
            epsB=in%hB-c%ev+c%ea
            ! [A1+ap,-a;-ap,A2+a]*[x_l;x_g]=[r1+s1*dV;r2+s2*dV], x_k=T_k'-T_g0
            A1=Cvl+bl
            A2=Cv+bg
            det=A1*A2+a*A1+ap*A2
            r1=Cvl*(st%Tl-st%Tg)+bl*(in%TBl-st%Tg)-Lam*dm
            r2=bg*(in%TBg-st%Tg)+(Lam+c%e+c%pj*c%v-c%ev)*dm+epsB*t%dB
            s1=-c%Gl*st%Tl*c%cvl/c%v
            s2=st%pl-c%pj
            if (det.le.0.0_WP) then
               G=big
               if (r2+s2*W.gt.0.0_WP) G=-big
               return
            end if
            t01=((A2+a)*r1+a*r2)/det
            t02=(ap*r1+(A1+ap)*r2)/det
            t11=((A2+a)*s1+a*s2)/det
            t12=(ap*s1+(A1+ap)*s2)/det
            ! x_l-x_g from its own numerator, ap-a=dt*AUl*m*cp_v/den
            t03=((A2-(ap-a))*r1-(A1+(ap-a))*r2)/det
            t13=((A2-(ap-a))*s1-(A1+(ap-a))*s2)/det
         end block temperatures
         ! Volume and pressure as in vfc_end_state
         volume: block
            H0=Cvl*(t01-(st%Tl-st%Tg))
            H1=Cvl*t11-s1
            Kv=(c%Ks-c%Gl*H1)/(ml*c%v)
            P0=st%pl-c%pj+c%Gl*H0/(ml*c%v)
            if (P0.ge.Kv*W) then
               dVm=W
               Vm=0.0_WP
               Pm=P0-Kv*W
            else
               dVm=P0/Kv
               Vm=W-dVm
               Pm=0.0_WP
            end if
            Tm=st%Tg+t02+t12*dVm
            if (Tm.le.0.0_WP) then
               G=big
               return
            end if
            Bv=Kv*Vm+Pm+Rm*t12
            Dq=sqrt(Bv*Bv+4.0_WP*Kv*Rm*Tm)
            if (Bv.gt.0.0_WP) then
               yy=2.0_WP*Rm*Tm/(Bv+Dq)
            else
               yy=(Dq-Bv)/(2.0_WP*Kv)
            end if
            t%dV=dVm-yy
            t%pg=Pm+Kv*yy
            xl=t01+t11*t%dV
            t%Tl=st%Tg+xl
            t%Tg=st%Tg+t02+t12*t%dV
            t%dTlg=t03+t13*t%dV
            t%hl=H0+H1*t%dV
         end block volume
         if (t%Tg.le.0.0_WP) then
            G=big
            return
         end if
         if (t%pg.le.0.0_WP) then
            G=-big
            return
         end if
         t%ok=.true.
         G=0.0_WP
         t%Ql=al*t%dTlg
         if (.not.c%chem) return
         ! Q_l=al*(x_l-x_g)+(alp-al)*x_l+Lam*m
         t%Ql=t%Ql+c%AUl*m*(this%gas%cp(this%indV)*t%Tl+this%gas%q(this%indV)-c%e-(st%pg+c%pj)*c%v)/den
         G=plane_G(this,c,m,b,den,t,Ya)
      end associate
   end subroutine vfc_end_plane

   !> vfc_evap_state with the plane at the end state: limit m_l'->0 at the flux ml/dt
   subroutine vfc_evap_plane(this,c,dt,F,t)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: dt
      real(WP),                          intent(out) :: F
      type(vfc_trial),                   intent(out) :: t
      real(WP) :: mg,Ya,Cv,Rm,Dl,w,k,epsB,m,al,alp,Lam,b,den,xl,xg
      associate (st=>c%st,in=>c%in)
         mg=c%mg+st%ml
         t%dm=st%ml
         call vfc_comp(c,mg,dt,t%Yv,Ya)
         t%mv=t%Yv*mg
         t%ma=Ya*mg
         t%dB=st%ma-t%ma
         Cv=t%mv*this%gas%cv(this%indV)+t%ma*this%gas%cv(this%indA)
         Rm=t%mv*this%gas%R(this%indV)+t%ma*this%gas%R(this%indA)
         epsB=in%hB-c%ev+c%ea
         m=st%ml/dt
         call plane_coefs(this,c,m,al,alp,Lam,b,den)
         if (c%chem.and..not.den.gt.0.0_WP) then
            F=big
            return
         end if
         ! Without liquid heat capacity; Dl=0 only with AUl=0 and rBl=0, then Q_l=0 and x_l=x_g
         Dl=in%rBl+alp
         w=0.0_WP
         k=0.0_WP
         if (Dl.gt.0.0_WP) then
            w=in%rBl/Dl
            k=in%rBl*al/Dl
         end if
         xg=(dt*in%rBg*(in%TBg-st%Tg)+epsB*t%dB+(c%e+c%pj*c%v-c%ev)*st%ml+dt*w*(alp*(in%TBl-st%Tg)+Lam*m))/(Cv+dt*(in%rBg+k))
         xl=xg
         if (Dl.gt.0.0_WP) xl=(in%rBl*(in%TBl-st%Tg)+al*xg-Lam*m)/Dl
         t%Tg=st%Tg+xg
         if (t%Tg.le.0.0_WP) then
            F=big
            return
         end if
         t%pg=Rm*t%Tg/(st%Vl+st%Vg)
         t%Tl=st%Tg+xl
         t%dTlg=xl-xg
         t%Ql=alp*xl-al*xg+Lam*m
         t%ok=.true.
         F=0.0_WP
         if (c%chem) F=plane_G(this,c,m,b,den,t,Ya)
      end associate
   end subroutine vfc_evap_plane

   !> Residuals of the bracketed iterations of the step with C on
   real(WP) function vfc_resid(this,kind,c,x) result(r)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      integer,                           intent(in) :: kind
      type(vfc_ctx),                     intent(in) :: c
      real(WP),                          intent(in) :: x
      type(vfc_trial) :: t
      real(WP) :: mg,Yv,Ya,h,FCI,TI,pe,YI,xI
      select case (kind)
      case (RES_W)
         ! Unknown: logarithm of the distance of m_g' from its lower bound
         mg=c%lb+(c%mg-c%lb)*exp(x)
         call vfc_end_state(this,c,mg,mg-c%mg,c%dt,r,t)
      case (RES_DM)
         call vfc_end_state(this,c,c%mg+x,x,c%dt,r,t)
      case (RES_COND)
         call vfc_end_state(this,c,0.0_WP,-c%mg,x,r,t)
      case (RES_EVAP)
         call vfc_evap_state(this,c,x,r,t)
      case (RES_CAP)
         ! Eqs. vfc_rec, vfc_recsub at m_g'=x
         call vfc_comp(c,x,c%dt,Yv,Ya)
         h=c%in%Hrec*exp(min(c%in%rBv*c%tleft/x,600.0_WP))
         r=Yv*x-c%Y0*h
         ! An air condition that reads 0>=0 for every m_g' does not bound it
         if (Ya.gt.0.0_WP.or.c%Y0.lt.1.0_WP) r=min(r,Ya*x-(1.0_WP-c%Y0)*h)
      case (RES_FILM)
         ! Eqs. cr_FCm, cr_pve, cr_dif, cr_kin at the flux x; Y_v^I<0 is evaluated with x_v=0
         associate (st=>c%st,Rv=>this%gas%R(this%indV))
            FCI=st%F(3)+c%AUl*c%sig/(c%AUl+c%AUg)*st%F(2)-st%Tl*c%sig**2/(c%AUl+c%AUg)*x
            TI=st%Tg+(FCI-st%F(3))/c%sig
            pe=exp(log(st%xv*st%pg)+FCI/(Rv*TI))
            xI=1.0_WP
            if (c%Yv.lt.1.0_WP) then
               YI=1.0_WP-(1.0_WP-c%Yv)*exp(min(-x/c%kap,600.0_WP))
               xI=0.0_WP
               if (YI.ge.0.0_WP) xI=vfc_xv(this,YI,1.0_WP-YI)
            end if
            r=x-2.0_WP*this%accom/(2.0_WP-this%accom)*(pe-xI*st%pg)/sqrt(2.0_WP*Pi*Rv*st%Tg)
         end associate
      case (RES_PLANE)
         ! Kinetic law at T_I minus the flux x, TI and A_I from the plane at x
         plane: block
            real(WP) :: TI,AI,dxm
            call plane_state(this,c,x,TI,AI)
            ! Without a positive T_I the sign of x says on which side the root is
            if (TI.le.0.0_WP) then
               r=sign(big,x)
            else
               associate (st=>c%st,Rv=>this%gas%R(this%indV),Ra=>this%gas%R(this%indA))
                  ! x_v-x_v(Y_I) from Y_I-Y_v
                  dxm=0.0_WP
                  if (c%Yv.lt.1.0_WP) then
                     YI=-(1.0_WP-c%Yv)*expm1(min(-x/c%kap,500.0_WP))
                     if (c%Yv+YI.gt.0.0_WP) then
                        dxm=-Rv*Ra*YI/((c%Yv*Rv+(1.0_WP-c%Yv)*Ra)*((c%Yv+YI)*Rv+(1.0_WP-c%Yv-YI)*Ra))
                     else
                        dxm=st%xv
                     end if
                  end if
                  r=x-plane_K(this,c)/sqrt(TI)*(st%xv*st%pg*expm1(max(min(AI/(Rv*TI),300.0_WP),-600.0_WP))+st%pg*dxm)
               end associate
            end if
         end block plane
      case default
         r=0.0_WP
      end select
   end function vfc_resid

   !> Brent's bracketed root of vfc_resid to 4 epsilon, at most 200 evaluations; beyond Fbis only bisection
   subroutine vfc_brent(this,kind,c,xa,xb,fxa,fxb,root,ok)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      integer,                           intent(in)  :: kind
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: xa,xb,fxa,fxb
      real(WP),                          intent(out) :: root
      logical,                           intent(out) :: ok
      real(WP) :: a,b,d,fa,fb,fd,step,last,tol,xm,p,q,r,s
      logical :: interp
      integer :: it
      a=xa; fa=fxa
      b=xb; fb=fxb
      d=a; fd=fa
      step=b-a; last=step
      root=b
      ok=.false.
      if ((fa.gt.0.0_WP.and.fb.gt.0.0_WP).or.(fa.lt.0.0_WP.and.fb.lt.0.0_WP)) return
      do it=1,200
         if ((fb.gt.0.0_WP.and.fd.gt.0.0_WP).or.(fb.lt.0.0_WP.and.fd.lt.0.0_WP)) then
            d=a; fd=fa
            step=b-a; last=step
         end if
         if (abs(fd).lt.abs(fb)) then
            a=b; b=d; d=a
            fa=fb; fb=fd; fd=fa
         end if
         tol=2.0_WP*epsilon(1.0_WP)*abs(b)+tiny(1.0_WP)
         xm=0.5_WP*(d-b)
         if (abs(xm).le.tol.or.fb.eq.0.0_WP) then
            root=b
            ok=.true.
            return
         end if
         interp=abs(last).ge.tol.and.abs(fa).gt.abs(fb).and.max(abs(fa),abs(fd)).lt.Fbis
         if (interp) then
            s=fb/fa
            if (a.eq.d) then
               p=2.0_WP*xm*s
               q=1.0_WP-s
            else
               q=fa/fd
               r=fb/fd
               p=s*(2.0_WP*xm*q*(q-r)-(b-a)*(r-1.0_WP))
               q=(q-1.0_WP)*(r-1.0_WP)*(s-1.0_WP)
            end if
            if (p.gt.0.0_WP) q=-q
            p=abs(p)
            interp=2.0_WP*p.lt.min(3.0_WP*xm*q-abs(tol*q),abs(last*q))
         end if
         if (interp) then
            last=step
            step=p/q
         else
            step=xm
            last=step
         end if
         a=b; fa=fb
         if (abs(step).gt.tol) then
            b=b+step
         else
            b=b+sign(tol,xm)
         end if
         fb=vfc_resid(this,kind,c,b)
      end do
   end subroutine vfc_brent

   !> Root of eq. vfc_root nearest to m_g0 from below, bracketed by steps of m_g' that double up to m_g0/2, then halvings of m_g'
   subroutine vfc_solve_scan(this,c,G0,t,ok)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: G0
      type(vfc_trial),                   intent(out) :: t
      logical,                           intent(out) :: ok
      real(WP) :: hi,fhi,lo,flo,root,G
      integer :: it
      hi=0.0_WP; fhi=G0
      do it=1,60
         if (it.le.10) then
            lo=-c%mg*0.5_WP**(11-it)
         else
            lo=-c%mg*(1.0_WP-0.5_WP**(it-9))
         end if
         call vfc_end_state(this,c,c%mg+lo,lo,c%dt,flo,t)
         if (flo.lt.0.0_WP) exit
         ok=.false.
         if (.not.t%ok) return
         hi=lo; fhi=flo
      end do
      ok=.false.
      if (flo.ge.0.0_WP) return
      call vfc_brent(this,RES_DM,c,lo,hi,flo,fhi,root,ok)
      if (ok) call vfc_end_state(this,c,c%mg+root,root,c%dt,G,t)
   end subroutine vfc_solve_scan

   !> Root of eq. vfc_root below m_g0 on the logarithm of the distance of m_g' from its lower bound, G0>=0 at m_g0
   subroutine vfc_solve_log(this,c,G0,t,ok)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: G0
      type(vfc_trial),                   intent(out) :: t
      logical,                           intent(out) :: ok
      real(WP) :: w0,f0,root,mg,G
      ok=.false.
      w0=-1.0_WP
      f0=vfc_resid(this,RES_W,c,w0)
      do while (f0.gt.0.0_WP.and.w0.gt.-1000.0_WP)
         w0=2.0_WP*w0
         f0=vfc_resid(this,RES_W,c,w0)
      end do
      if (f0.gt.0.0_WP) return
      call vfc_brent(this,RES_W,c,w0,0.0_WP,f0,G0,root,ok)
      if (.not.ok) return
      mg=c%lb+(c%mg-c%lb)*exp(root)
      call vfc_end_state(this,c,mg,mg-c%mg,c%dt,G,t)
   end subroutine vfc_solve_log

   !> Lower bound m_g,min' of a receiver (eqs. vfc_rec, vfc_recsub); a start state that misses the condition by rounding gives m_g0
   subroutine vfc_min_mass(this,c,mmin,ok)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(out) :: mmin
      logical,                           intent(out) :: ok
      real(WP) :: lo,hi,flo,fhi
      integer :: it
      ok=.true.
      mmin=c%mg
      hi=c%mg
      fhi=vfc_resid(this,RES_CAP,c,hi)
      if (fhi.le.0.0_WP) return
      mmin=c%lb
      do it=1,200
         lo=c%lb+(c%mg-c%lb)*0.5_WP**it
         if (lo.le.c%lb) return
         flo=vfc_resid(this,RES_CAP,c,lo)
         if (flo.lt.0.0_WP) then
            call vfc_brent(this,RES_CAP,c,lo,hi,flo,fhi,mmin,ok)
            return
         end if
         hi=lo; fhi=flo
      end do
   end subroutine vfc_min_mass

   !> Gas vanishes within the sub-step (eqs. vfc_cond, vfc_condY, vfc_condU); Gdt the residual at m_g'=0 after the whole sub-step
   subroutine vfc_complete_cond(this,VF,Q,c,Gdt,dt,out,outcome,dtp)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)    :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      type(vfc_ctx),                     intent(in)    :: c
      real(WP),                          intent(in)    :: Gdt,dt
      type(face_C_output),               intent(inout) :: out
      integer,                           intent(out)   :: outcome
      real(WP),                          intent(out)   :: dtp
      type(vfc_trial) :: t
      real(WP) :: tlo,G,ml,El,p,Tl
      logical :: ok
      outcome=FACE_C_FAIL
      tlo=0.0_WP
      if (c%st%ma.gt.0.0_WP) tlo=c%st%ma/(c%in%rBv*c%in%YvB)
      ! The left side of eq. vfc_root is the smaller one at the lower end of dt'
      call vfc_brent(this,RES_COND,c,tlo,c%dt,-big,Gdt,dtp,ok)
      if (.not.ok) return
      call vfc_end_state(this,c,0.0_WP,-c%mg,dtp,G,t)
      ! Without an end state at m_g'=0 the condensation is refused as well
      outcome=FACE_C_REFUSED
      if (.not.t%ok) return
      ! Eq. vfc_condU
      ml=c%st%ml+c%mg
      El=c%st%El+c%st%Eg-c%pj*c%st%Vg+dtp*c%in%rBl*(c%in%TBl-t%Tl)+dtp*c%in%rBg*(c%in%TBg-t%Tg)+c%in%hB*c%st%ma
      ! Accepted if the liquid has a state, p_l>p_j, and a vapor seed at (p_l-p_j,T_l) does not grow
      if (.not.ml.lt.this%liq%get_rho_max(y=[1.0_WP])) return
      p=this%liq%get_p_from_rho_e(rho=ml,e=El/ml,y=[1.0_WP])
      Tl=this%liq%get_T_from_rho_e(rho=ml,e=El/ml,y=[1.0_WP])
      if (.not.(Tl.gt.0.0_WP.and.p.gt.c%pj)) return
      if (vfc_muv(this,p-c%pj,Tl).lt.this%liq%get_g_from_p_T(p=p,T=Tl,y=[1.0_WP])) return
      VF=1.0_WP
      Q=0.0_WP
      Q(1)=ml
      Q(3)=El
      outcome=FACE_C_COND
      call vfc_accumulate(c,t,dtp,dt,out)
   end subroutine vfc_complete_cond

   !> Liquid used up within the sub-step (eqs. vfc_evaproot, vfc_evapU); Fdt<=0 the residual at dt'=h
   subroutine vfc_complete_evap(this,VF,Q,c,Fdt,dt,out,outcome,dtp)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)    :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      type(vfc_ctx),                     intent(in)    :: c
      real(WP),                          intent(in)    :: Fdt,dt
      type(face_C_output),               intent(inout) :: out
      integer,                           intent(out)   :: outcome
      real(WP),                          intent(out)   :: dtp
      type(vfc_trial) :: t
      real(WP) :: lo,hi,flo,fhi,F
      integer :: it,iV
      logical :: ok
      outcome=FACE_C_FAIL
      dtp=c%dt
      ! Halved from h until the left side is the larger one or T_g'<=0
      hi=c%dt; fhi=Fdt
      lo=hi; flo=fhi
      do it=1,1000
         if (flo.gt.0.0_WP) exit
         hi=lo; fhi=flo
         lo=0.5_WP*lo
         flo=vfc_resid(this,RES_EVAP,c,lo)
      end do
      if (flo.le.0.0_WP) return
      call vfc_brent(this,RES_EVAP,c,lo,hi,flo,fhi,dtp,ok)
      if (.not.ok) return
      call vfc_evap_state(this,c,dtp,F,t)
      if (.not.t%ok) return
      ! Eq. vfc_evapU
      iV=this%iVQ()
      VF=0.0_WP
      Q=0.0_WP
      Q(2)=c%mg+c%st%ml
      Q(4)=c%st%El+c%st%Eg+c%pj*c%st%Vl+dtp*c%in%rBl*(c%in%TBl-t%Tl)+dtp*c%in%rBg*(c%in%TBg-t%Tg)+c%in%hB*t%dB
      Q(iV)=c%st%mv+c%st%ml+t%dB
      outcome=FACE_C_EVAP
      call vfc_accumulate(c,t,dtp,dt,out)
   end subroutine vfc_complete_evap

   !> Add the end state t of a sub-step h, both face sets open, to the weighted output of the step dt
   subroutine vfc_accumulate(c,t,h,dt,out)
      implicit none
      type(vfc_ctx),       intent(in)    :: c
      type(vfc_trial),     intent(in)    :: t
      real(WP),            intent(in)    :: h,dt
      type(face_C_output), intent(inout) :: out
      out%w=out%w+h/dt
      out%T=out%T+h/dt*[t%Tl,t%Tg]
      out%Yv=out%Yv+h/dt*t%Yv
      out%dm=out%dm+t%dm
      out%dmBv=out%dmBv+t%dB
      ! Heat given by the liquid to the plane, r_T*F_T+r_TC*F_C over the step
      if (c%in%plane) then
         out%dUT=out%dUT+h*t%Ql
      else
         out%dUT=out%dUT+h*c%Ah*t%dTlg+c%lam*t%dm
      end if
   end subroutine vfc_accumulate

   !> Rest of the step of a pure liquid at fixed volume and mass (eq. vfc_condT)
   subroutine vfc_rest_liquid(this,VF,Q,in,trest,dt,out)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)    :: this
      real(WP),                          intent(in)    :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      type(face_C_input),                intent(in)    :: in
      real(WP),                          intent(in)    :: trest,dt
      type(face_C_output),               intent(inout) :: out
      real(WP) :: Cl,T,x
      Cl=Q(1)*this%liq%get_cv_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
      T=this%liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
      x=trest*in%rBl/Cl
      T=(T+x*in%TBl)/(1.0_WP+x)
      Q(3)=Q(3)+trest*in%rBl*(in%TBl-T)
      out%w(1)=out%w(1)+trest/dt
      out%T(1)=out%T(1)+trest/dt*T
   end subroutine vfc_rest_liquid

   !> Rest of the step of a pure gas at fixed volume and mass (eq. vfc_evapT)
   subroutine vfc_rest_gas(this,Q,in,trest,dt,out)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)    :: this
      real(WP), dimension(:),            intent(inout) :: Q
      type(face_C_input),                intent(in)    :: in
      real(WP),                          intent(in)    :: trest,dt
      type(face_C_output),               intent(inout) :: out
      real(WP) :: mg,mv,ma,T,x,bg,Yn,dB,epsB,Cv
      integer :: iV
      iV=this%iVQ()
      associate (g=>this%gas,v=>this%indV,a=>this%indA)
         mg=Q(2)
         mv=Q(iV); ma=mg-mv
         T=(Q(4)-mv*g%q(v)-ma*g%q(a))/(mv*g%cv(v)+ma*g%cv(a))
         epsB=in%hB-(g%cv(v)*T+g%q(v))+(g%cv(a)*T+g%q(a))
         x=trest*in%rBv
         bg=trest*in%rBg
         dB=x*(mg*in%YvB-mv)/(mg+x)
         Yn=(mv+dB)/mg
         Cv=(mv+dB)*g%cv(v)+(ma-dB)*g%cv(a)
         T=T+(bg*(in%TBg-T)+epsB*dB)/(Cv+bg)
      end associate
      Q(4)=Q(4)+bg*(in%TBg-T)+in%hB*dB
      Q(iV)=Q(iV)+dB
      out%w(2)=out%w(2)+trest/dt
      out%T(2)=out%T(2)+trest/dt*T
      out%Yv=out%Yv+trest/dt*Yn
      out%dmBv=out%dmBv+dB
   end subroutine vfc_rest_gas

   !> One relaxation step of the first nact transfers (algorithm.tex steps 1-8): dry-gas seed, restore I, frozen exponential
   !> step of F with the Schur complement S (eqs. alg_step, schur), restore I, admissibility of the end state
   subroutine coupled_step(this,nact,nI,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      integer,                           intent(in)    :: nact,nI
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,                           intent(out)   :: ierr
      type(phasic_state) :: st
      real(WP), dimension(3,3) :: D,K0
      real(WP), dimension(3) :: dx,Rv
      real(WP), dimension(:,:), allocatable :: KII,W,S
      real(WP), dimension(:),   allocatable :: dxF
      integer,  dimension(3) :: iF
      integer :: ns,nF,i,j
      logical :: ok
      ! Finite transfers of this call, in the order M, T, C
      nF=0
      iF=0
      do ns=nI+1,nact
         if (this%stage_kind(ns).eq.stage_finite) then
            nF=nF+1
            iF(nF)=ns
         end if
      end do
      ! Steps 1-2: start state; a dry gas is seeded along d_C of the instantaneous stages when C is not off
      call this%get_state(VF,Q,Pjump,st,ierr)
      if (ierr.ne.RELAX_OK) return
      if (nact.eq.3.and.this%stage_kind(3).ne.stage_off.and.st%dry_gas) then
         D=this%get_dir(st,Pjump)
         call this%transfer(D,[0.0_WP,0.0_WP,this%xv_dry_seed*st%ma*this%gas%R(this%indA)/this%gas%R(this%indV)],Pjump,VF,Q)
      end if
      ! Step 3: restore I with the coordinates of F and of the transfers that are off held
      call this%restore_inst(nI,VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) return
      ! Step 4
      if (nF.gt.0) then
         ! Step 5: coefficients at the restored state, Schur complement S=K_FF-K_FI*K_II^-1*K_IF (eq. schur)
         call this%get_state(VF,Q,Pjump,st,ierr)
         if (ierr.ne.RELAX_OK) return
         call this%coupled_coefs(st,Pjump,D,K0)
         allocate(KII(nI,nI),W(nI,nF),S(nF,nF),dxF(nF))
         do j=1,nF
            do i=1,nF
               S(i,j)=K0(iF(i),iF(j))
            end do
            do i=1,nI
               W(i,j)=K0(i,iF(j))
            end do
         end do
         KII=K0(1:nI,1:nI)
         call solve_lin(nI,nF,KII,W,ok)
         if (.not.ok) then
            ierr=RELAX_SINGULAR
            return
         end if
         if (nI.gt.0) S=S-matmul(K0(iF(1:nF),1:nI),W)
         ! Positive diagonal of S; a relaxation time sets R=1/(S_kk*tau) (eq. R_tau), written back into R_T, R_C
         do i=1,nF
            if (.not.S(i,i).gt.0.0_WP) then
               ierr=RELAX_SINGULAR
               return
            end if
            select case (iF(i))
            case (1)
               this%KM=S(i,i)
            case (2)
               if (this%tau_T.gt.0.0_WP) this%R_T=1.0_WP/(S(i,i)*this%tau_T)
               this%KT=S(i,i)
            case (3)
               if (this%tauC.gt.0.0_WP) this%R_C=1.0_WP/(S(i,i)*this%tauC)
               this%KC=S(i,i)
            end select
         end do
         ! Step 6: frozen step dx~_F=dt*R_F*W*F^_F, dx~_I=-K_II^-1*K_IF*dx~_F (eq. alg_step), cell updated along D (eq. update_frozen)
         Rv=[this%R_M,this%R_T,this%R_C]
         dxF=phi1_step(nF,S,Rv(iF(1:nF)),dt,st%F(iF(1:nF)))
         dx=0.0_WP
         dx(iF(1:nF))=dxF
         if (nI.gt.0) dx(1:nI)=-matmul(W,dxF)
         call this%transfer(D,dx,Pjump,VF,Q)
         ! Step 7: restore I again
         call this%restore_inst(nI,VF,Q,Pjump,ierr)
         if (ierr.ne.RELAX_OK) return
      end if
      ! Step 8: conditions of step 1 at the end state
      call this%admissible(VF,Q,Pjump,ierr)
   end subroutine coupled_step

   !> Solve A*X=B (n x n, n x m) by Gaussian elimination with partial pivoting; B is overwritten with X, ok=.false. on a zero pivot
   subroutine solve_lin(n,m,A,B,ok)
      implicit none
      integer,                  intent(in)    :: n,m
      real(WP), dimension(n,n), intent(in)    :: A
      real(WP), dimension(n,m), intent(inout) :: B
      logical,                  intent(out)   :: ok
      real(WP), dimension(n,n) :: M2
      real(WP), dimension(n) :: t
      real(WP), dimension(m) :: tb
      real(WP) :: f
      integer :: i,j,p
      ok=.true.
      if (n.eq.0) return
      M2=A
      do i=1,n
         p=i-1+maxloc(abs(M2(i:n,i)),1)
         if (M2(p,i).eq.0.0_WP) then
            ok=.false.
            return
         end if
         if (p.ne.i) then
            t=M2(i,:); M2(i,:)=M2(p,:); M2(p,:)=t
            tb=B(i,:); B(i,:)=B(p,:); B(p,:)=tb
         end if
         do j=i+1,n
            f=M2(j,i)/M2(i,i)
            M2(j,i:n)=M2(j,i:n)-f*M2(i,i:n)
            B(j,:)=B(j,:)-f*B(i,:)
         end do
      end do
      do i=n,1,-1
         do j=i+1,n
            B(i,:)=B(i,:)-M2(i,j)*B(j,:)
         end do
         B(i,:)=B(i,:)/M2(i,i)
      end do
   end subroutine solve_lin

   !> dt*R*W*F with W=phi_1(-S*R*dt) (eq. W_series), the upper right block of the augmented exponential (eq. aug_pow),
   !> rows and columns scaled by |F| (algorithm.tex, Computation of the transfers)
   function phi1_step(n,S,R,dt,F) result(dx)
      implicit none
      integer,                  intent(in) :: n
      real(WP), dimension(n,n), intent(in) :: S
      real(WP), dimension(n),   intent(in) :: R,F
      real(WP),                 intent(in) :: dt
      real(WP), dimension(n) :: dx,sf
      real(WP), dimension(n+1,n+1) :: A,E
      integer :: i,j
      sf=abs(F)
      where (sf.eq.0.0_WP) sf=1.0_WP
      A=0.0_WP
      do j=1,n
         do i=1,n
            A(i,j)=-S(i,j)*R(j)*dt*sf(j)/sf(i)
         end do
      end do
      A(1:n,n+1)=F/sf
      call expm(n+1,A,E)
      dx=R*dt*E(1:n,n+1)*sf
   end function phi1_step

   !> Matrix exponential by scaling and squaring with the Taylor polynomial of degree 16 (Moler & Van Loan 2003, Method 3)
   subroutine expm(n,A,E)
      implicit none
      integer,                  intent(in)  :: n
      real(WP), dimension(n,n), intent(in)  :: A
      real(WP), dimension(n,n), intent(out) :: E
      real(WP), dimension(n,n) :: As,T
      real(WP) :: nrm
      integer :: s,k,i
      nrm=maxval(sum(abs(A),dim=2))
      s=0
      if (nrm.gt.0.5_WP) s=ceiling(log(nrm/0.5_WP)/log(2.0_WP))
      As=A/2.0_WP**s
      E=0.0_WP
      T=0.0_WP
      do i=1,n
         E(i,i)=1.0_WP
         T(i,i)=1.0_WP
      end do
      do k=1,16
         T=matmul(T,As)/real(k,WP)
         E=E+T
      end do
      do i=1,s
         E=matmul(E,E)
      end do
   end subroutine expm

   !> K^B of eq. cf_KB, rows and columns M,T,B_l,B_g; entries K_MM..K_TT from eqs. J_cols, dM_phase, dT_phase at a general p_I
   pure function cf_KB(pl,pg,pI,pj,Tl,Tg,Vl,Vg,Gl,Gg,Cvl,Cvg,Ksl,Ksg) result(K)
      implicit none
      real(WP), intent(in) :: pl,pg,pI,pj,Tl,Tg,Vl,Vg,Gl,Gg,Cvl,Cvg,Ksl,Ksg
      real(WP), dimension(4,4) :: K
      real(WP) :: dMTl,dMTg
      dMTl=(pl-pI)/Cvl-Gl*Tl/Vl
      dMTg=(pI-pj-pg)/Cvg+Gg*Tg/Vg
      K(1,1)=(Ksg+Gg*(pI-pj-pg))/Vg+(Ksl+Gl*(pI-pl))/Vl
      K(1,2)=Gg/Vg+Gl/Vl
      K(1,3)=-Gl/Vl
      K(1,4)=Gg/Vg
      K(2,1)=dMTg-dMTl
      K(2,2)=1.0_WP/Cvl+1.0_WP/Cvg
      K(2,3)=-1.0_WP/Cvl
      K(2,4)=1.0_WP/Cvg
      K(3,1)=dMTl
      K(3,2)=-1.0_WP/Cvl
      K(3,3)=1.0_WP/Cvl
      K(3,4)=0.0_WP
      K(4,1)=dMTg
      K(4,2)=1.0_WP/Cvg
      K(4,3)=0.0_WP
      K(4,4)=1.0_WP/Cvg
   end function cf_KB

   !> S^B of eq. cf_SB in the order T,B_l,B_g (rows and columns 2:4 of K^B) after elimination of M
   pure function cf_SB(K) result(S)
      implicit none
      real(WP), dimension(4,4), intent(in) :: K
      real(WP), dimension(3,3) :: S
      integer :: i,j
      do j=1,3
         do i=1,3
            S(i,j)=K(1+i,1+j)-K(1+i,1)*K(1,1+j)/K(1,1)
         end do
      end do
   end function cf_SB

   !> Conditions eq. cf_metzler of the frozen system with M held, S^B in the order T,B_l,B_g
   pure logical function cf_metzler(S,rT,rBl,rBg) result(ok)
      implicit none
      real(WP), dimension(3,3), intent(in) :: S
      real(WP),                 intent(in) :: rT,rBl,rBg
      ok=(rT*(S(2,2)-S(2,3)).ge.rBg*S(2,3)).and.(rT*(S(3,3)-S(3,2)).ge.rBl*S(3,2))
   end function cf_metzler

   !> phi_n(z), n=1,2, real z: series (25 terms) for |z|<1, closed form otherwise
   pure function cf_rphi(n,z) result(f)
      implicit none
      integer,  intent(in) :: n
      real(WP), intent(in) :: z
      real(WP) :: f,t
      integer :: k
      if (abs(z).lt.1.0_WP) then
         t=merge(1.0_WP,0.5_WP,n.eq.1)
         f=t
         do k=1,24
            t=t*z/real(k+n,WP)
            f=f+t
         end do
      else if (n.eq.1) then
         f=(exp(z)-1.0_WP)/z
      else
         f=(exp(z)-1.0_WP-z)/z**2
      end if
   end function cf_rphi

   !> phi_n(z), n=1,2, complex z: series (25 terms) for |z|<1, closed form otherwise
   pure function cf_cphi(n,z) result(f)
      implicit none
      integer,     intent(in) :: n
      complex(WP), intent(in) :: z
      complex(WP) :: f,t
      integer :: k
      if (abs(z).lt.1.0_WP) then
         t=cmplx(merge(1.0_WP,0.5_WP,n.eq.1),0.0_WP,WP)
         f=t
         do k=1,24
            t=t*z/real(k+n,WP)
            f=f+t
         end do
      else if (n.eq.1) then
         f=(exp(z)-1.0_WP)/z
      else
         f=(exp(z)-1.0_WP-z)/z**2
      end if
   end function cf_cphi

   !> g_j(sigma)=int_0^1 t^j exp(-sigma t) dt, j=0..7: series (30 terms) for sigma<=1, upward recursion from -expm1(-sigma)/sigma otherwise
   pure subroutine cf_gj(sig,G)
      implicit none
      real(WP),                 intent(in)  :: sig
      real(WP), dimension(0:7), intent(out) :: G
      real(WP) :: t,v,e
      integer :: j,n
      if (sig.le.1.0_WP) then
         do j=0,7
            G(j)=0.0_WP
            t=1.0_WP
            do n=0,29
               G(j)=G(j)+t/real(n+j+1,WP)
               t=t*(-sig)/real(n+1,WP)
            end do
         end do
      else
         v=-expm1(-sig)/sig
         e=exp(-sig)
         G(0)=v
         do j=1,7
            v=(real(j,WP)*v-e)/sig
            G(j)=v
         end do
      end if
   end subroutine cf_gj

   !> Coefficients of I-exp(-M)=c0*I+b0*N and I-phi_1(-M)=c1*I+b1*N for M=sigma*I+N, d2=N11^2+N12*N21 (any sign), det=det M
   pure subroutine cf_coefs(sig,d2,det,c0,b0,c1,b1)
      implicit none
      real(WP), intent(in)  :: sig,d2,det
      real(WP), intent(out) :: c0,b0,c1,b1
      real(WP) :: dl,m1,m2,ch,sh,chm1,e,wr,dmin2,G(0:7)
      complex(WP) :: z
      logical :: realbr,cplxbr
      ! Exponential
      if (d2.gt.1.0_WP) then
         m1=sig+sqrt(d2)
         m2=det/m1
         dl=0.5_WP*(m1-m2)
         b0=(exp(-m2)-exp(-m1))/(2.0_WP*dl)
         c0=-0.5_WP*(expm1(-m1)+expm1(-m2))
      else
         if (d2.ge.0.0_WP) then
            dl=sqrt(d2)
            ch=cosh(dl)
            if (dl.gt.1.0e-4_WP) then
               sh=sinh(dl)/dl
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
            chm1=2.0_WP*sinh(0.5_WP*dl)**2
         else
            wr=sqrt(-d2)
            ch=cos(wr)
            if (wr.gt.1.0e-4_WP) then
               sh=sin(wr)/wr
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
            chm1=-2.0_WP*sin(0.5_WP*wr)**2
         end if
         e=exp(-sig)
         b0=e*sh
         c0=-expm1(-sig)*ch-chm1
      end if
      ! phi_1
      dmin2=(1.0e-3_WP*max(1.0_WP,sig))**2
      realbr=d2.gt.dmin2
      cplxbr=d2.lt.-dmin2
      if (realbr) then
         m1=sig+sqrt(d2)
         m2=det/m1
         dl=0.5_WP*(m1-m2)
         b1=(cf_rphi(1,-m2)-cf_rphi(1,-m1))/(2.0_WP*dl)
         c1=0.5_WP*(m1*cf_rphi(2,-m1)+m2*cf_rphi(2,-m2))
      else if (cplxbr) then
         wr=sqrt(-d2)
         z=cmplx(-sig,-wr,WP)
         b1=-aimag(cf_cphi(1,z))/wr
         c1=real(-z*cf_cphi(2,z),WP)
      else
         call cf_gj(sig,G)
         b1=G(1)+d2*G(3)/6.0_WP+d2**2*G(5)/120.0_WP+d2**3*G(7)/5040.0_WP
         c1=sig*cf_rphi(2,-sig)-(d2*G(2)/2.0_WP+d2**2*G(4)/24.0_WP+d2**3*G(6)/720.0_WP)
      end if
   end subroutine cf_coefs

   !> Unified real 2x2 closed form of the frozen step for I={M}: M=dt*S*L=sigma*I+N, mean and end temperatures from w=T_inf-T0, net heats Q=S^-1(T(dt)-T0);
   !> ST=S^B_TT
   pure subroutine cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
      implicit none
      real(WP), intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt
      real(WP), intent(out) :: Tlm,Tgm,Tl1,Tg1,Ql,Qg
      real(WP) :: M(2,2),N(2,2),sig,det,dL,d2,Tinf(2),w(2),Nw(2),c0,b0,c1,b1,dTl,dTg
      M(1,1)=dt*(a*(rBl+rT)-b*rT); M(1,2)=dt*(-a*rT+b*(rBg+rT))
      M(2,1)=dt*(c*(rBl+rT)-d*rT); M(2,2)=dt*(-c*rT+d*(rBg+rT))
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      dL=rBl*rBg+rT*(rBl+rBg)
      det=dt*dt*detS*dL
      N(1,1)=0.5_WP*(M(1,1)-M(2,2)); N(1,2)=M(1,2); N(2,1)=M(2,1); N(2,2)=-N(1,1)
      d2=N(1,1)**2+M(1,2)*M(2,1)
      if (dL.gt.0.0_WP) then
         Tinf(1)=((rBg+rT)*rBl*TBl+rT*rBg*TBg)/dL
         Tinf(2)=(rT*rBl*TBl+(rBl+rT)*rBg*TBg)/dL
      else if (rT.gt.0.0_WP) then
         Tinf=Tl0
      else
         Tinf(1)=merge(TBl,Tl0,rBl.gt.0.0_WP)
         Tinf(2)=merge(TBg,Tg0,rBg.gt.0.0_WP)
      end if
      w=Tinf-[Tl0,Tg0]
      call cf_coefs(sig,d2,det,c0,b0,c1,b1)
      Nw=matmul(N,w)
      Tlm=Tl0+c1*w(1)+b1*Nw(1)
      Tgm=Tg0+c1*w(2)+b1*Nw(2)
      dTl=c0*w(1)+b0*Nw(1)
      dTg=c0*w(2)+b0*Nw(2)
      Tl1=Tl0+dTl
      Tg1=Tg0+dTg
      Ql=(d*dTl-b*dTg)/detS
      Qg=(-c*dTl+a*dTg)/detS
   end subroutine cf_closed2

   !> Changes X1*q of the end and X2*q of the mean temperatures by heats q received at a constant rate over the step (eq. ii_Theta):
   !> X1=phi_1(-M)*S, X2=phi_2(-M)*S, dX=det X1; M=sigma*I+N as in cf_closed2
   pure subroutine cf_response(a,b,c,d,detS,ST,rT,rBl,rBg,dt,X1,X2,dX)
      implicit none
      real(WP),                 intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,dt
      real(WP), dimension(2,2), intent(out) :: X1,X2
      real(WP),                 intent(out) :: dX
      real(WP) :: S(2,2),N(2,2),NS(2,2),G(0:7),sig,det,d2,m1,m2,dl,wr,p1,p2,q1,q2,f1,g1,f2,g2
      complex(WP) :: z,zp
      S(1,1)=a; S(1,2)=b; S(2,1)=c; S(2,2)=d
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      det=dt*dt*detS*(rBl*rBg+rT*(rBl+rBg))
      N(1,1)=0.5_WP*dt*(a*(rBl+rT)-b*rT+c*rT-d*(rBg+rT)); N(2,2)=-N(1,1)
      N(1,2)=dt*(-a*rT+b*(rBg+rT)); N(2,1)=dt*(c*(rBl+rT)-d*rT)
      d2=N(1,1)**2+N(1,2)*N(2,1)
      ! phi_n(-M)=f_n*I+g_n*N, branches as in cf_coefs
      if (d2.gt.(1.0e-3_WP*max(1.0_WP,sig))**2) then
         m1=sig+sqrt(d2); m2=det/m1
         dl=0.5_WP*(m1-m2)
         p1=cf_rphi(1,-m1); p2=cf_rphi(1,-m2)
         q1=cf_rphi(2,-m1); q2=cf_rphi(2,-m2)
         f1=0.5_WP*(p1+p2); g1=(p1-p2)/(2.0_WP*dl)
         f2=0.5_WP*(q1+q2); g2=(q1-q2)/(2.0_WP*dl)
         dX=p1*p2*detS
      else if (d2.lt.-(1.0e-3_WP*max(1.0_WP,sig))**2) then
         wr=sqrt(-d2)
         z=cmplx(-sig,-wr,WP)
         zp=cf_cphi(1,z); f1=real(zp,WP); g1=aimag(zp)/wr
         dX=(f1**2-d2*g1**2)*detS
         zp=cf_cphi(2,z); f2=real(zp,WP); g2=aimag(zp)/wr
      else
         call cf_gj(sig,G)
         f1=G(0)+d2*G(2)/2.0_WP+d2**2*G(4)/24.0_WP+d2**3*G(6)/720.0_WP
         g1=-(G(1)+d2*G(3)/6.0_WP+d2**2*G(5)/120.0_WP+d2**3*G(7)/5040.0_WP)
         f2=G(0)-G(1)+d2*(G(2)-G(3))/2.0_WP+d2**2*(G(4)-G(5))/24.0_WP+d2**3*(G(6)-G(7))/720.0_WP
         g2=-(G(1)-G(2)+d2*(G(3)-G(4))/6.0_WP+d2**2*(G(5)-G(6))/120.0_WP)
         dX=(f1**2-d2*g1**2)*detS
      end if
      NS=matmul(N,S)
      X1=f1*S+g1*NS
      X2=f2*S+g2*NS
   end subroutine cf_response

   !> Eq. cf_beta: beta(k)=[exp(-M)]_kk, M=dt*S*L, same sigma, N, d2 and thresholds as cf_closed2; raw value (no clipping at 0)
   pure subroutine cf_beta(a,b,c,d,detS,ST,rT,rBl,rBg,dt,beta)
      implicit none
      real(WP), intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,dt
      real(WP), dimension(2), intent(out) :: beta
      real(WP) :: M11,M12,M21,M22,N11,Nk,sig,dL,det,d2,m1,m2,vp,f1,f2,ch,sh,wr
      integer :: k
      M11=dt*(a*(rBl+rT)-b*rT); M12=dt*(-a*rT+b*(rBg+rT))
      M21=dt*(c*(rBl+rT)-d*rT); M22=dt*(-c*rT+d*(rBg+rT))
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      dL=rBl*rBg+rT*(rBl+rBg)
      det=dt*dt*detS*dL
      N11=0.5_WP*(M11-M22)
      d2=N11**2+M12*M21
      if (d2.gt.1.0_WP) then
         m1=sig+sqrt(d2)
         m2=det/m1
         vp=0.5_WP*(m1-m2)
         do k=1,2
            Nk=merge(N11,-N11,k.eq.1)
            f1=1.0_WP+Nk/vp
            f2=1.0_WP-Nk/vp
            if (Nk.gt.0.0_WP) f2=M12*M21/(vp*(vp+Nk))
            if (Nk.lt.0.0_WP) f1=M12*M21/(vp*(vp-Nk))
            beta(k)=0.5_WP*(f2*exp(-m2)+f1*exp(-m1))
         end do
      else
         if (d2.ge.0.0_WP) then
            vp=sqrt(d2)
            ch=cosh(vp)
            if (vp.gt.1.0e-4_WP) then
               sh=sinh(vp)/vp
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
         else
            wr=sqrt(-d2)
            ch=cos(wr)
            if (wr.gt.1.0e-4_WP) then
               sh=sin(wr)/wr
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
         end if
         do k=1,2
            Nk=merge(N11,-N11,k.eq.1)
            beta(k)=exp(-sig)*(ch-Nk*sh)
         end do
      end if
   end subroutine cf_beta

end module relax_igmix_max_ent_finite_class
