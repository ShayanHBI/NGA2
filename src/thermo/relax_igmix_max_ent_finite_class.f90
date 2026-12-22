!> Coupled finite-rate maximum-entropy relaxation (relaxation_framework coupled.tex, algorithm.tex): rate law dx~/dt=R*F^,
!> R=diag(R_M,R_T,R_C), all finite transfers in one frozen exponential step; the leading instantaneous set is restored before and after.
module relax_igmix_max_ent_finite_class
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: relax_igmix_max_ent_inst,phasic_state,max_ent_apply
   use thermorelax_class,              only: RELAX_OK,RELAX_SINGULAR
   implicit none
   private

   public :: relax_igmix_max_ent_finite

   !> Kind of a stage: inactive (zero rate), instantaneous (rate huge) or finite
   integer, parameter :: stage_off=0,stage_inst=1,stage_finite=2

   type, extends(relax_igmix_max_ent_inst) :: relax_igmix_max_ent_finite
      !> Rates R_M, R_T, R_C and tauC are inherited from relax_igmix_sg; a step with tauC>0 (tau_T>0) sets R_C (R_T) to 1/(S_kk*tau)
      real(WP) :: tau_T=-1.0_WP       !< Thermal relaxation time; >0 sets R_T=1/(S_TT*tau_T) at the step start (eq. R_tau)
      integer  :: N_sub=1             !< Equal sub-steps of dt, each a full relaxation step (algorithm.tex, after step 8)
      !> p_I: inherited default pI_end, p* for the instantaneous mechanical stage (NR_stage_pI_end); the finite mechanical step
      !> holds the impedance p_I of its start state, between the pressures (tex: Choice of p_I)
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
      procedure :: coupled_face_beta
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
   subroutine coupled_face_step(this,VF,Q,Pjump,rT,rBl,rBg,TBl,TBg,dt,Tlm,Tgm,dUT,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump,rT,rBl,rBg,TBl,TBg,dt
      real(WP),                          intent(out)   :: Tlm,Tgm,dUT
      integer,                           intent(out)   :: ierr
      real(WP), dimension(4,4) :: K
      real(WP), dimension(3,3) :: S
      real(WP), dimension(size(Q)) :: Q0
      real(WP) :: VF0,a,b,c,d,detS,Tl,Tg,pI,Tl1,Tg1,Ql,Qg,Qlr,Qgr,dUBl,dUBg,r,dV
      Tlm=0.0_WP; Tgm=0.0_WP; dUT=0.0_WP
      VF0=VF; Q0=Q
      call this%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call face_coefs(this,VF,Q,Pjump,K,S,a,b,c,d,detS,Tl,Tg,pI,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      ! Closed form of the frozen step and net heats Q_l, Q_g of the phases
      call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,TBl,TBg,Tl,Tg,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
      ! Net-heat update: the residual to the face heats goes to the phase of smaller S^B_kk, volume change from K_{M,B}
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
      call this%relax_M(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      call this%admissible(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then; VF=VF0; Q=Q0; return; end if
      dUT=dt*rT*(Tlm-Tgm)
   end subroutine coupled_face_step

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
