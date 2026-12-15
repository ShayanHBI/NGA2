!> Finite-rate maximum-entropy relaxation (relaxation_ent_max.tex, Finite-rate relaxation): rate law dx~/dt=R*Phi,
!> R=diag(R_M,R_T,R_C), Phi=[F^_M,F^_T,Phi_C]. The leading instantaneous stages (rate huge) hold their forces at zero; each
!> finite stage moves dx~_k=omega*Phi_k/K_k, omega=1-exp(-R_k*K_k*dt) (eqs. fin_M-fin_C_x), with the coordinates of the
!> other finite stages held and K_k its stiffness at the step start (eq. K_steps); with the faster stages instantaneous these
!> are Pelanti 2022 eqs. 54-56, 65-67, 75-77.
module relax_igmix_max_ent_finite_class
   use precision,                 only: WP
   use relax_igmix_max_ent_inst_class, only: relax_igmix_max_ent_inst,phasic_state,max_ent_apply
   use thermorelax_class,         only: RELAX_OK,RELAX_FAILED,RELAX_SINGULAR
   implicit none
   private

   public :: relax_igmix_max_ent_finite
   public :: restore_faster_eq,energy_split

   !> Closure after a finite step: restore the instantaneous stages (tex: Algorithm of a relaxation call), or Pelanti's
   !> mixture-energy relation at the new V_l and masses (Pelanti 2022 eqs. 59, 70, 82), used only with R_M=huge
   integer, parameter :: restore_faster_eq=1,energy_split=2

   !> Kind of a stage: inactive (zero rate), instantaneous (rate huge) or finite
   integer, parameter :: stage_off=0,stage_inst=1,stage_finite=2

   type, extends(relax_igmix_max_ent_inst) :: relax_igmix_max_ent_finite
      !> Rates R_M, R_T, R_C and tauC are inherited from relax_igmix_sg; a step with tauC>0 (tau_T>0) sets R_C (R_T) to 1/(K*tau)
      real(WP) :: tau_T=-1.0_WP       !< Thermal relaxation time; >0 sets R_T=1/(K_T*tau_T), K_T at the step start, so omega=1-exp(-dt/tau_T); the film model writes 1/(R_T*K_T)
      !> Film model (rate_closure.tex): film conductances a_I*h_l, a_I*h_g [W/(m^3 K)] of the cell; both >=0 set R_T (films in
      !> series) and R_C=J/Phi_C at each step start, J the Stefan evaporation rate (film_evap); they override tau_T, tauC
      real(WP) :: hAl=-1.0_WP,hAg=-1.0_WP
      real(WP) :: nC_clip=0.0_WP      !< Chemical steps with R_C=0 because J and Phi_C differ in sign (rank-local count)
      !> Default restore_faster_eq: the instantaneous stages end exactly at their equilibria. energy_split is Pelanti's one-pass closure
      !> (F^_M=0 only), whose second-order energy error stays in the phase of smaller heat capacity: T_l/=T_g grows with the transfer
      integer  :: closure=restore_faster_eq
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
      procedure :: finite_step
      procedure :: mixture_energy_closure
      procedure :: film_on
      procedure :: film_evap
   end type relax_igmix_max_ent_finite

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
      if (this%film_on()) then
         if (this%hAg.le.0.0_WP) this%do_nucleate=.false.
      else if (this%R_C.le.0.0_WP.and.this%tauC.le.0.0_WP) then
         this%do_nucleate=.false.
      end if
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
      ! Film model: T and C finite where the cell has film conductances, off elsewhere
      if (ns.gt.1.and.this%film_on()) then
         sk=stage_off
         if ((ns.eq.2.and.this%hAl*this%hAg.gt.0.0_WP).or.(ns.eq.3.and.this%hAg.gt.0.0_WP)) sk=stage_finite
         return
      end if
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

   !> Equilibria of the leading nI instantaneous stages (tex: Iteration of the stages)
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
      end select
   end subroutine restore_inst

   !> First nact stages (tex: Algorithm of a relaxation call): the leading instantaneous stages to their equilibria, then
   !> each finite stage in the order M, T, C; the instantaneous stages must precede the finite and inactive ones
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
      integer :: ns,nI
      nI=0
      do ns=1,nact
         if (this%stage_kind(ns).ne.stage_inst) exit
         nI=ns
      end do
      do ns=nI+1,nact
         if (this%stage_kind(ns).eq.stage_inst) call die('[relax_igmix_max_ent_finite] an instantaneous stage (rate huge) must not follow a finite or zero-rate one')
      end do
      ! All stages instantaneous: the iterated stages of the instantaneous class
      if (nI.eq.nact) then
         select case (nact)
         case (1); call this%relax_M(VF,Q,Pjump,ierr)
         case (2); call this%relax_MT(VF,Q,Pjump,ierr)
         case default
            call this%relax_MT(VF,Q,Pjump,ierr)
            if (ierr.eq.RELAX_OK) call this%relax_C(VF,Q,Pjump,ierr)
         end select
         return
      end if
      call this%restore_inst(nI,VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) return
      do ns=nI+1,nact
         if (this%stage_kind(ns).eq.stage_off) cycle
         call this%finite_step(ns,nI,dt,VF,Q,Pjump,ierr)
         if (ierr.ne.RELAX_OK) return
      end do
   end subroutine finite_relax

   !> Finite-rate step of stage ns (eqs. fin_M-fin_C_x) with the leading nI instantaneous stages held: force Phi_ns and
   !> stiffness K_ns at the step start (eqs. J_Phi, K_steps), transfer omega*Phi_ns/K_ns, then the closure
   subroutine finite_step(this,ns,nI,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      integer,                           intent(in)    :: ns,nI
      real(WP),                          intent(in)    :: dt
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,                           intent(out)   :: ierr
      type(phasic_state) :: st
      real(WP), dimension(3,3) :: D,J,JP
      real(WP), dimension(3) :: Phi,dx
      real(WP), dimension(2) :: y
      real(WP) :: K,rate,omega,det,Jev
      call this%get_state(VF,Q,Pjump,st,ierr)
      if (ierr.ne.RELAX_OK) return
      ! A dry gas is seeded along d_C (tex: Dry gas), then the instantaneous stages restored
      if (ns.eq.3.and.st%dry_gas) then
         D=this%get_dir(st,Pjump)
         call this%transfer(D,[0.0_WP,0.0_WP,this%xv_dry_seed*st%ma*this%gas%R(this%indA)/this%gas%R(this%indV)],Pjump,VF,Q)
         call this%restore_inst(nI,VF,Q,Pjump,ierr)
         if (ierr.ne.RELAX_OK) return
         call this%get_state(VF,Q,Pjump,st,ierr)
         if (ierr.ne.RELAX_OK) return
      end if
      D=this%get_dir(st,Pjump,ns)
      J=this%get_jac(st,D,Pjump)
      ! Forces of the steps, Phi_C=F^_C-v_l*F^_M+s_l*F^_T, and their Jacobian rows (eqs. Ftilde_any, J_Phi)
      Phi=st%F
      Phi(3)=st%F(3)-st%Vl/st%ml*st%F(1)+st%sl*st%F(2)
      JP=J
      JP(3,:)=J(3,:)-st%Vl/st%ml*J(1,:)+st%sl*J(2,:)
      ! Stiffness and transfer per unit dx~_ns with the instantaneous stages held (eq. K_steps)
      dx=0.0_WP
      dx(ns)=1.0_WP
      select case (nI)
      case (0)
         K=-JP(ns,ns)
      case (1)
         y(1)=J(1,ns)/J(1,1)
         K=-(JP(ns,ns)-JP(ns,1)*y(1))
         dx(1)=-y(1)
      case default
         det=J(1,1)*J(2,2)-J(1,2)*J(2,1)
         y(1)=(J(1,ns)*J(2,2)-J(1,2)*J(2,ns))/det
         y(2)=(J(1,1)*J(2,ns)-J(2,1)*J(1,ns))/det
         K=-(JP(ns,ns)-JP(ns,1)*y(1)-JP(ns,2)*y(2))
         dx(1:2)=-y
      end select
      if (.not.K.gt.0.0_WP) then
         ierr=RELAX_SINGULAR
         return
      end if
      ! Rate of the stage; a relaxation time sets R=1/(K*tau), so that R*K*dt=dt/tau
      select case (ns)
      case (1)
         rate=this%R_M; this%KM=K
      case (2)
         if (this%tau_T.gt.0.0_WP) this%R_T=1.0_WP/(K*this%tau_T)
         if (this%film_on()) then
            this%R_T=this%hAl*this%hAg/(this%hAl+this%hAg)
            if (this%R_T*K.gt.0.0_WP) this%tau_T=1.0_WP/(this%R_T*K)
         end if
         rate=this%R_T; this%KT=K
      case default
         if (this%tauC.gt.0.0_WP) this%R_C=1.0_WP/(K*this%tauC)
         ! Film model: R_C=J/Phi_C returns the film evaporation rate J; zero where J and Phi_C differ in sign (R_C>=0)
         if (this%film_on()) then
            Jev=this%film_evap(st)
            this%R_C=0.0_WP
            if (Jev*Phi(3).gt.0.0_WP) then
               this%R_C=Jev/Phi(3)
            else if (Jev.ne.0.0_WP) then
               this%nC_clip=this%nC_clip+1.0_WP
            end if
         end if
         rate=this%R_C; this%KC=K
      end select
      ! omega=1-exp(-R*K*dt), 1 once R*K*dt>=50
      omega=0.0_WP
      if (rate.gt.0.0_WP) then
         omega=1.0_WP
         if (log(rate)+log(K*dt).lt.log(50.0_WP)) omega=1.0_WP-exp(-rate*K*dt)
      end if
      dx=dx*(omega*Phi(ns)/K)
      call this%transfer(D,dx,Pjump,VF,Q)
      ! Closure: the instantaneous stages restored, or Pelanti's mixture-energy relation (needs R_M=huge)
      if (nI.eq.0) return
      if (this%closure.eq.energy_split) then
         call this%mixture_energy_closure(VF,Q,Pjump,ierr)
      else
         call this%restore_inst(nI,VF,Q,Pjump,ierr)
      end if
   end subroutine finite_step

   !> True when the film model sets R_T and R_C (both film conductances set)
   logical function film_on(this)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      film_on=(this%hAl.ge.0.0_WP.and.this%hAg.ge.0.0_WP)
   end function film_on

   !> Film evaporation rate J=a_I*j [kg/(m^3 s)] at state st (rate_closure.tex eq. TI): j=rho_g*k_m*ln[(1-Y_v)/(1-Y_vI)],
   !> k_m=h_g/(rho_g*c_pg) (Lewis one), T_I from hAl*(T_l-T_I)+hAg*(T_g-T_I)=L(T_I)*J(T_I) by bisection; pure vapor: T_I=T_sat(p_g)
   real(WP) function film_evap(this,st) result(Jev)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      type(phasic_state),                intent(in) :: st
      integer, parameter :: nexp=200,nbis=80
      real(WP) :: Yv,cpg,cpv,Rv,Ra,Ta,Tb,TI
      integer :: n
      logical :: pure_vapor
      Jev=0.0_WP
      if (this%hAg.le.0.0_WP) return
      Yv=st%mv/(st%mv+st%ma)
      pure_vapor=(st%ma.le.0.0_WP)
      cpv=this%gas%cp(this%indV); Rv=this%gas%R(this%indV); Ra=this%gas%R(this%indA)
      cpg=Yv*cpv+(1.0_WP-Yv)*this%gas%cp(this%indA)
      ! Bracket of the interface temperature, widened until the balance changes sign
      Ta=min(st%Tl,st%Tg); Tb=max(st%Tl,st%Tg)
      do n=1,nexp
         if (balance(Ta).ge.0.0_WP) exit
         Ta=0.95_WP*Ta
      end do
      do n=1,nexp
         if (balance(Tb).le.0.0_WP) exit
         Tb=1.05_WP*Tb
      end do
      do n=1,nbis
         TI=0.5_WP*(Ta+Tb)
         if (balance(TI).gt.0.0_WP) then
            Ta=TI
         else
            Tb=TI
         end if
      end do
      ! J from the energy balance at the lower bracket end, finite also where the root sits at the boiling limit x_vI=1
      TI=Ta
      Jev=(this%hAl*(st%Tl-TI)+this%hAg*(st%Tg-TI))/latent(TI)
   contains
      !> Vapor mole fraction at the interface, x_vI=p_s(p_l,T)/p_g, with g_v(p_s,T)=g_l(p_l,T) for the ideal vapor
      real(WP) function xvI(T)
         real(WP), intent(in) :: T
         real(WP) :: gl
         gl=this%liq%get_g_from_p_T(p=st%pl,T=T,y=[1.0_WP])
         xvI=exp((gl-cpv*T-this%gas%q(this%indV)+T*(cpv*log(T)+this%gas%qp(this%indV)))/(Rv*T))/st%pg
      end function xvI
      !> Latent heat L=h_v(T)-h_l(p_l,T)
      real(WP) function latent(T)
         real(WP), intent(in) :: T
         latent=cpv*T+this%gas%q(this%indV)-this%liq%get_h_from_p_T(p=st%pl,T=T,y=[1.0_WP])
      end function latent
      !> Stefan evaporation rate at interface temperature T; boiling (x_vI>=1) is unbounded
      real(WP) function flux(T)
         real(WP), intent(in) :: T
         real(WP) :: x,YvI
         x=xvI(T)
         if (x.ge.1.0_WP) then
            flux=huge(1.0_WP)
            return
         end if
         YvI=(x/Rv)/(x/Rv+(1.0_WP-x)/Ra)
         flux=this%hAg/cpg*log((1.0_WP-Yv)/(1.0_WP-YvI))
      end function flux
      !> Interface energy balance, decreasing in T; pure vapor: its sign is that of p_g-p_s, root at T_sat(p_g)
      real(WP) function balance(T)
         real(WP), intent(in) :: T
         real(WP) :: J
         if (pure_vapor) then
            balance=1.0_WP-xvI(T)
            return
         end if
         J=flux(T)
         if (J.ge.huge(1.0_WP)) then
            balance=-huge(1.0_WP)
         else
            balance=this%hAl*(st%Tl-T)+this%hAg*(st%Tg-T)-latent(T)*J
         end if
      end function balance
   end function film_evap

   !> Pelanti 2022 eqs. 59, 70, 82: V_l and the masses kept, energies split so that p_l-p_g=p_j with E_l+E_g fixed
   !> (tex: Update of pressure and temperature, option 3: heat dE~ along d_T until F^_M=0)
   subroutine mixture_energy_closure(this,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_finite), intent(inout) :: this
      real(WP),                          intent(inout) :: VF
      real(WP), dimension(:),            intent(inout) :: Q
      real(WP),                          intent(in)    :: Pjump
      integer,                           intent(out)   :: ierr
      type(phasic_state) :: st
      real(WP) :: dE
      integer  :: it
      ! Newton in dE~ for a general equation of state on the root that defines option 3; one step for a stiffened-gas/NASG liquid and an ideal gas
      do it=1,this%itmax
         call this%get_state(VF,Q,Pjump,st,ierr)
         if (ierr.ne.RELAX_OK) return
         if (this%converged(st,1,Pjump)) return
         dE=st%F(1)/(st%Zl(1,2)+st%Zg(1,2))
         Q(3)=Q(3)-dE
         Q(4)=Q(4)+dE
      end do
      ierr=RELAX_FAILED
   end subroutine mixture_energy_closure

end module relax_igmix_max_ent_finite_class
