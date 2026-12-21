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

end module relax_igmix_max_ent_finite_class
