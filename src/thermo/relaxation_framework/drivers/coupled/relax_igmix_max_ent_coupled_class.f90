!> SCRATCH prototype of the coupled (unsplit) finite-rate relaxation (coupled_finite_rate.tex), theta=1 (mu_I=mu_l).
!> Rate law dxt/dt=R*Fhat, R=diag(R_M,R_T,R_C); frozen-coefficient step dxt_F=dt*R_F*phi1(-S*R_F*dt)*Fhat_F with the instantaneous set I
!> restored before and after (eqs. F_exp-transfers, jump, schur); any subset of {M,T,C} may be instantaneous (R huge), finite or off (R<=0).
module relax_igmix_max_ent_coupled_class
   use precision,                        only: WP
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite
   use relax_igmix_max_ent_inst_class,   only: phasic_state
   use thermorelax_class,                only: RELAX_OK,RELAX_FAILED,RELAX_SINGULAR,RELAX_DEGENERATE
   implicit none
   private

   public :: relax_igmix_max_ent_coupled,phi1_step,expm

   !> Values of the class's stage kinds (stage_kind of relax_igmix_max_ent_finite): off, instantaneous, finite
   integer, parameter :: sk_off=0,sk_inst=1,sk_fin=2

   type, extends(relax_igmix_max_ent_finite) :: relax_igmix_max_ent_coupled
   contains
      procedure :: finite_relax=>coupled_finite_relax
      procedure :: coupled_relax
      procedure :: coupled_coefs
      procedure :: restore_set
      procedure :: newton_set
   end type relax_igmix_max_ent_coupled

contains

   !> Override of the finite class's stage driver: the first nact transfers relaxed together (the class's apply dispatches here)
   subroutine coupled_finite_relax(this,nact,dt,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_coupled), intent(inout) :: this
      integer,                            intent(in)    :: nact
      real(WP),                           intent(in)    :: dt
      real(WP),                           intent(inout) :: VF
      real(WP), dimension(:),             intent(inout) :: Q
      real(WP),                           intent(in)    :: Pjump
      integer,                            intent(out)   :: ierr
      call this%coupled_relax(dt,VF,Q,Pjump,ierr,nact)
   end subroutine coupled_finite_relax

   !> Coefficients of the note at a state: D=[d_M,d_T,d_C] with d_C=[0,-mu_I,-1], p_I of get_dir, mu_I=mu_l, and Kmat=-Jhat*B (eq. K_from_J)
   subroutine coupled_coefs(this,st,Pjump,D,pI,muI,K)
      implicit none
      class(relax_igmix_max_ent_coupled), intent(in)  :: this
      type(phasic_state),                 intent(in)  :: st
      real(WP),                           intent(in)  :: Pjump
      real(WP), dimension(3,3),           intent(out) :: D,K
      real(WP),                           intent(out) :: pI,muI
      real(WP), dimension(3,3) :: D0,Jh,B
      real(WP) :: vl,el,bb
      D0=this%get_dir(st,Pjump)
      Jh=this%get_jac(st,D0,Pjump)
      pI=-D0(2,1); muI=st%gl
      vl=st%Vl/st%ml; el=st%El/st%ml; bb=muI-el-pI*vl
      B=reshape([1.0_WP,0.0_WP,0.0_WP,0.0_WP,1.0_WP,0.0_WP,vl,bb,1.0_WP],[3,3])
      K=-matmul(Jh,B)
      D=D0
      D(:,3)=[0.0_WP,-muI,-1.0_WP]
   end subroutine coupled_coefs

   !> Coupled relaxation of the first nact transfers (default 3) over dt: restore I, frozen coupled step of F, restore I, admissibility
   subroutine coupled_relax(this,dt,VF,Q,Pjump,ierr,nact)
      use messager, only: die
      implicit none
      class(relax_igmix_max_ent_coupled), intent(inout) :: this
      real(WP),                           intent(in)    :: dt
      real(WP),                           intent(inout) :: VF
      real(WP), dimension(:),             intent(inout) :: Q
      real(WP),                           intent(in)    :: Pjump
      integer,                            intent(out)   :: ierr
      integer, optional,                  intent(in)    :: nact
      type(phasic_state) :: st
      real(WP), dimension(size(Q)) :: Q0
      real(WP), dimension(3,3) :: D,K0,D0
      real(WP), dimension(3) :: dx,Rv
      real(WP) :: VF0,pI,muI
      real(WP), dimension(:,:), allocatable :: KII,W,S
      real(WP), dimension(:),   allocatable :: dxF
      integer,  dimension(3) :: sk,idx,iI,iF
      integer :: k,na,nI,nF,i,j
      logical, dimension(3) :: inst,fin
      logical :: ok
      if (this%film_on()) call die('[relax_igmix_max_ent_coupled] the film model is not supported')
      na=3
      if (present(nact)) na=nact
      idx=[1,2,3]
      sk=sk_off
      do k=1,min(na,3)
         sk(k)=this%stage_kind(k)
      end do
      inst=(sk.eq.sk_inst); fin=(sk.eq.sk_fin)
      nI=count(inst); nF=count(fin)
      iI=0; iF=0
      iI(1:nI)=pack(idx,inst); iF(1:nF)=pack(idx,fin)
      VF0=VF; Q0=Q
      ierr=RELAX_OK
      if (nI+nF.eq.0) return
      run: block
         ! Step 1: start state, dry gas seeded along d_C of the class (as the finite class) and I restored
         start: block
            call this%get_state(VF,Q,Pjump,st,ierr)
            if (ierr.ne.RELAX_OK) exit run
            if (sk(3).ne.sk_off.and.st%dry_gas) then
               D0=this%get_dir(st,Pjump)
               call this%transfer(D0,[0.0_WP,0.0_WP,this%xv_dry_seed*st%ma*this%gas%R(this%indA)/this%gas%R(this%indV)],Pjump,VF,Q)
            end if
         end block start
         ! Step 3: restore I with x_F, x_O fixed
         call this%restore_set(inst,VF,Q,Pjump,ierr)
         if (ierr.ne.RELAX_OK) exit run
         ! Step 4
         if (nF.eq.0) exit run
         ! Steps 5-6: Kmat at the restored state, Schur S=K_FF-K_FI*K_II^-1*K_IF, frozen coupled step of F
         step: block
            call this%get_state(VF,Q,Pjump,st,ierr)
            if (ierr.ne.RELAX_OK) exit run
            call this%coupled_coefs(st,Pjump,D,pI,muI,K0)
            allocate(KII(nI,nI),W(nI,nF),S(nF,nF),dxF(nF))
            do j=1,nF
               do i=1,nF
                  S(i,j)=K0(iF(i),iF(j))
               end do
               do i=1,nI
                  W(i,j)=K0(iI(i),iF(j))
               end do
            end do
            do j=1,nI
               do i=1,nI
                  KII(i,j)=K0(iI(i),iI(j))
               end do
            end do
            ! W=K_II^-1*K_IF
            call solve_lin(nI,nF,KII,W,ok)
            if (.not.ok) then
               ierr=RELAX_SINGULAR
               exit run
            end if
            if (nI.gt.0) S=S-matmul(K0(iF(1:nF),iI(1:nI)),W)
            ! A relaxation time sets R=1/(S_kk*tau), so that the diagonal factor is 1-exp(-dt/tau); written back as the finite class does
            do i=1,nF
               if (.not.S(i,i).gt.0.0_WP) then
                  ierr=RELAX_SINGULAR
                  exit run
               end if
               if (iF(i).eq.2.and.this%tau_T.gt.0.0_WP) this%R_T=1.0_WP/(S(i,i)*this%tau_T)
               if (iF(i).eq.3.and.this%tauC.gt.0.0_WP) this%R_C=1.0_WP/(S(i,i)*this%tauC)
            end do
            Rv=[this%R_M,this%R_T,this%R_C]
            dxF=phi1_step(nF,S,Rv(iF(1:nF)),dt,st%F(iF(1:nF)))
            dx=0.0_WP
            dx(iF(1:nF))=dxF
            if (nI.gt.0) dx(iI(1:nI))=-matmul(W,dxF)
            ! Cell update of eq. (update) with D frozen at this state
            call this%transfer(D,dx,Pjump,VF,Q)
         end block step
         ! Step 7: restore I again
         call this%restore_set(inst,VF,Q,Pjump,ierr)
      end block run
      ! Step 8: admissibility of the end state; the start state is returned on any failure
      if (ierr.eq.RELAX_OK) call this%admissible(VF,Q,Pjump,ierr)
      if (ierr.ne.RELAX_OK) then
         VF=VF0; Q=Q0
      end if
   end subroutine coupled_relax

   !> Restore the instantaneous set: Fhat_I=0 with x_F, x_O fixed; the class's relax_M/relax_MT/relax_MT+relax_C for {M},{M,T},{M,T,C}, else Newton
   subroutine restore_set(this,inst,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_coupled), intent(inout) :: this
      logical, dimension(3),              intent(in)    :: inst
      real(WP),                           intent(inout) :: VF
      real(WP), dimension(:),             intent(inout) :: Q
      real(WP),                           intent(in)    :: Pjump
      integer,                            intent(out)   :: ierr
      ierr=RELAX_OK
      if (.not.any(inst)) return
      if (all(inst.eqv.[.true.,.false.,.false.])) then
         call this%relax_M(VF,Q,Pjump,ierr)
      else if (all(inst.eqv.[.true.,.true.,.false.])) then
         call this%relax_MT(VF,Q,Pjump,ierr)
      else if (all(inst)) then
         call this%relax_MT(VF,Q,Pjump,ierr)
         if (ierr.eq.RELAX_OK) call this%relax_C(VF,Q,Pjump,ierr)
      else
         call this%newton_set(inst,VF,Q,Pjump,ierr)
      end if
   end subroutine restore_set

   !> Damped Newton on Fhat_I=0 in the note's directions D (re-evaluated at each iterate): Kmat_II*dxt_I=Fhat_I, u=ln(m_v) step for C as the class
   subroutine newton_set(this,inst,VF,Q,Pjump,ierr)
      implicit none
      class(relax_igmix_max_ent_coupled), intent(inout) :: this
      logical, dimension(3),              intent(in)    :: inst
      real(WP),                           intent(inout) :: VF
      real(WP), dimension(:),             intent(inout) :: Q
      real(WP),                           intent(in)    :: Pjump
      integer,                            intent(out)   :: ierr
      type(phasic_state) :: st,stt
      real(WP), dimension(size(Q)) :: Qt
      real(WP), dimension(3,3) :: D,K
      real(WP), dimension(3) :: dx
      real(WP), dimension(:,:), allocatable :: KII,A,KOO,AO
      real(WP), dimension(:),   allocatable :: dxN
      integer,  dimension(3) :: idx,iI,io
      real(WP) :: pI,muI,du,dumax,lam,VFt,mv0,dxs
      integer :: it,ih,nI,no,ic,i,j
      logical :: ok,conv
      idx=[1,2,3]
      nI=count(inst)
      iI=0; iI(1:nI)=pack(idx,inst)
      ic=0
      do i=1,nI
         if (iI(i).eq.3) ic=i
      end do
      io=0; no=0
      do i=1,nI
         if (i.ne.ic) then
            no=no+1; io(no)=i
         end if
      end do
      allocate(KII(nI,nI),A(nI,1),dxN(nI))
      do it=1,this%itmax
         call this%get_state(VF,Q,Pjump,st,ierr)
         if (ierr.ne.RELAX_OK) return
         conv=.true.
         do i=1,nI
            if (abs(st%F(iI(i))).gt.this%force_tol(st,iI(i),Pjump)) conv=.false.
         end do
         if (conv) then
            ierr=RELAX_OK
            return
         end if
         call this%coupled_coefs(st,Pjump,D,pI,muI,K)
         do j=1,nI
            do i=1,nI
               KII(i,j)=K(iI(i),iI(j))
            end do
            A(j,1)=st%F(iI(j))
         end do
         call solve_lin(nI,1,KII,A,ok)
         if (.not.ok) then
            ierr=RELAX_SINGULAR
            return
         end if
         dxN=A(:,1)
         mv0=st%mv; du=0.0_WP; dumax=0.0_WP
         if (ic.gt.0) then
            if (.not.mv0.gt.0.0_WP) then
               ierr=RELAX_DEGENERATE
               return
            end if
            du=dxN(ic)/mv0
            dumax=log(1.0_WP+st%ml/mv0)
         end if
         lam=1.0_WP
         do ih=0,this%itmax_half
            ierr=RELAX_FAILED
            if (ic.eq.0.or.(lam*du.lt.dumax.and.mv0*exp(lam*du).gt.0.0_WP)) then
               dx=0.0_WP
               if (ic.eq.0) then
                  dx(iI(1:nI))=lam*dxN
               else
                  dxs=mv0*(exp(lam*du)-1.0_WP)
                  dx(3)=dxs
                  if (no.gt.0) then
                     ! Other members of I hold their forces: K_oo*dx_o=lam*F_o-K_oC*dxs
                     allocate(KOO(no,no),AO(no,1))
                     do j=1,no
                        do i=1,no
                           KOO(i,j)=K(iI(io(i)),iI(io(j)))
                        end do
                        AO(j,1)=lam*st%F(iI(io(j)))-K(iI(io(j)),3)*dxs
                     end do
                     call solve_lin(no,1,KOO,AO,ok)
                     if (.not.ok) then
                        ierr=RELAX_SINGULAR
                        return
                     end if
                     do j=1,no
                        dx(iI(io(j)))=AO(j,1)
                     end do
                     deallocate(KOO,AO)
                  end if
               end if
               VFt=VF; Qt=Q
               if (ic.eq.0) then
                  call this%transfer(D,dx,Pjump,VFt,Qt)
               else
                  call this%transfer(D,dx,Pjump,VFt,Qt,mv=mv0*exp(lam*du))
               end if
               call this%get_state(VFt,Qt,Pjump,stt,ierr)
               if (ierr.eq.RELAX_OK) exit
            end if
            lam=0.5_WP*lam
         end do
         if (ierr.ne.RELAX_OK) return
         VF=VFt; Q=Qt
      end do
      ierr=RELAX_FAILED
   end subroutine newton_set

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

   !> dt*R*phi1(-S*R*dt)*F from the augmented exponential exp([[-S*R*dt,F],[0,0]]) in forces scaled by |F| (similarity D^-1*Z*D)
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

   !> Matrix exponential by scaling and squaring with a Taylor series of order 16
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
      E=0.0_WP; T=0.0_WP
      do i=1,n
         E(i,i)=1.0_WP; T(i,i)=1.0_WP
      end do
      do k=1,16
         T=matmul(T,As)/real(k,WP)
         E=E+T
      end do
      do i=1,s
         E=matmul(E,E)
      end do
   end subroutine expm

end module relax_igmix_max_ent_coupled_class
