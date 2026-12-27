!> Verification driver of the coupled (unsplit) finite-rate relaxation (coupled_finite_rate.tex), theta=1 (mu_I=mu_l): checks (a)-(e)
program drv_coupled
   use precision,                        only: WP
   use nasg_class,                       only: nasg
   use igmix_class,                      only: igmix
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite
   use relax_igmix_max_ent_inst_class,   only: phasic_state
   use relax_igmix_sg_class,             only: Prelax,PTrelax,PTgrelax
   use thermorelax_class,                only: RELAX_OK
   implicit none
   real(WP), parameter :: Dt=1.0e-4_WP,hugeWP=huge(1.0_WP),hrel=2.0e-3_WP
   integer,  parameter :: NDRAW=2200,NCONF=11
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_finite), target :: rl
   ! Statistics
   integer  :: nst,nstart_bad,na,nb,nc1,nc2,ncm(4)
   real(WP) :: a_e2n(3),a_e1(3),a_e2(3),a_e2h(3),b_e(3,3),c_KM,c_KTf,c_KTd,c_KCf,c_KCd,c_dmc(4),c_dmw(4),c_aug,c_trf
   integer  :: nc_fail,nd_fail
   integer  :: d_n(NCONF),d_sneg(NCONF),d_sneg_any(NCONF),d_inad(NCONF),d_kbad,d_mvneg(NCONF),d_ncond
   real(WP) :: d_remv(NCONF)
   real(WP) :: d_cons(3),d_xcls,d_aug
   character(len=34), dimension(NCONF), parameter :: cname=[character(len=34) :: 'all finite, random omega', 'all finite, omega=0.9', 'R_M=0', 'R_T=0', 'R_C=0', &
   &  'R_M=huge', 'R_M=R_T=huge', 'R_M=huge,R_T=0', 'R_T=huge', 'R_C=huge', 'all huge']

   call setup_eos()
   call run_random()
   call run_convergence()

contains

   subroutine setup_eos()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=1234567
      call random_seed(put=seed)
      call liq%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
      liq%brhomax=1.0e10_WP
      call gas%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
      call reset_rates()
   end subroutine setup_eos

   subroutine reset_rates()
      rl%R_M=hugeWP; rl%R_T=hugeWP; rl%R_C=hugeWP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   end subroutine reset_rates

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

   real(WP) function unif(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: r
      call random_number(r)
      unif=a+(b-a)*r
   end function unif

   real(WP) function logunif(a,b)
      real(WP), intent(in) :: a,b
      logunif=exp(unif(log(a),log(b)))
   end function logunif

   !> Relative difference with a floor
   real(WP) function rerr(a,b,floor)
      real(WP), intent(in) :: a,b,floor
      rerr=abs(a-b)/max(abs(a),abs(b),floor,tiny(1.0_WP))
   end function rerr

   !> Coefficients of the note at a state: D0 (class, d_C=[-v_l,-e_l,-1]), D (mu_I=mu_l, d_C=[0,-mu_I,-1]), p_I, mu_I, Jhat, Kmat=-Jhat*B
   subroutine coefs(st,Pj,D0,D,pI,muI,Jh,Kf)
      type(phasic_state),       intent(in)  :: st
      real(WP),                 intent(in)  :: Pj
      real(WP), dimension(3,3), intent(out) :: D0,D,Jh,Kf
      real(WP),                 intent(out) :: pI,muI
      real(WP), dimension(3,3) :: B
      real(WP) :: vl,el,bb
      D0=rl%get_dir(st,Pj)
      Jh=rl%get_jac(st,D0,Pj)
      pI=-D0(2,1); muI=st%gl
      vl=st%Vl/st%ml; el=st%El/st%ml; bb=muI-el-pI*vl
      B=reshape([1.0_WP,0.0_WP,0.0_WP, 0.0_WP,1.0_WP,0.0_WP, vl,bb,1.0_WP],[3,3])
      Kf=-matmul(Jh,B)
      D=D0
      D(:,3)=[0.0_WP,-muI,-1.0_WP]
   end subroutine coefs

   !> Scales of the finite-difference displacements along the three transfers
   function hscale(st) result(h)
      type(phasic_state), intent(in) :: st
      real(WP), dimension(3) :: h
      h(1)=hrel*min(st%Vl,st%Vg)
      h(2)=hrel*min(st%ml*liq%cv,st%mv*gas%cv(1)+st%ma*gas%cv(2))*min(st%Tl,st%Tg)
      h(3)=hrel*min(st%ml,st%mv)
   end function hscale

   !> Forces and entropy of the state displaced by dx along the columns of D
   subroutine disp_eval(VF,Q,Pj,D,dx,F,S,ok)
      real(WP), intent(in)  :: VF,Q(8),Pj,D(3,3),dx(3)
      real(WP), intent(out) :: F(3),S
      logical,  intent(out) :: ok
      real(WP) :: V2,Q2(8)
      type(phasic_state) :: st
      integer :: ier
      V2=VF; Q2=Q
      call rl%transfer(D,dx,Pj,V2,Q2)
      call rl%get_state(V2,Q2,Pj,st,ier)
      ok=(ier.eq.RELAX_OK)
      F=0.0_WP; S=0.0_WP
      if (.not.ok) return
      F=st%F
      S=rl%get_entropy(V2,Q2)
   end subroutine disp_eval

   !> Central differences of F and S along the columns of D (Romberg, 3 levels): dF/dh=-Kmat column, dS/dh=Ftilde
   subroutine fd_cols(VF,Q,Pj,D,hk,dFd,dSd,ok)
      real(WP), intent(in)  :: VF,Q(8),Pj,D(3,3),hk(3)
      real(WP), intent(out) :: dFd(3,3),dSd(3)
      logical,  intent(out) :: ok
      real(WP) :: Fp(3),Fm(3),Sp,Sm,f(3,3),s(3),e(3),h
      logical :: o1,o2
      integer :: k,r
      ok=.true.
      do k=1,3
         do r=1,3
            h=hk(k)/real(2**(r-1),WP)
            e=0.0_WP; e(k)=h
            call disp_eval(VF,Q,Pj,D,e,Fp,Sp,o1)
            call disp_eval(VF,Q,Pj,D,-e,Fm,Sm,o2)
            if (.not.(o1.and.o2)) then; ok=.false.; dFd=0.0_WP; dSd=0.0_WP; return; end if
            f(:,r)=(Fp-Fm)/(2.0_WP*h); s(r)=(Sp-Sm)/(2.0_WP*h)
         end do
         dFd(:,k)=(16.0_WP*((4.0_WP*f(:,3)-f(:,2))/3.0_WP)-(4.0_WP*f(:,2)-f(:,1))/3.0_WP)/15.0_WP
         dSd(k)=(16.0_WP*((4.0_WP*s(3)-s(2))/3.0_WP)-(4.0_WP*s(2)-s(1))/3.0_WP)/15.0_WP
      end do
   end subroutine fd_cols

   !> Solve A X=B (n x n, n x m) by Gaussian elimination with partial pivoting; B is overwritten with X
   subroutine linsolve(n,m,A,B)
      integer,  intent(in)    :: n,m
      real(WP), intent(in)    :: A(n,n)
      real(WP), intent(inout) :: B(n,m)
      real(WP) :: M2(n,n),t(n),tb(m),f
      integer :: i,j,p
      if (n.eq.0) return
      M2=A
      do i=1,n
         p=i-1+maxloc(abs(M2(i:n,i)),1)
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
   end subroutine linsolve

   !> Matrix exponential by scaling and squaring with a Taylor series of order 16
   subroutine expm(n,A,E)
      integer,  intent(in)  :: n
      real(WP), intent(in)  :: A(n,n)
      real(WP), intent(out) :: E(n,n)
      real(WP) :: As(n,n),T(n,n),nrm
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

   !> One coupled step with frozen coefficients: dxt=Dt*R*phi1(-K*R*Dt)*F0 for the finite set, jump+Schur (eqs. jump, schur) for the instantaneous set.
   !> dxu is the same step through the unscaled x-space augmented exponential exp([[-R*S*Dt,R*F+*Dt],[0,0]])
   subroutine frozen_step(K,R,inst,F0,Dt_,dx,dxu)
      real(WP), intent(in)  :: K(3,3),R(3),F0(3),Dt_
      logical,  intent(in)  :: inst(3)
      real(WP), intent(out) :: dx(3),dxu(3)
      integer, allocatable :: iI(:),iF(:)
      real(WP), allocatable :: B(:,:),Y(:),W(:,:),Fp(:),S(:,:),Zs(:,:),A(:,:),E(:,:),sf(:),Rf(:),dxF(:),dxFu(:),Kii(:,:)
      integer :: nI,nF,i,j,l,idx(3)
      idx=[1,2,3]
      nI=count(inst); nF=3-nI
      iI=pack(idx,inst); iF=pack(idx,.not.inst)
      allocate(Y(nI),W(nI,nF),Fp(nF),S(nF,nF),Kii(nI,nI),B(nI,1+nF))
      if (nI.gt.0) then
         do i=1,nI
            do j=1,nI
               Kii(i,j)=K(iI(i),iI(j))
            end do
            B(i,1)=F0(iI(i))
            do j=1,nF
               B(i,1+j)=K(iI(i),iF(j))
            end do
         end do
         call linsolve(nI,1+nF,Kii,B)
         Y=B(:,1); W=B(:,2:1+nF)
      end if
      do i=1,nF
         Fp(i)=F0(iF(i))
         do j=1,nF
            S(i,j)=K(iF(i),iF(j))
         end do
         do j=1,nI
            Fp(i)=Fp(i)-K(iF(i),iI(j))*Y(j)
            do l=1,nF
               S(i,l)=S(i,l)-K(iF(i),iI(j))*W(j,l)
            end do
         end do
      end do
      allocate(Rf(nF),sf(nF),dxF(nF),dxFu(nF),Zs(nF,nF),A(nF+1,nF+1),E(nF+1,nF+1))
      dx=0.0_WP; dxu=0.0_WP
      if (nF.gt.0) then
         Rf=R(iF)
         sf=abs(Fp)
         where (sf.eq.0.0_WP) sf=1.0_WP
         A=0.0_WP
         do i=1,nF
            do j=1,nF
               A(i,j)=-S(i,j)*Rf(j)*Dt_*sf(j)/sf(i)
            end do
            A(i,nF+1)=Fp(i)/sf(i)
         end do
         call expm(nF+1,A,E)
         dxF=Rf*Dt_*E(1:nF,nF+1)*sf
         A=0.0_WP
         do i=1,nF
            do j=1,nF
               A(i,j)=-Rf(i)*S(i,j)*Dt_
            end do
            A(i,nF+1)=Rf(i)*Fp(i)*Dt_
         end do
         call expm(nF+1,A,E)
         dxFu=E(1:nF,nF+1)
         dx(iF)=dxF; dxu(iF)=dxFu
      end if
      do i=1,nI
         dx(iI(i))=Y(i)-dot_product(W(i,:),dxF)
         dxu(iI(i))=Y(i)-dot_product(W(i,:),dxFu)
      end do
   end subroutine frozen_step

   !> Cell update of eq. (update) with frozen p_I,mu_I on both phases; returns the new cell and the conservation errors
   subroutine update_cell(st,Pj,pI,muI,dxt,VF,Q,cons)
      type(phasic_state), intent(in)  :: st
      real(WP),           intent(in)  :: Pj,pI,muI,dxt(3)
      real(WP),           intent(out) :: VF,Q(8),cons(3)
      real(WP) :: Vl,Vg,ml,mv,El,Eg
      Vl=st%Vl+dxt(1); Vg=st%Vg-dxt(1)
      ml=st%ml-dxt(3); mv=st%mv+dxt(3)
      El=st%El-pI*dxt(1)-dxt(2)-muI*dxt(3)
      Eg=st%Eg+(pI-Pj)*dxt(1)+dxt(2)+muI*dxt(3)
      cons(1)=abs((Vl+Vg)-(st%Vl+st%Vg))
      cons(2)=abs((ml+mv)-(st%ml+st%mv))/(st%ml+st%mv)
      cons(3)=abs((El+Eg+Pj*Vl)-(st%El+st%Eg+Pj*st%Vl))/(abs(st%El)+abs(st%Eg)+abs(Pj*st%Vl))
      VF=Vl
      Q(1)=ml; Q(2)=mv+st%ma; Q(3)=El; Q(4)=Eg; Q(5:7)=0.0_WP; Q(8)=mv
   end subroutine update_cell

   !> ------------------------------------------------------------ random states: checks (a)-(d)
   subroutine run_random()
      integer :: i,ip,ier
      real(WP) :: pl,pg,Tl,Tg,Yv,Q(8),Pj,VF
      type(phasic_state) :: st
      nst=0; nstart_bad=0; na=0; nb=0; nc1=0; nc2=0; ncm=0; nc_fail=0; nd_fail=0
      a_e2n=0.0_WP; a_e1=0.0_WP; a_e2=0.0_WP; b_e=0.0_WP; c_KM=0.0_WP; c_KTf=0.0_WP; c_KTd=0.0_WP; c_KCf=0.0_WP; c_KCd=0.0_WP; c_dmc=0.0_WP; c_dmw=0.0_WP; c_aug=0.0_WP; c_trf=0.0_WP
      d_mvneg=0; d_ncond=0; d_remv=0.0_WP; d_n=0; d_sneg=0; d_sneg_any=0; d_inad=0; d_kbad=0; d_cons=0.0_WP; d_xcls=0.0_WP; d_aug=0.0_WP
      do i=1,NDRAW
         pl=logunif(1.0e5_WP,5.0e6_WP); pg=logunif(1.0e5_WP,5.0e6_WP)
         Tl=unif(300.0_WP,450.0_WP); Tg=unif(300.0_WP,600.0_WP); Yv=logunif(0.01_WP,0.9_WP)
         do ip=1,2
            Pj=merge(0.0_WP,1.0e3_WP,ip.eq.1)
            VF=0.5_WP
            call mkstate(VF,pl,pg,Tl,Tg,Yv,Q)
            call rl%get_state(VF,Q,Pj,st,ier)
            nst=nst+1
            if (ier.ne.RELAX_OK) then; nstart_bad=nstart_bad+1; cycle; end if
            call check_abc(VF,Q,Pj,st)
            call check_d(VF,Q,Pj,st)
         end do
      end do
      print '(a)','=== States'
      print '(a,i0,a,i0,a)','   draws x p_j: ',nst,' states, VF=0.5, ',nstart_bad,' without a start state (get_state fails, skipped)'
      print '(/,a)','=== (a) Entropy forces, max relative error over states'
      print '(a,i0,a)','   states: ',na,'  (Romberg central FD, 3 levels, hrel=2e-3)'
      print '(a,3es11.3)','   |Ftilde-C*Fhat|/|.|  (M,T,C)               : ',a_e1
      print '(a,3es11.3)','   |dS/dx_k(FD)-Ftilde_k|/|Ftilde_k| (M,T,C)  : ',a_e2
      print '(a,3es11.3)','   FD error in units of S round-off (|dF-dSd|*h/(eps*S)) (M,T,C)  : ',a_e2n
      print '(/,a)','=== (b) Kmat: formula -Jhat*B vs central FD of Fhat along columns of D, max relative error per entry (row a = force, column = transfer)'
      print '(a,i0,a)','   states: ',nb,'  (entries floored at 1e-9 of the column max)'
      print '(3x,3es12.3)',transpose(b_e)
      print '(/,a)','=== (c) Limits vs the former class'
      print '(a,i0,a,i0,a,i0)','   states: K_M ',na,'  K_T (after relax_M) ',nc1,'  K_C (after relax_MT) ',nc2
      print '(a,es11.3)','   F={M}:        |K_MM - class K_M|/K_M                          : ',c_KM
      print '(a,es11.3,a,es11.3)','   I={M},F={T}:  |Schur - class K_T|/K_T  formula Kmat: ',c_KTf,'   FD Kmat: ',c_KTd
      print '(a,es11.3,a,es11.3)','   I={M,T},F={C}:|Schur - class K_C|/K_C  formula Kmat: ',c_KCf,'   FD Kmat: ',c_KCd
      print '(a,i0)','   class calls that failed (relax_M/relax_MT/apply), skipped: ',nc_fail
      print '(a)','   dm_t of the note (I={M,T}, F={C}, jump+Schur) at the end of relax_MT vs class finite C step, per omega=1e-3,0.1,0.5,0.9'
      print '(a,4es11.3)','   |dmt - class actual m_l change|/|dmt|           : ',c_dmc
      print '(a,4es11.3)','   |dmt - omega*Fhat_C/K_C|/|dmt|                  : ',c_dmw
      print '(a,i0,a,4i7)','   states used: ',ncm(1),'  per omega: ',ncm
      print '(a,es10.3)','   scaled F-space exponential vs unscaled x-space augmented exponential, max rel diff: ',c_aug
      print '(/,a)','=== (d) Random steps (VF=0.5), Dt=1e-4, omega_k=1-exp(-R_k Kmat_kk Dt) in 1e-3..0.95; entropy S from the EOS'
      print '(a)','   config                              steps  S_end<S_start(>1e-12 rel)  S_end<S_start(any)  inadmissible_end'
      do i=1,NCONF
         print '(3x,a,i7,i14,i22,i18)',cname(i),d_n(i),d_sneg(i),d_sneg_any(i),d_inad(i)
      end do
      print '(a,i0,a,i0)','   start states with F_C<0 (condensation): ',d_ncond,' of ',sum(d_n(1:1))
      print '(a,11i7)','   inadmissible ends with m_v<0 per config: ',d_mvneg
      print '(a,11es8.1)','   max fraction of the start vapor mass removed (-dm_t/m_v) per config: ',d_remv
      print '(a,i0)','   states skipped because a diagonal Kmat entry <=0: ',d_kbad
      print '(a,i0,a,i0,a,i0)','   totals: steps ',sum(d_n),'  S decrease (>1e-12) ',sum(d_sneg),'  inadmissible ',sum(d_inad)
      print '(a,3es11.3)','   max conservation error (V abs, mass rel, E_l+E_g+p_j*V_l rel): ',d_cons
      print '(a,es10.3,a,es10.3)','   own update vs rl%transfer max |dQ|/|Q|: ',d_xcls,'   scaled vs unscaled exponential max rel diff: ',d_aug
   end subroutine run_random

   subroutine check_abc(VF,Q,Pj,st)
      real(WP), intent(in) :: VF,Q(8),Pj
      type(phasic_state), intent(in) :: st
      real(WP), dimension(3,3) :: D0,D,Jh,Kf,Kfd,dFd,Kf1,Kfd1,Kf2,Kfd2,Jh1,Jh2,D01,D02
      real(WP), dimension(3) :: F,Ft,CF,dSd,hk,dd
      real(WP) :: pI,muI,w,invTM,Kc,sc,Kcl,Ktl,Kml,VF1,Q1(8),VF2,Q2(8),pI1,gI1,pI2,gI2,VFc,Qc(8),dmt,dxu(3),dx(3),Rr(3),om(4),Ksch,dmc,omg
      type(phasic_state) :: st1,st2
      integer :: i,j,k,ier,ier1,ier2,ierc
      logical :: ok
      call coefs(st,Pj,D0,D,pI,muI,Jh,Kf)
      hk=hscale(st)
      call fd_cols(VF,Q,Pj,D,hk,dFd,dSd,ok)
      if (.not.ok) return
      Kfd=-dFd
      ! (a)
      F=[st%pl/st%Tl-(st%pg+Pj)/st%Tg, 1.0_WP/st%Tl-1.0_WP/st%Tg, -st%gl/st%Tl+st%gv/st%Tg]
      Ft=matmul(transpose(D),F)
      if (abs(st%F(1)).gt.0.0_WP) then
         w=(st%pl-pI)/st%F(1)
         invTM=w/st%Tl+(1.0_WP-w)/st%Tg
         CF=[st%F(1)*invTM, st%F(2)/(st%Tl*st%Tg), st%F(3)/st%Tg]
         na=na+1
         do k=1,3
            a_e1(k)=max(a_e1(k),rerr(Ft(k),CF(k),0.0_WP))
            a_e2(k)=max(a_e2(k),rerr(Ft(k),dSd(k),0.0_WP))
            a_e2n(k)=max(a_e2n(k),abs(Ft(k)-dSd(k))*hk(k)/(2.2e-16_WP*abs(rl%get_entropy(VF,Q))))
         end do
      end if
      ! (b)
      nb=nb+1
      do k=1,3
         sc=maxval(abs(Kf(:,k)))
         do i=1,3
            b_e(i,k)=max(b_e(i,k),rerr(Kf(i,k),Kfd(i,k),1.0e-9_WP*sc))
         end do
      end do
      ! (c) K_M class: finite M step with a tiny rate, pivots stored by the class
      call reset_rates()
      rl%model=Prelax; rl%R_M=1.0e-30_WP
      VFc=VF; Qc=Q
      call rl%apply(Dt,VFc,Qc,Pj,ierc)
      if (ierc.eq.RELAX_OK) then
         Kml=rl%KM
         c_KM=max(c_KM,rerr(Kf(1,1),Kml,0.0_WP))
      else
         nc_fail=nc_fail+1
      end if
      ! K_T with M instantaneous, at the state produced by relax_M
      VF1=VF; Q1=Q
      call rl%relax_M(VF1,Q1,Pj,ier1)
      if (ier1.eq.RELAX_OK) then
         call rl%get_state(VF1,Q1,Pj,st1,ier1)
         call reset_rates()
         rl%model=PTrelax; rl%R_T=1.0e-30_WP
         VFc=VF; Qc=Q
         call rl%apply(Dt,VFc,Qc,Pj,ierc)
         if (ier1.eq.RELAX_OK.and.ierc.eq.RELAX_OK) then
            Ktl=rl%KT
            call coefs(st1,Pj,D01,D,pI1,gI1,Jh1,Kf1)
            call fd_cols(VF1,Q1,Pj,D,hscale(st1),dFd,dSd,ok)
            if (ok) then
               Kfd1=-dFd
               nc1=nc1+1
               Ksch=Kf1(2,2)-Kf1(2,1)*Kf1(1,2)/Kf1(1,1)
               c_KTf=max(c_KTf,rerr(Ksch,Ktl,0.0_WP))
               Ksch=Kfd1(2,2)-Kfd1(2,1)*Kfd1(1,2)/Kfd1(1,1)
               c_KTd=max(c_KTd,rerr(Ksch,Ktl,0.0_WP))
            end if
         else
            nc_fail=nc_fail+1
         end if
      else
         nc_fail=nc_fail+1
      end if
      ! K_C with M,T instantaneous, at the state produced by relax_MT; chemical transfer of the note vs the class step
      VF2=VF; Q2=Q
      call rl%relax_MT(VF2,Q2,Pj,ier2)
      if (ier2.ne.RELAX_OK) then; nc_fail=nc_fail+1; return; end if
      call rl%get_state(VF2,Q2,Pj,st2,ier2)
      if (ier2.ne.RELAX_OK) then; nc_fail=nc_fail+1; return; end if
      call reset_rates()
      rl%model=PTgrelax; rl%R_C=1.0e-30_WP
      VFc=VF2; Qc=Q2
      call rl%apply(Dt,VFc,Qc,Pj,ierc)
      if (ierc.ne.RELAX_OK) then; nc_fail=nc_fail+1; return; end if
      Kcl=rl%KC
      call coefs(st2,Pj,D02,D,pI2,gI2,Jh2,Kf2)
      call fd_cols(VF2,Q2,Pj,D,hscale(st2),dFd,dSd,ok)
      if (.not.ok) return
      Kfd2=-dFd
      nc2=nc2+1
      Ksch=Kf2(3,3)-dot_product(Kf2(3,1:2),solve2(Kf2(1:2,1:2),Kf2(1:2,3)))
      c_KCf=max(c_KCf,rerr(Ksch,Kcl,0.0_WP))
      Ksch=Kfd2(3,3)-dot_product(Kfd2(3,1:2),solve2(Kfd2(1:2,1:2),Kfd2(1:2,3)))
      c_KCd=max(c_KCd,rerr(Ksch,Kcl,0.0_WP))
      om=[1.0e-3_WP,0.1_WP,0.5_WP,0.9_WP]
      do i=1,4
         Rr=0.0_WP; Rr(3)=-log(1.0_WP-om(i))/(Kcl*Dt)
         call frozen_step(Kf2,Rr,[.true.,.true.,.false.],st2%F,Dt,dx,dxu)
         dmt=dx(3)
         c_aug=max(c_aug,maxval(abs(dx-dxu))/max(maxval(abs(dx)),tiny(1.0_WP)))
         call reset_rates()
         rl%model=PTgrelax; rl%R_C=Rr(3)
         VFc=VF2; Qc=Q2
         call rl%apply(Dt,VFc,Qc,Pj,ierc)
         if (ierc.ne.RELAX_OK) cycle
         dmc=Q2(1)-Qc(1)
         omg=1.0_WP-exp(-Rr(3)*Kcl*Dt)
         ncm(i)=ncm(i)+1
         c_dmc(i)=max(c_dmc(i),rerr(dmt,dmc,0.0_WP))
         c_dmw(i)=max(c_dmw(i),rerr(dmt,omg*(st2%F(3)-st2%Vl/st2%ml*st2%F(1)+st2%sl*st2%F(2))/Kcl,0.0_WP))
      end do
      call reset_rates()
      dd=0.0_WP
   end subroutine check_abc

   function solve2(A,b) result(x)
      real(WP), intent(in) :: A(2,2),b(2)
      real(WP) :: x(2),det
      det=A(1,1)*A(2,2)-A(1,2)*A(2,1)
      x=[(b(1)*A(2,2)-A(1,2)*b(2))/det,(A(1,1)*b(2)-A(2,1)*b(1))/det]
   end function solve2

   !> Check (d): entropy, conservation and admissibility of one coupled step for the configurations of cname
   subroutine check_d(VF,Q,Pj,st)
      real(WP), intent(in) :: VF,Q(8),Pj
      type(phasic_state), intent(in) :: st
      real(WP), dimension(3,3) :: D0,D,Jh,Kf
      real(WP), dimension(3) :: om,Rr,dx,dxu,cons
      real(WP) :: pI,muI,S0,S1,VFn,Qn(8),VFt,Qt(8),dQ
      logical :: inst(3)
      type(phasic_state) :: stn
      integer :: c,k,ier
      call coefs(st,Pj,D0,D,pI,muI,Jh,Kf)
      if (any([Kf(1,1),Kf(2,2),Kf(3,3)].le.0.0_WP)) then
         d_kbad=d_kbad+1
         return
      end if
      S0=rl%get_entropy(VF,Q)
      if (st%F(3).lt.0.0_WP) d_ncond=d_ncond+1
      do c=1,NCONF
         do k=1,3
            om(k)=exp(unif(log(1.0e-3_WP),log(0.95_WP)))
         end do
         if (c.eq.2) om=0.9_WP
         inst=.false.
         Rr=-log(1.0_WP-om)/([Kf(1,1),Kf(2,2),Kf(3,3)]*Dt)
         select case (c)
         case (3); Rr(1)=0.0_WP
         case (4); Rr(2)=0.0_WP
         case (5); Rr(3)=0.0_WP
         case (6); inst(1)=.true.
         case (7); inst(1:2)=.true.
         case (8); inst(1)=.true.; Rr(2)=0.0_WP
         case (9); inst(2)=.true.
         case (10); inst(3)=.true.
         case (11); inst=.true.
         end select
         call frozen_step(Kf,Rr,inst,st%F,Dt,dx,dxu)
         d_aug=max(d_aug,maxval(abs(dx-dxu))/max(maxval(abs(dx)),tiny(1.0_WP)))
         d_n(c)=d_n(c)+1
         call update_cell(st,Pj,pI,muI,dx,VFn,Qn,cons)
         d_cons=max(d_cons,cons)
         VFt=VF; Qt=Q
         call rl%transfer(D,dx,Pj,VFt,Qt)
         dQ=abs(VFt-VFn)/abs(VFn)
         do k=1,4
            dQ=max(dQ,abs(Qt(k)-Qn(k))/max(abs(Qn(k)),tiny(1.0_WP)))
         end do
         d_xcls=max(d_xcls,dQ)
         d_remv(c)=max(d_remv(c),-dx(3)/st%mv)
         call rl%get_state(VFn,Qn,Pj,stn,ier)
         if (ier.ne.RELAX_OK) then
            d_inad(c)=d_inad(c)+1
            if (Qn(8).lt.0.0_WP) d_mvneg(c)=d_mvneg(c)+1
            cycle
         end if
         S1=rl%get_entropy(VFn,Qn)
         if (S1-S0.lt.-1.0e-12_WP*abs(S0)) d_sneg(c)=d_sneg(c)+1
         if (S1-S0.lt.0.0_WP) d_sneg_any(c)=d_sneg_any(c)+1
      end do
   end subroutine check_d

   !> ------------------------------------------------------------ (e) convergence
   !> Rate of the cell state y=[VF,Q(1:8)] for ODE kind 1 (note: Fhat_C, d_C=[0,-mu_I,-1]) or 2 (class: Phi_C, d_C=[-v_l,-e_l,-1])
   subroutine rhs(y,Pj,Rr,kind,dy,ok)
      real(WP), intent(in)  :: y(9),Pj,Rr(3)
      integer,  intent(in)  :: kind
      real(WP), intent(out) :: dy(9)
      logical,  intent(out) :: ok
      type(phasic_state) :: st
      real(WP) :: D0(3,3),D(3,3),Jh(3,3),Kf(3,3),pI,muI,rate(3),dxl(3)
      integer :: ier
      dy=0.0_WP
      call rl%get_state(y(1),y(2:9),Pj,st,ier)
      ok=(ier.eq.RELAX_OK)
      if (.not.ok) return
      call coefs(st,Pj,D0,D,pI,muI,Jh,Kf)
      rate=Rr*st%F
      if (kind.eq.2) then
         D=D0
         rate(3)=Rr(3)*(st%F(3)-st%Vl/st%ml*st%F(1)+st%sl*st%F(2))
      end if
      dxl=matmul(D,rate)
      dy(1)=dxl(1); dy(2)=dxl(3); dy(3)=-dxl(3); dy(4)=dxl(2); dy(5)=-dxl(2)-Pj*dxl(1); dy(9)=-dxl(3)
   end subroutine rhs

   subroutine rk4(y0,Pj,Rr,kind,T,N,y,ok)
      real(WP), intent(in)  :: y0(9),Pj,Rr(3),T
      integer,  intent(in)  :: kind,N
      real(WP), intent(out) :: y(9)
      logical,  intent(out) :: ok
      real(WP) :: k1(9),k2(9),k3(9),k4(9),h
      integer :: i
      logical :: o1,o2,o3,o4
      y=y0; h=T/real(N,WP); ok=.true.
      do i=1,N
         call rhs(y,Pj,Rr,kind,k1,o1)
         call rhs(y+0.5_WP*h*k1,Pj,Rr,kind,k2,o2)
         call rhs(y+0.5_WP*h*k2,Pj,Rr,kind,k3,o3)
         call rhs(y+h*k3,Pj,Rr,kind,k4,o4)
         if (.not.(o1.and.o2.and.o3.and.o4)) then; ok=.false.; return; end if
         y=y+h/6.0_WP*(k1+2.0_WP*k2+2.0_WP*k3+k4)
      end do
   end subroutine rk4

   !> One coupled frozen step of length T on the cell vector y
   subroutine coupled_cell(y,Pj,Rr,T,ynew,ok)
      real(WP), intent(in)  :: y(9),Pj,Rr(3),T
      real(WP), intent(out) :: ynew(9)
      logical,  intent(out) :: ok
      type(phasic_state) :: st
      real(WP) :: D0(3,3),D(3,3),Jh(3,3),Kf(3,3),pI,muI,dx(3),dxu(3),VF,Q(8),cons(3)
      integer :: ier
      ynew=y
      call rl%get_state(y(1),y(2:9),Pj,st,ier)
      ok=(ier.eq.RELAX_OK)
      if (.not.ok) return
      call coefs(st,Pj,D0,D,pI,muI,Jh,Kf)
      call frozen_step(Kf,Rr,[.false.,.false.,.false.],st%F,T,dx,dxu)
      call update_cell(st,Pj,pI,muI,dx,VF,Q,cons)
      ynew(1)=VF; ynew(2:9)=Q
      call rl%get_state(VF,Q,Pj,st,ier)
      ok=(ier.eq.RELAX_OK)
   end subroutine coupled_cell

   !> n repeated steps of the existing class (all-finite pTg at rates Rr)
   subroutine class_cell(y,Pj,Rr,T,n,ynew,ok)
      real(WP), intent(in)  :: y(9),Pj,Rr(3),T
      integer,  intent(in)  :: n
      real(WP), intent(out) :: ynew(9)
      logical,  intent(out) :: ok
      real(WP) :: VF,Q(8)
      integer :: i,ier
      call reset_rates()
      rl%model=PTgrelax; rl%R_M=Rr(1); rl%R_T=Rr(2); rl%R_C=Rr(3)
      VF=y(1); Q=y(2:9); ok=.true.
      do i=1,n
         call rl%apply(T/real(n,WP),VF,Q,Pj,ier)
         if (ier.ne.RELAX_OK) then; ok=.false.; exit; end if
      end do
      ynew(1)=VF; ynew(2:9)=Q
      call reset_rates()
   end subroutine class_cell

   !> Final-state errors: F error relative to F0 per component (max), x_l=[V_l,E_l,m_l] error relative to the reference change (max)
   subroutine errs(y,yref,y0,Pj,eF,ex)
      real(WP), intent(in)  :: y(9),yref(9),y0(9),Pj
      real(WP), intent(out) :: eF,ex
      type(phasic_state) :: s,sr,s0
      real(WP) :: xl(3),xr(3),x0(3)
      integer :: ier,k
      call rl%get_state(y(1),y(2:9),Pj,s,ier)
      call rl%get_state(yref(1),yref(2:9),Pj,sr,ier)
      call rl%get_state(y0(1),y0(2:9),Pj,s0,ier)
      eF=0.0_WP
      do k=1,3
         eF=max(eF,abs(s%F(k)-sr%F(k))/abs(s0%F(k)))
      end do
      xl=[s%Vl,s%El,s%ml]; xr=[sr%Vl,sr%El,sr%ml]; x0=[s0%Vl,s0%El,s0%ml]
      ex=maxval(abs(xl-xr)/max(abs(xr-x0),tiny(1.0_WP)))
   end subroutine errs

   subroutine run_convergence()
      integer, parameter :: NC=4
      real(WP), dimension(NC) :: cpl,cpg,cTl,cTg,cYv,cPj
      real(WP), dimension(3,NC) :: com
      real(WP) :: y0(9),Q(8),Pj,Rr(3),D0(3,3),D(3,3),Jh(3,3),Kf(3,3),pI,muI,om(3)
      real(WP) :: yref1(9),yref2(9),yref1b(9),y1(9),y2(9)
      real(WP) :: e1F(0:3),e1x(0:3),e2F(0:3),e2x(0:3),e3F(0:3),e3x(0:3),Tn
      type(phasic_state) :: st
      integer :: ic,j,n,ier
      logical :: ok,ok2
      cpl=[2.0e5_WP,1.0e5_WP,5.0e6_WP,1.0e6_WP]
      cpg=[1.0e5_WP,1.2e5_WP,4.9e6_WP,1.0e6_WP]
      cTl=[320.0_WP,320.0_WP,400.0_WP,330.0_WP]
      cTg=[400.0_WP,350.0_WP,420.0_WP,400.0_WP]
      cYv=[0.05_WP,0.5_WP,0.1_WP,0.2_WP]
      cPj=[0.0_WP,0.0_WP,0.0_WP,1.0e3_WP]
      com(:,1)=[0.3_WP,0.5_WP,0.7_WP]
      com(:,2)=[0.5_WP,0.3_WP,0.9_WP]
      com(:,3)=[0.9_WP,0.6_WP,0.4_WP]
      com(:,4)=[0.6_WP,0.9_WP,0.5_WP]
      print '(/,a)','=== (e) Convergence: n repeated steps of Dt/n to t=Dt; reference RK4 (N=20000, checked against N=40000) of the nonlinear ODE'
      print '(a)','    ODE1 = note (Fhat_C, d_C=[0,-mu_I,-1]); ODE2 = former class (Phi_C, d_C=[-v_l,-e_l,-1]); eF=max_k|F-Fref|/|F0_k|, ex=max over (V_l,E_l,m_l) of |x-xref|/|xref-x0|'
      do ic=1,NC
         Pj=cPj(ic)
         call mkstate(0.5_WP,cpl(ic),cpg(ic),cTl(ic),cTg(ic),cYv(ic),Q)
         y0(1)=0.5_WP; y0(2:9)=Q
         call rl%get_state(y0(1),y0(2:9),Pj,st,ier)
         call coefs(st,Pj,D0,D,pI,muI,Jh,Kf)
         om=com(:,ic)
         Rr=-log(1.0_WP-om)/([Kf(1,1),Kf(2,2),Kf(3,3)]*Dt)
         print '(/,a,i0,a,2es9.2,2f6.0,f6.2,es9.1,a,3es11.3)','   case ',ic,': p_l,p_g,T_l,T_g,Y_v,p_j = ',cpl(ic),cpg(ic),cTl(ic),cTg(ic),cYv(ic),Pj,'  F0(M,T,C)=',st%F
         print '(a,3f6.2,a,3es11.3,a,3es10.2)','      omega_k (Kmat diag)=',om,'  Kmat diag=',Kf(1,1),Kf(2,2),Kf(3,3),'  R=',Rr
         print '(a)','      K*R*Dt (rows M,T,C; dimensionless in scaled forces diag=omega-rate, off-diagonal = coupling):'
         do j=1,3
            print '(9x,3es12.4)',(Kf(j,n)*Rr(n)*Dt,n=1,3)
         end do
         call rk4(y0,Pj,Rr,1,Dt,20000,yref1,ok)
         call rk4(y0,Pj,Rr,1,Dt,40000,yref1b,ok2)
         call rk4(y0,Pj,Rr,2,Dt,20000,yref2,ok2)
         if (.not.(ok.and.ok2)) then; print '(a)','      reference RK4 left the admissible set'; cycle; end if
         call errs(yref1b,yref1,y0,Pj,e1F(0),e1x(0))
         print '(a,2es10.2)','      RK4 reference (20000 vs 40000 steps) differs by eF,ex = ',e1F(0),e1x(0)
         call errs(yref2,yref1,y0,Pj,e2F(0),e2x(0))
         print '(a,2es10.2)','      ODE2 reference vs ODE1 reference at t=Dt: eF,ex = ',e2F(0),e2x(0)
         print '(a)','       n   coupled vs ODE1 (eF, ex)    class vs ODE1 (eF, ex)       class vs ODE2 (eF, ex)    ok(c,k)'
         do j=0,3
            n=2**j
            Tn=Dt
            call repeat_coupled(y0,Pj,Rr,n,y1,ok)
            call class_cell(y0,Pj,Rr,Tn,n,y2,ok2)
            if (ok) call errs(y1,yref1,y0,Pj,e1F(j),e1x(j))
            if (ok2) call errs(y2,yref1,y0,Pj,e2F(j),e2x(j))
            if (ok2) call errs(y2,yref2,y0,Pj,e3F(j),e3x(j))
            print '(3x,i4,3x,2es11.3,3x,2es11.3,3x,2es11.3,3x,2l2)',n,e1F(j),e1x(j),e2F(j),e2x(j),e3F(j),e3x(j),ok,ok2
         end do
         print '(a,2f7.2,a,2f7.2,a,2f7.2)','      observed order [last pair, mean of 3 pairs]: coupled vs ODE1 eF ',ordr(e1F),' ex ',ordr(e1x),'   class vs ODE2 eF ',ordr(e3F)
         print '(a,2f7.2,a,2f7.2)','      class vs ODE2 ex ',ordr(e3x),'   class vs ODE1 eF ',ordr(e2F),' ex ',ordr(e2x)
      end do
   end subroutine run_convergence

   subroutine repeat_coupled(y0,Pj,Rr,n,y,ok)
      real(WP), intent(in)  :: y0(9),Pj,Rr(3)
      integer,  intent(in)  :: n
      real(WP), intent(out) :: y(9)
      logical,  intent(out) :: ok
      real(WP) :: yn(9)
      integer :: i
      y=y0; ok=.true.
      do i=1,n
         call coupled_cell(y,Pj,Rr,Dt/real(n,WP),yn,ok)
         if (.not.ok) return
         y=yn
      end do
   end subroutine repeat_coupled

   !> Observed order from the errors at n=1,2,4,8: log2 of the ratio of successive errors, [last pair, mean of the three]
   function ordr(e) result(o)
      real(WP), intent(in) :: e(0:3)
      real(WP) :: o(2)
      o(1)=log(e(2)/e(3))/log(2.0_WP)
      o(2)=(log(e(0)/e(1))+log(e(1)/e(2))+log(e(2)/e(3)))/(3.0_WP*log(2.0_WP))
   end function ordr

end program drv_coupled
