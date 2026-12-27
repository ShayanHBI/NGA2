!> Test driver of the coupled (unsplit) finite-rate prototype class relax_igmix_max_ent_coupled (coupled_finite_rate.tex), theta=1; tests T1-T6
program drv_coupled_proto
   use precision,                        only: WP
   use nasg_class,                       only: nasg
   use igmix_class,                      only: igmix
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite
   use relax_igmix_max_ent_coupled_class,only: relax_igmix_max_ent_coupled
   use relax_igmix_max_ent_inst_class,   only: phasic_state
   use relax_igmix_sg_class,             only: PTgrelax
   use thermorelax_class,                only: RELAX_OK
   implicit none
   real(WP), parameter :: Dt=1.0e-4_WP,hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP
   integer,  parameter :: NCFG=14
   integer :: NDRAW=2200
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_coupled), target :: rc
   type(relax_igmix_max_ent_finite),  target :: rf
   character(len=40), dimension(NCFG), parameter :: cname=[character(len=40) :: &
   &  'all finite (omega random)','all finite, tau_T,tau_C','I={M}, T,C finite','I={T}, M,C finite','I={C}, M,T finite', &
   &  'I={M,C}, T finite','I={M,T}, C finite','I={T,C}, M finite','M,C finite, T off','I={M}, T finite, C off', &
   &  'I={C}, M off, T finite','I={M,T,C}','I={M}, T,C tau','I={M,T}, C tau']
   ! start states of the convergence tests (as drv_coupled)
   integer, parameter :: NC=4
   real(WP), dimension(NC) :: cpl,cpg,cTl,cTg,cYv,cPj
   real(WP), dimension(3,NC) :: com

   call get_arg()
   call setup_eos()
   call run_T1()
   call run_T2()
   call run_T3()
   call run_T4()
   call run_T5()
   call run_T6()
   call run_T7()
   call run_T8()

contains

   subroutine get_arg()
      character(len=32) :: a
      integer :: n
      if (command_argument_count().ge.1) then
         call get_command_argument(1,a)
         read(a,*) n
         NDRAW=n
      end if
   end subroutine get_arg

   subroutine setup_eos()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=1234567
      call random_seed(put=seed)
      call liq%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
      liq%brhomax=1.0e10_WP
      call gas%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call rc%initialize(liq=liq,gas=gas,indV=1,indA=2)
      call rf%initialize(liq=liq,gas=gas,indV=1,indA=2)
      rc%model=PTgrelax; rf%model=PTgrelax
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
   end subroutine setup_eos

   subroutine set_rates(r,Rm,Rt,Rc,tT,tC)
      class(relax_igmix_max_ent_finite), intent(inout) :: r
      real(WP), intent(in) :: Rm,Rt,Rc,tT,tC
      r%R_M=Rm; r%R_T=Rt; r%R_C=Rc; r%tau_T=tT; r%tauC=tC
   end subroutine set_rates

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

   !> A random start state of the sampling of drv_coupled (VF=0.5)
   subroutine draw_state(ip,Pj,VF,Q)
      integer,  intent(in)  :: ip
      real(WP), intent(out) :: Pj,VF,Q(8)
      real(WP) :: pl,pg,Tl,Tg,Yv
      pl=logunif(1.0e5_WP,5.0e6_WP); pg=logunif(1.0e5_WP,5.0e6_WP)
      Tl=unif(300.0_WP,450.0_WP); Tg=unif(300.0_WP,600.0_WP); Yv=logunif(0.01_WP,0.9_WP)
      Pj=merge(0.0_WP,1.0e3_WP,ip.eq.1)
      VF=0.5_WP
      call mkstate(VF,pl,pg,Tl,Tg,Yv,Q)
   end subroutine draw_state

   !> -log(1-omega): the dimensionless R_k*S_kk*dt of a diagonal factor omega
   elemental real(WP) function lnom(om)
      real(WP), intent(in) :: om
      lnom=-log(1.0_WP-om)
   end function lnom

   !> Linear solve A X=B by Gaussian elimination (driver's own copy, independent of the class)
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

   !> Schur complement S=K_FF-K_FI K_II^-1 K_IF of Kmat for the set inst (full 3x3, rows/columns of I eliminated, F kept in place)
   subroutine schur(K,inst,S,iF,nF)
      real(WP), intent(in)  :: K(3,3)
      logical,  intent(in)  :: inst(3)
      real(WP), intent(out) :: S(3,3)
      integer,  intent(out) :: iF(3),nF
      integer :: idx(3),iI(3),nI,i,j
      real(WP), allocatable :: KII(:,:),W(:,:)
      idx=[1,2,3]; nI=count(inst); nF=3-nI
      iI=0; iF=0
      iI(1:nI)=pack(idx,inst); iF(1:nF)=pack(idx,.not.inst)
      S=0.0_WP
      allocate(KII(nI,nI),W(nI,nF))
      do j=1,nI
         do i=1,nI
            KII(i,j)=K(iI(i),iI(j))
         end do
      end do
      do j=1,nF
         do i=1,nI
            W(i,j)=K(iI(i),iF(j))
         end do
      end do
      call linsolve(nI,nF,KII,W)
      do j=1,nF
         do i=1,nF
            S(i,j)=K(iF(i),iF(j))
            if (nI.gt.0) S(i,j)=S(i,j)-dot_product(K(iF(i),iI(1:nI)),W(:,j))
         end do
      end do
   end subroutine schur

   !> Conservation errors between two cells: mass (total, rel), air mass (rel), E_l+E_g+p_j*V_l (rel)
   subroutine cons_err(VF0,Q0,VF1,Q1,Pj,c)
      real(WP), intent(in)  :: VF0,Q0(8),VF1,Q1(8),Pj
      real(WP), intent(out) :: c(3)
      c(1)=abs((Q1(1)+Q1(2))-(Q0(1)+Q0(2)))/(Q0(1)+Q0(2))
      c(2)=abs((Q1(2)-Q1(8))-(Q0(2)-Q0(8)))/(Q0(2)-Q0(8))
      c(3)=abs((Q1(3)+Q1(4)+Pj*VF1)-(Q0(3)+Q0(4)+Pj*VF0))/(abs(Q0(3))+abs(Q0(4))+abs(Pj*VF0))
   end subroutine cons_err

   !> Max relative difference of the cells (VF,Q(1:4),Q(8))
   real(WP) function cell_diff(VFa,Qa,VFb,Qb)
      real(WP), intent(in) :: VFa,Qa(8),VFb,Qb(8)
      integer :: k
      cell_diff=rerr(VFa,VFb,0.0_WP)
      do k=1,4
         cell_diff=max(cell_diff,rerr(Qa(k),Qb(k),0.0_WP))
      end do
      cell_diff=max(cell_diff,rerr(Qa(8),Qb(8),0.0_WP))
   end function cell_diff

   !> ------------------------------------------------------------ T1: limits vs the finite class
   subroutine run_T1()
      integer, parameter :: NOM=4
      real(WP), parameter :: omv(NOM)=[1.0e-3_WP,0.1_WP,0.5_WP,0.9_WP]
      integer  :: i,ip,ier,k,nst
      real(WP) :: Pj,VF,Q(8),VFc,Qc(8),VFf,Qf(8),D(3,3),Km(3,3),om,dA,dB,dC(NOM),dD
      integer  :: nbA,nbB,nbC(NOM),nbD,nokA,nokB,nokC(NOM),nokD
      type(phasic_state) :: st
      integer :: ierc,ierf
      dA=0.0_WP; dB=0.0_WP; dC=0.0_WP; dD=0.0_WP
      nbA=0; nbB=0; nbC=0; nbD=0; nokA=0; nokB=0; nokC=0; nokD=0; nst=0
      do i=1,NDRAW
         do ip=1,2
            call draw_state(ip,Pj,VF,Q)
            call rc%get_state(VF,Q,Pj,st,ier)
            if (ier.ne.RELAX_OK) cycle
            nst=nst+1
            call rc%coupled_coefs(st,Pj,D,Km)
            ! (a) R_M finite only
            om=exp(unif(log(1.0e-3_WP),log(0.95_WP)))
            call set_rates(rc,lnom(om)/(Km(1,1)*Dt),0.0_WP,0.0_WP,-1.0_WP,-1.0_WP)
            call set_rates(rf,lnom(om)/(Km(1,1)*Dt),0.0_WP,0.0_WP,-1.0_WP,-1.0_WP)
            call pair(Dt,VF,Q,Pj,ierc,ierf,VFc,Qc,VFf,Qf)
            call tally(ierc,ierf,VFc,Qc,VFf,Qf,dA,nokA,nbA)
            ! (b) R_M huge, tau_T finite, R_C=0
            call set_rates(rc,hugeWP,hugeWP,0.0_WP,Dt/lnom(om),-1.0_WP)
            call set_rates(rf,hugeWP,hugeWP,0.0_WP,Dt/lnom(om),-1.0_WP)
            call pair(Dt,VF,Q,Pj,ierc,ierf,VFc,Qc,VFf,Qf)
            call tally(ierc,ierf,VFc,Qc,VFf,Qf,dB,nokB,nbB)
            ! (c) R_M=R_T huge, tau_C finite for several omega
            do k=1,NOM
               call set_rates(rc,hugeWP,hugeWP,hugeWP,-1.0_WP,Dt/lnom(omv(k)))
               call set_rates(rf,hugeWP,hugeWP,hugeWP,-1.0_WP,Dt/lnom(omv(k)))
               call pair(Dt,VF,Q,Pj,ierc,ierf,VFc,Qc,VFf,Qf)
               call tally(ierc,ierf,VFc,Qc,VFf,Qf,dC(k),nokC(k),nbC(k))
            end do
            ! (d) all huge (pTg)
            call set_rates(rc,hugeWP,hugeWP,hugeWP,-1.0_WP,-1.0_WP)
            call set_rates(rf,hugeWP,hugeWP,hugeWP,-1.0_WP,-1.0_WP)
            call pair(Dt,VF,Q,Pj,ierc,ierf,VFc,Qc,VFf,Qf)
            call tally(ierc,ierf,VFc,Qc,VFf,Qf,dD,nokD,nbD)
         end do
      end do
      print '(a)','=== T1 Limits vs relax_igmix_max_ent_finite (apply, PTgrelax): max rel diff of (VF,Q1..Q4,Q8); both OK / ierr disagreements'
      print '(a,i0,a)','   start states: ',nst,' (VF=0.5, p_j in {0,1e3}); omega random in 1e-3..0.95 for (a),(b); R_M from Kmat_11, tau mode for T,C'
      print '(a,es10.3,2i7)','   (a) R_M finite only             : ',dA,nokA,nbA
      print '(a,es10.3,2i7)','   (b) R_M huge, T finite (tau_T)  : ',dB,nokB,nbB
      do k=1,NOM
         print '(a,f6.3,a,es10.3,2i7)','   (c) R_M=R_T huge, C finite om=',omv(k),': ',dC(k),nokC(k),nbC(k)
      end do
      print '(a,es10.3,2i7)','   (d) all huge (pTg)              : ',dD,nokD,nbD
   end subroutine run_T1

   subroutine pair(dt_,VF,Q,Pj,ierc,ierf,VFc,Qc,VFf,Qf)
      real(WP), intent(in)  :: dt_,VF,Q(8),Pj
      integer,  intent(out) :: ierc,ierf
      real(WP), intent(out) :: VFc,Qc(8),VFf,Qf(8)
      VFc=VF; Qc=Q; VFf=VF; Qf=Q
      call rc%apply(dt_,VFc,Qc,Pj,ierc)
      call rf%apply(dt_,VFf,Qf,Pj,ierf)
   end subroutine pair

   subroutine tally(ierc,ierf,VFc,Qc,VFf,Qf,d,nok,nbad)
      integer,  intent(in)    :: ierc,ierf
      real(WP), intent(in)    :: VFc,Qc(8),VFf,Qf(8)
      real(WP), intent(inout) :: d
      integer,  intent(inout) :: nok,nbad
      if (ierc.eq.RELAX_OK.and.ierf.eq.RELAX_OK) then
         nok=nok+1
         d=max(d,cell_diff(VFc,Qc,VFf,Qf))
      else if (ierc.ne.ierf) then
         nbad=nbad+1
      end if
   end subroutine tally

   !> ------------------------------------------------------------ T2: random configurations
   subroutine run_T2()
      integer :: nstep(NCFG),ierh(0:8,NCFG),nsneg(NCFG),noos(NCFG),i,ip,ier,c,k
      real(WP) :: fI(NCFG)
      real(WP) :: Pj,VF,Q(8),VFn,Qn(8),S0,S1,cons(3),cmax(3),Rr(3),om(3),Kd(3),D(3,3),Km(3,3),rM_,rT_,rC_,tT_,tC_
      real(WP) :: dSmin
      type(phasic_state) :: st,stn
      logical :: inst(3)
      nstep=0; ierh=0; nsneg=0; noos=0; cmax=0.0_WP; dSmin=0.0_WP; fI=0.0_WP
      do i=1,NDRAW
         do ip=1,2
            call draw_state(ip,Pj,VF,Q)
            call rc%get_state(VF,Q,Pj,st,ier)
            if (ier.ne.RELAX_OK) cycle
            call rc%coupled_coefs(st,Pj,D,Km)
            Kd=[Km(1,1),Km(2,2),Km(3,3)]
            S0=rc%get_entropy(VF,Q)
            do c=1,NCFG
               if (any(c.eq.[4,5,6,8,11])) cycle   ! the instantaneous set of the class must be leading
               do k=1,3
                  om(k)=exp(unif(log(1.0e-3_WP),log(0.95_WP)))
               end do
               Rr=lnom(om)/(Kd*Dt)
               call config_rates(c,Rr,om,rM_,rT_,rC_,tT_,tC_)
               call set_rates(rc,rM_,rT_,rC_,tT_,tC_)
               VFn=VF; Qn=Q
               call rc%coupled_relax(Dt,VFn,Qn,Pj,ier)
               nstep(c)=nstep(c)+1
               ierh(ier,c)=ierh(ier,c)+1
               if (ier.ne.RELAX_OK) cycle
               S1=rc%get_entropy(VFn,Qn)
               if (S1-S0.lt.-1.0e-12_WP*abs(S0)) nsneg(c)=nsneg(c)+1
               dSmin=min(dSmin,(S1-S0)/abs(S0))
               call cons_err(VF,Q,VFn,Qn,Pj,cons)
               cmax=max(cmax,cons)
               call rc%get_state(VFn,Qn,Pj,stn,ier)
               if (rM_.ge.hugeWP) fI(c)=max(fI(c),abs(stn%F(1))/rc%force_tol(stn,1,Pj))
               if (rT_.ge.hugeWP) fI(c)=max(fI(c),abs(stn%F(2))/rc%force_tol(stn,2,Pj))
               if (rC_.ge.hugeWP) fI(c)=max(fI(c),abs(stn%F(3))/rc%force_tol(stn,3,Pj))
               if (stn%Tl.ge.Tcrit.or.stn%Tg.ge.Tcrit.or.stn%xv*stn%pg.ge.pcrit) noos(c)=noos(c)+1
            end do
         end do
      end do
      print '(/,a)','=== T2 Random configurations (coupled_relax, Dt=1e-4, omega_k=1-exp(-R_k Kmat_kk Dt) in 1e-3..0.95)'
      print '(a)','   config                                   steps  ierr(0..8)                              S_dec(>1e-12)  out-of-scope ends  max|F_I|/tol'
      do c=1,NCFG
         print '(3x,a40,i6,2x,9i6,2i8,es12.2)',cname(c),nstep(c),ierh(:,c),nsneg(c),noos(c),fI(c)
      end do
      print '(a,i0,a,i0,a,i0)','   totals: steps ',sum(nstep),'  ierr/=0 ',sum(ierh(1:8,:)),'  entropy decreases ',sum(nsneg)
      print '(a,3es10.3)','   max conservation error over OK ends (total mass rel, air mass rel, E_l+E_g+p_j*V_l rel): ',cmax
      print '(a,es10.3)','   most negative (S_end-S_start)/|S_start| over OK ends: ',dSmin
   end subroutine run_T2

   !> Rates of configuration c from omega-derived finite rates Rr (M,T,C), taus from omega
   subroutine config_rates(c,Rr,omg,Rmo,Rto,Rco,tTo,tCo)
      integer,  intent(in)  :: c
      real(WP), intent(in)  :: Rr(3),omg(3)
      real(WP), intent(out) :: Rmo,Rto,Rco,tTo,tCo
      logical :: qM,qT,qC,zM,zT,zC,tau
      qM=.false.; qT=.false.; qC=.false.; zM=.false.; zT=.false.; zC=.false.; tau=.false.
      select case (c)
      case (2); tau=.true.
      case (3); qM=.true.
      case (4); qT=.true.
      case (5); qC=.true.
      case (6); qM=.true.; qC=.true.
      case (7); qM=.true.; qT=.true.
      case (8); qT=.true.; qC=.true.
      case (9); zT=.true.
      case (10); qM=.true.; zC=.true.
      case (11); qC=.true.; zM=.true.
      case (12); qM=.true.; qT=.true.; qC=.true.
      case (13); qM=.true.; tau=.true.
      case (14); qM=.true.; qT=.true.; tau=.true.
      end select
      Rmo=Rr(1); Rto=Rr(2); Rco=Rr(3); tTo=-1.0_WP; tCo=-1.0_WP
      if (tau) then
         tTo=Dt/lnom(omg(2)); tCo=Dt/lnom(omg(3))
      end if
      if (qM) Rmo=hugeWP
      if (qT) Rto=hugeWP
      if (qC) Rco=hugeWP
      if (zM) Rmo=0.0_WP
      if (zT) Rto=0.0_WP
      if (zC) Rco=0.0_WP
      ! An instantaneous transfer has no relaxation time
      if (qT) tTo=-1.0_WP
      if (qC) tCo=-1.0_WP
      if (zT) tTo=-1.0_WP
      if (zC) tCo=-1.0_WP
   end subroutine config_rates

   !> ------------------------------------------------------------ T3: tau mode
   subroutine run_T3()
      integer, parameter :: NT=3
      logical, parameter :: instc(3,NT)=reshape([.false.,.false.,.false., .true.,.false.,.false., .true.,.true.,.false.],[3,NT])
      character(len=22), parameter :: tn(NT)=[character(len=22) :: 'all finite (M finite)','I={M}, F={T,C}','I={M,T}, F={C}']
      real(WP) :: e(NT),Pj,VF,Q(8),VFn,Qn(8),VFr,Qr(8),Km(3,3),D(3,3),S(3,3),om,tT,tC,lhsv,rhsv
      integer  :: n(NT),nfail(NT),i,ip,t,ier,iF(3),nF,kk,ik
      type(phasic_state) :: st
      e=0.0_WP; n=0; nfail=0
      do i=1,NDRAW
         do ip=1,2
            call draw_state(ip,Pj,VF,Q)
            call rc%get_state(VF,Q,Pj,st,ier)
            if (ier.ne.RELAX_OK) cycle
            call rc%coupled_coefs(st,Pj,D,Km)
            do t=1,NT
               om=exp(unif(log(1.0e-3_WP),log(0.95_WP)))
               tT=Dt/lnom(om)
               om=exp(unif(log(1.0e-3_WP),log(0.95_WP)))
               tC=Dt/lnom(om)
               call set_rates(rc,lnom(0.5_WP)/(Km(1,1)*Dt),1.0_WP,1.0_WP,tT,tC)
               if (instc(1,t)) rc%R_M=hugeWP
               if (instc(2,t)) then; rc%R_T=hugeWP; rc%tau_T=-1.0_WP; end if
               if (instc(3,t)) then; rc%R_C=hugeWP; rc%tauC=-1.0_WP; end if
               VFn=VF; Qn=Q
               call rc%coupled_relax(Dt,VFn,Qn,Pj,ier)
               if (ier.ne.RELAX_OK) then; nfail(t)=nfail(t)+1; cycle; end if
               ! Independent Schur of Kmat at the restored state of I
               VFr=VF; Qr=Q
               if (all(instc(:,t).eqv.[.true.,.false.,.false.])) call rc%relax_M(VFr,Qr,Pj,ier)
               if (all(instc(:,t).eqv.[.true.,.true.,.false.])) call rc%relax_MT(VFr,Qr,Pj,ier)
               call rc%get_state(VFr,Qr,Pj,st,ier)
               call rc%coupled_coefs(st,Pj,D,Km)
               call schur(Km,instc(:,t),S,iF,nF)
               do ik=1,nF
                  kk=iF(ik)
                  if (kk.eq.2) then
                     lhsv=1.0_WP-exp(-S(ik,ik)*rc%R_T*Dt); rhsv=1.0_WP-exp(-Dt/tT)
                     e(t)=max(e(t),rerr(lhsv,rhsv,0.0_WP))
                  else if (kk.eq.3) then
                     lhsv=1.0_WP-exp(-S(ik,ik)*rc%R_C*Dt); rhsv=1.0_WP-exp(-Dt/tC)
                     e(t)=max(e(t),rerr(lhsv,rhsv,0.0_WP))
                  end if
               end do
               n(t)=n(t)+1
            end do
         end do
      end do
      print '(/,a)','=== T3 tau mode: max rel diff between 1-exp(-S_kk R_k dt) (R_k written back by the class, S_kk from the driver Schur) and 1-exp(-dt/tau_k)'
      do t=1,NT
         print '(3x,a22,a,es10.3,a,i0,a,i0)',tn(t),': ',e(t),'   states ',n(t),'  ierr/=0 ',nfail(t)
      end do
   end subroutine run_T3

   !> ------------------------------------------------------------ T4-T6 helpers
   !> Rate of the cell state y=[VF,Q(1:8)] (note's ODE: Fhat_C, d_C=[-v_l,-e_l,-1], D re-evaluated along the path)
   subroutine rhs(y,Pj,Rr,dy,ok)
      real(WP), intent(in)  :: y(9),Pj,Rr(3)
      real(WP), intent(out) :: dy(9)
      logical,  intent(out) :: ok
      type(phasic_state) :: st
      real(WP) :: D(3,3),Km(3,3),dxl(3)
      integer :: ier
      dy=0.0_WP
      call rc%get_state(y(1),y(2:9),Pj,st,ier)
      ok=(ier.eq.RELAX_OK)
      if (.not.ok) return
      call rc%coupled_coefs(st,Pj,D,Km)
      dxl=matmul(D,Rr*st%F)
      dy(1)=dxl(1); dy(2)=dxl(3); dy(3)=-dxl(3); dy(4)=dxl(2); dy(5)=-dxl(2)-Pj*dxl(1); dy(9)=-dxl(3)
   end subroutine rhs

   subroutine rk4(y0,Pj,Rr,T,N,y,ok)
      real(WP), intent(in)  :: y0(9),Pj,Rr(3),T
      integer,  intent(in)  :: N
      real(WP), intent(out) :: y(9)
      logical,  intent(out) :: ok
      real(WP) :: k1(9),k2(9),k3(9),k4(9),h
      integer :: i
      logical :: o1,o2,o3,o4
      y=y0; h=T/real(N,WP); ok=.true.
      do i=1,N
         call rhs(y,Pj,Rr,k1,o1)
         call rhs(y+0.5_WP*h*k1,Pj,Rr,k2,o2)
         call rhs(y+0.5_WP*h*k2,Pj,Rr,k3,o3)
         call rhs(y+h*k3,Pj,Rr,k4,o4)
         if (.not.(o1.and.o2.and.o3.and.o4)) then; ok=.false.; return; end if
         y=y+h/6.0_WP*(k1+2.0_WP*k2+2.0_WP*k3+k4)
      end do
   end subroutine rk4

   !> n repeated coupled_relax calls of Dt/n at the rates already set in rc (PTgrelax)
   subroutine repeat_coupled(y0,Pj,n,y,ok)
      real(WP), intent(in)  :: y0(9),Pj
      integer,  intent(in)  :: n
      real(WP), intent(out) :: y(9)
      logical,  intent(out) :: ok
      real(WP) :: VF,Q(8)
      integer :: i,ier
      VF=y0(1); Q=y0(2:9); ok=.true.
      do i=1,n
         call rc%coupled_relax(Dt/real(n,WP),VF,Q,Pj,ier)
         if (ier.ne.RELAX_OK) then; ok=.false.; exit; end if
      end do
      y(1)=VF; y(2:9)=Q
   end subroutine repeat_coupled

   !> Final-state errors: F error relative to F0 per component (max), x_l=[V_l,E_l,m_l] error relative to the reference change (max)
   subroutine errs(y,yref,y0,Pj,eF,ex)
      real(WP), intent(in)  :: y(9),yref(9),y0(9),Pj
      real(WP), intent(out) :: eF,ex
      type(phasic_state) :: s,sr,s0
      real(WP) :: xl(3),xr(3),x0(3)
      integer :: ier,k
      call rc%get_state(y(1),y(2:9),Pj,s,ier)
      call rc%get_state(yref(1),yref(2:9),Pj,sr,ier)
      call rc%get_state(y0(1),y0(2:9),Pj,s0,ier)
      eF=0.0_WP
      do k=1,3
         eF=max(eF,abs(s%F(k)-sr%F(k))/abs(s0%F(k)))
      end do
      xl=[s%Vl,s%El,s%ml]; xr=[sr%Vl,sr%El,sr%ml]; x0=[s0%Vl,s0%El,s0%ml]
      ex=maxval(abs(xl-xr)/max(abs(xr-x0),tiny(1.0_WP)))
   end subroutine errs

   !> Observed orders log2(e(j-1)/e(j)) for j=1..5
   function ordr(e) result(o)
      real(WP), intent(in) :: e(0:5)
      real(WP) :: o(5)
      integer :: j
      do j=1,5
         o(j)=log(e(j-1)/e(j))/log(2.0_WP)
      end do
   end function ordr

   !> ------------------------------------------------------------ T4: all finite, convergence vs RK4 of the nonlinear ODE
   subroutine run_T4()
      real(WP) :: y0(9),Q(8),Pj,Rr(3),D(3,3),Km(3,3),om(3),yref(9),yrefb(9),y1(9),eF(0:5),ex(0:5),e0F,e0x
      type(phasic_state) :: st
      integer :: ic,j,n,ier
      logical :: ok,ok2
      print '(/,a)','=== T4 All finite, n repeated coupled_relax calls of Dt/n to t=Dt vs RK4 (N=20000; 40000 check) of the nonlinear ODE (note, Fhat_C, d_C=[-v_l,-e_l,-1])'
      print '(a)','    eF=max_k|F-Fref|/|F0_k|, ex=max over (V_l,E_l,m_l) of |x-xref|/|xref-x0|; order j = log2(e(n/2)/e(n))'
      do ic=1,NC
         Pj=cPj(ic)
         call mkstate(0.5_WP,cpl(ic),cpg(ic),cTl(ic),cTg(ic),cYv(ic),Q)
         y0(1)=0.5_WP; y0(2:9)=Q
         call rc%get_state(y0(1),y0(2:9),Pj,st,ier)
         call rc%coupled_coefs(st,Pj,D,Km)
         om=com(:,ic)
         Rr=lnom(om)/([Km(1,1),Km(2,2),Km(3,3)]*Dt)
         call set_rates(rc,Rr(1),Rr(2),Rr(3),-1.0_WP,-1.0_WP)
         call rk4(y0,Pj,Rr,Dt,20000,yref,ok)
         call rk4(y0,Pj,Rr,Dt,40000,yrefb,ok2)
         if (.not.(ok.and.ok2)) then; print '(a,i0,a)','   case ',ic,': RK4 reference left the admissible set'; cycle; end if
         call errs(yrefb,yref,y0,Pj,e0F,e0x)
         print '(a,i0,a,es9.2,a,es9.2,a,3f5.2,a,es9.2)','   case ',ic,': RK4 20000 vs 40000: eF=',e0F,' ex=',e0x,'   omega(M,T,C)=',om,'  p_j=',Pj
         eF=-1.0_WP; ex=-1.0_WP
         do j=0,5
            n=2**j
            call repeat_coupled(y0,Pj,n,y1,ok)
            if (.not.ok) then; print '(a,i0)','      call failed at n=',n; exit; end if
            call errs(y1,yref,y0,Pj,eF(j),ex(j))
            if (j.eq.0) call fratio(y1,y0,Pj)
         end do
         if (j.gt.5) then
            print '(a,6es10.2)','      eF(n=1..32): ',eF
            print '(a,5f7.2)','      order eF:    ',ordr(eF)
            print '(a,6es10.2)','      ex(n=1..32): ',ex
            print '(a,5f7.2)','      order ex:    ',ordr(ex)
         end if
      end do
   end subroutine run_T4

   !> End-state forces of the n=1 step relative to the start forces
   subroutine fratio(y1,y0,Pj)
      real(WP), intent(in) :: y1(9),y0(9),Pj
      type(phasic_state) :: s1,s0
      integer :: ier
      call rc%get_state(y1(1),y1(2:9),Pj,s1,ier)
      call rc%get_state(y0(1),y0(2:9),Pj,s0,ier)
      print '(a,3es10.2,a,3es10.2)','      n=1: F_end/F_start (M,T,C) ',s1%F/s0%F,'   VF_end-VF_start ',y1(1)-y0(1)
   end subroutine fratio

   !> ------------------------------------------------------------ T5: I={M}, T and C finite
   subroutine run_T5()
      real(WP) :: y0(9),Q(8),Pj,Rr(3),D(3,3),Km(3,3),S(3,3),om(3),yref(9),y1(9),eF(0:5),ex(0:5),VFr,Qr(8)
      type(phasic_state) :: st
      integer :: ic,j,n,ier,iF(3),nF
      logical :: ok
      print '(/,a)','=== T5 I={M} (R_M huge), T and C finite (R from the Schur diagonal at the M-restored start state): coupled_relax dt..dt/32 vs coupled_relax dt/1024 (1024 calls)'
      do ic=1,NC
         Pj=cPj(ic)
         call mkstate(0.5_WP,cpl(ic),cpg(ic),cTl(ic),cTg(ic),cYv(ic),Q)
         y0(1)=0.5_WP; y0(2:9)=Q
         VFr=0.5_WP; Qr=Q
         call rc%relax_M(VFr,Qr,Pj,ier)
         call rc%get_state(VFr,Qr,Pj,st,ier)
         call rc%coupled_coefs(st,Pj,D,Km)
         call schur(Km,[.true.,.false.,.false.],S,iF,nF)
         om=com(:,ic)
         Rr=0.0_WP
         Rr(2)=lnom(om(2))/(S(1,1)*Dt); Rr(3)=lnom(om(3))/(S(2,2)*Dt)
         call set_rates(rc,hugeWP,Rr(2),Rr(3),-1.0_WP,-1.0_WP)
         call repeat_coupled(y0,Pj,1024,yref,ok)
         if (.not.ok) then; print '(a,i0,a)','   case ',ic,': reference failed'; cycle; end if
         print '(a,i0,a,2f5.2,a,2es10.2)','   case ',ic,': omega(T,C)=',om(2:3),'  R_T,R_C=',Rr(2:3)
         do j=0,5
            n=2**j
            call repeat_coupled(y0,Pj,n,y1,ok)
            if (.not.ok) then; print '(a,i0)','      call failed at n=',n; exit; end if
            call errs(y1,yref,y0,Pj,eF(j),ex(j))
            if (j.eq.0) call fratio(y1,y0,Pj)
         end do
         if (j.gt.5) then
            print '(a,6es10.2)','      eF(n=1..32): ',eF
            print '(a,5f7.2)','      order eF:    ',ordr(eF)
            print '(a,6es10.2)','      ex(n=1..32): ',ex
            print '(a,5f7.2)','      order ex:    ',ordr(ex)
         end if
      end do
   end subroutine run_T5

   !> ------------------------------------------------------------ T6: approach to equilibrium
   subroutine run_T6()
      integer, parameter :: NCK=3
      integer, parameter :: nck_(NCK)=[200,2000,20000]
      real(WP) :: y0(9),Q(8),Pj,Rr(3),D(3,3),Km(3,3),om(3),VF,Qn(8),VFe,Qe(8),S0,S1,Fn(3),dmax
      type(phasic_state) :: st
      integer :: ic,i,ier,ierf,nsd,ick
      print '(/,a)','=== T6 Approach to equilibrium: all finite, repeated coupled_relax calls of Dt (200 as specified; 2000, 20000 added); class pTg (all huge) end state as equilibrium reference'
      do ic=1,3
         Pj=cPj(ic)
         call mkstate(0.5_WP,cpl(ic),cpg(ic),cTl(ic),cTg(ic),cYv(ic),Q)
         y0(1)=0.5_WP; y0(2:9)=Q
         call rc%get_state(y0(1),y0(2:9),Pj,st,ier)
         call rc%coupled_coefs(st,Pj,D,Km)
         om=com(:,ic)
         Rr=lnom(om)/([Km(1,1),Km(2,2),Km(3,3)]*Dt)
         call set_rates(rc,Rr(1),Rr(2),Rr(3),-1.0_WP,-1.0_WP)
         VFe=y0(1); Qe=Q
         call set_rates(rf,hugeWP,hugeWP,hugeWP,-1.0_WP,-1.0_WP)
         call rf%apply(Dt,VFe,Qe,Pj,ierf)
         VF=y0(1); Qn=Q; nsd=0; dmax=0.0_WP
         S0=rc%get_entropy(VF,Qn)
         i=0
         do ick=1,NCK
            do while (i.lt.nck_(ick))
               i=i+1
               call rc%coupled_relax(Dt,VF,Qn,Pj,ier)
               if (ier.ne.RELAX_OK) exit
               S1=rc%get_entropy(VF,Qn)
               if (S1-S0.lt.-1.0e-12_WP*abs(S0)) nsd=nsd+1
               dmax=min(dmax,(S1-S0)/abs(S0))
               S0=S1
            end do
            if (ier.ne.RELAX_OK) then; print '(a,i0,a,i0,a,i0)','   case ',ic,': ierr=',ier,' at call ',i; exit; end if
            call rc%get_state(VF,Qn,Pj,st,ier)
            Fn=[abs(st%F(1))/rc%force_tol(st,1,Pj),abs(st%F(2))/rc%force_tol(st,2,Pj),abs(st%F(3))/rc%force_tol(st,3,Pj)]
            print '(a,i0,a,i6,a,i0,a,es9.2,a,3es9.2,a,es9.2,a,i0)','   case ',ic,': calls ',i,'  entropy decreases ',nsd,'  min dS/S ',dmax,'  |F_k|/tol_k ',Fn, &
            &  '  rel diff to class pTg ',cell_diff(VF,Qn,VFe,Qe),'  class ierr ',ierf
         end do
      end do
   end subroutine run_T6

   !> ------------------------------------------------------------ T7: shift s_0 of the entropy constants of the liquid and the vapor
   subroutine run_T7()
      type(nasg),  target :: liq2
      type(igmix), target :: gas2
      type(relax_igmix_max_ent_coupled), target :: r2
      real(WP), parameter :: s0=1000.0_WP
      integer  :: i,ip,ier,ier2,c,n(3),nb
      real(WP) :: Pj,VF,Q(8),VFa,Qa(8),VFb,Qb(8),D(3,3),D2(3,3),Km(3,3),K2(3,3),dF,dK,dE(3),Rr(3)
      type(phasic_state) :: st,st2
      call liq2%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=s0,name='water')
      liq2%brhomax=1.0e10_WP
      call gas2%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP+s0,0.0_WP],species_names=['vapor','air  '],name='gas')
      call r2%initialize(liq=liq2,gas=gas2,indV=1,indA=2)
      r2%model=PTgrelax
      dF=0.0_WP; dK=0.0_WP; dE=0.0_WP; n=0; nb=0
      do i=1,NDRAW
         do ip=1,2
            call draw_state(ip,Pj,VF,Q)
            call rc%get_state(VF,Q,Pj,st,ier); call r2%get_state(VF,Q,Pj,st2,ier2)
            if (ier.ne.RELAX_OK.or.ier2.ne.RELAX_OK) cycle
            call rc%coupled_coefs(st,Pj,D,Km); call r2%coupled_coefs(st2,Pj,D2,K2)
            dF=max(dF,abs(st2%F(3)-st%F(3))/(gas%R(1)*st%Tg)); dK=max(dK,maxval(abs(K2-Km)/max(abs(Km),1.0e-30_WP)))
            Rr=lnom([0.5_WP,0.5_WP,0.5_WP])/([Km(1,1),Km(2,2),Km(3,3)]*Dt)
            do c=1,3
               call set_rates(rc,merge(hugeWP,Rr(1),c.ge.2),merge(hugeWP,Rr(2),c.ge.3),Rr(3),-1.0_WP,-1.0_WP)
               call set_rates(r2,merge(hugeWP,Rr(1),c.ge.2),merge(hugeWP,Rr(2),c.ge.3),Rr(3),-1.0_WP,-1.0_WP)
               VFa=VF; Qa=Q; VFb=VF; Qb=Q
               call rc%coupled_relax(Dt,VFa,Qa,Pj,ier); call r2%coupled_relax(Dt,VFb,Qb,Pj,ier2)
               if (ier.ne.ier2) nb=nb+1
               if (ier.ne.RELAX_OK.or.ier2.ne.RELAX_OK) cycle
               n(c)=n(c)+1; dE(c)=max(dE(c),cell_diff(VFa,Qa,VFb,Qb))
            end do
         end do
      end do
      print '(/,a)','=== T7 Entropy constants of liquid and vapor shifted by s_0=1000 J/(kg K): change of F_C/(R_v T_g), of K (rel per entry), of the end state (I=0, {M}, {M,T})'
      print '(3x,a,es10.2,a,es10.2,a,3es10.2,a,3i6,a,i0)','dF_C ',dF,'  dK ',dK,'  d(end) ',dE,'  steps ',n,'  ierr differs ',nb
   end subroutine run_T7

   !> ---- T8: class forces, K, Schur complements, single-transfer limits, one Newton step
   subroutine run_T8()
      integer :: i,ip,k,a,ier,l,n,nd,nn,nm,ncf(3)
      real(WP) :: Pj,VF,Q(8),D(3,3),Km(3,3),Ff(3),eF(3),eS(3),eK(3,3),Kfd(3,3),h,xsc(3),r(3),VFp,Qp(8),VFm,Qm(8),dS(3),T(3),w,pI
      real(WP) :: il,ig,TM,rhs(3,1),S0,S1,Gl,Gg,Kl,Kg,Cl,Cg,STT,SC,eT,eC,mg,mw,dV,Pi_,Th_,xx,om,dx(3),eL(3),VFa,Qa(8),VFb,Qb(8),KT(3,3),Kr(3)
      integer :: nfl=0,nfv=0
      type(phasic_state) :: st,sp,sm
      logical :: inst(3)
      real(WP) :: S(3,3)
      integer :: iF(3),nF
      eF=0;eS=0;eK=0;eT=0;eC=0;eL=0;n=0;nd=0;nn=0;nm=0;ncf=0
      do i=1,NDRAW
         do ip=1,2
            call draw_state(ip,Pj,VF,Q)
            call rc%get_state(VF,Q,Pj,st,ier); if (ier.ne.RELAX_OK) cycle
            n=n+1
            call rc%coupled_coefs(st,Pj,D,Km)
            ! conjugate forces D^T F from the definition of dS
            T=[st%pl/st%Tl-(st%pg+Pj)/st%Tg,1.0_WP/st%Tl-1.0_WP/st%Tg,-(st%gl/st%Tl-st%gv/st%Tg)]
            Ff=matmul(transpose(D),T)
            pI=-D(2,1)
            w=(pI-st%pg-Pj)/(st%pl-st%pg-Pj)
            TM=1.0_WP/((1.0_WP-w)/st%Tl+w/st%Tg)
            r=[1.0_WP/TM,1.0_WP/(st%Tl*st%Tg),1.0_WP/st%Tg]*st%F
            eF=max(eF,abs(Ff-r)/abs(r))
            xsc=[st%Vl,min(st%ml*3610.0_WP*st%Tl,(st%mv+st%ma)*800.0_WP*st%Tg),min(st%mv,st%ml)]
            do k=1,3
               ! 3-level Richardson central differences
               block
                  real(WP) :: ds3(3),k3(3,3),hh
                  do l=1,3
                     hh=2.0e-3_WP*xsc(k)/2.0_WP**(l-1); if (k.eq.1) hh=hh*0.02_WP
                     dx=0; dx(k)=hh
                     VFp=VF;Qp=Q; call rc%transfer(D,dx,Pj,VFp,Qp)
                     VFm=VF;Qm=Q; call rc%transfer(D,-dx,Pj,VFm,Qm)
                     call rc%get_state(VFp,Qp,Pj,sp,ier); if (ier.ne.RELAX_OK) nd=nd+1
                     call rc%get_state(VFm,Qm,Pj,sm,ier); if (ier.ne.RELAX_OK) nd=nd+1
                     k3(:,l)=-(sp%F-sm%F)/(2*hh)
                  end do
                  do l=1,3
                     hh=2.0e-3_WP*xsc(k)/2.0_WP**(l-1); dx=0; dx(k)=hh
                     VFp=VF;Qp=Q; call rc%transfer(D,dx,Pj,VFp,Qp); VFm=VF;Qm=Q; call rc%transfer(D,-dx,Pj,VFm,Qm)
                     ds3(l)=(rc%get_entropy(VFp,Qp)-rc%get_entropy(VFm,Qm))/(2*hh)
                  end do
                  dS(k)=(64*ds3(3)-20*ds3(2)+ds3(1))/45.0_WP
                  Kfd(:,k)=(64*k3(:,3)-20*k3(:,2)+k3(:,1))/45.0_WP
               end block
            end do
            eS=max(eS,abs(dS-r)/abs(r))
            eK=max(eK,abs(Kfd-Km)/abs(Km))
            ! one Newton step of all three transfers, no restoration
            rhs(:,1)=st%F; call linsolve(3,1,Km,rhs)
            VFp=VF;Qp=Q; S0=rc%get_entropy(VF,Q)
            call rc%transfer(D,rhs(:,1),Pj,VFp,Qp)
            call rc%get_state(VFp,Qp,Pj,sp,ier)
            if (Qp(8).lt.0.0_WP) then
               nm=nm+1
            else if (ier.eq.RELAX_OK) then
               if (rc%get_entropy(VFp,Qp)-S0.lt.-1.0e-12_WP*abs(S0)) nn=nn+1
            else
               ncf(1)=ncf(1)+1
            end if
            ! single finite transfer behind I=0,{M},{M,T}: class vs dx=(1-exp(-r S dt))F/S on the restored state
            do k=1,3
               inst=[k.ge.2,k.ge.3,.false.]
               VFa=VF;Qa=Q
               call rc%restore_set(inst,VFa,Qa,Pj,ier); if (ier.ne.RELAX_OK) cycle
               call rc%get_state(VFa,Qa,Pj,sm,ier)
               call rc%coupled_coefs(sm,Pj,D,KT)
               call schur(KT,inst,S,iF,nF)
               Gl=0.19_WP*sm%Vl/(sm%Vl-6.61e-4_WP*sm%ml); Cl=sm%ml*3610.0_WP; Kl=sm%ml/sm%Vl*sm%cl**2
               mg=sm%mv+sm%ma; Cg=sm%mv*955.0_WP+sm%ma*718.0_WP
               Gg=(sm%mv*gas%R(1)+sm%ma*gas%R(2))/Cg; Kg=(1.0_WP+Gg)*sm%pg
               if (k.ge.2) STT=1/Cl+1/Cg-(Gl*sm%Tl/sm%Vl+Gg*sm%Tg/sm%Vg)*(Gl/sm%Vl+Gg/sm%Vg)/(Kl/sm%Vl+Kg/sm%Vg)
               if (k.eq.2) eT=max(eT,abs(S(1,1)-STT)/STT)
               if (k.eq.3) then
                  ! change of F_C per dm_l with F_M=F_T=0 held, by re-equilibration
                  block
                     real(WP) :: f3(3),hh
                     do l=1,3
                        hh=1.0e-3_WP*min(sm%mv,sm%ml)/2.0_WP**(l-1)
                        VFp=VFa;Qp=Qa; call rc%transfer(D,[0.0_WP,0.0_WP,hh],Pj,VFp,Qp); call rc%relax_MT(VFp,Qp,Pj,ier); call rc%get_state(VFp,Qp,Pj,sp,ier)
                        f3(l)=sp%F(3)
                        VFp=VFa;Qp=Qa; call rc%transfer(D,[0.0_WP,0.0_WP,-hh],Pj,VFp,Qp); call rc%relax_MT(VFp,Qp,Pj,ier); call rc%get_state(VFp,Qp,Pj,sp,ier)
                        f3(l)=-(f3(l)-sp%F(3))/(2*hh)
                     end do
                     SC=(64*f3(3)-20*f3(2)+f3(1))/45.0_WP
                  end block
                  eC=max(eC,abs(S(1,1)-SC)/abs(SC))
               end if
               om=0.5_WP
               Kr=0.0_WP; Kr(k)=lnom(om)/(S(1,1)*Dt)
               call set_rates(rc,merge(hugeWP,Kr(1),k.ge.2),merge(hugeWP,Kr(2),k.ge.3),Kr(3),-1.0_WP,-1.0_WP)
               VFb=VF;Qb=Q
               call rc%coupled_relax(Dt,VFb,Qb,Pj,ier)
               if (ier.ne.RELAX_OK) then
                  nfl=nfl+1; if (-om*sm%F(k)/S(1,1).ge.sm%mv) nfv=nfv+1
                  cycle
               end if
               dx=0; dx(k)=om*sm%F(k)/S(1,1)
               if (k.eq.2) dx(1)=-KT(1,2)/KT(1,1)*dx(2)
               if (k.eq.3) then
                  rhs(1:2,1)=-KT(1:2,3)*dx(3)
                  block
                     real(WP) :: b2(2,1); b2=rhs(1:2,1:1); call linsolve(2,1,KT(1:2,1:2),b2); dx(1:2)=b2(:,1)
                  end block
               end if
               call rc%transfer(D,dx,Pj,VFa,Qa); call rc%restore_set(inst,VFa,Qa,Pj,ier); if (ier.ne.RELAX_OK) cycle
               eL(k)=max(eL(k),cell_diff(VFb,Qb,VFa,Qa)); ncf(k)=ncf(k)+merge(1,0,k.ge.2)
            end do
         end do
      end do
      print '(/,a,i0,a,i0)','=== T8 class checks, states ',n,'  FD states without EOS ',nd
      print '(3x,a,3es10.2)','C*F^ vs D^T*F (rel, M,T,C)    ',eF
      print '(3x,a,3es10.2)','C*F^ vs FD of S (rel, M,T,C)  ',eS
      do a=1,3
         print '(3x,a,3es10.2)','K vs FD of F^ (rel), row     ',eK(a,:)
      end do
      print '(3x,a,2es10.2)','S_TT vs eq. S_T; S_CC vs dF_C/dm_l with F_M=F_T=0 held by re-equilibration ',eT,eC
      print '(3x,a,3es10.2,a,2i6)','one finite transfer behind I=0,{M},{M,T}, omega=0.5: class vs closed exponential ',eL,'  steps M;MT ',ncf(2:3)
      print '(3x,a,i0,a,i0)','   steps that fail ',nfl,'  of these with -dm_l>=m_v (restored state) ',nfv
      print '(3x,a,i0,a,i0,a,i0)','single Newton step of M,T,C without restoration: m_v<0 ',nm,'  entropy decrease (admissible ends) ',nn,'  other inadmissible ',ncf(1)
   end subroutine run_T8

end program drv_coupled_proto
