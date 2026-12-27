!> Verification driver V1-V3 of the coupled finite-rate prototype (relax_igmix_max_ent_coupled): frozen-step sweep (V1), phi1_step data (V2), Sirianni & Re water analogs (V3)
!> usage: drv_verif [v1|v2|v3|all] [file] [kN=20] [bases=123] [pj=12] [s=12345] [sg=12] [cfg=1234] [f1=..] [f2=..] [sep=0|1]  (indices: sg 1=+ evaporating, 2=-; cfg 1 I=none, 2 I={M}, 3 I={M,T}, 4 I={M}, r_T=100 r_C)
program drv_verif
   use precision,                        only: WP
   use nasg_class,                       only: nasg
   use igmix_class,                      only: igmix
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite
   use relax_igmix_max_ent_coupled_class,only: relax_igmix_max_ent_coupled,phi1_step
   use relax_igmix_max_ent_inst_class,   only: phasic_state
   use relax_igmix_sg_class,             only: PTgrelax
   use thermorelax_class,                only: RELAX_OK
   implicit none
   real(WP), parameter :: Dt=1.0e-4_WP,hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP
   integer,  parameter :: NB=3,NPJ=2,NSA=5,NSG=2,NCF=4,NR=7
   real(WP), parameter :: pbar(NB)=[1.0e5_WP,1.0e6_WP,5.0e6_WP],Tbar(NB)=[360.0_WP,430.0_WP,530.0_WP]
   real(WP), parameter :: pjv(NPJ)=[0.0_WP,1.0e3_WP],samp(NSA)=[1.0e-3_WP,1.0e-2_WP,1.0e-1_WP,0.5_WP,1.0_WP],sgn(NSG)=[1.0_WP,-1.0_WP]
   real(WP), parameter :: rlist(NR)=[1.0e-3_WP,1.0e-2_WP,1.0e-1_WP,1.0_WP,1.0e1_WP,1.0e2_WP,1.0e3_WP]
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_coupled), target :: rc
   type(relax_igmix_max_ent_finite),  target :: rf
   logical :: use_b(NB),use_pj(NPJ),use_s(NSA),use_sg(NSG),use_cf(NCF),use_cs(3),use_r4(2)
   character(len=256) :: f1,f2
   character(len=16)  :: which
   real(WP) :: kN=20.0_WP,lamseen=0.0_WP,hl=0.05_WP
   logical  :: est=.false.,eqmode=.false.
   real(WP) :: stol=-1.0_WP
   ! V1 accumulators per (config,s,r)
   real(WP) :: mx_eF(NCF,NSA,NR),mx_eFf(NCF,NSA,NR),mx_ex(NCF,NSA,NR),mx_ea(NCF,NSA,NR),mx_rr(NCF,NSA,NR),mn_ds(NCF,NSA,NR),mx_cs(NCF,NSA,NR),mx_dp(NCF,NSA,NR)
   integer  :: n2m(NCF,NSA,NR),n3m(NCF,NSA,NR),nneg(NCF,NSA,NR),nneg12(NCF,NSA,NR),nie(NCF,NSA,NR),nok(NCF,NSA,NR),nflg(NCF,NSA,NR)
   integer  :: noos,nrefbad,nrest,nunreach,nstate,nsing
   real(WP) :: sl1min(NCF,NSA,2),sl1max(NCF,NSA,2),sl2min(NCF,NSA,2),sl2max(NCF,NSA,2),eabs_r(NR),eabs_a(NR)
   integer  :: nsl(NCF,NSA,2)
   integer  :: u1
   integer, parameter :: MAXREC=9000
   real(WP), allocatable :: recS(:,:,:),recR(:,:),recF(:,:),recdx(:,:),recnrm(:)
   integer,  allocatable :: recn(:)
   character(len=160), dimension(128) :: xcl
   integer  :: nxc
   real(WP) :: xcmax(NCF)

   call get_args()
   call setup_eos()
   select case (trim(which))
   case ('v1'); call run_V1()
   case ('v2'); call run_V2()
   case ('v3'); call run_V3()
   case ('v4'); call run_V4()
   case default
      call run_V1()
      call run_V2()
      call run_V3()
   end select

contains

   subroutine get_args()
      character(len=256) :: a,key,val
      integer :: i,ie,k,j
      which='all'; f1='verif_v1_cases.txt'; f2='verif_v2_mats.txt'
      use_b=.true.; use_pj=.true.; use_s=.true.; use_sg=.true.; use_cf=.true.; use_cs=.true.; use_r4=.true.
      do i=1,command_argument_count()
         call get_command_argument(i,a)
         if (i.eq.1) then
            which=a
            cycle
         end if
         ie=index(a,'=')
         if (ie.eq.0) then
            if (trim(which).eq.'v2') then
               f2=a
            else
               f1=a
            end if
            cycle
         end if
         key=a(1:ie-1); val=a(ie+1:)
         select case (trim(key))
         case ('kN'); read(val,*) kN
         case ('hl'); read(val,*) hl
         case ('est'); est=(trim(val).eq.'1')
         case ('eq'); eqmode=(trim(val).eq.'1')
         case ('stol'); read(val,*) stol
         case ('f1'); f1=val
         case ('f2'); f2=val
         case ('sep'); if (trim(val).eq.'0') use_cf(4)=.false.
         case ('bases'); use_b=.false.
         case ('pj'); use_pj=.false.
         case ('s'); use_s=.false.
         case ('sg'); use_sg=.false.
         case ('cfg'); use_cf=.false.
         case ('cs'); use_cs=.false.
         case ('v4r'); use_r4=.false.
         end select
         do k=1,len_trim(val)
            j=ichar(val(k:k))-48
            select case (trim(key))
            case ('bases'); if (j.ge.1.and.j.le.NB) use_b(j)=.true.
            case ('pj'); if (j.ge.1.and.j.le.NPJ) use_pj(j)=.true.
            case ('s'); if (j.ge.1.and.j.le.NSA) use_s(j)=.true.
            case ('sg'); if (j.ge.1.and.j.le.NSG) use_sg(j)=.true.
            case ('cfg'); if (j.ge.1.and.j.le.NCF) use_cf(j)=.true.
            case ('cs'); j=ichar(val(k:k))-64; if (j.ge.1.and.j.le.3) use_cs(j)=.true.
            case ('v4r'); if (j.ge.1.and.j.le.2) use_r4(j)=.true.
            end select
         end do
      end do
   end subroutine get_args

   subroutine setup_eos()
      call liq%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
      liq%brhomax=1.0e10_WP
      call gas%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call rc%initialize(liq=liq,gas=gas,indV=1,indA=2)
      call rf%initialize(liq=liq,gas=gas,indV=1,indA=2)
      rc%model=PTgrelax; rf%model=PTgrelax
   end subroutine setup_eos

   subroutine set_rates(r,Rm,Rt,Rc,tT,tC)
      class(relax_igmix_max_ent_finite), intent(inout) :: r
      real(WP), intent(in) :: Rm,Rt,Rc,tT,tC
      r%R_M=Rm; r%R_T=Rt; r%R_C=Rc; r%tau_T=tT; r%tauC=tC
   end subroutine set_rates

   !> Newton force tolerances of the instantaneous restore (reference runs use a tight value)
   subroutine set_tol(t)
      real(WP), intent(in) :: t
      rc%FM_tol=t; rc%FT_tol=t; rc%FC_tol=t
   end subroutine set_tol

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

   !> Relative difference with a floor
   real(WP) function rerr(a,b,floor)
      real(WP), intent(in) :: a,b,floor
      rerr=abs(a-b)/max(abs(a),abs(b),floor,tiny(1.0_WP))
   end function rerr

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

   !> Schur complement S=K_FF-K_FI K_II^-1 K_IF of Kmat for the set inst (compact nF x nF in S(1:nF,1:nF), F indices in iF)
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

   !> Scope of the cell: both phases below T_crit and vapor partial pressure below p_crit
   logical function in_scope(y,Pj)
      real(WP), intent(in) :: y(9),Pj
      type(phasic_state) :: st
      integer :: ier
      call rc%get_state(y(1),y(2:9),Pj,st,ier)
      in_scope=(ier.eq.RELAX_OK)
      if (.not.in_scope) return
      in_scope=(st%Tl.lt.Tcrit.and.st%Tg.lt.Tcrit.and.st%xv*st%pg.lt.pcrit)
   end function in_scope

   !> ------------------------------------------------------------ integrators and errors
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
      real(WP) :: k1(9),k2(9),k3(9),k4(9),h,yd(9)
      integer :: i
      logical :: o1,o2,o3,o4
      y=y0; yd=0.0_WP; h=T/real(N,WP); ok=.true.
      do i=1,N
         call rhs(y,Pj,Rr,k1,o1)
         call rhs(y+0.5_WP*h*k1,Pj,Rr,k2,o2)
         call rhs(y+0.5_WP*h*k2,Pj,Rr,k3,o3)
         call rhs(y+h*k3,Pj,Rr,k4,o4)
         if (.not.(o1.and.o2.and.o3.and.o4)) then; ok=.false.; return; end if
         yd=yd+h/6.0_WP*(k1+2.0_WP*k2+2.0_WP*k3+k4)
         y=y0+yd
      end do
   end subroutine rk4

   !> State-space form with the set inst held at F_I=0: finite xt_F'=R_F*F_F, K_II xt_I'=-K_IF xt_F' (differentiated constraint), gas side by conservation
   subroutine rhs_dae(y,Pj,Rr,inst,dy,ok)
      real(WP), intent(in)  :: y(9),Pj,Rr(3)
      logical,  intent(in)  :: inst(3)
      real(WP), intent(out) :: dy(9)
      logical,  intent(out) :: ok
      type(phasic_state) :: st
      real(WP) :: D(3,3),Km(3,3),S(3,3),dxl(3),xt(3),KII(3,3),b(3,1)
      integer :: idx(3),iI(3),iF(3),iF2(3),nI,nF,nF2,i,j,ier
      idx=[1,2,3]; nI=count(inst); nF=3-nI
      iI=0; iF=0
      iI(1:nI)=pack(idx,inst); iF(1:nF)=pack(idx,.not.inst)
      dy=0.0_WP
      call rc%get_state(y(1),y(2:9),Pj,st,ier)
      ok=(ier.eq.RELAX_OK)
      if (.not.ok) return
      call rc%coupled_coefs(st,Pj,D,Km)
      xt=0.0_WP
      do i=1,nF
         xt(iF(i))=Rr(iF(i))*st%F(iF(i))
      end do
      if (nI.gt.0) then
         KII=0.0_WP; b=0.0_WP
         do j=1,nI
            do i=1,nI
               KII(i,j)=Km(iI(i),iI(j))
            end do
            do i=1,nF
               b(j,1)=b(j,1)-Km(iI(j),iF(i))*xt(iF(i))
            end do
         end do
         call linsolve(nI,1,KII(1:nI,1:nI),b(1:nI,1:1))
         do i=1,nI
            xt(iI(i))=b(i,1)
         end do
      end if
      call schur(Km,inst,S,iF2,nF2)
      do i=1,nF2
         lamseen=max(lamseen,Rr(iF2(i))*S(i,i))
      end do
      dxl=matmul(D,xt)
      dy(1)=dxl(1); dy(2)=dxl(3); dy(3)=-dxl(3); dy(4)=dxl(2); dy(5)=-dxl(2)-Pj*dxl(1); dy(9)=-dxl(3)
   end subroutine rhs_dae

   !> RK4 of the state-space form, projected onto F_I=0 after each step (rc%restore_set); starts from the I-restored y0
   subroutine rk4_dae(y0,Pj,Rr,inst,T,N,y,ok)
      real(WP), intent(in)  :: y0(9),Pj,Rr(3),T
      logical,  intent(in)  :: inst(3)
      integer,  intent(in)  :: N
      real(WP), intent(out) :: y(9)
      logical,  intent(out) :: ok
      real(WP) :: k1(9),k2(9),k3(9),k4(9),h,VF,Q(8),yd(9),ys(9)
      integer :: i,ier
      logical :: o1,o2,o3,o4
      y=y0; h=T/real(N,WP); ok=.true.
      VF=y(1); Q=y(2:9)
      call rc%restore_set(inst,VF,Q,Pj,ier)
      if (ier.ne.RELAX_OK) then; ok=.false.; return; end if
      y(1)=VF; y(2:9)=Q
      ys=y
      do i=1,N
         call rhs_dae(y,Pj,Rr,inst,k1,o1)
         call rhs_dae(y+0.5_WP*h*k1,Pj,Rr,inst,k2,o2)
         call rhs_dae(y+0.5_WP*h*k2,Pj,Rr,inst,k3,o3)
         call rhs_dae(y+h*k3,Pj,Rr,inst,k4,o4)
         if (.not.(o1.and.o2.and.o3.and.o4)) then; ok=.false.; return; end if
         yd=h/6.0_WP*(k1+2.0_WP*k2+2.0_WP*k3+k4)
         y=ys+yd
         VF=y(1); Q=y(2:9)
         call rc%restore_set(inst,VF,Q,Pj,ier)
         if (ier.ne.RELAX_OK) then; ok=.false.; return; end if
         y(1)=VF; y(2:9)=Q
         ys=y
      end do
   end subroutine rk4_dae

   !> Reference solution at t=T with N steps: RK4 of the nonlinear ODE (I empty) or the state-space form with projection (I not empty); tight restore tolerance
   subroutine ref_solve(y0,Pj,Rr,inst,T,N,y,ok)
      real(WP), intent(in)  :: y0(9),Pj,Rr(3),T
      logical,  intent(in)  :: inst(3)
      integer,  intent(in)  :: N
      real(WP), intent(out) :: y(9)
      logical,  intent(out) :: ok
      real(WP) :: t0(3)
      t0=[rc%FM_tol,rc%FT_tol,rc%FC_tol]
      call set_tol(1.0e-13_WP)
      if (any(inst)) then
         call rk4_dae(y0,Pj,Rr,inst,T,N,y,ok)
      else
         call rk4(y0,Pj,Rr,T,N,y,ok)
      end if
      rc%FM_tol=t0(1); rc%FT_tol=t0(2); rc%FC_tol=t0(3)
   end subroutine ref_solve

   !> n repeated coupled_relax calls of tf/n at the rates set in rc
   subroutine rep_calls(y0,Pj,n,tf,y,ier)
      real(WP), intent(in)  :: y0(9),Pj,tf
      integer,  intent(in)  :: n
      real(WP), intent(out) :: y(9)
      integer,  intent(out) :: ier
      real(WP) :: VF,Q(8)
      integer :: i
      VF=y0(1); Q=y0(2:9); ier=RELAX_OK
      do i=1,n
         call rc%coupled_relax(tf/real(n,WP),VF,Q,Pj,ier)
         if (ier.ne.RELAX_OK) exit
      end do
      y(1)=VF; y(2:9)=Q
   end subroutine rep_calls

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

   !> F error relative to max(|F0_k|, 1e-2 nom_k): the nominal start force scale keeps cancellations of F0 (e.g. p_j=s*pbar) from dominating
   real(WP) function ferr_floor(y,yref,y0,Pj,nom)
      real(WP), intent(in) :: y(9),yref(9),y0(9),Pj,nom(3)
      type(phasic_state) :: s,sr,s0
      integer :: ier,k
      call rc%get_state(y(1),y(2:9),Pj,s,ier)
      call rc%get_state(yref(1),yref(2:9),Pj,sr,ier)
      call rc%get_state(y0(1),y0(2:9),Pj,s0,ier)
      ferr_floor=0.0_WP
      do k=1,3
         ferr_floor=max(ferr_floor,abs(s%F(k)-sr%F(k))/max(abs(s0%F(k)),1.0e-2_WP*nom(k)))
      end do
   end function ferr_floor

   !> Absolute error of x_l=[V_l,E_l,m_l] relative to the start state: max_k |x-xref|/|x0|
   real(WP) function xerr(y,yref,y0,Pj)
      real(WP), intent(in) :: y(9),yref(9),y0(9),Pj
      type(phasic_state) :: s,sr,s0
      integer :: ier
      call rc%get_state(y(1),y(2:9),Pj,s,ier)
      call rc%get_state(yref(1),yref(2:9),Pj,sr,ier)
      call rc%get_state(y0(1),y0(2:9),Pj,s0,ier)
      xerr=maxval(abs([s%Vl,s%El,s%ml]-[sr%Vl,sr%El,sr%ml])/abs([s0%Vl,s0%El,s0%ml]))
   end function xerr

   !> Instantaneous set of configuration c: 1 none, 2 {M}, 3 {M,T}, 4 {M} (separated T and C)
   function cfg_inst(c) result(inst)
      integer, intent(in) :: c
      logical :: inst(3)
      inst=.false.
      if (c.ge.2) inst(1)=.true.
      if (c.eq.3) inst(2)=.true.
   end function cfg_inst

   !> Ratios r_k=Dt*R_k*S_kk of configuration c at the ratio r (separated set: r_T=100 r_C)
   function rv_of(c,r) result(rv)
      integer,  intent(in) :: c
      real(WP), intent(in) :: r
      real(WP) :: rv(3)
      rv=r
      if (c.eq.4) rv(2)=100.0_WP*r
   end function rv_of

   !> I-restored start state of y0: Schur complement S of Kmat, finite forces Ff and the state
   subroutine restored_coefs(y0,Pj,inst,S,iF,nF,Ff,st,ier)
      real(WP), intent(in)  :: y0(9),Pj
      logical,  intent(in)  :: inst(3)
      real(WP), intent(out) :: S(3,3),Ff(3)
      integer,  intent(out) :: iF(3),nF,ier
      type(phasic_state), intent(out) :: st
      real(WP) :: VF,Q(8),D(3,3),Km(3,3)
      VF=y0(1); Q=y0(2:9)
      Ff=0.0_WP; S=0.0_WP; iF=0; nF=0
      call rc%restore_set(inst,VF,Q,Pj,ier)
      if (ier.ne.RELAX_OK) return
      call rc%get_state(VF,Q,Pj,st,ier)
      if (ier.ne.RELAX_OK) return
      call rc%coupled_coefs(st,Pj,D,Km)
      call schur(Km,inst,S,iF,nF)
      Ff(1:nF)=st%F(iF(1:nF))
   end subroutine restored_coefs

   !> Rates from the ratios rv: R_k=rv_k/(Dt*S_kk) for the finite set (Rr, 0 on I), class rates Rcl (huge on I); ok=.false. if a diagonal is not positive
   subroutine rates_from_r(inst,rv,S,iF,nF,Rr,Rcl,ok)
      logical,  intent(in)  :: inst(3)
      real(WP), intent(in)  :: rv(3),S(3,3)
      integer,  intent(in)  :: iF(3),nF
      real(WP), intent(out) :: Rr(3),Rcl(3)
      logical,  intent(out) :: ok
      integer :: k
      ok=.true.
      Rr=0.0_WP
      do k=1,nF
         if (.not.S(k,k).gt.0.0_WP) then; ok=.false.; return; end if
         Rr(iF(k))=rv(iF(k))/(Dt*S(k,k))
      end do
      Rcl=Rr
      do k=1,3
         if (inst(k)) Rcl(k)=hugeWP
      end do
   end subroutine rates_from_r

   !> V1 start state: p_l=pb(1+sg s/2), p_g=pb(1-sg s/2), T_l=Tb+sg s 50, T_g=Tb-sg s 50, Y_v by bisection so that Fhat_C=sg s R_v Tb
   subroutine build_state(ib,ip,is,isg,y0,Pj,reach,Fgot,Ftgt,Yv)
      integer,  intent(in)  :: ib,ip,is,isg
      real(WP), intent(out) :: y0(9),Pj,Fgot,Ftgt,Yv
      logical,  intent(out) :: reach
      real(WP) :: pl,pg,Tl,Tg,s,sg,lo,hi,flo,fhi,fm,mid,Q(8)
      integer :: it
      s=samp(is); sg=sgn(isg)
      pl=pbar(ib)*(1.0_WP+sg*s/2.0_WP); pg=pbar(ib)*(1.0_WP-sg*s/2.0_WP)
      Tl=Tbar(ib)+sg*s*50.0_WP; Tg=Tbar(ib)-sg*s*50.0_WP
      Pj=pjv(ip)
      Ftgt=sg*s*gas%R(1)*Tbar(ib)
      lo=1.0e-6_WP; hi=1.0_WP-1.0e-6_WP
      flo=fc_of(lo,pl,pg,Tl,Tg,Pj)-Ftgt; fhi=fc_of(hi,pl,pg,Tl,Tg,Pj)-Ftgt
      reach=(flo*fhi.le.0.0_WP)
      if (.not.reach) then
         Yv=merge(lo,hi,abs(flo).lt.abs(fhi))
      else
         do it=1,200
            mid=0.5_WP*(lo+hi)
            fm=fc_of(mid,pl,pg,Tl,Tg,Pj)-Ftgt
            if (fm*flo.gt.0.0_WP) then
               lo=mid; flo=fm
            else
               hi=mid
            end if
         end do
         Yv=0.5_WP*(lo+hi)
      end if
      Fgot=fc_of(Yv,pl,pg,Tl,Tg,Pj)
      call mkstate(0.5_WP,pl,pg,Tl,Tg,Yv,Q)
      y0(1)=0.5_WP; y0(2:9)=Q
   end subroutine build_state

   !> Chemical force Fhat_C=g_l-g_v of the VF=0.5 start state at the vapor mass fraction Y
   real(WP) function fc_of(Y,pl,pg,Tl,Tg,Pj)
      real(WP), intent(in) :: Y,pl,pg,Tl,Tg,Pj
      type(phasic_state) :: st
      real(WP) :: Qq(8)
      integer :: ier
      call mkstate(0.5_WP,pl,pg,Tl,Tg,Y,Qq)
      call rc%get_state(0.5_WP,Qq,Pj,st,ier)
      fc_of=st%F(3)
   end function fc_of

   !> Infinity norm of S*diag(R)*Dt (n x n)
   real(WP) function normS(n,Sm,R)
      integer,  intent(in) :: n
      real(WP), intent(in) :: Sm(3,3),R(3)
      integer :: a,b
      real(WP) :: rs
      normS=0.0_WP
      do a=1,n
         rs=0.0_WP
         do b=1,n
            rs=rs+abs(Sm(a,b)*R(b)*Dt)
         end do
         normS=max(normS,rs)
      end do
   end function normS

   !> Append a V2 record (n,S,R,F and the phi1_step result)
   subroutine add_rec(n,Sm,R,F,nr)
      integer,  intent(in)    :: n
      real(WP), intent(in)    :: Sm(3,3),R(3),F(3)
      integer,  intent(inout) :: nr
      real(WP) :: Rl(n)
      if (nr.ge.MAXREC) return
      nr=nr+1
      Rl=R(1:n)
      recn(nr)=n; recS(:,:,nr)=Sm; recR(1:n,nr)=Rl; recF(1:n,nr)=F(1:n)
      recdx(1:n,nr)=phi1_step(n,Sm(1:n,1:n),Rl,Dt,F(1:n))
      recnrm(nr)=normS(n,Sm,R)
   end subroutine add_rec

   !> Eigenvalues (smaller first) of the real 2x2 matrix [[a,b],[c,d]] with positive trace, the smaller from the determinant
   function eig2(a,b,c,d) result(ev)
      real(WP), intent(in) :: a,b,c,d
      real(WP) :: ev(2),tr,dt2,disc
      tr=a+d; dt2=a*d-b*c
      disc=sqrt(max((a-d)**2+4.0_WP*b*c,0.0_WP))
      ev(2)=0.5_WP*(tr+disc)
      ev(1)=dt2/ev(2)
   end function eig2

   !> V3 history row: VF,Y_v,T_l,T_g,p_l,p_g
   function hist(yy,Pjj) result(h)
      real(WP), intent(in) :: yy(9),Pjj
      real(WP) :: h(6)
      type(phasic_state) :: s2
      integer :: ie
      call rc%get_state(yy(1),yy(2:9),Pjj,s2,ie)
      h=[yy(1),s2%mv/(s2%mv+s2%ma),s2%Tl,s2%Tg,s2%pl,s2%pg]
   end function hist

   !> ------------------------------------------------------------ V1
   subroutine run_V1()
      real(WP) :: y0(9),Pj,Fgot,Ftgt,Yv,ypg(9),VFe,Qe(8),t0,t1,ts
      integer :: ib,ip,is,isg,ic,ir,ierpg,i1
      logical :: reach,okpg
      integer :: nfl,k,j
      real(WP) :: sl1,sl2
      mx_eF=0.0_WP; mx_eFf=0.0_WP; mx_ex=0.0_WP; mx_ea=0.0_WP; mx_rr=0.0_WP; mn_ds=hugeWP; mx_cs=0.0_WP; mx_dp=0.0_WP
      n2m=0; n3m=0; nneg=0; nneg12=0; nie=0; nok=0; nflg=0
      noos=0; nrefbad=0; nrest=0; nunreach=0; nstate=0; nsing=0; nxc=0; xcmax=0.0_WP
      sl1min=hugeWP; sl1max=-hugeWP; sl2min=hugeWP; sl2max=-hugeWP; nsl=0
      u1=21
      if (stol.gt.0.0_WP) call set_tol(stol)
      open(u1,file=trim(f1),status='replace')
      write(u1,'(a)') '# ib ip is sg cfg ir ierr | eF ex eabs refdiff dS dSref cons | n(1e-2) n(1e-3) dpTg | refdiff-flag | cons: mass, air mass, energy'
      print '(a)','=== V1 One frozen coupled_relax step, Dt=1e-4, VF=0.5: eF=max_k|F-Fref|/|F0_k|, ex=max|x_l-xref|/|xref-x0|, eabs=max|x_l-xref|/|x0| (x_l=V_l,E_l,m_l);'
      print '(a)','    reference: RK4 N=max(2000,kN*r_max) (I empty) or state-space RK4 with projection (I not empty), compared with 2N; R_k=r/(Dt S_kk) at the I-restored start state'
      print '(a,es9.2,a)','    kN=',kN,'; cfg 1: I none; 2: I={M}; 3: I={M,T}; 4: I={M}, r_T=100 r_C; r is r_C for cfg 4'
      call cpu_time(t0)
      do ib=1,NB
         if (.not.use_b(ib)) cycle
         do ip=1,NPJ
            if (.not.use_pj(ip)) cycle
            do is=1,NSA
               if (.not.use_s(is)) cycle
               do isg=1,NSG
                  if (.not.use_sg(isg)) cycle
                  call cpu_time(ts)
                  call build_state(ib,ip,is,isg,y0,Pj,reach,Fgot,Ftgt,Yv)
                  nstate=nstate+1
                  if (.not.reach) then
                     nunreach=nunreach+1
                     if (nunreach.le.12) print '(a,4i2,a,es10.3,a,es10.3,a,es10.3)','   FLAG F_C target unreachable (ib,ip,is,sg)=',ib,ip,is,isg,'  target ',Ftgt,'  got ',Fgot,'  Y_v clipped to ',Yv
                  end if
                  ! pTg equilibrium of the start state (class, all rates huge)
                  call set_rates(rf,hugeWP,hugeWP,hugeWP,-1.0_WP,-1.0_WP)
                  VFe=y0(1); Qe=y0(2:9)
                  call rf%apply(Dt,VFe,Qe,Pj,ierpg)
                  okpg=(ierpg.eq.RELAX_OK)
                  ypg(1)=VFe; ypg(2:9)=Qe
                  do ic=1,NCF
                     if (.not.use_cf(ic)) cycle
                     eabs_r=-1.0_WP; eabs_a=-1.0_WP
                     do ir=1,NR
                        call v1_case(ib,ip,is,isg,ic,ir,y0,Pj,ypg,okpg)
                     end do
                     do k=1,2
                        if (k.eq.1.and..not.all(eabs_r(1:3).gt.0.0_WP)) cycle
                        if (k.eq.2.and..not.all(eabs_a(1:3).gt.0.0_WP)) cycle
                        if (k.eq.1) then
                           sl1=log10(eabs_r(2)/eabs_r(1)); sl2=log10(eabs_r(3)/eabs_r(2))
                        else
                           sl1=log10(eabs_a(2)/eabs_a(1)); sl2=log10(eabs_a(3)/eabs_a(2))
                        end if
                        sl1min(ic,is,k)=min(sl1min(ic,is,k),sl1); sl1max(ic,is,k)=max(sl1max(ic,is,k),sl1)
                        sl2min(ic,is,k)=min(sl2min(ic,is,k),sl2); sl2max(ic,is,k)=max(sl2max(ic,is,k),sl2)
                        nsl(ic,is,k)=nsl(ic,is,k)+1
                     end do
                  end do
                  call cpu_time(t1)
                  print '(a,4i2,a,f8.2,a,f9.2)','   state (ib,ip,is,sg)=',ib,ip,is,isg,'  time(s) ',t1-ts,'  cumulative ',t1-t0
                  flush(6)
               end do
            end do
         end do
      end do
      close(u1)
      call cpu_time(t1)
      print '(a,f9.2,a)','V1 total cpu time (s): ',t1-t0,'   (per-state lines above)'
      ! Summary tables
      print '(/,a)','--- V1 summary: worst over bases, p_j, sign (oos ends and failed cases excluded from the maxima; n = number of cases used); eFfl = eF with |F0_k| floored at 1e-2*(s pbar, 100 s K, s R_v Tbar)'
      print '(a)',' cfg      s        r      max eF   max eFfl   max ex   max eabs  n1e-2 n1e-3 nS<0 nS<-1e-12 min dS/dSr-1  max cons   ierr  refdiff/eabs  max dpTg(r>=1e2)   n'
      do ic=1,NCF
         if (.not.use_cf(ic)) cycle
         do is=1,NSA
            if (.not.use_s(is)) cycle
            do ir=1,NR
               if (nok(ic,is,ir)+nie(ic,is,ir).eq.0) cycle
               print '(i3,2es9.1,4es10.2,2i6,2i6,es13.3,es10.2,i6,es13.3,es14.3,i6)',ic,samp(is),rlist(ir),mx_eF(ic,is,ir),mx_eFf(ic,is,ir),mx_ex(ic,is,ir),mx_ea(ic,is,ir), &
               &  n2m(ic,is,ir),n3m(ic,is,ir),nneg(ic,is,ir),nneg12(ic,is,ir),mn_ds(ic,is,ir),mx_cs(ic,is,ir),nie(ic,is,ir),mx_rr(ic,is,ir),mx_dp(ic,is,ir),nok(ic,is,ir)
            end do
         end do
      end do
      print '(/,a)','--- V1 local-order slopes log10(eabs(r=1e-2)/eabs(1e-3)) [slope1], log10(eabs(1e-1)/eabs(1e-2)) [slope2]; "ok" = cases with reference difference <=1e-3 eabs only, "all" = every case'
      print '(a)',' cfg      s   | ok: slope1 min   max    slope2 min   max     n  | all: slope1 min   max    slope2 min   max      n'
      do ic=1,NCF
         if (.not.use_cf(ic)) cycle
         do is=1,NSA
            if (.not.use_s(is)) cycle
            print '(i3,es9.1,a,4f8.2,i6,a,4f8.2,i6)',ic,samp(is),'   |',sc(sl1min(ic,is,1)),sc(sl1max(ic,is,1)),sc(sl2min(ic,is,1)),sc(sl2max(ic,is,1)),nsl(ic,is,1),'   |',sc(sl1min(ic,is,2)),sc(sl1max(ic,is,2)),sc(sl2min(ic,is,2)),sc(sl2max(ic,is,2)),nsl(ic,is,2)
         end do
      end do
      print '(/,a,i0,a,i0,a,i0,a,i0)','V1 totals: states ',nstate,'  unreachable Y_v ',nunreach,'  entropy decreases dS<0 ',sum(nneg),'  dS<-1e-12|S0| ',sum(nneg12)
      print '(a,i0,a,i0,a,i0,a,i0)','           ierr/=0 ',sum(nie),'  out-of-scope ends (skipped) ',noos,'  reference failed ',nrefbad,'  restore/Schur failed ',nrest+nsing
      print '(a,i0,a,i0)','           cases with refdiff>1e-3*eabs: ',sum(nflg),' of ',sum(nok)
      print '(/,a)','--- V1 reference cross-check: coupled_relax x4096 calls of Dt/4096 vs the reference (base 2, p_j=0, s in {1e-2,1}, both signs, r in {1,100}): eF, ex, eabs'
      do k=1,nxc
         print '(a)',trim(xcl(k))
      end do
      print '(a,4es10.2)','   max eabs (ref vs 4096 calls) per cfg: ',xcmax
      if (nxc.eq.0) print '(a)','   (no cross-check cases in this selection)'
   end subroutine run_V1

   !> Slope for printing: sentinel (no case) becomes 0
   real(WP) function sc(x)
      real(WP), intent(in) :: x
      sc=x
      if (abs(x).gt.1.0e100_WP) sc=0.0_WP
   end function sc

   !> One (state, config, r) case of V1
   subroutine v1_case(ib,ip,is,isg,ic,ir,y0,Pj,ypg,okpg)
      integer,  intent(in) :: ib,ip,is,isg,ic,ir
      real(WP), intent(in) :: y0(9),Pj,ypg(9)
      logical,  intent(in) :: okpg
      type(phasic_state) :: st
      real(WP) :: S(3,3),Ff(3),Rr(3),Rcl(3),rv(3),y1(9),yr1(9),yr2(9),yn(9),y4(9),c(3),rmax
      real(WP) :: eFf,nom(3),eF,ex,ea,rd,S0,S1,Sr,dS,dSr,cons,dpg,exn,eFn,xx,e4F,e4x,e4a
      integer :: iF(3),nF,ier,Nref,n,n2,n3,flg,ier4
      logical :: inst(3),ok,ok1,ok2
      inst=cfg_inst(ic); rv=rv_of(ic,rlist(ir))
      call restored_coefs(y0,Pj,inst,S,iF,nF,Ff,st,ier)
      if (ier.ne.RELAX_OK) then; nrest=nrest+1; return; end if
      call rates_from_r(inst,rv,S,iF,nF,Rr,Rcl,ok)
      if (.not.ok) then; nsing=nsing+1; return; end if
      call set_rates(rc,Rcl(1),Rcl(2),Rcl(3),-1.0_WP,-1.0_WP)
      rmax=maxval(rv,mask=.not.inst)
      Nref=max(2000,ceiling(kN*rmax))
      call rep_calls(y0,Pj,1,Dt,y1,ier)
      if (ier.ne.RELAX_OK) then
         nie(ic,is,ir)=nie(ic,is,ir)+1
         write(u1,'(7i3,a)') ib,ip,is,isg,ic,ir,ier,'  scheme failed'
         return
      end if
      call ref_solve(y0,Pj,Rr,inst,Dt,Nref,yr1,ok1)
      call ref_solve(y0,Pj,Rr,inst,Dt,2*Nref,yr2,ok2)
      if (.not.(ok1.and.ok2)) then
         nrefbad=nrefbad+1
         write(u1,'(7i3,a)') ib,ip,is,isg,ic,ir,ier,'  reference failed'
         return
      end if
      if (.not.(in_scope(y1,Pj).and.in_scope(yr2,Pj))) then
         noos=noos+1
         write(u1,'(7i3,a)') ib,ip,is,isg,ic,ir,ier,'  out of scope end state'
         return
      end if
      call errs(y1,yr2,y0,Pj,eF,ex)
      ea=xerr(y1,yr2,y0,Pj)
      nom=[samp(is)*pbar(ib),100.0_WP*samp(is),samp(is)*gas%R(1)*Tbar(ib)]
      eFf=ferr_floor(y1,yr2,y0,Pj,nom)
      rd=xerr(yr1,yr2,y0,Pj)
      S0=rc%get_entropy(y0(1),y0(2:9)); S1=rc%get_entropy(y1(1),y1(2:9)); Sr=rc%get_entropy(yr2(1),yr2(2:9))
      dS=S1-S0; dSr=Sr-S0
      if (dS.lt.0.0_WP) then
         block
            integer :: nn,mm,ie2
            real(WP) :: yy(9)
            logical :: okk
            do nn=1,8
               yy=y0; okk=.true.
               do mm=1,nn
                  call rc%coupled_relax(Dt/real(nn,WP),yy(1),yy(2:9),Pj,ie2)
                  okk=okk.and.ie2.eq.RELAX_OK
               end do
               print '(a,5i3,a,i3,a,2es12.3,l2)','   ENTROPY ',ib,is,isg,ic,ir,'  n=',nn,'  dS/dSref, dSref ',(rc%get_entropy(yy(1),yy(2:9))-S0)/dSr,dSr,okk
            end do
            print '(a,9es12.4)','   start ',y0
            print '(a,9es12.4)','   end   ',y1
            print '(a,9es12.4)','   ref   ',yr2
         end block
      end if
      call cons_err(y0(1),y0(2:9),y1(1),y1(2:9),Pj,c); cons=maxval(c)
      ! smallest n of repeated calls of Dt/n reaching ex<=tol
      n2=99; n3=99
      exn=ex
      n=1
      do
         if (n2.eq.99.and.exn.le.1.0e-2_WP) n2=n
         if (n3.eq.99.and.exn.le.1.0e-3_WP) n3=n
         if (n3.ne.99.or.n.ge.64) exit
         n=2*n
         call rep_calls(y0,Pj,n,Dt,yn,ier)
         exn=hugeWP
         if (ier.eq.RELAX_OK) call errs(yn,yr2,y0,Pj,eFn,exn)
      end do
      dpg=-1.0_WP
      if (rlist(ir).ge.100.0_WP.and.okpg) dpg=cell_diff(y1(1),y1(2:9),ypg(1),ypg(2:9))
      flg=0
      if (rd.gt.1.0e-3_WP*ea) flg=1
      ! accumulate
      nok(ic,is,ir)=nok(ic,is,ir)+1
      mx_eF(ic,is,ir)=max(mx_eF(ic,is,ir),eF); mx_eFf(ic,is,ir)=max(mx_eFf(ic,is,ir),eFf); mx_ex(ic,is,ir)=max(mx_ex(ic,is,ir),ex); mx_ea(ic,is,ir)=max(mx_ea(ic,is,ir),ea)
      xx=rd/max(ea,tiny(1.0_WP)); mx_rr(ic,is,ir)=max(mx_rr(ic,is,ir),xx)
      n2m(ic,is,ir)=max(n2m(ic,is,ir),n2); n3m(ic,is,ir)=max(n3m(ic,is,ir),n3)
      if (dS.lt.0.0_WP) nneg(ic,is,ir)=nneg(ic,is,ir)+1
      if (dS.lt.-1.0e-12_WP*abs(S0)) nneg12(ic,is,ir)=nneg12(ic,is,ir)+1
      if (dSr.ne.0.0_WP) mn_ds(ic,is,ir)=min(mn_ds(ic,is,ir),dS/dSr-1.0_WP)
      mx_cs(ic,is,ir)=max(mx_cs(ic,is,ir),cons)
      if (dpg.ge.0.0_WP) mx_dp(ic,is,ir)=max(mx_dp(ic,is,ir),dpg)
      nflg(ic,is,ir)=nflg(ic,is,ir)+flg
      if (flg.eq.0) eabs_r(ir)=ea
      eabs_a(ir)=ea
      write(u1,'(7i3,7es11.3,2i4,es11.3,i3,3es11.3)') ib,ip,is,isg,ic,ir,ier,eF,ex,ea,rd,dS,dSr,cons,n2,n3,dpg,flg,c
      ! cross-check with 4096 calls (base 2, p_j=0, s in {1e-2,1}, r in {1,100})
      if (ib.eq.2.and.ip.eq.1.and.(is.eq.2.or.is.eq.5).and.(ir.eq.4.or.ir.eq.6).and.nxc.lt.size(xcl)) then
         call rep_calls(y0,Pj,4096,Dt,y4,ier4)
         if (ier4.eq.RELAX_OK) then
            call errs(y4,yr2,y0,Pj,e4F,e4x); e4a=xerr(y4,yr2,y0,Pj)
            nxc=nxc+1
            write(xcl(nxc),'(a,i1,a,i1,a,es8.1,a,es8.1,a,3es11.3,a,es10.2)') '   cfg ',ic,' sg ',isg,' s=',samp(is),' r=',rlist(ir),' : eF,ex,eabs = ',e4F,e4x,e4a,'   (scheme eabs ',ea
            xcl(nxc)=trim(xcl(nxc))//')'
            xcmax(ic)=max(xcmax(ic),e4a)
         else
            nxc=nxc+1
            write(xcl(nxc),'(a,i1,a,i1,a,es8.1,a,es8.1,a,i0)') '   cfg ',ic,' sg ',isg,' s=',samp(is),' r=',rlist(ir),' : 4096-call run failed ierr=',ier4
         end if
      end if
   end subroutine v1_case

   !> ------------------------------------------------------------ V2
   subroutine run_V2()
      integer, parameter :: NTG=40
      real(WP) :: y0(9),Pj,Fgot,Ftgt,Yv,S(3,3),Ff(3),Rr(3),Rcl(3),rv(3),dx(3),base(3,3,NSA*NCF),Fb(3,NSA*NCF),R0(3,NSA*NCF),Sk(3,3)
      real(WP) :: rho,tg,fac,mult(3),Rk(3),nrm0,nrm
      integer :: nb_(NSA*NCF),nrec,ic,is,ir,ier,iF(3),nF,ibase,ip,pat,j,k,idir,ig,it,u,i
      logical :: inst(3),ok,reach
      type(phasic_state) :: st
      real(WP), parameter :: rhov(4)=[1.0_WP,1.0e4_WP,1.0e8_WP,1.0e12_WP]
      real(WP) :: t0,t1
      call cpu_time(t0)
      allocate(recS(3,3,MAXREC),recR(3,MAXREC),recF(3,MAXREC),recdx(3,MAXREC),recnrm(MAXREC),recn(MAXREC))
      nrec=0; ibase=0
      print '(a)','=== V2 phi1_step data: (S,R,Dt,F_F) of V1 states base 2 (p=1e6,T=430), p_j=0, sg=+1, all s, cfg 1-4, all r; plus synthetic R scalings'
      print '(a)','    of the s,cfg matrices at r=1: ||S R Dt||_inf from 1e-3 to 1e10 (3 per decade) and R ratios 1,1e4,1e8,1e12 (ascending and descending); record = n,S,R,Dt,F,dx,nrm'
      do is=1,NSA
         do ic=1,NCF
            call build_state(2,1,is,1,y0,Pj,reach,Fgot,Ftgt,Yv)
            inst=cfg_inst(ic)
            call restored_coefs(y0,Pj,inst,S,iF,nF,Ff,st,ier)
            if (ier.ne.RELAX_OK) cycle
            ibase=ibase+1
            base(:,:,ibase)=S; Fb(:,ibase)=Ff; nb_(ibase)=nF
            do ir=1,NR
               rv=rv_of(ic,rlist(ir))
               call rates_from_r(inst,rv,S,iF,nF,Rr,Rcl,ok)
               if (.not.ok) cycle
               do k=1,nF
                  Rk(k)=Rr(iF(k))
               end do
               if (ir.eq.4) R0(1:nF,ibase)=Rk(1:nF)
               call add_rec(nF,S,Rk,Ff,nrec)
            end do
         end do
      end do
      do i=1,ibase
         nF=nb_(i)
         Sk=base(:,:,i)
         do ig=1,4
            do idir=1,2
               if (ig.eq.1.and.idir.eq.2) cycle
               if (nF.eq.1.and.(ig.gt.1)) cycle
               do k=1,nF
                  rho=rhov(ig)
                  if (nF.gt.1) then
                     mult(k)=rho**(real(k-1,WP)/real(nF-1,WP))
                     if (idir.eq.2) mult(k)=rho**(real(nF-k,WP)/real(nF-1,WP))
                  else
                     mult(k)=1.0_WP
                  end if
               end do
               Rk(1:nF)=R0(1:nF,i)*mult(1:nF)
               nrm0=normS(nF,Sk,Rk)
               do it=0,NTG-1
                  tg=10.0_WP**(-3.0_WP+real(it,WP)/3.0_WP)
                  fac=tg/nrm0
                  call add_rec(nF,Sk,Rk*fac,Fb(:,i),nrec)
               end do
            end do
         end do
      end do
      u=22
      open(u,file=trim(f2),status='replace')
      do j=1,nrec
         write(u,'(i0,*(1x,es24.16e3))') recn(j),reshape(transpose(recS(1:recn(j),1:recn(j),j)),[recn(j)*recn(j)]),recR(1:recn(j),j),Dt,recF(1:recn(j),j),recdx(1:recn(j),j),recnrm(j)
      end do
      close(u)
      call cpu_time(t1)
      print '(a,i0,a,a,a,f7.2,a)','V2 records written: ',nrec,'  file ',trim(f2),'  cpu ',t1-t0,' s'
   end subroutine run_V2

   !> ------------------------------------------------------------ V3
   !> Saturation pressure of the water/vapor pair: g_l(p,T)=g_v(p,T) with pure-vapor Gibbs energies, bisection in ln p
   real(WP) function psat(T)
      real(WP), intent(in) :: T
      real(WP) :: lo,hi,mid,f
      integer :: it
      lo=log(1.0e3_WP); hi=log(3.0e7_WP)
      do it=1,200
         mid=0.5_WP*(lo+hi)
         f=liq%get_g_from_p_T(p=exp(mid),T=T,y=[1.0_WP])-gas%get_g_from_p_T(p=exp(mid),T=T,y=[1.0_WP,0.0_WP])
         if (f.gt.0.0_WP) then
            lo=mid
         else
            hi=mid
         end if
      end do
      psat=exp(0.5_WP*(lo+hi))
   end function psat

   !> Output quantities of V3: VF, p_l, T_l, T_g, Y_v, Y_a=1-Y_v
   function qty(y,Pj) result(v)
      real(WP), intent(in) :: y(9),Pj
      real(WP) :: v(6)
      type(phasic_state) :: st
      integer :: ier
      call rc%get_state(y(1),y(2:9),Pj,st,ier)
      v=[y(1),st%pl,st%Tl,st%Tg,st%mv/(st%mv+st%ma),st%ma/(st%mv+st%ma)]
   end function qty

   subroutine run_V3()
      integer, parameter :: NCS=3,NNT=9
      character(len=1), parameter :: cn(NCS)=['A','B','C']
      real(WP), parameter :: VFc(NCS)=[0.5_WP,0.9_WP,0.9_WP],Tlc(NCS)=[536.0_WP,498.0_WP,517.0_WP],Tgc(NCS)=[570.0_WP,474.0_WP,526.0_WP]
      real(WP), parameter :: fpl(NCS)=[1.0655_WP,0.0780_WP,1.0289_WP],fpg(NCS)=[0.9660_WP,0.7329_WP,0.8657_WP],nuc(NCS)=[1.0e2_WP,1.0e3_WP,1.0e5_WP]
      real(WP), parameter :: ylist(3)=[1.0e-6_WP,1.0e-4_WP,1.0e-2_WP],tf=1.0e-4_WP,thetaT=1.0e12_WP,RM=1.0e4_WP
      real(WP) :: y0(9),Q(8),Pj,pl,pg,Yv,S(3,3),Ff(3),Rr(3),Rcl(3),rv(3),D(3,3),Km(3,3),lam,t0,t1,y(9),yr1(9),yr2(9),yh(9)
      real(WP) :: qr1(6),qr2(6),qn(6),e(6,0:NNT-1),vh(6),Tt(6),Nr,VF,Qe(8),t0r(3),ypg(9),yeq(9),ev(2),NRMAX=1.7e7_WP
      logical :: Neq,VF0
      integer :: ic,iy,N,N0,Nt,j,k,iF(3),nF,ier,uh,i,Ysel
      logical :: inst(3),ok,okr,okall
      type(phasic_state) :: st
      character(len=64) :: fn
      call cpu_time(t0)
      inst=[.true.,.false.,.false.]
      print '(a)','=== V3 Sirianni & Re (2026) water analogs, t_final=1e-4 s, I={M}, T and C finite, R_T=1e12, R_C=nu literal; Y_v=1-1e-6 (fallback 1e-4, 1e-2); p_j=0'
      print '(a)','    errors |a-aref|/|aref| of (VF,p_l,T_l,T_g,Y_v) vs the state-space RK4 reference (2N steps, h*max(R_k S_kk)<=hl, hl=0.05 unless set), N_t equal coupled_relax calls; Y_a=1-Y_v shown as extra'
      Tt=[536.0_WP,570.0_WP,498.0_WP,474.0_WP,517.0_WP,526.0_WP]
      print '(a,6(f7.1,es11.4))','    p_sat(T) [Pa] at T: ',(Tt(i),psat(Tt(i)),i=1,6)
      open(23,file='verif_v3_psat.txt',status='replace')
      write(23,'(a)') '# T[K]  p_sat[Pa]'
      do i=0,80
         write(23,'(f8.2,es16.8)') 440.0_WP+2.0_WP*real(i,WP),psat(440.0_WP+2.0_WP*real(i,WP))
      end do
      close(23)
      do ic=1,NCS
         if (.not.use_cs(ic)) cycle
         Pj=0.0_WP
         pl=fpl(ic)*psat(Tlc(ic)); pg=fpg(ic)*psat(Tgc(ic))
         Ysel=0; Neq=.false.
         do iy=1,3
            Yv=1.0_WP-ylist(iy)
            call mkstate(VFc(ic),pl,pg,Tlc(ic),Tgc(ic),Yv,Q)
            y0(1)=VFc(ic); y0(2:9)=Q
            call restored_coefs(y0,Pj,inst,S,iF,nF,Ff,st,ier)
            if (ier.ne.RELAX_OK) cycle
            rv=0.0_WP
            Rr=[0.0_WP,thetaT,nuc(ic)]
            Rcl=[hugeWP,thetaT,nuc(ic)]
            call set_rates(rc,Rcl(1),Rcl(2),Rcl(3),-1.0_WP,-1.0_WP)
            lam=0.0_WP
            do k=1,nF
               lam=max(lam,Rr(iF(k))*S(k,k))
            end do
            Nr=tf*lam/hl
            if (est) then
               print '(a,a,a,es10.3,a,es10.3,a,es10.3,a)','   case ',cn(ic),': R_k S_kk max at the start state ',lam,'; N for h*lam<=hl: ',Nr,'  (est. cpu for the N+2N runs, 3 us/step: ',9.0e-6_WP*Nr,' s)'
               Ysel=iy
               exit
            end if
            if (Nr.gt.NRMAX.or.eqmode) then
               ! Reference by the R->infinity limit: all forces zero, conserved quantities fixed (the stiff DAE reference is infeasible)
               VF=y0(1); Qe=y0(2:9)
               t0r=[rc%FM_tol,rc%FT_tol,rc%FC_tol]
               call set_tol(1.0e-13_WP)
               call rc%restore_set([.true.,.true.,.true.],VF,Qe,Pj,ier)
               rc%FM_tol=t0r(1); rc%FT_tol=t0r(2); rc%FC_tol=t0r(3)
               if (ier.ne.RELAX_OK) cycle
               yr1(1)=VF; yr1(2:9)=Qe; yr2=yr1
               Ysel=iy; Neq=.true.; N0=0
               exit
            end if
            ! Pre-run at h*lam=0.5 (if hl is smaller) to find the largest R_k S_kk along the path, then N from h*lam_max=hl
            lamseen=lam
            N0=max(100,ceiling(tf*lam/hl))
            if (hl.lt.0.5_WP) then
               N0=max(100,ceiling(tf*lam/0.5_WP))
               call ref_solve(y0,Pj,Rr,inst,tf,N0,yr1,ok)
               if (.not.ok) cycle
               N0=max(100,ceiling(tf*max(lam,lamseen)/hl))
            end if
            okall=.false.
            do j=1,6
               lamseen=lam
               call ref_solve(y0,Pj,Rr,inst,tf,N0,yr1,ok)
               if (.not.ok) exit
               if (tf/real(N0,WP)*lamseen.le.hl) then
                  call ref_solve(y0,Pj,Rr,inst,tf,2*N0,yr2,okr)
                  okall=okr
                  exit
               end if
               N0=ceiling(tf*lamseen/hl)
            end do
            if (okall) then; Ysel=iy; exit; end if
         end do
         if (Ysel.eq.0.and..not.est) then
            print '(a,a)','   case ',cn(ic)//': no usable Y_v (state or reference failed)'
            cycle
         end if
         if (est) cycle
         N=int(N0)
         call rc%get_state(y0(1),y0(2:9),Pj,st,ier)
         call rc%coupled_coefs(st,Pj,D,Km)
         print '(/,a,a,a,f4.2,a,f6.1,a,f6.1,a,es10.3,a,es10.3,a,es9.2)','--- V3 case ',cn(ic),': VF=',VFc(ic),' T_l=',Tlc(ic),' T_g=',Tgc(ic),' p_l=',pl,' p_g=',pg,' nu=',nuc(ic)
         print '(a,es10.3,a,es10.3,a,es10.3,a,es10.3)','    Y_v used = 1-',ylist(Ysel),'   p_sat(T_l)=',psat(Tlc(ic)),' p_sat(T_g)=',psat(Tgc(ic)),'   F_hat M=',st%F(1)
         print '(a,es10.3,a,es10.3,a,es10.3)','    F_hat T,C = ',st%F(2),',',st%F(3),'   Dt*R_M*K_MM (R_M=1e4, start state) = ',tf*RM*Km(1,1)
         print '(a,es10.3,a,es10.3,a,es10.3)','    r_T=Dt R_T S_TT = ',tf*thetaT*S(1,1),'   r_C=Dt R_C S_CC = ',tf*nuc(ic)*S(2,2),'   R_k S_kk max at start ',lam
         ev=eig2(S(1,1)*Rr(iF(1))*tf,S(1,2)*Rr(iF(2))*tf,S(2,1)*Rr(iF(1))*tf,S(2,2)*Rr(iF(2))*tf)
         print '(a,2es11.3,a,es9.2)','    eigenvalues of S R Dt (T,C block, start state): ',ev,'   exp(-lambda_min) = ',exp(-ev(1))
         ! pTg equilibrium (all forces zero) from the class: reference for the R->infinity limit
         call set_rates(rf,hugeWP,hugeWP,hugeWP,-1.0_WP,-1.0_WP)
         VF=y0(1); Qe=y0(2:9)
         call rf%apply(tf,VF,Qe,Pj,ier)
         ypg(1)=VF; ypg(2:9)=Qe
         VF=y0(1); Qe=y0(2:9)
         t0r=[rc%FM_tol,rc%FT_tol,rc%FC_tol]
         call set_tol(1.0e-13_WP)
         call rc%restore_set([.true.,.true.,.true.],VF,Qe,Pj,ier)
         rc%FM_tol=t0r(1); rc%FT_tol=t0r(2); rc%FC_tol=t0r(3)
         yeq(1)=VF; yeq(2:9)=Qe
         if (Neq) then
            print '(a,es9.2,a,es9.2,a,i0)','    REFERENCE = equilibrium limit (restore of M,T,C, tol 1e-13): N for the stiff DAE reference would be ',Nr,' (hl=',hl,'); class pTg ierr=',ier
            print '(a,es10.2)','    equilibrium (restore_set) vs class pTg: max rel diff of (VF,Q1..Q4,Q8) = ',cell_diff(yr2(1),yr2(2:9),ypg(1),ypg(2:9))
         else
            print '(a,i0,a,i0,a,es9.2)','    reference: state-space RK4 N=',N,' 2N=',2*N,'  h*max(R_k S_kk) seen <= ',tf/real(N,WP)*lamseen
            print '(a,es10.2,a,es10.2,a,i0)','    DAE reference end vs equilibrium: max rel diff of (VF,Q1..Q4,Q8) = ',cell_diff(yr2(1),yr2(2:9),ypg(1),ypg(2:9)),' (class pTg) ',cell_diff(yr2(1),yr2(2:9),yeq(1),yeq(2:9)),' (restore M,T,C tol 1e-13); class ierr ',ier
            print '(a,es10.2)','    class pTg vs restore M,T,C equilibrium: ',cell_diff(ypg(1),ypg(2:9),yeq(1),yeq(2:9))
            qr1=qty(yr1,Pj); qr2=qty(yr2,Pj)
            print '(a,6es10.2)','    reference N vs 2N rel diff (VF,p_l,T_l,T_g,Y_v,Y_a): ',abs(qr1-qr2)/abs(qr2)
         end if
         qr2=qty(yr2,Pj)
         print '(a,6es14.6)','    reference end (VF,p_l,T_l,T_g,Y_v,Y_a): ',qr2
         print '(a)','     N_t  ierr      e_VF       e_pl       e_Tl       e_Tg       e_Yv       e_Ya   | orders log2(e(N)/e(2N)) VF pl Tl Tg Yv Ya'
         e=-1.0_WP
         do j=0,NNT-1
            Nt=2**j
            call rep_calls(y0,Pj,Nt,tf,y,ier)
            if (ier.ne.RELAX_OK) then
               print '(i8,i5,a)',Nt,ier,'   failed'
               cycle
            end if
            qn=qty(y,Pj)
            e(:,j)=abs(qn-qr2)/abs(qr2)
            okr=.false.
            if (j.gt.0) okr=all(e(:,max(j-1,0)).gt.0.0_WP).and.all(e(:,j).gt.0.0_WP)
            if (okr) then
               print '(i8,i5,6es11.3,3x,6f7.2)',Nt,ier,e(:,j),log(e(:,j-1)/e(:,j))/log(2.0_WP)
            else
               print '(i8,i5,6es11.3)',Nt,ier,e(:,j)
            end if
         end do
         ! history at N_t=1024
         fn='verif_v3_hist_'//cn(ic)//'.txt'
         open(24,file=trim(fn),status='replace')
         write(24,'(a)') '# t[s] VF Y_v T_l T_g p_l p_g'
         yh=y0
         write(24,'(es14.6,6es18.9)') 0.0_WP,hist(yh,Pj)
         do k=1,1024
            call rep_calls(yh,Pj,1,tf/1024.0_WP,y,ier)
            if (ier.ne.RELAX_OK) then
               write(24,'(a,i0,a,i0)') '# failed at call ',k,' ierr ',ier
               exit
            end if
            yh=y
            write(24,'(es14.6,6es18.9)') tf*real(k,WP)/1024.0_WP,hist(yh,Pj)
         end do
         close(24)
      end do
      call cpu_time(t1)
      print '(/,a,f8.2,a)','V3 cpu time (s): ',t1-t0
   end subroutine run_V3

   !> ------------------------------------------------------------ V4
   !> Global order of the frozen coupled step: n repeated calls of Dt/n, n=1..1024, err_0=max_k|x_l-xref|/|x0| and err_tr=max_k|x_l-xref|/|xref-x0|
   subroutine run_V4()
      integer, parameter :: NV4S=3,NV4R=2,NN=11
      integer,  parameter :: isl(NV4S)=[2,3,5]
      real(WP), parameter :: r4(NV4R)=[1.0_WP,10.0_WP]
      real(WP) :: y0(9),Pj,Fgot,Ftgt,Yv,pmin3(2,NV4S,NV4R,2),pmax3(2,NV4S,NV4R,2),t0,t1,ts
      integer :: ib,is,isg,ic,ir,jc,nused(2,NV4S,NV4R),nnoise(2,NV4S,NV4R),nskip(2,NV4S,NV4R),nblk
      logical :: reach
      pmin3=hugeWP; pmax3=-hugeWP; nused=0; nnoise=0; nskip=0; nblk=0
      print '(a)','=== V4 global order of the coupled frozen step, Dt=1e-4, VF=0.5, p_j=0: n repeated coupled_relax calls of Dt/n from the start state, n=1,2,4,...,1024'
      print '(a)','    err_0(n)=max_k|x_l-xref|/|x0|, err_tr(n)=max_k|x_l-xref|/|xref-x0| (x_l=V_l,E_l,m_l); p(n)=log2(err_0(n/2)/err_0(n)), printed for n=2..1024'
      print '(a)','    reference: RK4 (I empty) / state-space RK4 with projection (I={M}), N=max(20000,2000 r) and 2N steps, compared with 2N; refdiff = err_0 of N vs 2N; r=Dt*R_k*S_kk equal for all finite transfers'
      print '(a)','    cfg 1: I none; cfg 2: I={M}; F0 = Fhat(M,T,C) at the start state (and at the I-restored start state)'
      call cpu_time(t0)
      do ib=1,NB
         if (.not.use_b(ib)) cycle
         do jc=1,NV4S
            is=isl(jc)
            if (.not.use_s(is)) cycle
            do isg=1,NSG
               if (.not.use_sg(isg)) cycle
               call build_state(ib,1,is,isg,y0,Pj,reach,Fgot,Ftgt,Yv)
               if (.not.reach) then
                  print '(a,3i2,a,es10.3,a,es10.3)','   SKIPPED (F_C target unreachable) (ib,is,sg)=',ib,is,isg,'  target ',Ftgt,'  got ',Fgot
                  cycle
               end if
               do ic=1,2
                  if (.not.use_cf(ic)) cycle
                  do ir=1,NV4R
                     if (.not.use_r4(ir)) cycle
                     call cpu_time(ts)
                     call v4_block(ib,is,isg,ic,ir,r4(ir),jc,y0,Pj,pmin3,pmax3,nused,nnoise,nskip)
                     call cpu_time(t1)
                     print '(a,f9.2,a,f9.2)','   block cpu time (s) ',t1-ts,'  cumulative ',t1-t0
                     flush(6)
                     nblk=nblk+1
                  end do
               end do
            end do
         end do
      end do
      call cpu_time(t1)
      print '(/,a,i0,a,f9.2)','V4 blocks run: ',nblk,'   total cpu time (s): ',t1-t0
      print '(/,a)','--- V4 summary: min/max of p over n=256,512,1024 (late) and n=32,64,128 (mid) among blocks with err_0(1024)>max(100*refdiff,1e3*eps=2.2e-13); excluded = noise-limited, skipped = a needed n failed (ierr) or out of scope'
      print '(a)',' cfg      s      r  | late: pmin   pmax  | mid: pmin   pmax  | used excl. skip'
      do ic=1,2
         if (.not.use_cf(ic)) cycle
         do jc=1,NV4S
            if (.not.use_s(isl(jc))) cycle
            do ir=1,NV4R
               if (.not.use_r4(ir)) cycle
               if (nused(ic,jc,ir)+nnoise(ic,jc,ir)+nskip(ic,jc,ir).eq.0) cycle
               print '(i3,es9.1,f7.1,a,2f8.2,a,2f8.2,a,3i5)',ic,samp(isl(jc)),r4(ir),'  |',sc(pmin3(ic,jc,ir,1)),sc(pmax3(ic,jc,ir,1)),'  |',sc(pmin3(ic,jc,ir,2)),sc(pmax3(ic,jc,ir,2)),'  |',nused(ic,jc,ir),nnoise(ic,jc,ir),nskip(ic,jc,ir)
            end do
         end do
      end do
   end subroutine run_V4

   !> One (state, config, r) block of V4
   subroutine v4_block(ib,is,isg,ic,ir,rr_,jc,y0,Pj,pmin3,pmax3,nused,nnoise,nskip)
      integer,  intent(in) :: ib,is,isg,ic,ir,jc
      real(WP), intent(in) :: rr_,y0(9),Pj
      real(WP), intent(inout) :: pmin3(:,:,:,:),pmax3(:,:,:,:)
      integer,  intent(inout) :: nused(:,:,:),nnoise(:,:,:),nskip(:,:,:)
      integer, parameter :: NN=11
      type(phasic_state) :: st,st0
      real(WP) :: S(3,3),Ff(3),Rr(3),Rcl(3),rv(3),yr1(9),yr2(9),yn(9),e0(NN),etr(NN),pp(NN),refd,eF,ex,F0(3)
      integer :: iF(3),nF,ier,Nref,i,n
      logical :: inst(3),ok,ok1,ok2,bad
      inst=cfg_inst(ic); rv=rv_of(ic,rr_)
      call restored_coefs(y0,Pj,inst,S,iF,nF,Ff,st,ier)
      if (ier.ne.RELAX_OK) then; print '(a,4i2)','   SKIPPED (restore failed) (ib,is,sg,cfg)=',ib,is,isg,ic; nskip(ic,jc,ir)=nskip(ic,jc,ir)+1; return; end if
      call rates_from_r(inst,rv,S,iF,nF,Rr,Rcl,ok)
      if (.not.ok) then; print '(a,4i2)','   SKIPPED (S_kk not positive) (ib,is,sg,cfg)=',ib,is,isg,ic; nskip(ic,jc,ir)=nskip(ic,jc,ir)+1; return; end if
      call set_rates(rc,Rcl(1),Rcl(2),Rcl(3),-1.0_WP,-1.0_WP)
      call rc%get_state(y0(1),y0(2:9),Pj,st0,ier)
      F0=st0%F
      Nref=max(20000,ceiling(2000.0_WP*rr_))
      call ref_solve(y0,Pj,Rr,inst,Dt,Nref,yr1,ok1)
      call ref_solve(y0,Pj,Rr,inst,Dt,2*Nref,yr2,ok2)
      if (.not.(ok1.and.ok2)) then; print '(a,4i2)','   SKIPPED (reference failed) (ib,is,sg,cfg)=',ib,is,isg,ic; nskip(ic,jc,ir)=nskip(ic,jc,ir)+1; return; end if
      if (.not.in_scope(yr2,Pj)) then; print '(a,4i2)','   OUT OF SCOPE reference end state (ib,is,sg,cfg)=',ib,is,isg,ic; nskip(ic,jc,ir)=nskip(ic,jc,ir)+1; return; end if
      refd=xerr(yr1,yr2,y0,Pj)
      bad=.false.
      e0=-1.0_WP; etr=-1.0_WP
      n=1
      do i=1,NN
         call rep_calls(y0,Pj,n,Dt,yn,ier)
         if (ier.ne.RELAX_OK) then
            print '(a,i0,a,i0)','   ierr from coupled_relax at n=',n,': ',ier
         else
            call errs(yn,yr2,y0,Pj,eF,ex)
            e0(i)=xerr(yn,yr2,y0,Pj); etr(i)=ex
         end if
         n=2*n
      end do
      pp=0.0_WP
      do i=2,NN
         if (e0(i).gt.0.0_WP.and.e0(i-1).gt.0.0_WP) pp(i)=log(e0(i-1)/e0(i))/log(2.0_WP)
      end do
      print '(/,a,i1,a,es8.1,a,f5.1,a,f5.1,a,i1)','--- block base ',ib,' s=',samp(is),' sg=',sgn(isg),' r=',rr_,' cfg ',ic
      print '(a,3es11.3,a,3es11.3)','   F_hat0(M,T,C) = ',F0,'   restored: ',st%F
      print '(a,es10.3,a,es10.3,a,es10.3)','   ref N-vs-2N diff (err_0 units) = ',refd,'   N=',real(Nref,WP),'   err_0(1)=',e0(1)
      print '(a,11es10.2)','   err_0(n=1..1024): ',e0
      print '(a,11es10.2)','   err_tr(n=1..1024):',etr
      print '(a,10f10.2)','   p(n=2..1024):     ',pp(2:NN)
      if (any(e0(5:NN).le.0.0_WP)) bad=.true.
      if (bad) then
         nskip(ic,jc,ir)=nskip(ic,jc,ir)+1
      else if (.not.e0(NN).gt.max(100.0_WP*refd,1.0e3_WP*epsilon(1.0_WP))) then
         nnoise(ic,jc,ir)=nnoise(ic,jc,ir)+1
      else
         nused(ic,jc,ir)=nused(ic,jc,ir)+1
         ! late: p at n=256,512,1024 (i=9..11); mid: n=32,64,128 (i=6..8)
         pmin3(ic,jc,ir,1)=min(pmin3(ic,jc,ir,1),minval(pp(9:11))); pmax3(ic,jc,ir,1)=max(pmax3(ic,jc,ir,1),maxval(pp(9:11)))
         pmin3(ic,jc,ir,2)=min(pmin3(ic,jc,ir,2),minval(pp(6:8))); pmax3(ic,jc,ir,2)=max(pmax3(ic,jc,ir,2),maxval(pp(6:8)))
      end if
   end subroutine v4_block

end program drv_verif
