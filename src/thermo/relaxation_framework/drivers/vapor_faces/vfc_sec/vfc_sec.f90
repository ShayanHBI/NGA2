!> Task P2: secant composition law V_sec and V_r against the saved V_CB results (copy of vfc_t5d; spec SPEC_P2.md)
!> Usage: vfc_sec <main|sub|scan|vr> <E|D> [slice nslices [nlim]] ; vfc_sec <regen|vrjac> <E|D> ; vfc_sec report E
!> vfc_t5d (task N1b): real(16) implicit integration (Radau IIA 5) of the frozen 4x4 system in transfer space with the variants V_lin, V_C, V_B, V_CB
!> Usage: vfc_t5d <E|D|X|C> [ndraw] [stride of the bound-keeping subset (b)]. Sampler, K, stab, refs copied from vfc_t4s_lm (same EOS, seed, sets)
program vfc_sec
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   use cf_tools,                              only: cf_closed2
   use vfc_mod
   use omp_lib
   implicit none

   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP,tinyv=1.0e-300_WP
   integer,  parameter :: NM=3,NB1=27,NB2=21,NBS=5,NB3=24,NBY=6
   character(len=4), parameter :: mname(NM)=['A   ','AX  ','G   ']
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rl
   type :: auxt
      real(WP) :: pl,pg,Tl,Tg,vl,el,sl,vbar,sbar,epsB,dmu,Yv,mg,mu,hB,Dh
   end type auxt
   !> Random parameters of one draw
   type :: prm
      real(WP) :: VF,pl,pj,Tl,Tg,Yv,YB,lS,lSB,S,SB,dTh,dTBl,dTBg,mT,mBl,mBg,mBv,ratio,kap,u3,u4,u5
      logical  :: Pof,Cof
   end type prm
   !> Plane and face rates (+ plane data)
   type :: rts
      real(WP) :: rT,rC,rCT,rTC,rBl,rBg,rBv,Ul,Ug,sigma,detTC,Ah
   end type rts
   type :: stres
      logical  :: a,b,c,cplx
      integer  :: nz
      real(WP) :: wr(4),wi(4),zdev
   end type stres
   !> Frozen problem in transfer space (order Bl,Bg,C,Bv), real(16); vC, vB select the exact mu_v composition and Y_v
   type :: prob
      real(QP) :: S(4,4),L(4,4),JB(4),Xi0(4),mv0,ma0,Y0,Rv,Ra,Tg0,dmuY,atol(4),Yq0,D0,RT
      logical  :: vC,vB
      logical  :: vr=.false.
      real(QP) :: A,UC,Ul,Ug,ml0,hls0,cpv,qv,rBl,rBg
   end type prob
   !> Problem of V_sec and record of one draw (task P2)
   type :: sprob
      type(prob) :: pb
      real(QP)   :: S3h(4)
   end type sprob
   type :: recd
      integer  :: n,grp,ierr4,found,nbr,nsec,secok,secmis,unst,detneg,detSneg,c4app,zconf,nstat
      logical  :: rC0
      real(WP) :: VF,Sv,SBv,muC,muBv,muBl,muBg,muT,z1,mg1r,mv1r,ma1r,mgcbr,c0a,c0brel,c0bs,esec_xi,Xsec,elin_xi,Xlin,c4err,xchk,gn,resid,statd
   end type recd
   !> Counters of the sampling phase
   type :: hdrt
      integer :: nused,nscope,nkan,nunst,nrefbad,nunrel,nrel,nkeep,nR2v,nR2mv,nR2ma,nR2t
      real(WP) :: tsamp
   end type hdrt
   !> One integrated draw: data, references, end transfers of the 4 variants (V_lin,V_C,V_B,V_CB)
   type :: seld
      integer    :: n,grp,ierr(4),nst(4),nrej(4)
      type(vdat) :: d
      real(QP)   :: Sx(4,4),dxe2(4),Jref(4),xi(4,4),mvq(4),maq(4),xf(4)
      real(WP)   :: s(4),sc(4),Sv,SBv,VF,tm(4)
   end type seld
   external :: dgeevx

   real(WP) :: ckS,ckSB,ckpve,ckdp
   integer :: nboil(3)
   character(len=8) :: tag
   character(len=16) :: arg,mode
   integer :: isl,nsl,nlim,nrep
   character(len=*), parameter :: bindir='/private/tmp/claude-501/s/666543005594/scratchpad/t5d_bins/'
   integer :: nseed
   integer, allocatable :: seed(:)
   integer :: sub(3,6,3),nsub(3)

   call get_command_argument(1,mode)
   call get_command_argument(2,tag)
   isl=1; nsl=1; nlim=0
   if (command_argument_count().ge.4) then
      call get_command_argument(3,arg); read(arg,*) isl
      call get_command_argument(4,arg); read(arg,*) nsl
   end if
   if (command_argument_count().ge.5) then
      call get_command_argument(5,arg); read(arg,*) nlim
   end if
   call random_seed(size=nseed)
   allocate(seed(nseed)); seed=20261221
   call random_seed(put=seed)
   call gas%initialize(gamma=[1.47_WP,1.1_WP],cv=[955.0_WP,1623.38_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.19_WP,pinf=6.217e8_WP,b=6.7212e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='liquid')
   liq%brhomax=1.0e10_WP
   call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
   rl%model=Prelax
   rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   rl%relax_near_pure=.true.
   call init_subsets()
   ckS=0.0_WP; ckSB=0.0_WP; ckdp=0.0_WP; ckpve=1.0_WP; nboil=0
   select case (trim(mode))
   case ('main')
      call run_main(trim(tag),isl,nsl)
   case ('sub')
      call run_sub(trim(tag),isl,nsl)
   case ('scan')
      call run_scan(trim(tag),isl,nsl)
   case ('regen')
      call run_regen(trim(tag))
   case ('vrjac')
      call run_vrjac(trim(tag))
   case ('vr')
      call run_vr(trim(tag),isl,nsl)
   case ('diag')
      call run_diag(trim(tag),isl)
   case ('subx')
      call run_subx(trim(tag))
   case ('report')
      call run_report()
   end select

contains

   subroutine init_subsets()
      integer :: i,j,k,n
      sub=0; nsub=[4,6,4]
      do i=1,4
         sub(1,i,1)=i
      end do
      n=0
      do i=1,4
         do j=i+1,4
            n=n+1; sub(1:2,n,2)=[i,j]
         end do
      end do
      n=0
      do k=1,4
         n=n+1
         sub(1:3,n,3)=pack([1,2,3,4],[1,2,3,4].ne.(5-k))
      end do
   end subroutine init_subsets

   real(WP) function unif(lo,hi)
      real(WP), intent(in) :: lo,hi
      real(WP) :: r
      call random_number(r)
      unif=lo+(hi-lo)*r
   end function unif

   real(WP) function lunif(lo,hi)
      real(WP), intent(in) :: lo,hi
      lunif=10.0_WP**unif(lo,hi)
   end function lunif

   !> Draw of one mu: 10^U(-6,14), or bimodal 10^U(-6,-2) / 10^U(10,14) in set K
   real(WP) function dmu_draw(tg)
      character(len=*), intent(in) :: tg
      real(WP) :: u
      u=unif(0.0_WP,1.0_WP)
      if (tg.eq.'K') then
         if (u.lt.0.5_WP) then
            dmu_draw=lunif(-6.0_WP,-2.0_WP)
         else
            dmu_draw=lunif(10.0_WP,14.0_WP)
         end if
      else
         dmu_draw=lunif(-6.0_WP,14.0_WP)
      end if
   end function dmu_draw

   !> State parameters of one draw (RNG order of vfc_eval make_draw)
   subroutine draw_state(tgs,p)
      character(len=*), intent(in)  :: tgs
      type(prm),        intent(out) :: p
      real(WP) :: VFm
      select case (tgs)
      case ('N')
         VFm=lunif(-5.0_WP,-3.0_WP)
         p%VF=merge(VFm,1.0_WP-VFm,unif(0.0_WP,1.0_WP).lt.0.5_WP)
      case default
         do
            VFm=lunif(-5.0_WP,0.0_WP)
            p%VF=merge(VFm,1.0_WP-VFm,unif(0.0_WP,1.0_WP).lt.0.5_WP)
            if (p%VF.ge.1.0e-5_WP.and.1.0_WP-p%VF.ge.1.0e-5_WP) exit
         end do
      end select
      p%pl=unif(1.0e5_WP,5.0e6_WP); p%pj=unif(0.0_WP,1.0e4_WP)
      p%Tl=unif(280.0_WP,450.0_WP); p%Tg=unif(280.0_WP,450.0_WP)
      if (tgs.eq.'D') then
         p%lS=unif(-4.0_WP,-2.0_WP); p%lSB=unif(-1.0_WP,log10(5.0_WP))
      else
         p%lS=unif(-4.0_WP,log10(5.0_WP)); p%lSB=unif(-4.0_WP,log10(5.0_WP))
      end if
      p%dTh=unif(-20.0_WP,20.0_WP)
   end subroutine draw_state

   !> Vapor content from the saturation ratios S, S^B: p_v^e=p_v*exp(F_C/(R_v*T_g)) at a trial Y_v; why=3 p_v^e>=p_g, why=4 S*p_v^e or S^B*p_v^e>=p_g
   subroutine phys_vapor(p,ok,why)
      type(prm), intent(inout) :: p
      logical,   intent(out)   :: ok
      integer,   intent(out)   :: why
      real(WP) :: x0(7),Ka(6,6),Rv,Ra,xv,pg,Tg,FC,pve,xt
      type(auxt) :: ax
      p%Yv=0.01_WP
      call eval_state(p,.false.,x0,ax,Ka,ok,why)
      if (.not.ok) return
      ok=.false.
      Rv=gas%R(1); Ra=gas%R(2)
      pg=ax%pg; Tg=ax%Tg
      FC=class_FC(x0,p%pj)
      xv=p%Yv*Rv/(p%Yv*Rv+(1.0_WP-p%Yv)*Ra)
      pve=xv*pg*exp(FC/(Rv*Tg))
      ckpve=pve
      p%S=10.0_WP**p%lS; p%SB=10.0_WP**p%lSB
      if (pve.ge.pg) then
         nboil(1)=nboil(1)+1; why=3; return
      end if
      if (p%S*pve.ge.pg.or.p%SB*pve.ge.pg) then
         nboil(2)=nboil(2)+1; why=4; return
      end if
      xt=p%S*pve/pg
      p%Yv=xt*Ra/(xt*Ra+(1.0_WP-xt)*Rv)
      xt=p%SB*pve/pg
      p%YB=xt*Ra/(xt*Ra+(1.0_WP-xt)*Rv)
      ok=.true.; why=0
   end subroutine phys_vapor

   !> Recompute p_v^e and p_v from the rebuilt state; stops if |p_v/p_v^e/S-1| or the S^B analogue exceeds 1e-10
   subroutine selfcheck_S(p,x0,ax)
      type(prm),  intent(in) :: p
      real(WP),   intent(in) :: x0(7)
      type(auxt), intent(in) :: ax
      real(WP) :: Rv,Ra,xv,pv,pve,FC,xB,eS,eB
      Rv=gas%R(1); Ra=gas%R(2)
      FC=class_FC(x0,p%pj)
      xv=p%Yv*Rv/(p%Yv*Rv+(1.0_WP-p%Yv)*Ra)
      pv=xv*ax%pg
      pve=pv*exp(FC/(Rv*ax%Tg))
      xB=p%YB*Rv/(p%YB*Rv+(1.0_WP-p%YB)*Ra)
      eS=abs(pv/pve/p%S-1.0_WP); eB=abs(xB*ax%pg/pve/p%SB-1.0_WP)
      ckS=max(ckS,eS); ckSB=max(ckSB,eB); ckdp=max(ckdp,abs(pve/ckpve-1.0_WP))
      if (eS.gt.1.0e-10_WP.or.eB.gt.1.0e-10_WP) then
         write(*,'(a,2es12.4,a,2es12.4)') 'SELF-CHECK FAILURE S, S^B errors ',eS,eB,' ; S,S^B = ',p%S,p%SB
         error stop 'saturation-ratio self-check failed'
      end if
   end subroutine selfcheck_S

   !> Rate parameters of one draw (RNG order of vfc_eval make_draw)
   subroutine draw_rates(tgs,p)
      character(len=*), intent(in)    :: tgs
      type(prm),        intent(inout) :: p
      real(WP) :: u1,u2
      p%dTBl=unif(-50.0_WP,50.0_WP); p%dTBg=unif(-50.0_WP,50.0_WP)
      u1=unif(0.0_WP,1.0_WP); u2=unif(0.0_WP,1.0_WP)
      p%Pof=(u1.lt.0.1_WP); p%Cof=(u2.lt.0.15_WP)
      p%mT=dmu_draw(tgs); p%mBl=dmu_draw(tgs); p%mBg=dmu_draw(tgs); p%mBv=dmu_draw(tgs)
      if (tgs.eq.'D') p%mBv=lunif(0.0_WP,14.0_WP)
      p%ratio=lunif(-6.0_WP,6.0_WP); p%kap=lunif(-6.0_WP,6.0_WP)
      p%u3=unif(0.0_WP,1.0_WP); p%u4=unif(0.0_WP,1.0_WP); p%u5=unif(0.0_WP,1.0_WP)
   end subroutine draw_rates

   !> State x0 (and EOS data, K of kan) of a draw; v5 rebuilds the liquid at T_l=T_g keeping p_l and V_l. why=1 scope, 2 get_state
   subroutine eval_state(p,v5,x0,ax,Ka,ok,why)
      type(prm),  intent(in)  :: p
      logical,    intent(in)  :: v5
      real(WP),   intent(out) :: x0(7),Ka(6,6)
      type(auxt), intent(out) :: ax
      logical,    intent(out) :: ok
      integer,    intent(out) :: why
      real(WP) :: pg,Tlx,y(2),hk(2),hB,rho,e,F0(6)
      logical :: oka,okf
      ok=.false.; why=0
      pg=p%pl-p%pj
      y=[p%Yv,1.0_WP-p%Yv]
      call gas%get_hk_from_p_T(p=pg,T=p%Tg+p%dTh,y=y,hk=hk); hB=hk(1)-hk(2)
      Tlx=p%Tl
      if (v5) Tlx=p%Tg
      rho=liq%get_rho_from_p_T(p=p%pl,T=Tlx,y=[1.0_WP]); e=liq%get_e_from_p_T(p=p%pl,T=Tlx,y=[1.0_WP])
      if (.not.(rho.lt.liq%get_rho_max(y=[1.0_WP]))) then
         nboil(3)=nboil(3)+1; why=5; return
      end if
      x0(1)=p%VF; x0(3)=p%VF*rho; x0(2)=x0(3)*e
      rho=gas%get_rho_from_p_T(p=pg,T=p%Tg,y=y); e=gas%get_e_from_p_T(p=pg,T=p%Tg,y=y)
      x0(4)=1.0_WP-p%VF; x0(5)=(1.0_WP-p%VF)*rho*e; x0(6)=p%Yv*(1.0_WP-p%VF)*rho; x0(7)=(1.0_WP-p%VF)*rho-x0(6)
      call forces(x0,p%pj,F0,okf)
      if (.not.okf) then
         why=1; return
      end if
      call kan(x0,p%pj,p%pl,hB,Ka,ax,oka)
      if (.not.oka) then
         why=2; return
      end if
      ok=.true.
   end subroutine eval_state

   !> Schur complement on M in real(16) of the double K; Sd is the double S^B (order T,C,Bl,Bg,Bv)
   subroutine schur(Ka,Sq,Sd)
      real(WP), intent(in)  :: Ka(6,6)
      real(QP), intent(out) :: Sq(5,5)
      real(WP), intent(out) :: Sd(5,5)
      real(QP) :: Kq(6,6)
      integer :: ia,ib
      Kq=real(Ka,QP)
      do ib=1,5
         do ia=1,5
            Sq(ia,ib)=Kq(ia+1,ib+1)-Kq(ia+1,1)*Kq(1,ib+1)/Kq(1,1)
            Sd(ia,ib)=real(Sq(ia,ib),WP)
         end do
      end do
   end subroutine schur

   !> Plane and face rates from the mu targets (vfc_eval make_draw) with the S^B of the variant
   function get_rates(p,S,ax,Aout,UCout) result(r)
      real(WP),   intent(out), optional :: Aout,UCout
      type(prm),  intent(in) :: p
      real(WP),   intent(in) :: S(5,5)
      type(auxt), intent(in) :: ax
      type(rts) :: r
      real(WP) :: Ul,Ug,sig,Tlp,UC,Dd,gT,A
      Ul=p%ratio; Ug=1.0_WP
      sig=ax%sbar-ax%sl
      Tlp=ax%Tl
      UC=p%kap*(Ul+Ug)/(Tlp*sig*sig)
      if (p%Cof) UC=0.0_WP
      Dd=Ul+Ug+Tlp*UC*sig*sig
      gT=Ul*(Ug+Tlp*UC*sig*sig)/Dd
      A=p%mT/(dt*abs(S(1,1))*gT)
      if (p%Pof) A=0.0_WP
      if (present(Aout)) Aout=A
      if (present(UCout)) UCout=UC
      r%rT=A*gT
      r%rC=A*UC*(Ul+Ug)/Dd
      r%rCT=A*Ul*UC*sig/Dd
      r%rTC=Tlp*r%rCT
      r%Ul=Ul; r%Ug=Ug; r%sigma=sig
      r%detTC=A*A*Ul*Ug*UC/Dd
      r%Ah=A*Ul*Ug/(Ul+Ug)
      r%rBl=p%mBl/(dt*abs(S(3,3))); r%rBg=p%mBg/(dt*abs(S(4,4))); r%rBv=p%mBv/(dt*abs(S(5,5)))
      if (p%u3.lt.0.15_WP) r%rBl=0.0_WP
      if (p%u4.lt.0.15_WP) r%rBg=0.0_WP
      if (p%u5.lt.0.15_WP) r%rBv=0.0_WP
   end function get_rates

   !> Structural nullity of L_Xi from its rates
   integer function nullL(r)
      type(rts), intent(in) :: r
      nullL=0
      if (r%rBv.eq.0.0_WP) nullL=nullL+1
      if (r%rC.eq.0.0_WP) then
         nullL=nullL+1
         if (r%rBl.eq.0.0_WP.and.r%rBg.eq.0.0_WP.and.r%rT.eq.0.0_WP) then
            nullL=nullL+2
         else if ((r%rBl.eq.0.0_WP.or.r%rBg.eq.0.0_WP).and.(r%rT.eq.0.0_WP.or.(r%rBl.eq.0.0_WP.and.r%rBg.eq.0.0_WP))) then
            nullL=nullL+1
         end if
      else
         if (r%rBl.eq.0.0_WP.and.r%rBg.eq.0.0_WP) nullL=nullL+1
      end if
   end function nullL

   !> Determinant of A(r,c) of order k<=3 (explicit expansion)
   function detk(A,rr,cc,k) result(d)
      real(QP), intent(in) :: A(4,4)
      integer,  intent(in) :: rr(3),cc(3),k
      real(QP) :: d
      select case (k)
      case (1)
         d=A(rr(1),cc(1))
      case (2)
         d=A(rr(1),cc(1))*A(rr(2),cc(2))-A(rr(1),cc(2))*A(rr(2),cc(1))
      case default
         d=A(rr(1),cc(1))*(A(rr(2),cc(2))*A(rr(3),cc(3))-A(rr(2),cc(3))*A(rr(3),cc(2))) &
          -A(rr(1),cc(2))*(A(rr(2),cc(1))*A(rr(3),cc(3))-A(rr(2),cc(3))*A(rr(3),cc(1))) &
          +A(rr(1),cc(3))*(A(rr(2),cc(1))*A(rr(3),cc(2))-A(rr(2),cc(2))*A(rr(3),cc(1)))
      end select
   end function detk

   !> Determinant of a 4x4 real(16) matrix by LU with partial pivoting
   function qdet4(A0) result(d)
      real(QP), intent(in) :: A0(4,4)
      real(QP) :: d,A(4,4),t(4),f
      integer :: i,j,k,ip
      A=A0; d=1.0_QP
      do k=1,4
         ip=k
         do i=k+1,4
            if (abs(A(i,k)).gt.abs(A(ip,k))) ip=i
         end do
         if (A(ip,k).eq.0.0_QP) then
            d=0.0_QP; return
         end if
         if (ip.ne.k) then
            t=A(k,:); A(k,:)=A(ip,:); A(ip,:)=t; d=-d
         end if
         d=d*A(k,k)
         do i=k+1,4
            f=A(i,k)/A(k,k)
            do j=k+1,4
               A(i,j)=A(i,j)-f*A(k,j)
            end do
         end do
      end do
   end function qdet4

   !> Three stability tests of M=dt*S*L; Sx real(16) S_Xi in the order Bl,Bg,C,Bv; ev: also dgeevx
   subroutine stab(Sx,r,ev,res)
      real(QP),   intent(in)  :: Sx(4,4)
      type(rts),  intent(in)  :: r
      logical,    intent(in)  :: ev
      type(stres), intent(out) :: res
      real(QP) :: L(4,4),Mq(4,4),E(0:4),Esc(0:4),dS,dL3,sc3,c0,c1,c2,c3,d2,d3
      real(WP) :: Md(4,4),vdum(1),wk(64),scal(4),abnrm,rce(4),rcv(4),mx,a
      integer :: k,i,nz,ilo,ihi,info,iw(8),n
      logical :: stable
      L=0.0_QP
      L(1,1)=real(r%rBl,QP)+real(r%rT,QP); L(1,2)=-real(r%rT,QP); L(1,3)=-real(r%rTC,QP)
      L(2,1)=-real(r%rT,QP); L(2,2)=real(r%rBg,QP)+real(r%rT,QP); L(2,3)=real(r%rTC,QP)
      L(3,1)=-real(r%rCT,QP); L(3,2)=real(r%rCT,QP); L(3,3)=real(r%rC,QP)
      L(4,4)=real(r%rBv,QP)
      Mq=real(dt,QP)*matmul(Sx,L)
      nz=nullL(r)
      res%nz=nz
      ! (a) sign of det S_Xi
      dS=qdet4(Sx)
      res%a=(dS.lt.0.0_QP)
      ! (b) characteristic polynomial s^4+c3 s^3+c2 s^2+c1 s+c0 of det(sI+M): E_k = sum of principal k-minors (Cauchy-Binet)
      E=0.0_QP; Esc=0.0_QP
      do k=1,3
         call cbk(Sx,L,k,E(k),Esc(k))
      end do
      dL3=real(r%rBl,QP)*real(r%rBg,QP)*real(r%rC,QP)+(real(r%rBl,QP)+real(r%rBg,QP))*(real(r%rT,QP)*real(r%rC,QP)-real(r%rTC,QP)*real(r%rCT,QP))
      E(4)=dS*real(r%rBv,QP)*dL3
      Esc(4)=abs(dS)*real(r%rBv,QP)*(abs(real(r%rBl,QP)*real(r%rBg,QP)*real(r%rC,QP))+(real(r%rBl,QP)+real(r%rBg,QP))*(abs(real(r%rT,QP)*real(r%rC,QP))+abs(real(r%rTC,QP)*real(r%rCT,QP))))
      ! Zero roots dividing out: E_k=0 exactly for k>4-nz (nullity of L); report the relative size of the discarded values
      res%zdev=0.0_WP
      do k=1,4
         if (k.gt.4-nz) then
            if (Esc(k).gt.0.0_QP) res%zdev=max(res%zdev,real(abs(E(k))/Esc(k),WP))
            E(k)=0.0_QP
         end if
      end do
      c3=E(1); c2=E(2); c1=E(3); c0=E(4)
      n=4-nz
      select case (n)
      case (0)
         stable=.true.
      case (1)
         stable=(c3.gt.0.0_QP)
      case (2)
         stable=(c3.gt.0.0_QP.and.c2.gt.0.0_QP)
      case (3)
         stable=(c3.gt.0.0_QP.and.c2.gt.0.0_QP.and.c1.gt.0.0_QP)
         if (stable) stable=(c3*c2-c1.gt.0.0_QP)
      case default
         stable=(c3.gt.0.0_QP.and.c2.gt.0.0_QP.and.c1.gt.0.0_QP.and.c0.gt.0.0_QP)
         if (stable) then
            d2=c3*c2-c1
            d3=c1*d2-c3*c3*c0
            stable=(d2.gt.0.0_QP.and.d3.gt.0.0_QP)
         end if
      end select
      res%b=.not.stable
      ! (c) dgeevx with balancing on M rounded to double
      res%c=.false.; res%cplx=.false.; res%wr=0.0_WP; res%wi=0.0_WP
      if (ev) then
         Md=real(Mq,WP)
         call dgeevx('B','N','N','N',4,Md,4,res%wr,res%wi,vdum,1,vdum,1,ilo,ihi,scal,abnrm,rce,rcv,wk,64,iw,info)
         if (info.eq.0) then
            mx=0.0_WP
            do i=1,4
               mx=max(mx,hypot(res%wr(i),res%wi(i)))
            end do
            res%c=(minval(res%wr).lt.-1.0e-12_WP*mx)
            do i=1,4
               a=hypot(res%wr(i),res%wi(i))
               if (abs(res%wi(i)).gt.1.0e-12_WP*a) res%cplx=.true.
            end do
         end if
      end if
   end subroutine stab

   !> E_k (sum of principal k-minors of S*L, Cauchy-Binet) and the sum of absolute terms
   subroutine cbk(S,L,k,Ek,Esk)
      real(QP), intent(in)  :: S(4,4),L(4,4)
      integer,  intent(in)  :: k
      real(QP), intent(out) :: Ek,Esk
      real(QP) :: ds,dl
      integer :: i,j
      Ek=0.0_QP; Esk=0.0_QP
      do i=1,nsub(k)
         do j=1,nsub(k)
            ds=detk(S,sub(:,i,k),sub(:,j,k),k)
            dl=detk(L,sub(:,j,k),sub(:,i,k),k)
            Ek=Ek+ds*dl; Esk=Esk+abs(ds*dl)
         end do
      end do
   end subroutine cbk

   !> S_Xi (order Bl,Bg,C,Bv) of an S^B
   function sxi(S) result(Sx)
      real(WP), intent(in) :: S(5,5)
      real(WP) :: Sx(4,4)
      integer :: i,j
      do j=1,4
         do i=1,4
            Sx(i,j)=S(ix(i),ix(j))
         end do
      end do
   end function sxi

   !> Op3 (row C in affinity form) and, if doV, OpV (B_v law in affinity form) on K; sizes of the changes and the dpg check against K(1,b)
   subroutine kops(K,x,axx,pjj,pII,FC,doV,s3,sV,dchk)
      real(WP),   intent(inout) :: K(6,6)
      real(WP),   intent(in)    :: x(7),pjj,pII,FC
      type(auxt), intent(in)    :: axx
      logical,    intent(in)    :: doV
      real(WP),   intent(out)   :: s3,sV,dchk(3)
      real(WP) :: dg(4,6),dpg(6),K3(6),K6(6),aD,h,pp,pm,mgg,Rv,Ra
      integer :: b,i
      Rv=gas%R(1); Ra=gas%R(2)
      ! gas part (dVg,dUg,dmv,dma) of the directions M,T,C,Bl,Bg,Bv
      dg=0.0_WP
      dg(:,1)=[-1.0_WP,pII-pjj,0.0_WP,0.0_WP]
      dg(:,2)=[0.0_WP,1.0_WP,0.0_WP,0.0_WP]
      dg(:,3)=[axx%vl,axx%el+pjj*axx%vl,1.0_WP,0.0_WP]
      dg(:,5)=[0.0_WP,1.0_WP,0.0_WP,0.0_WP]
      dg(:,6)=[0.0_WP,axx%hB,1.0_WP,-1.0_WP]
      do b=1,6
         if (all(dg(:,b).eq.0.0_WP)) then
            dpg(b)=0.0_WP; cycle
         end if
         ! relative step 1e-6 of the smallest component of the gas state that changes
         h=hugeWP
         do i=1,4
            if (dg(i,b).ne.0.0_WP) h=min(h,abs(x(3+i))/abs(dg(i,b)))
         end do
         h=1.0e-6_WP*h
         pp=gp(x(4)+h*dg(1,b),x(5)+h*dg(2,b),x(6)+h*dg(3,b),x(7)+h*dg(4,b))
         pm=gp(x(4)-h*dg(1,b),x(5)-h*dg(2,b),x(6)-h*dg(3,b),x(7)-h*dg(4,b))
         dpg(b)=(pp-pm)/(2.0_WP*h)
      end do
      dchk(1)=abs(dpg(3)-K(1,3))/abs(K(1,3)); dchk(2)=abs(dpg(5)-K(1,5))/abs(K(1,5)); dchk(3)=abs(dpg(6)-K(1,6))/abs(K(1,6))
      K3=K(3,:)
      K(3,:)=K(3,:)+(FC/axx%Tg)*K(5,:)
      s3=maxval(abs(K(3,:)-K3))/maxval(abs(K3))
      sV=0.0_WP
      if (doV) then
         K6=K(6,:)
         aD=axx%dmu/(1.0_WP-axx%Yv)
         K(6,:)=K(6,:)+((Rv-Ra)*axx%Tg/axx%pg*dpg+(axx%hB-axx%Dh)/axx%Tg*K(5,:))/aD
         sV=maxval(abs(K(6,:)-K6))/maxval(abs(K6))
      end if
   end subroutine kops

   !> Gas pressure from (Vg,Ug,mv,ma)
   real(WP) function gp(Vg,Ug,mv,ma)
      real(WP), intent(in) :: Vg,Ug,mv,ma
      real(WP) :: mgg
      mgg=mv+ma
      gp=gas%get_p_from_rho_e(rho=mgg/Vg,e=Ug/mgg,y=[mv/mgg,ma/mgg])
   end function gp

   !> Asymmetry of Wd^-1 S3 (rows/cols Bl,Bg,C), Wd=diag(Tl^2,Tg^2,Tg)
   real(WP) function asym3(Sx,Tl,Tg)
      real(WP), intent(in) :: Sx(4,4),Tl,Tg
      real(WP) :: A(3,3),w(3)
      integer :: i,j
      w=[Tl*Tl,Tg*Tg,Tg]
      do j=1,3
         do i=1,3
            A(i,j)=Sx(i,j)/w(i)
         end do
      end do
      asym3=0.0_WP
      do j=1,3
         do i=1,3
            asym3=max(asym3,abs(A(i,j)-A(j,i)))
         end do
      end do
      asym3=asym3/maxval(abs(A))
   end function asym3

   !> Vapor chemical potential in the gas at its partial pressure (formulas of relax_igmix_max_ent_inst_class.f90, gas_state)
   real(WP) function mu_v(p,T,Yvv)
      real(WP), intent(in) :: p,T,Yvv
      real(WP) :: Rv,Ra,xv,sv
      Rv=gas%R(1); Ra=gas%R(2)
      xv=Yvv*Rv/(Yvv*Rv+(1.0_WP-Yvv)*Ra)
      sv=gas%cp(1)*log(T)-Rv*log(xv*p)+gas%qp(1)
      mu_v=gas%cp(1)*T+gas%q(1)-T*sv
   end function mu_v

   real(WP) function cvl_of(x)
      real(WP), intent(in) :: x(7)
      cvl_of=x(3)*liq%get_cv_from_rho_e(rho=x(3)/x(1),e=x(2)/x(3),y=[1.0_WP])
   end function cvl_of

   real(WP) function cvg_of(x)
      real(WP), intent(in) :: x(7)
      real(WP) :: mgg
      mgg=x(6)+x(7)
      cvg_of=mgg*gas%get_cv_from_rho_e(rho=mgg/x(4),e=x(5)/mgg,y=[x(6)/mgg,x(7)/mgg])
   end function cvg_of

   !> Forces [F_M,F_T,F_C,F_Bl,F_Bg,F_Bv] from the EOS; ok=.false. outside the scope (T>=Tcrit, p_v>=pcrit) or without an EOS state
   subroutine forces(x,pjj,F,okk)
      real(WP), intent(in)  :: x(7),pjj
      real(WP), intent(out) :: F(6)
      logical,  intent(out) :: okk
      real(WP) :: rhol,el,pll,Tll,sll,mgg,yy(2),pgg,Tgg,Rv,Ra,xv
      F=0.0_WP; okk=.false.
      if (x(1).le.0.0_WP.or.x(3).le.0.0_WP.or.x(4).le.0.0_WP.or.x(6).le.0.0_WP.or.x(7).le.0.0_WP) return
      rhol=x(3)/x(1); el=x(2)/x(3)
      pll=liq%get_p_from_rho_e(rho=rhol,e=el,y=[1.0_WP])
      Tll=liq%get_T_from_rho_e(rho=rhol,e=el,y=[1.0_WP])
      if (.not.(Tll.gt.0.0_WP.and.Tll.lt.Tcrit)) return
      sll=liq%get_s_from_p_T(p=pll,T=Tll,y=[1.0_WP])
      mgg=x(6)+x(7); yy=[x(6)/mgg,x(7)/mgg]
      pgg=gas%get_p_from_rho_e(rho=mgg/x(4),e=x(5)/mgg,y=yy)
      Tgg=gas%get_T_from_rho_e(rho=mgg/x(4),e=x(5)/mgg,y=yy)
      if (.not.(Tgg.gt.0.0_WP.and.Tgg.lt.Tcrit.and.pgg.gt.0.0_WP)) return
      Rv=gas%R(1); Ra=gas%R(2)
      xv=yy(1)*Rv/(yy(1)*Rv+yy(2)*Ra)
      if (xv*pgg.ge.pcrit) return
      F(1)=pll-pgg-pjj
      F(2)=Tll-Tgg
      F(3)=el+(pgg+pjj)/rhol-Tgg*sll-mu_v(pgg,Tgg,yy(1))
      F(4)=-Tll
      F(5)=-Tgg
      F(6)=-yy(1)
      okk=.true.
   end subroutine forces

   !> st%glg-st%gv of the class at the state x
   real(WP) function class_FC(x,pjj)
      real(WP), intent(in) :: x(7),pjj
      type(phasic_state) :: st
      real(WP) :: Q(8)
      integer :: ierr
      Q=0.0_WP; Q(1)=x(3); Q(2)=x(6)+x(7); Q(3)=x(2); Q(4)=x(5); Q(8)=x(6)
      call rl%get_state(x(1),Q,pjj,st,ierr)
      class_FC=st%glg-st%gv
   end function class_FC

   !> Analytic K (rows/columns M,T,C,Bl,Bg,Bv) at x with constants p_j,p_I,h^B: block {M,T,C}^2 from the class get_jac, the rest from SPEC_VF2.md (as test_vf2.f90)
   subroutine kan(x,pjj,pII,hBB,K,axx,okk)
      real(WP), intent(in)  :: x(7),pjj,pII,hBB
      real(WP), intent(out) :: K(6,6)
      type(auxt), intent(out) :: axx
      logical,  intent(out) :: okk
      type(phasic_state) :: st
      real(WP) :: Q(8),D(3,3),J(3,3),Vl,Ul,ml,Vg,Ug,mv,ma,mgg,Yvv,Yaa,yy(2),Rv,Ra,Gl,Gg,Cvl,Cvg
      real(WP) :: vls,els,hkk(2),hv,ha,ev,ea,epsB,vbar,sbar,xv,dmu,mu,FT
      integer :: ierr
      K=0.0_WP
      axx%pl=-1.0_WP
      Vl=x(1); Ul=x(2); ml=x(3); Vg=x(4); Ug=x(5); mv=x(6); ma=x(7)
      mgg=mv+ma; Yvv=mv/mgg; Yaa=ma/mgg; yy=[Yvv,Yaa]
      Q=0.0_WP; Q(1)=ml; Q(2)=mgg; Q(3)=Ul; Q(4)=Ug; Q(8)=mv
      call rl%get_state(Vl,Q,pjj,st,ierr)
      okk=(ierr.eq.RELAX_OK)
      if (.not.okk) return
      vls=Vl/ml; els=Ul/ml
      D(:,1)=[1.0_WP,-pII,0.0_WP]
      D(:,2)=[0.0_WP,-1.0_WP,0.0_WP]
      D(:,3)=[-vls,-els,-1.0_WP]
      J=rl%get_jac(st=st,D=D,Pjump=pjj)
      K(1:3,1:3)=-J
      Rv=gas%R(1); Ra=gas%R(2)
      Gl=liq%get_gruneisen_from_rho_e(rho=ml/Vl,e=Ul/ml,y=[1.0_WP])
      Cvl=ml*liq%get_cv_from_rho_e(rho=ml/Vl,e=Ul/ml,y=[1.0_WP])
      Gg=gas%get_gruneisen_from_rho_e(rho=mgg/Vg,e=Ug/mgg,y=yy)
      Cvg=mgg*gas%get_cv_from_rho_e(rho=mgg/Vg,e=Ug/mgg,y=yy)
      call gas%get_hk_from_p_T(p=st%pg,T=st%Tg,y=yy,hk=hkk)
      hv=hkk(1); ha=hkk(2)
      ev=hv-Rv*st%Tg
      ea=ha-Ra*st%Tg
      epsB=hBB-(ev-ea)
      mu=st%gv
      xv=Yvv*Rv/(Yvv*Rv+Yaa*Ra)
      vbar=Rv*st%Tg/st%pg
      sbar=(hv-mu)/st%Tg
      dmu=Rv*st%Tg*(1.0_WP-xv)/(Yvv*Yaa)
      FT=st%Tl-st%Tg
      K(4,1)=(st%pl-pII)/Cvl-Gl*st%Tl/Vl
      K(5,1)=(pII-pjj-st%pg)/Cvg+Gg*st%Tg/Vg
      K(4,2)=-1.0_WP/Cvl
      K(5,2)=1.0_WP/Cvg
      K(5,3)=(els+(st%pg+pjj)*vls-ev)/Cvg-Gg*st%Tg*vls/Vg
      K(6,3)=Yaa/mgg
      K(4,4)=1.0_WP/Cvl
      K(5,5)=1.0_WP/Cvg
      K(5,6)=epsB/Cvg
      K(6,6)=1.0_WP/mgg
      K(1,4)=-Gl/Vl
      K(2,4)=-1.0_WP/Cvl
      K(3,4)=-FT/(ml*st%Tl)
      K(1,5)=Gg/Vg
      K(2,5)=1.0_WP/Cvg
      K(3,5)=(vbar-vls)*Gg/Vg-(sbar-st%sl)/Cvg
      K(1,6)=((Rv-Ra)*st%Tg+Gg*epsB)/Vg
      K(2,6)=epsB/Cvg
      K(3,6)=(vbar-vls)*K(1,6)-(sbar-st%sl)*epsB/Cvg+dmu/mgg
      axx%pl=st%pl; axx%pg=st%pg; axx%Tl=st%Tl; axx%Tg=st%Tg; axx%vl=vls; axx%el=els; axx%sl=st%sl
      axx%vbar=vbar; axx%sbar=sbar; axx%epsB=epsB; axx%dmu=dmu; axx%Yv=Yvv; axx%mg=mgg; axx%mu=mu; axx%hB=hBB; axx%Dh=hv-ha
   end subroutine kan

   real(WP) function pct(a,n)
      integer, intent(in) :: a,n
      pct=100.0_WP*real(a,WP)/real(max(n,1),WP)
   end function pct
   function d2r(d) result(r)
      type(vdat), intent(in) :: d
      type(rts) :: r
      r%rT=d%rT; r%rC=d%rC; r%rCT=d%rCT; r%rTC=d%rTC; r%rBl=d%rBl; r%rBg=d%rBg; r%rBv=d%rBv
      r%Ul=d%Ul; r%Ug=d%Ug; r%sigma=d%sigma; r%detTC=d%detTC; r%Ah=d%Ah
   end function d2r

   !> V1 + Op3 on K (row C): stiffness V6
   subroutine k6mod(K,x,axx,pjj,FC)
      real(WP),   intent(inout) :: K(6,6)
      real(WP),   intent(in)    :: x(7),pjj
      type(auxt), intent(in)    :: axx
      real(WP),   intent(out)   :: FC
      real(WP) :: FT
      FT=axx%Tl-axx%Tg
      K(3,4)=0.0_WP
      K(3,2)=K(3,2)-FT/(x(3)*axx%Tl)
      FC=class_FC(x,pjj)
      K(3,:)=K(3,:)+(FC/axx%Tg)*K(5,:)
   end subroutine k6mod

   !> One draw of the data of vfc_eval section 1 with the V6 stiffness (RNG order of vfc_eval make_draw); Sq real(16) Schur, d%S its double rounding
   subroutine make_draw(tgs,d,Sq,pr,ax,x0,ok,why)
      character(len=*), intent(in)  :: tgs
      type(vdat),       intent(out) :: d
      real(QP),         intent(out) :: Sq(5,5)
      type(prm),        intent(out) :: pr
      type(auxt),       intent(out) :: ax
      real(WP),         intent(out) :: x0(7)
      logical,          intent(out) :: ok
      integer,          intent(out) :: why
      real(WP) :: Ka(6,6),Sd(5,5),FC
      type(rts) :: r
      call draw_state(tgs,pr)
      call phys_vapor(pr,ok,why)
      if (.not.ok) return
      call eval_state(pr,.false.,x0,ax,Ka,ok,why)
      if (.not.ok) return
      call selfcheck_S(pr,x0,ax)
      call draw_rates(tgs,pr)
      if (tgs.eq.'X') pr%Cof=.true.
      call k6mod(Ka,x0,ax,pr%pj,FC)
      call schur(Ka,Sq,Sd)
      r=get_rates(pr,Sd,ax)
      if (tgs.eq.'X') r%rBv=0.0_WP
      d%S=Sd
      d%rT=r%rT; d%rC=r%rC; d%rCT=r%rCT; d%rTC=r%rTC; d%rBl=r%rBl; d%rBg=r%rBg; d%rBv=r%rBv
      d%Ul=r%Ul; d%Ug=r%Ug; d%sigma=r%sigma; d%detTC=r%detTC; d%Ah=r%Ah
      d%Tl0=ax%Tl; d%Tg0=ax%Tg; d%Yv0=pr%Yv; d%FC0=FC; d%YB=pr%YB
      d%TBl=d%Tl0+pr%dTBl; d%TBg=d%Tg0+pr%dTBg
      d%mv0=x0(6); d%ma0=x0(7)
   end subroutine make_draw


   !> Problem data of a selected draw and variant iv (1 V_lin, 2 V_C, 3 V_B, 4 V_CB); everything in real(16)
   subroutine build_prob(sd,iv,pb)
      type(seld), intent(in)  :: sd
      integer,    intent(in)  :: iv
      type(prob), intent(out) :: pb
      real(QP) :: rT,rC,rCT,rTC,rBl,rBg,rBv,x0
      rT=real(sd%d%rT,QP); rC=real(sd%d%rC,QP); rCT=real(sd%d%rCT,QP); rTC=real(sd%d%rTC,QP)
      rBl=real(sd%d%rBl,QP); rBg=real(sd%d%rBg,QP); rBv=real(sd%d%rBv,QP)
      pb%S=sd%Sx
      pb%L=0.0_QP
      pb%L(1,1)=rBl+rT; pb%L(1,2)=-rT; pb%L(1,3)=-rTC
      pb%L(2,1)=-rT; pb%L(2,2)=rBg+rT; pb%L(2,3)=rTC
      pb%L(3,1)=-rCT; pb%L(3,2)=rCT; pb%L(3,3)=rC
      pb%L(4,4)=rBv
      pb%JB=[rBl*real(sd%d%TBl,QP),rBg*real(sd%d%TBg,QP),0.0_QP,rBv*real(sd%d%YB,QP)]
      pb%Xi0=[real(sd%d%Tl0,QP),real(sd%d%Tg0,QP),-real(sd%d%FC0,QP),real(sd%d%Yv0,QP)]
      pb%mv0=real(sd%d%mv0,QP); pb%ma0=real(sd%d%ma0,QP); pb%Y0=real(sd%d%Yv0,QP)
      pb%Rv=real(gas%R(1),QP); pb%Ra=real(gas%R(2),QP); pb%Tg0=real(sd%d%Tg0,QP)
      x0=pb%Y0*pb%Rv/(pb%Y0*pb%Rv+(1.0_QP-pb%Y0)*pb%Ra)
      pb%dmuY=pb%Rv*pb%Tg0*(1.0_QP-x0)/(pb%Y0*(1.0_QP-pb%Y0))
      pb%atol=[1.0e-14_QP*pb%Xi0(1)/abs(pb%S(1,1)),1.0e-14_QP*pb%Xi0(2)/abs(pb%S(2,2)),1.0e-14_QP*(pb%mv0+pb%ma0),1.0e-14_QP*(pb%mv0+pb%ma0)]
      pb%Yq0=pb%mv0/(pb%mv0+pb%ma0); pb%D0=pb%mv0*pb%Rv+pb%ma0*pb%Ra; pb%RT=pb%Rv*pb%Tg0
      pb%vC=(iv.eq.2.or.iv.eq.4); pb%vB=(iv.eq.3.or.iv.eq.4)
      pb%rBl=rBl; pb%rBg=rBg
   end subroutine build_prob

   !> Xf(xq) of the variant and its Jacobian dXi/dxi; ok=.false. when m_g<=0 or, for V_C, m_v<=0 or the mixture sum <=0 inside a log
   subroutine xifun(pb,xq,Xf,dX,jac,ok)
      type(prob), intent(in)  :: pb
      real(QP),   intent(in)  :: xq(4)
      real(QP),   intent(out) :: Xf(4),dX(4,4)
      logical,    intent(in)  :: jac
      logical,    intent(out) :: ok
      real(QP) :: mv,ma,mg,Dm,lnr,dmv(4),dma(4)
      integer :: i,j
      ok=.true.
      do i=1,4
         Xf(i)=pb%Xi0(i)
         do j=1,4
            Xf(i)=Xf(i)+pb%S(i,j)*xq(j)
         end do
      end do
      if (jac) dX=pb%S
      if (.not.(pb%vC.or.pb%vB)) return
      mv=pb%mv0+xq(3)+xq(4); ma=pb%ma0-xq(4); mg=mv+ma
      if (.not.(mg.gt.0.0_QP)) then
         ok=.false.; return
      end if
      if (pb%vB) then
         Xf(4)=pb%Y0+(mv/mg-pb%Yq0)
         if (jac) dX(4,:)=[0.0_QP,0.0_QP,ma/(mg*mg),1.0_QP/mg]
      end if
      if (pb%vC) then
         Dm=mv*pb%Rv+ma*pb%Ra
         if (.not.(mv.gt.0.0_QP.and.Dm.gt.0.0_QP)) then
            ok=.false.; return
         end if
         lnr=log((mv*pb%D0)/(pb%mv0*Dm))
         Xf(3)=Xf(3)-pb%dmuY*(pb%S(4,1)*xq(1)+pb%S(4,2)*xq(2)+pb%S(4,3)*xq(3)+pb%S(4,4)*xq(4))+pb%RT*lnr
         if (jac) then
            dmv=[0.0_QP,0.0_QP,1.0_QP,1.0_QP]; dma=[0.0_QP,0.0_QP,0.0_QP,-1.0_QP]
            dX(3,:)=pb%S(3,:)-pb%dmuY*pb%S(4,:)+pb%RT*(dmv/mv-(pb%Rv*dmv+pb%Ra*dma)/Dm)
         end if
      end if
   end subroutine xifun

   !> Right-hand side JB-L*Xf(xq) and, with jac, the Jacobian -L*dXi/dxi
   subroutine rhsf(pb,xq,f,Jm,jac,ok)
      type(prob), intent(in)  :: pb
      real(QP),   intent(in)  :: xq(4)
      real(QP),   intent(out) :: f(4),Jm(4,4)
      logical,    intent(in)  :: jac
      logical,    intent(out) :: ok
      real(QP) :: Xf(4),dX(4,4)
      integer :: i,j,k
      if (pb%vr) then
         call rhs_vr(pb,xq,f,Jm,jac,ok); return
      end if
      call xifun(pb,xq,Xf,dX,jac,ok)
      if (.not.ok) then
         f=0.0_QP; Jm=0.0_QP; return
      end if
      do i=1,4
         f(i)=pb%JB(i)
         do j=1,4
            f(i)=f(i)-pb%L(i,j)*Xf(j)
         end do
      end do
      if (jac) then
         do j=1,4
            do i=1,4
               Jm(i,j)=0.0_QP
               do k=1,4
                  Jm(i,j)=Jm(i,j)-pb%L(i,k)*dX(k,j)
               end do
            end do
         end do
      end if
   end subroutine rhsf

   !> real(16) LU with partial pivoting in place (reciprocal of U diagonal stored); sing=.true. for an exactly zero pivot
   subroutine lufac(n,A,piv,sing)
      integer,  intent(in)    :: n
      real(QP), intent(inout) :: A(n,n)
      integer,  intent(out)   :: piv(n)
      logical,  intent(out)   :: sing
      real(QP) :: t,f,rp,amax
      integer :: i,j,k,p
      sing=.false.
      do k=1,n
         p=k; amax=abs(A(k,k))
         do i=k+1,n
            if (abs(A(i,k)).gt.amax) then
               amax=abs(A(i,k)); p=i
            end if
         end do
         piv(k)=p
         if (amax.eq.0.0_QP) then
            sing=.true.; return
         end if
         if (p.ne.k) then
            do j=1,n
               t=A(k,j); A(k,j)=A(p,j); A(p,j)=t
            end do
         end if
         rp=1.0_QP/A(k,k)
         A(k,k)=rp
         do i=k+1,n
            A(i,k)=A(i,k)*rp
            f=A(i,k)
            if (f.ne.0.0_QP) then
               do j=k+1,n
                  A(i,j)=A(i,j)-f*A(k,j)
               end do
            end if
         end do
      end do
   end subroutine lufac

   subroutine lusol(n,A,piv,b)
      integer,  intent(in)    :: n,piv(n)
      real(QP), intent(in)    :: A(n,n)
      real(QP), intent(inout) :: b(n)
      real(QP) :: t
      integer :: i,k
      do k=1,n
         if (piv(k).ne.k) then
            t=b(k); b(k)=b(piv(k)); b(piv(k))=t
         end if
      end do
      do k=1,n
         do i=k+1,n
            b(i)=b(i)-A(i,k)*b(k)
         end do
      end do
      do k=n,1,-1
         do i=k+1,n
            b(k)=b(k)-A(k,i)*b(i)
         end do
         b(k)=b(k)*A(k,k)
      end do
   end subroutine lusol

   !> Radau IIA (order 5, 3 stages) over [0,dt] from xi=0: simplified Newton (analytic Jacobian, decomposition reused while h is kept), embedded error estimate and step control of RADAU5 (Hairer-Wanner), real(16)
   !> ierr: 0 ok, 1 step limit, 2 step too small, 3 invalid start, 4 m_g fell below 1e-8 m_g0 (no state at dt); xiend is the last accepted state, xfin its time
   subroutine radau5(pb,xiend,xfin,nst,nrej,ierr)
      type(prob), intent(in)  :: pb
      real(QP),   intent(out) :: xiend(4),xfin
      integer,    intent(out) :: nst,nrej,ierr
      real(QP), parameter :: sq6=sqrt(6.0_QP)
      real(QP), parameter :: Am(3,3)=reshape([(88.0_QP-7.0_QP*sq6)/360.0_QP,(296.0_QP+169.0_QP*sq6)/1800.0_QP,(16.0_QP-sq6)/36.0_QP, &
         (296.0_QP-169.0_QP*sq6)/1800.0_QP,(88.0_QP+7.0_QP*sq6)/360.0_QP,(16.0_QP+sq6)/36.0_QP, &
         (-2.0_QP+3.0_QP*sq6)/225.0_QP,(-2.0_QP-3.0_QP*sq6)/225.0_QP,1.0_QP/9.0_QP],[3,3])
      real(QP), parameter :: cc(3)=[(4.0_QP-sq6)/10.0_QP,(4.0_QP+sq6)/10.0_QP,1.0_QP]
      real(QP), parameter :: w1=1.0_QP/(cc(1)*(cc(1)-cc(2))*(cc(1)-1.0_QP)),w2=1.0_QP/(cc(2)*(cc(2)-cc(1))*(cc(2)-1.0_QP)),w3=1.0_QP/((1.0_QP-cc(1))*(1.0_QP-cc(2)))
      real(QP), parameter :: dd(3)=[-(13.0_QP+7.0_QP*sq6)/3.0_QP,(-13.0_QP+7.0_QP*sq6)/3.0_QP,-1.0_QP/3.0_QP]
      real(QP), parameter :: rtol=1.0e-12_QP,fnewt=1.0e-2_QP,safe=0.9_QP,facl=5.0_QP,facr=0.125_QP,hmin=1.0e-45_QP,thet=1.0e-3_QP,quot1=1.0_QP,quot2=1.2_QP
      integer,  parameter :: nit=8,maxst=20000
      real(QP) :: hinv,u1,x,h,hold,hlu,y(4),f0(4),Jm(4,4),Z(4,3),Zp(4,3),Fs(4,3),dZ(12),Mm(12,12),E1(4,4),err(4),cont(4),F2(4),Fy(4),sw(4),yn(4),Jd(4,4)
      real(QP) :: dyno,dynold,thq,thqold,theta,thend,faccon,dyth,errn,fac,quot,hnew,Pq,xx,dtq,hj
      integer :: piv(12),piv4(4),it,i,j,k,l,newt
      logical :: ok,sing,first,reject,last,havep,conv,bad,calj,luok,Jaty,linear,extrap
      dtq=real(dt,QP)
      u1=30.0_QP/(6.0_QP+81.0_QP**(1.0_QP/3.0_QP)-9.0_QP**(1.0_QP/3.0_QP))
      xiend=0.0_QP; xfin=0.0_QP; nst=0; nrej=0; ierr=0
      linear=.not.(pb%vC.or.pb%vB)
      y=0.0_QP; x=0.0_QP
      call rhsf(pb,y,f0,Jm,.true.,ok)
      if (.not.ok) then
         ierr=3; return
      end if
      h=dtq
      hj=maxval(sum(abs(Jm),dim=1))
      if (hj.gt.0.0_QP) h=min(dtq,1.0e-2_QP/hj)
      hold=h; first=.true.; reject=.false.; havep=.false.; Zp=0.0_QP; newt=0
      calj=.true.; luok=.false.; hlu=0.0_QP; Jaty=.false.; thend=0.0_QP
      do
         if (x.ge.dtq) exit
         nst=nst+1
         if (nst.gt.maxst) then
            ierr=1; exit
         end if
         if (h.lt.hmin) then
            ierr=2; exit
         end if
         last=.false.
         if (x+h.ge.dtq) then
            h=dtq-x; last=.true.
         end if
         if (calj) then
            call rhsf(pb,y,f0,Jm,.true.,ok)
            Jaty=.true.; calj=.false.; luok=.false.
         else
            call rhsf(pb,y,f0,Jd,.false.,ok)
         end if
         hinv=1.0_QP/h
         if (.not.luok.or.h.ne.hlu) then
            do j=1,3
               do i=1,3
                  do l=1,4
                     do k=1,4
                        Mm(4*(i-1)+k,4*(j-1)+l)=-h*Am(i,j)*Jm(k,l)
                     end do
                  end do
               end do
            end do
            do i=1,12
               Mm(i,i)=Mm(i,i)+1.0_QP
            end do
            call lufac(12,Mm,piv,sing)
            E1=-Jm
            do i=1,4
               E1(i,i)=E1(i,i)+u1*hinv
            end do
            if (.not.sing) call lufac(4,E1,piv4,sing)
            if (sing) then
               h=0.5_QP*h; nrej=nrej+1; reject=.true.; luok=.false.; cycle
            end if
            hlu=h; luok=.true.
         end if
         ! starting stage values: cubic collocation polynomial of the previous step (nodes 0,c1,c2,1), else zero
         Z=0.0_QP; extrap=.false.
         if (havep.and..not.linear) then
            do i=1,3
               xx=1.0_QP+cc(i)*h/hold
               do k=1,4
                  Pq=Zp(k,1)*(xx*(xx-cc(2))*(xx-1.0_QP))*w1+Zp(k,2)*(xx*(xx-cc(1))*(xx-1.0_QP))*w2+Zp(k,3)*(xx*(xx-cc(1))*(xx-cc(2)))*w3
                  Z(k,i)=Pq-Zp(k,3)
               end do
            end do
            extrap=.true.
         end if
         ! simplified Newton
         conv=.false.; bad=.false.; dynold=1.0_QP; thqold=1.0_QP; theta=0.0_QP; newt=0
         it=0
         do
            it=it+1
            if (it.gt.nit) exit
            newt=it
            if (linear) then
               do i=1,3
                  do k=1,4
                     dZ(4*(i-1)+k)=h*(Am(i,1)+Am(i,2)+Am(i,3))*f0(k)
                  end do
               end do
            else
               do i=1,3
                  call rhsf(pb,y+Z(:,i),Fs(:,i),Jd,.false.,ok)
                  if (.not.ok) then
                     bad=.true.; exit
                  end if
               end do
               if (bad.and.extrap) then
                  Z=0.0_QP; extrap=.false.; bad=.false.; it=0; cycle
               end if
               if (bad) exit
               do i=1,3
                  do k=1,4
                     dZ(4*(i-1)+k)=-(Z(k,i)-h*(Am(i,1)*Fs(k,1)+Am(i,2)*Fs(k,2)+Am(i,3)*Fs(k,3)))
                  end do
               end do
            end if
            call lusol(12,Mm,piv,dZ)
            do i=1,3
               do k=1,4
                  Z(k,i)=Z(k,i)+dZ(4*(i-1)+k)
               end do
            end do
            if (linear) then
               conv=.true.; exit
            end if
            do k=1,4
               sw(k)=pb%atol(k)+rtol*max(abs(y(k)),abs(y(k)+Z(k,3)))
            end do
            dyno=0.0_QP
            do i=1,3
               do k=1,4
                  dyno=dyno+(dZ(4*(i-1)+k)/sw(k))**2
               end do
            end do
            dyno=sqrt(dyno/12.0_QP)
            if (.not.(dyno.lt.huge(1.0_WP))) then
               bad=.true.; exit
            end if
            if (it.ge.2) then
               thq=dyno/dynold
               if (it.eq.2) then
                  theta=thq
               else
                  theta=sqrt(thq*thqold)
               end if
               thqold=thq
            end if
            if (dyno.le.fnewt) then
               conv=.true.; exit
            end if
            if (it.ge.2) then
               if (theta.ge.0.99_QP) then
                  bad=.true.; exit
               end if
               faccon=theta/(1.0_QP-theta)
               if (faccon*dyno.le.fnewt) then
                  conv=.true.; exit
               end if
               dyth=faccon*dyno*theta**(nit-it)/fnewt
               if (dyth.ge.1.0_QP) then
                  bad=.true.; exit
               end if
            end if
            dynold=max(dyno,1.0e-34_QP)
         end do
         if (.not.conv.or.bad) then
            nrej=nrej+1; reject=.true.
            if (Jaty.or.linear) then
               h=0.5_QP*h
            else
               calj=.true.
            end if
            cycle
         end if
         thend=theta
         if (linear) thend=0.0_QP
         ! error estimate
         yn=y+Z(:,3)
         do k=1,4
            sw(k)=pb%atol(k)+rtol*max(abs(y(k)),abs(yn(k)))
         end do
         do k=1,4
            F2(k)=(dd(1)*Z(k,1)+dd(2)*Z(k,2)+dd(3)*Z(k,3))*hinv
         end do
         cont=F2+f0
         call lusol(4,E1,piv4,cont)
         err=cont
         errn=0.0_QP
         do k=1,4
            errn=errn+(err(k)/sw(k))**2
         end do
         errn=sqrt(errn/4.0_QP)
         if ((.not.(errn.lt.1.0_QP)).and.(first.or.reject)) then
            call rhsf(pb,y+err,Fy,Jd,.false.,ok)
            if (ok) then
               cont=F2+Fy
               call lusol(4,E1,piv4,cont)
               err=cont
               errn=0.0_QP
               do k=1,4
                  errn=errn+(err(k)/sw(k))**2
               end do
               errn=sqrt(errn/4.0_QP)
            end if
         end if
         fac=min(safe,safe*real(1+2*nit,QP)/real(newt+2*nit,QP))
         if (errn.ne.errn) then
            quot=facl
         else
            quot=max(facr,min(facl,sqrt(sqrt(errn))/fac))
         end if
         hnew=h/quot
         if (errn.lt.1.0_QP) then
            if (last) then
               x=dtq
            else
               x=x+h
            end if
            y=yn; Zp=Z; hold=h; havep=.true.; first=.false.; reject=.false.; Jaty=.false.
            if (.not.linear.and.thend.gt.thet) calj=.true.
            if (thend.le.thet.and.hnew/h.gt.quot1.and.hnew/h.lt.quot2) hnew=h
            if (.not.linear.and.pb%mv0+pb%ma0+y(3).lt.1.0e-8_QP*(pb%mv0+pb%ma0)) then
               ierr=4; exit
            end if
         else
            nrej=nrej+1; reject=.true.
            if (first) hnew=0.1_QP*h
         end if
         h=hnew
      end do
      xiend=y; xfin=x
   end subroutine radau5
   include 'vsec.inc'
   include 'vsec_report.inc'

   subroutine swap(a,b)
      real(WP), intent(inout) :: a,b
      real(WP) :: t
      t=a; a=b; b=t
   end subroutine swap

   subroutine swapi(a,b)
      integer, intent(inout) :: a,b
      integer :: t
      t=a; a=b; b=t
   end subroutine swapi

end program vfc_sec
