!> vfc_t5d (task N1b): real(16) implicit integration (Radau IIA 5) of the frozen 4x4 system in transfer space with the variants V_lin, V_C, V_B, V_CB
!> Usage: vfc_t5d <E|D|X|C> [ndraw] [stride of the bound-keeping subset (b)]. Sampler, K, stab, refs copied from vfc_t4s_lm (same EOS, seed, sets)
program vfc_t5d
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
   end type prob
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
   character(len=16) :: arg
   integer :: nd,nseed,nsc,chunk,nchunk
   integer(8) :: c0,c1,cr
   integer, allocatable :: seed(:)
   integer :: sub(3,6,3),nsub(3)

   call get_command_argument(1,tag)
   nd=10000; nsc=25
   if (command_argument_count().ge.2) then
      call get_command_argument(2,arg); read(arg,*) nd
   end if
   if (command_argument_count().ge.3) then
      call get_command_argument(3,arg); read(arg,*) nsc
   end if
   chunk=0; nchunk=1
   if (command_argument_count().ge.5) then
      call get_command_argument(4,arg); read(arg,*) chunk
      call get_command_argument(5,arg); read(arg,*) nchunk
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
   select case (trim(tag))
   case ('X')
      call run_X()
   case ('C')
      call run_check()
   case default
      call run_t5()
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
   function get_rates(p,S,ax) result(r)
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
   !> First check: dY_ex/dxi and dXi_3/dxi (V_C) at xi=0 against S_Xi rows 4 and 3, analytic (xifun) and real(16) central differences, 100 draws
   subroutine run_check()
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax
      real(QP) :: Sq(5,5),Xp(4),Xm(4),dXd(4,4),dXa(4,4),xi(4),hh,fd(4,2),ref(4,2),ea(2),ef(2),mx(4),dumm(4,4)
      real(WP) :: x0(7)
      type(seld) :: sd
      type(prob) :: pbB,pbC
      integer :: n,k,why,r,nd1
      logical :: ok,ok1,ok2
      n=0; mx=0.0_QP
      do while (n.lt.100)
         call make_draw(trim(tag),dd,Sq,pr,ax,x0,ok,why)
         if (.not.ok) cycle
         n=n+1
         sd%d=dd
         do k=1,4
            do r=1,4
               sd%Sx(r,k)=Sq(ix(r),ix(k))
            end do
         end do
         call build_prob(sd,3,pbB); call build_prob(sd,2,pbC)
         xi=0.0_QP
         ref(:,1)=sd%Sx(4,:); ref(:,2)=sd%Sx(3,:)
         call xifun(pbB,xi,Xp,dXa,.true.,ok1); fd(:,1)=dXa(4,:)
         call xifun(pbC,xi,Xp,dXd,.true.,ok2); fd(:,2)=dXd(3,:)
         do r=1,2
            ea(r)=maxval(abs(fd(:,r)-ref(:,r)))/maxval(abs(ref(:,r)))
         end do
         ! central differences (columns C,Bv; the heat columns enter linearly)
         ef=0.0_QP
         do k=1,4
            hh=1.0e-8_QP*pbB%mv0
            xi=0.0_QP; xi(k)=hh
            call xifun(pbB,xi,Xp,dumm,.false.,ok1); call xifun(pbC,xi,Xm,dumm,.false.,ok2)
            fd(k,1)=Xp(4); fd(k,2)=Xm(3)
            xi=0.0_QP; xi(k)=-hh
            call xifun(pbB,xi,Xp,dumm,.false.,ok1); call xifun(pbC,xi,Xm,dumm,.false.,ok2)
            fd(k,1)=(fd(k,1)-Xp(4))/(2.0_QP*hh); fd(k,2)=(fd(k,2)-Xm(3))/(2.0_QP*hh)
         end do
         do r=1,2
            ef(r)=maxval(abs(fd(:,r)-ref(:,r)))/maxval(abs(ref(:,r)))
         end do
         mx(1)=max(mx(1),ea(1)); mx(2)=max(mx(2),ea(2)); mx(3)=max(mx(3),ef(1)); mx(4)=max(mx(4),ef(2))
      end do
      write(*,'(a,i0,a)') 'FIRST CHECK, set ',n,' draws (V6 data, every ok draw): max over draws of max_k|dXi_row-S_row|_k / max_k|S_row|_k'
      write(*,'(a,es10.2,a,es10.2)') '  dY_ex/dxi (V_B row 4) vs S(4,:): analytic ',real(mx(1),WP),' ; central difference ',real(mx(3),WP)
      write(*,'(a,es10.2,a,es10.2)') '  dXi_3/dxi (V_C row 3) vs S(3,:): analytic ',real(mx(2),WP),' ; central difference ',real(mx(4),WP)
   end subroutine run_check

   !> Median and max of val per bin (bin index b -> decade b+off) printed as n, max, median
   subroutine binstats(nb,off,n,bin,val)
      integer,  intent(in) :: nb,off,n,bin(n)
      real(WP), intent(in) :: val(n)
      real(WP), allocatable :: v(:)
      integer :: b,m,i
      allocate(v(max(n,1)))
      do b=1,nb
         m=0
         do i=1,n
            if (bin(i).eq.b) then
               m=m+1; v(m)=val(i)
            end if
         end do
         if (m.gt.0) then
            call sort_d(m,v(1:m))
            write(*,'(2x,a,i4,i7,2es11.3)') '1e',b+off,m,v(m),0.5_WP*(v((m+1)/2)+v((m+2)/2))
         end if
      end do
   end subroutine binstats

   !> Task N1b: sampling (parallel references), selection (a) R2-violating, (b) every nsc-th keeping, integration of the 4 variants; chunk>0 integrates slice chunk of nchunk and writes a file, chunk<0 reports from the files
   subroutine run_t5()
      type(vdat), allocatable :: dda(:)
      real(QP),   allocatable :: Sqa(:,:,:)
      real(WP),   allocatable :: pS(:),pSB(:),pVF(:)
      integer,    allocatable :: st(:),isel(:)
      type(seld), allocatable :: sa(:),sel(:)
      logical,    allocatable :: vsa(:)
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax
      type(stres) :: res
      type(hdrt) :: hdr
      type(prob) :: pb
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),a2e(4),a2m(4),a1e(4),a1m(4),a2w(4),a2Mq(4,4),Sxq(4,4),Sinv(4,4),eye(4,4),Jref(4),mvq,maq
      real(WP) :: x0(7),gnm,gn2,s(4),sc(4),rc,tolv,t0,t1,t2,wt
      integer :: nused,nscope,nkan,nsel,why,i,k,b,iv,nth,nkeep,u,nsl,f,nrd
      logical :: ok,vs2,fl
      character(len=64) :: fname
      allocate(sel(nd))
      if (chunk.lt.0) then
         nsel=0
         do f=1,nchunk
            write(fname,'(a,a,a,i0,a)') 'res_',trim(tag),'_',f,'.bin'
            open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old')
            read(u) hdr
            read(u) nsl
            do i=1,nsl
               read(u) sel((i-1)*nchunk+f)
               nsel=max(nsel,(i-1)*nchunk+f)
            end do
            close(u)
         end do
         call report(sel,nsel,hdr,0.0_WP,0)
         return
      end if
      allocate(dda(nd),Sqa(5,5,nd),pS(nd),pSB(nd),pVF(nd),st(nd),sa(nd),vsa(nd))
      eye=0.0_QP
      do i=1,4
         eye(i,i)=1.0_QP
      end do
      nused=0; nscope=0; nkan=0
      call system_clock(c0,cr)
      do while (nused.lt.nd)
         call make_draw(trim(tag),dd,Sq,pr,ax,x0,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         nused=nused+1
         dda(nused)=dd; Sqa(:,:,nused)=Sq; pS(nused)=pr%S; pSB(nused)=pr%SB; pVF(nused)=pr%VF
      end do
      !$omp parallel do schedule(dynamic,32) default(shared) private(i,k,b,res,dxe2,dxm2,dxe1,dxm1,wq,Mq,a2e,a2m,a1e,a1m,a2w,a2Mq,Sxq,Sinv,Jref,s,sc,rc,gnm,gn2,mvq,maq)
      do i=1,nused
         st(i)=0; vsa(i)=.false.
         call stab(real(sxi(dda(i)%S),QP),d2r(dda(i)),.false.,res)
         if (res%b) then
            st(i)=1; cycle
         end if
         call refs(dda(i),Sqa(:,:,i),0,30,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnm)
         if (.not.(all(abs(dxe2).lt.hugeWP).and.all(abs(dxm2).lt.hugeWP).and.all(abs(dxe1).lt.hugeWP).and.all(abs(dxm1).lt.hugeWP).and.all(abs(wq).lt.hugeWP))) then
            st(i)=2; cycle
         end if
         do k=1,4
            s(k)=max(abs(real(dxe2(k),WP)),abs(real(dxm2(k),WP)),abs(real(wq(k),WP)),tinyv)
         end do
         call refs(dda(i),Sqa(:,:,i),3,40,a2e,a2m,a1e,a1m,a2w,a2Mq,gn2)
         rc=0.0_WP
         do k=1,4
            rc=max(rc,real(abs(a2e(k)-dxe2(k)),WP)/s(k),real(abs(a2m(k)-dxm2(k)),WP)/s(k))
         end do
         if (rc.gt.1.0e-9_WP) then
            st(i)=3; cycle
         end if
         do k=1,4
            do b=1,4
               Sxq(b,k)=Sqa(ix(b),ix(k),i)
            end do
         end do
         call qp_solve(4,Sxq,eye,4,Sinv)
         Jref=matmul(Sinv,dxe2)
         do k=1,4
            sc(k)=0.0_WP
            do b=1,4
               sc(k)=sc(k)+real(abs(Sinv(k,b)),WP)*s(b)
            end do
         end do
         mvq=real(dda(i)%mv0,QP)+Jref(3)+Jref(4); maq=real(dda(i)%ma0,QP)-Jref(4)
         vsa(i)=(mvq.lt.0.0_QP.or.maq.lt.0.0_QP)
         sa(i)%d=dda(i); sa(i)%Sx=Sxq; sa(i)%dxe2=dxe2; sa(i)%Jref=Jref; sa(i)%s=s; sa(i)%sc=sc
         sa(i)%Sv=pS(i); sa(i)%SBv=pSB(i); sa(i)%VF=pVF(i); sa(i)%n=i
      end do
      !$omp end parallel do
      allocate(isel(nd))
      hdr%nused=nused; hdr%nscope=nscope; hdr%nkan=nkan
      hdr%nunst=0; hdr%nrefbad=0; hdr%nunrel=0; hdr%nrel=0; hdr%nkeep=0; hdr%nR2v=0; hdr%nR2mv=0; hdr%nR2ma=0; hdr%nR2t=0
      nkeep=0; nsel=0
      do i=1,nused
         select case (st(i))
         case (1)
            hdr%nunst=hdr%nunst+1; cycle
         case (2)
            hdr%nrefbad=hdr%nrefbad+1; cycle
         case (3)
            hdr%nunrel=hdr%nunrel+1; cycle
         end select
         hdr%nrel=hdr%nrel+1
         mvq=real(sa(i)%d%mv0,QP)+sa(i)%Jref(3)+sa(i)%Jref(4); maq=real(sa(i)%d%ma0,QP)-sa(i)%Jref(4)
         tolv=1.0e-9_WP*(sa(i)%d%mv0+sa(i)%d%ma0)
         fl=.false.
         if (vsa(i)) then
            hdr%nR2v=hdr%nR2v+1
            if (mvq.lt.0.0_QP) hdr%nR2mv=hdr%nR2mv+1
            if (maq.lt.0.0_QP) hdr%nR2ma=hdr%nR2ma+1
            if (mvq.lt.-real(tolv,QP).or.maq.lt.-real(tolv,QP)) hdr%nR2t=hdr%nR2t+1
            fl=.true.; sa(i)%grp=1
         else
            nkeep=nkeep+1
            if (mod(nkeep,nsc).eq.0) then
               fl=.true.; sa(i)%grp=2
            end if
         end if
         if (fl) then
            nsel=nsel+1; isel(nsel)=i
         end if
      end do
      hdr%nkeep=nkeep
      call system_clock(c1)
      hdr%tsamp=real(c1-c0,WP)/real(cr,WP)
      do i=1,nsel
         sel(i)=sa(isel(i))
         sel(i)%ierr=0; sel(i)%nst=0; sel(i)%nrej=0; sel(i)%tm=0.0_WP; sel(i)%xi=0.0_QP; sel(i)%xf=0.0_QP
      end do
      deallocate(dda,Sqa,sa)
      nth=omp_get_max_threads()
      t0=omp_get_wtime()
      !$omp parallel do schedule(dynamic,1) default(shared) private(i,iv,pb,wt)
      do i=1,nsel
         if (chunk.gt.0.and.mod(i-1,nchunk).ne.chunk-1) cycle
         do iv=1,4
            call build_prob(sel(i),iv,pb)
            wt=omp_get_wtime()
            call radau5(pb,sel(i)%xi(:,iv),sel(i)%xf(iv),sel(i)%nst(iv),sel(i)%nrej(iv),sel(i)%ierr(iv))
            sel(i)%tm(iv)=omp_get_wtime()-wt
         end do
      end do
      !$omp end parallel do
      t2=omp_get_wtime()-t0
      if (chunk.gt.0) then
         write(fname,'(a,a,a,i0,a)') 'res_',trim(tag),'_',chunk,'.bin'
         open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='replace')
         write(u) hdr
         nsl=0
         do i=1,nsel
            if (mod(i-1,nchunk).eq.chunk-1) nsl=nsl+1
         end do
         write(u) nsl
         do i=1,nsel
            if (mod(i-1,nchunk).eq.chunk-1) write(u) sel(i)
         end do
         close(u)
         write(*,'(a,i0,a,i0,a,i0,a,i0,a,f8.1,a,f8.1,a)') 'chunk ',chunk,' of ',nchunk,': integrated ',nsl,' of ',nsel,' selected draws, sampling ',hdr%tsamp,' s, integration wall ',t2,' s'
         return
      end if
      call report(sel,nsel,hdr,t2,nth)
   end subroutine run_t5

   !> Statistics and output of the integrated selection
   subroutine report(sel,nsel,hdr,t2,nth)
      type(seld), intent(inout) :: sel(:)
      integer,    intent(in)    :: nsel,nth
      type(hdrt), intent(in)    :: hdr
      real(WP),   intent(in)    :: t2
      type(prob) :: pb
      real(QP) :: mvq,maq,mg0,dd4(4),Xv(4),dXv(4,4)
      real(WP) :: tolv,lcC
      integer :: i,k,b,iv,g,typ,pat,m,nx,na,nbk,uf
      logical :: ok,kp(4)
      integer, allocatable :: ia(:),ib(:),bn(:),bm(:)
      real(WP), allocatable :: ev(:)
      integer :: nfail(4),nfl(4),nfv(4),cnt(0:7,0:3),cov(4,4),nmv(4,2,2),nma(4,2,2),ntm(4)
      real(WP) :: exi(4,2),sumtm(4),maxe(4,2),maxX(2),sumst(4),maxst(4),sumrej(4),nex(2)
      character(len=24) :: lab
      allocate(ia(nsel+1),ib(nsel+1))
      write(*,'(a,a,a,i0,a,i0,a,i0,a,f8.1,a)') 'SET ',trim(tag),' draws used=',hdr%nused,' skipped(scope)=',hdr%nscope,' skipped(get_state)=',hdr%nkan,' ; sampler+references time ',hdr%tsamp,' s'
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'excluded: V6-unstable (b) = ',hdr%nunst,' ; non-finite reference = ',hdr%nrefbad,' ; truth-unreliable = ',hdr%nunrel,' ; evaluated (stable, reliable) = ',hdr%nrel
      write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') 'R2 violates strict = ',hdr%nR2v,' (m_v<0: ',hdr%nR2mv,' ; m_a<0: ',hdr%nR2ma,') ; tol 1e-9 m_g0 = ',hdr%nR2t,' ; keeping draws = ',hdr%nkeep
      na=0; nbk=0
      do i=1,nsel
         if (sel(i)%grp.eq.1) then
            na=na+1; ia(na)=i
         else
            nbk=nbk+1; ib(nbk)=i
         end if
      end do
      write(*,'(a,i0,a,i0,a,i0,a)') 'integrated: (a) R2-violating = ',na,' ; (b) every ',nsc,'th keeping = ',nbk,' draws x 4 variants'
      if (t2.gt.0.0_WP) write(*,'(a,i0,a,f8.1,a)') 'integration with ',nth,' OpenMP threads: wall ',t2,' s'
      ! per draw results
      open(newunit=uf,file='failed_'//trim(tag)//'.txt',status='replace')
      sumtm=0.0_WP; sumst=0.0_WP; maxst=0.0_WP; sumrej=0.0_WP; nfail=0; nfl=0; nfv=0; ntm=0
      do i=1,nsel
         do iv=1,4
            sumtm(iv)=sumtm(iv)+sel(i)%tm(iv); sumst(iv)=sumst(iv)+real(sel(i)%nst(iv),WP); sumrej(iv)=sumrej(iv)+real(sel(i)%nrej(iv),WP)
            maxst(iv)=max(maxst(iv),real(sel(i)%nst(iv),WP)); ntm(iv)=ntm(iv)+1
            sel(i)%mvq(iv)=real(sel(i)%d%mv0,QP)+sel(i)%xi(3,iv)+sel(i)%xi(4,iv)
            sel(i)%maq(iv)=real(sel(i)%d%ma0,QP)-sel(i)%xi(4,iv)
            if (sel(i)%ierr(iv).ne.0) then
               nfail(iv)=nfail(iv)+1
               if (sel(i)%ierr(iv).eq.4) nfl(iv)=nfl(iv)+1
               if (sel(i)%mvq(iv).lt.0.0_QP.or.sel(i)%maq(iv).lt.0.0_QP) nfv(iv)=nfv(iv)+1
            end if
         end do
      end do
      write(*,'(a)') 'integrator: Radau IIA order 5 real(16), rtol 1e-12, atol 1e-14*(m_v0+m_a0) (masses), 1e-14*T0/|S_kk| (heats); per variant (V_lin V_C V_B V_CB):'
      write(*,'(a,4f10.2)') '  mean time per integration [ms] (one thread) = ',1.0e3_WP*sumtm/real(max(ntm,1),WP)
      write(*,'(a,4f10.1)') '  mean steps (attempts)              = ',sumst/real(max(ntm,1),WP)
      write(*,'(a,4f10.0)') '  max steps                          = ',maxst
      write(*,'(a,4f10.2)') '  mean rejected steps                = ',sumrej/real(max(ntm,1),WP)
      write(*,'(a,4i10)')   '  integrator failures                = ',nfail
      write(*,'(a,4i10)')   '  of which ierr 4 (m_g<1e-8 m_g0, no state at dt) = ',nfl
      write(*,'(a,4i10)')   '  failures with m_v<0 or m_a<0 at the last accepted state = ',nfv
      do iv=1,4
         if (nfail(iv).gt.0) then
            write(*,'(a,i1,a)') '  failed draw numbers variant ',iv,' (first 30 of the list; all in failed_<set>.txt; ierr 1 step limit, 2 step<1e-45, 3 invalid start, 4 m_g<1e-8 m_g0) ; last accepted time, min(m_v,m_a)/m_g0 there :'
            nx=0
            do i=1,nsel
               if (sel(i)%ierr(iv).ne.0) then
                  nx=nx+1
                  write(uf,'(a,i1,a,i0,a,i0,a,i0,a,i0,a,es10.2,es10.2)') 'variant ',iv,' draw ',sel(i)%n,' group ',sel(i)%grp,' ierr ',sel(i)%ierr(iv),' steps ',sel(i)%nst(iv),' x,fr ',real(sel(i)%xf(iv),WP),real(min(sel(i)%mvq(iv),sel(i)%maq(iv))/(real(sel(i)%d%mv0,QP)+real(sel(i)%d%ma0,QP)),WP)
                  if (nx.le.30) write(*,'(4x,a,i0,a,i0,a,i0,a,i0,a,es10.2,es10.2)') 'draw ',sel(i)%n,' group ',sel(i)%grp,' ierr ',sel(i)%ierr(iv),' steps ',sel(i)%nst(iv),' x,fr ',real(sel(i)%xf(iv),WP),real(min(sel(i)%mvq(iv),sel(i)%maq(iv))/(real(sel(i)%d%mv0,QP)+real(sel(i)%d%ma0,QP)),WP)
               end if
            end do
         end if
      end do
      close(uf)
      ! acceptance V_lin vs R2
      maxe=0.0_WP; maxX=0.0_WP; nex=0.0_WP
      do i=1,nsel
         g=sel(i)%grp
         do iv=1,4
            exi(iv,1)=0.0_WP
            if (sel(i)%ierr(iv).ne.0) cycle
            do k=1,4
               exi(iv,1)=max(exi(iv,1),real(abs(sel(i)%xi(k,iv)-sel(i)%Jref(k)),WP)/sel(i)%sc(k))
            end do
            if (iv.eq.1) then
               dd4=matmul(sel(i)%Sx,sel(i)%xi(:,1))-sel(i)%dxe2
               exi(1,2)=0.0_WP
               do k=1,4
                  exi(1,2)=max(exi(1,2),real(abs(dd4(k)),WP)/sel(i)%s(k))
               end do
               maxX(g)=max(maxX(g),exi(1,2))
               if (exi(1,1).gt.1.0e-9_WP.or.exi(1,2).gt.1.0e-9_WP) nex(g)=nex(g)+1.0_WP
            end if
         end do
         maxe(1,g)=max(maxe(1,g),exi(1,1))
      end do
      write(*,'(a)') 'ACCEPTANCE V_lin vs R2 (scale of notes_t4 def. 4; e_xi = max_k|xi-xi_R2|_k/sc_k, e_Xi = max_k|S xi-(Xi_R2-Xi0)|_k/s_k), limit 1e-9:'
      write(*,'(a,2es11.3,a,2es11.3,a,2f6.0)') '  max e_xi (a),(b) = ',maxe(1,1),maxe(1,2),' ; max e_Xi (a),(b) = ',maxX(1),maxX(2),' ; draws above 1e-9 (a),(b) = ',nex
      ! bound counts
      do g=1,2
         if (g.eq.1) then
            nx=na
         else
            nx=nbk
         end if
         nmv=0; nma=0; cnt=0; cov=0
         do b=1,nx
            if (g.eq.1) then
               i=ia(b)
            else
               i=ib(b)
            end if
            tolv=1.0e-9_WP*(sel(i)%d%mv0+sel(i)%d%ma0)
            do iv=1,4
               if (sel(i)%ierr(iv).ne.0.and..not.(sel(i)%mvq(iv).lt.0.0_QP.or.sel(i)%maq(iv).lt.0.0_QP)) cycle
               if (sel(i)%mvq(iv).lt.0.0_QP) nmv(iv,1,g)=nmv(iv,1,g)+1
               if (sel(i)%maq(iv).lt.0.0_QP) nma(iv,1,g)=nma(iv,1,g)+1
               if (sel(i)%mvq(iv).lt.-real(tolv,QP)) nmv(iv,2,g)=nmv(iv,2,g)+1
               if (sel(i)%maq(iv).lt.-real(tolv,QP)) nma(iv,2,g)=nma(iv,2,g)+1
            end do
            ok=.true.
            do iv=1,4
               if (sel(i)%ierr(iv).ne.0.and..not.(sel(i)%mvq(iv).lt.0.0_QP.or.sel(i)%maq(iv).lt.0.0_QP)) ok=.false.
            end do
            if (.not.ok) cycle
            do iv=1,4
               kp(iv)=(sel(i)%mvq(iv).ge.0.0_QP.and.sel(i)%maq(iv).ge.0.0_QP)
            end do
            pat=merge(4,0,kp(2))+merge(2,0,kp(3))+merge(1,0,kp(4))
            mvq=real(sel(i)%d%mv0,QP)+sel(i)%Jref(3)+sel(i)%Jref(4); maq=real(sel(i)%d%ma0,QP)-sel(i)%Jref(4)
            typ=0
            if (mvq.lt.0.0_QP.and.maq.ge.0.0_QP) typ=1
            if (mvq.ge.0.0_QP.and.maq.lt.0.0_QP) typ=2
            if (mvq.lt.0.0_QP.and.maq.lt.0.0_QP) typ=3
            cnt(pat,0)=cnt(pat,0)+1
            if (typ.gt.0) cnt(pat,typ)=cnt(pat,typ)+1
            do iv=1,4
               do k=1,4
                  if (.not.kp(iv).and..not.kp(k)) cov(iv,k)=cov(iv,k)+1
               end do
            end do
         end do
         if (g.eq.1) write(*,'(a,i0,a)') 'GROUP (a): R2 violates; ',na,' draws. Counts per variant (V_lin V_C V_B V_CB), failed runs counted at their last accepted state when a bound is violated there, other failures excluded:'
         if (g.eq.2) write(*,'(a,i0,a)') 'GROUP (b): R2 keeps; ',nbk,' draws. Counts per variant (V_lin V_C V_B V_CB):'
         write(*,'(a,4i8)') '  m_v<0 strict      = ',nmv(:,1,g)
         write(*,'(a,4i8)') '  m_a<0 strict      = ',nma(:,1,g)
         write(*,'(a,4i8)') '  m_v<-1e-9 m_g0    = ',nmv(:,2,g)
         write(*,'(a,4i8)') '  m_a<-1e-9 m_g0    = ',nma(:,2,g)
         write(*,'(a)') '  co-violation matrix (draws where variants i and j both violate a bound, strict; diagonal = violators); rows/cols V_lin V_C V_B V_CB:'
         do iv=1,4
            write(*,'(4x,4i8)') cov(iv,:)
         end do
         write(*,'(a)') '  pattern of variants keeping both bounds (strict): V_C V_B V_CB (K keeps, x violates) ; all / R2 m_v only / R2 m_a only / R2 both'
         do pat=7,0,-1
            lab=merge('K','x',iand(pat,4).ne.0)//' '//merge('K','x',iand(pat,2).ne.0)//' '//merge('K','x',iand(pat,1).ne.0)
            write(*,'(4x,a,4i8)') lab(1:5),cnt(pat,:)
         end do
      end do
      ! item 3: errors of the variants against R2 (transfer scale sc), failed integrations excluded
      do g=1,2
         if (g.eq.1) then
            nx=na
         else
            nx=nbk
         end if
         if (nx.eq.0) cycle
         allocate(ev(nx),bn(nx),bm(nx))
         do iv=2,4
            m=0
            do b=1,nx
               if (g.eq.1) then
                  i=ia(b)
               else
                  i=ib(b)
               end if
               if (sel(i)%ierr(iv).ne.0) cycle
               m=m+1
               ev(m)=0.0_WP
               do k=1,4
                  ev(m)=max(ev(m),real(abs(sel(i)%xi(k,iv)-sel(i)%Jref(k)),WP)/sel(i)%sc(k))
               end do
               lcC=log10(max(abs(sel(i)%d%S(2,2))*sel(i)%d%rC,1.0e-300_WP))
               bn(m)=min(NB3,max(1,int(floor(lcC))+9))
               bm(m)=min(NBY,max(1,int(floor(log10(max(sel(i)%d%Yv0,1.0e-300_WP))))+7))
               if (iv.eq.4) cycle
            end do
            if (m.eq.0) cycle
            if (iv.eq.4) then
               write(*,'(a,i1,a,i0,a)') 'ERROR V_CB group ',g,' per decade of mu_C=|S_CC| r_C : decade, n, max, median  (n=',m,')'
               call binstats(NB3,-9,m,bn,ev)
               write(*,'(a,i1,a)') 'ERROR V_CB group ',g,' per decade of Y_v0 : decade, n, max, median'
               call binstats(NBY,-7,m,bm,ev)
            end if
            call sort_d(m,ev(1:m))
            write(*,'(a,i1,a,i1,a,es11.3,a,es11.3,a,i0)') 'ERROR |xi-xi_R2|/sc variant ',iv,' (2=V_C 3=V_B 4=V_CB) group ',g,' : max ',ev(m),' median ',0.5_WP*(ev((m+1)/2)+ev((m+2)/2)),' n ',m
         end do
         deallocate(ev,bn,bm)
      end do
      ! item 4: the 5 worst R2 violations
      write(*,'(a)') '5 WORST R2 VIOLATIONS: S SB Y_v0 Y^B VF log10mu_C log10mu_Bv | min(m_v,m_a)/m_g0 R2 V_C V_B V_CB (failed runs: last accepted state) | F_C(dt)/(R_v T_g0) R2 V_CB | ierr of V_C V_B V_CB | draw#'
      allocate(ev(max(na,1)))
      do b=1,na
         i=ia(b)
         mvq=real(sel(i)%d%mv0,QP)+sel(i)%Jref(3)+sel(i)%Jref(4); maq=real(sel(i)%d%ma0,QP)-sel(i)%Jref(4)
         ev(b)=real(min(mvq,maq)/(real(sel(i)%d%mv0,QP)+real(sel(i)%d%ma0,QP)),WP)
      end do
      do m=1,min(5,na)
         b=minloc(ev(1:na),dim=1)
         i=ia(b)
         mg0=real(sel(i)%d%mv0,QP)+real(sel(i)%d%ma0,QP)
         call build_prob(sel(i),4,pb)
         call xifun(pb,sel(i)%xi(:,4),Xv,dXv,.false.,ok)
         write(*,'(2x,2es9.2,es10.3,es9.2,f9.5,2f7.2,a,4es10.2,a,2es10.2,a,3i2,a,i0)') sel(i)%Sv,sel(i)%SBv,sel(i)%d%Yv0,sel(i)%d%YB,sel(i)%VF,log10(max(abs(sel(i)%d%S(2,2))*sel(i)%d%rC,1.0e-300_WP)), &
            log10(max(abs(sel(i)%d%S(5,5))*sel(i)%d%rBv,1.0e-300_WP)),' |',ev(b), &
            (real(min(sel(i)%mvq(iv),sel(i)%maq(iv))/mg0,WP),iv=2,4),' |', &
            real((real(sel(i)%d%FC0,QP)-sel(i)%dxe2(3))/(pb%Rv*pb%Tg0),WP),real(-Xv(3)/(pb%Rv*pb%Tg0),WP),' | ierr(C,B,CB) ',sel(i)%ierr(2:4),' | ',sel(i)%n
         ev(b)=huge(1.0_WP)
      end do
   end subroutine report

   !> X set: C off, r_Bv=0; R2 (Sq-based) and R2d (S built from the rounded double S, as cf_closed2 receives it) against cf_closed2
   subroutine run_X()
      type(vdat) :: dd,wd
      type(prm) :: pr
      type(auxt) :: ax
      type(stres) :: res,res2
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),dxd(4),dxmd(4),Sd(5,5),detq
      real(WP) :: x0(7),gnm,Tlm,Tgm,Tl1,Tg1,Ql,Qg,rng,dmax(3),dif(3),a,b,c,dd2,detS,d2,sig,d2w,sigw,lmx,worst(2,12)
      integer :: nused,nscope,nkan,nuns,why,m
      logical :: ok
      nused=0; nscope=0; nkan=0; dmax=0.0_WP; nuns=0; worst=0.0_WP
      do while (nused.lt.nd)
         call make_draw('X',dd,Sq,pr,ax,x0,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         nused=nused+1
         call stab(real(sxi(dd%S),QP),d2r(dd),.false.,res)
         call refs(dd,Sq,0,30,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnm)
         if (res%b.or..not.(all(abs(dxe2).lt.hugeWP).and.all(abs(dxm2).lt.hugeWP))) then
            nuns=nuns+1; nused=nused-1; cycle
         end if
         Sd=real(dd%S,QP)
         call refs(dd,Sd,0,30,dxd,dxmd,dxe1,dxm1,wq,Mq,gnm)
         a=dd%S(3,3); b=dd%S(3,4); c=dd%S(4,3); dd2=dd%S(4,4)
         detq=real(a,QP)*real(dd2,QP)-real(b,QP)*real(c,QP)
         detS=real(detq,WP)
         call cf_closed2(a,b,c,dd2,detS,dd%S(1,1),dd%rT,dd%rBl,dd%rBg,dd%TBl,dd%TBg,dd%Tl0,dd%Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg,d2,sig)
         rng=max(dd%Tl0,dd%Tg0,dd%TBl,dd%TBg)-min(dd%Tl0,dd%Tg0,dd%TBl,dd%TBg)
         dif(1)=max(abs(real(dxe2(1),WP)+dd%Tl0-Tl1),abs(real(dxe2(2),WP)+dd%Tg0-Tg1),abs(real(dxm2(1),WP)+dd%Tl0-Tlm),abs(real(dxm2(2),WP)+dd%Tg0-Tgm))/rng
         dif(2)=max(abs(real(dxd(1),WP)+dd%Tl0-Tl1),abs(real(dxd(2),WP)+dd%Tg0-Tg1),abs(real(dxmd(1),WP)+dd%Tl0-Tlm),abs(real(dxmd(2),WP)+dd%Tg0-Tgm))/rng
         dif(3)=max(abs(real(dxe2(1)-dxd(1),WP)),abs(real(dxe2(2)-dxd(2),WP)),abs(real(dxm2(1)-dxmd(1),WP)),abs(real(dxm2(2)-dxmd(2),WP)))/rng
         do m=1,3
            if (dif(m).gt.dmax(m)) then
               dmax(m)=dif(m)
               if (m.le.2) then
                  call stab(real(sxi(dd%S),QP),d2r(dd),.true.,res2)
                  lmx=maxval(hypot(res2%wr,res2%wi))
                  worst(m,1:12)=[pr%VF,dd%Tl0,dd%Tg0,lmx,d2/(sig*sig),sig,d2,dd%S(1,1),dd%rT,dd%rBl,dd%rBg,dif(m)]
               end if
            end if
         end do
      end do
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'SET X (C off, r_Bv=0) draws used=',nused,' skipped scope=',nscope,' get_state fail=',nkan,' ; V6-unstable/non-finite-reference draws skipped=',nuns
      write(*,'(a)') 'max |T_k-diff| / range(Tl0,Tg0,TBl,TBg), end and mean of both phases (limit 1e-10):'
      write(*,'(a,es11.3,l6)') '  R2  vs cf_closed2 = ',dmax(1),dmax(1).le.1.0e-10_WP
      write(*,'(a,es11.3,l6)') '  R2d vs cf_closed2 = ',dmax(2),dmax(2).le.1.0e-10_WP
      write(*,'(a,es11.3)')    '  R2  vs R2d        = ',dmax(3)
      write(*,'(a)') 'worst draw: VF T_l0 T_g0 max|lam(M)| d2/sig^2 sigma d2 S_TT r_T r_Bl r_Bg diff'
      write(*,'(a,12es11.3)') '  worst R2d vs cf_closed2: ',worst(2,:)
      write(*,'(a,12es11.3)') '  worst R2  vs cf_closed2: ',worst(1,:)
      write(*,'(a,es22.14,a,es22.14)') '  worst R2d draw: VF = ',worst(2,1),' ; 1-VF = ',1.0_WP-worst(2,1)
   end subroutine run_X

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

end program vfc_t5d
