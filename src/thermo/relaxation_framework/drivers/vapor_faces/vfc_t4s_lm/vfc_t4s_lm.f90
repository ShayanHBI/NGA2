!> vfc_t4s_lm (task T4): evaluation methods A, AX, G of the frozen 4x4 step on the adopted stiffness V6 (= V1 + Op3, B_v Fick as V0)
!> Usage: vfc_t4s_lm <P1|E|N|D|K|X|T> [ndraw] [self-check stride]. Routines for the draws, K, kops, stab are copied from drivers/vapor_faces/vfc_stab/vfc_stab.f90;
!> references and candidates from vfc_eval (vfc_mod.f90 here adds AX and the fields mv0,ma0)
program vfc_t4s_lm
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   use cf_tools,                              only: cf_closed2
   use vfc_mod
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
   external :: dgeevx

   real(WP) :: ckS,ckSB,ckpve,ckdp
   integer :: nboil(3)
   character(len=8) :: tag
   character(len=16) :: arg
   integer :: nd,nseed,nsc
   integer, allocatable :: seed(:)
   integer :: sub(3,6,3),nsub(3)

   call get_command_argument(1,tag)
   nd=10000; nsc=1
   if (command_argument_count().ge.2) then
      call get_command_argument(2,arg); read(arg,*) nd
   end if
   if (command_argument_count().ge.3) then
      call get_command_argument(3,arg); read(arg,*) nsc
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
   case ('P1')
      call run_part1()
   case ('X')
      call run_X()
   case ('T')
      call run_time()
   case default
      call run_set()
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

   !> Part 1: draws of set D unstable under V6 or V7: eigenvalues under V6, V6z, V7, V56 and the asymmetry of the (Bl,Bg,C) block
   subroutine run_part1()
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax0,ax5
      type(rts) :: r6,r6z,r56
      type(stres) :: rs6,rs6z,rs7,rs56
      real(QP) :: Sq(5,5),Sqt(5,5),Sx(4,4)
      real(WP) :: x0(7),x5(7),Ka0(6,6),Ka(6,6),Ka5(6,6),Sdt(5,5),FC0,FC5,s3,sV,dchk(3),FT,as6,as56
      integer :: nused,nscope,nkan,why,nu6,nu7,nu6b,nu7b,i,m
      logical :: ok,ok5
      nused=0; nscope=0; nkan=0; nu6=0; nu7=0; nu6b=0; nu7b=0
      do while (nused.lt.nd)
         call make_draw('D',dd,Sq,pr,ax0,x0,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         nused=nused+1
         r6=d2r(dd)
         Sx=real(sxi(dd%S),QP)
         call stab(Sx,r6,.true.,rs6)
         call eval_state(pr,.false.,x0,ax0,Ka0,ok,why)
         Ka=Ka0
         call k6mod(Ka,x0,ax0,pr%pj,FC0)
         Ka=Ka0; FT=ax0%Tl-ax0%Tg
         Ka(3,4)=0.0_WP; Ka(3,2)=Ka(3,2)-FT/(x0(3)*ax0%Tl)
         call kops(Ka,x0,ax0,pr%pj,pr%pl,FC0,.true.,s3,sV,dchk)
         call schur(Ka,Sqt,Sdt)
         call stab(real(sxi(Sdt),QP),r6,.true.,rs7)
         if (rs6%b) nu6=nu6+1
         if (rs7%b) nu7=nu7+1
         if (rs6%c) nu6b=nu6b+1
         if (rs7%c) nu7b=nu7b+1
         if (.not.(rs6%b.or.rs7%b)) cycle
         r6z=r6; r6z%rBv=0.0_WP
         call stab(Sx,r6z,.true.,rs6z)
         call eval_state(pr,.true.,x5,ax5,Ka5,ok5,why)
         as56=-1.0_WP
         rs56%b=.false.; rs56%c=.false.; rs56%wr=0.0_WP; rs56%wi=0.0_WP
         if (ok5) then
            Ka=Ka5; FT=ax5%Tl-ax5%Tg
            Ka(3,4)=0.0_WP; Ka(3,2)=Ka(3,2)-FT/(x5(3)*ax5%Tl)
            FC5=class_FC(x5,pr%pj)
            call kops(Ka,x5,ax5,pr%pj,pr%pl,FC5,.false.,s3,sV,dchk)
            call schur(Ka,Sqt,Sdt)
            r56=get_rates(pr,Sdt,ax5)
            call stab(real(sxi(Sdt),QP),r56,.true.,rs56)
            as56=asym3(sxi(Sdt),ax5%Tl,ax5%Tg)
         end if
         as6=asym3(sxi(dd%S),ax0%Tl,ax0%Tg)
         write(*,'(a,i0,a,l1,a,l1)') 'PART1 draw ',nused,' : unstable(b) under V6 = ',rs6%b,' , under V7 = ',rs7%b
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' VF=',pr%VF,' p_l=',pr%pl,' T_l=',ax0%Tl,' T_g=',ax0%Tg,' Y_v=',pr%Yv
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' m_l=',x0(3),' m_g=',x0(6)+x0(7),' F_C=',dd%FC0,' Y^B=',pr%YB
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' r_T=',dd%rT,' r_C=',dd%rC,' r_TC=',dd%rTC,' r_CT=',dd%rCT
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' r_Bl=',dd%rBl,' r_Bg=',dd%rBg,' r_Bv=',dd%rBv,' dt=',dt
         write(*,'(a)') ' S_Xi V6 (rows/cols Bl,Bg,C,Bv):'
         do i=1,4
            write(*,'(4es24.15)') real(Sx(i,:),WP)
         end do
         write(*,'(a,4(2es12.4,1x),a,l1,a,l1)') ' eig(M) V6  (re,im):',(rs6%wr(m),rs6%wi(m),m=1,4),' (b)=',rs6%b,' (c)=',rs6%c
         write(*,'(a,4(2es12.4,1x),a,l1,a,l1)') ' eig(M) V6z (re,im):',(rs6z%wr(m),rs6z%wi(m),m=1,4),' (b)=',rs6z%b,' (c)=',rs6z%c
         write(*,'(a,4(2es12.4,1x),a,l1,a,l1)') ' eig(M) V7  (re,im):',(rs7%wr(m),rs7%wi(m),m=1,4),' (b)=',rs7%b,' (c)=',rs7%c
         write(*,'(a,4(2es12.4,1x),a,l1,a,l1)') ' eig(M) V56 (re,im):',(rs56%wr(m),rs56%wi(m),m=1,4),' (b)=',rs56%b,' (c)=',rs56%c
         write(*,'(a,es10.2,a,es10.2,a)') ' asymmetry of Wd^-1 S3: V6 (V0 state T_l,T_g) = ',as6,' ; V56 (V5 state) = ',as56,'   (V56 = V5 state + V1 + Op3, V5 rates, B_v on)'
      end do
      write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') 'PART1 SET D draws used=',nused,' skipped(scope)=',nscope,' skipped(get_state)=',nkan,' ; unstable (b): V6=',nu6,' V7=',nu7,' ; unstable (c): V6=',nu6b,' V7=',nu7b
   end subroutine run_part1

   !> Run of one set (E,N,D,K): methods A, AX, G
   subroutine run_set()
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax
      type(stres) :: res
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),a2e(4),a2m(4),a1e(4),a1m(4),a2w(4),a2Mq(4,4),Sxq(4,4),Sinv(4,4),eye(4,4),xi2(4),Jref(4)
      real(WP) :: x0(7),gnm,gn2,s(4),dxe(4,NM),dxm(4,NM),e(NM),eJ(NM),e2v,fl1,Sxd(4,4),rj(4),sc(4),lmax,lmin,ratio,thr,rc,mvE,maE,tolv,r,t0,t1
      real(WP) :: maxe(NM),maxeJ(NM),maxrat(NM),maxe2(NM),rcmax,flmax,sumfl
      real(WP) :: emb1(NM,NB1),emb2(NM,NB2),flb1(NB1),flb2(NB2)
      integer :: nused,nscope,nkan,nunst,nrefbad,nunrel,nrel,n2,i,k,m,b,b1,b2,why,nb1c(NB1),nb2c(NB2),nunrb(NB1)
      integer :: nviol1(NM),nviol2(NM),nnan(NM),nvb(NM,2),nR2v(2),nR2mv,nR2ma,nself
      real(WP) :: stv(4,2),lc
      logical :: ok,nanf,vs,vt,vs2,vt2,rel
      integer(8) :: c0,c1,cr
      real(WP), allocatable :: eAXa(:),recs(:,:)
      real(WP) :: wY(NBY),emb1x(NM,NB1,2),emb2x(NM,NB2,2),maxek(NM,2),wS(NBS),wM(NB3),top(14,5),topv(5),fr2,lcC,lcB,lcT
      integer :: nYc(NBY),nYv(NBY),bY,nb1x(NB1,2),nb2x(NB2,2),nS(NBS),nSv(NBS),nMc(NB3),nMv(NB3),k2,bS,b3,nev(2),jj,tt
      allocate(eAXa(nd),recs(9,nd))
      emb1x=0.0_WP; emb2x=0.0_WP; maxek=0.0_WP; nb1x=0; nb2x=0; nS=0; nSv=0; nMc=0; nMv=0; wS=hugeWP; wM=hugeWP; wY=hugeWP; nYc=0; nYv=0; top=0.0_WP; topv=hugeWP; nev=0
      nused=0; nscope=0; nkan=0; nunst=0; nrefbad=0; nunrel=0; nrel=0; n2=0; nself=0
      maxe=0.0_WP; maxeJ=0.0_WP; maxrat=0.0_WP; maxe2=0.0_WP; rcmax=0.0_WP; flmax=0.0_WP
      emb1=0.0_WP; emb2=0.0_WP; flb1=0.0_WP; flb2=0.0_WP; nb1c=0; nb2c=0; nunrb=0
      nviol1=0; nviol2=0; nnan=0; nvb=0; nR2v=0; nR2mv=0; nR2ma=0
      stv(:,1)=hugeWP; stv(:,2)=-hugeWP
      eye=0.0_QP
      do i=1,4
         eye(i,i)=1.0_QP
      end do
      call system_clock(c0,cr)
      do while (nused.lt.nd)
         call make_draw(trim(tag),dd,Sq,pr,ax,x0,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         nused=nused+1
         ! V6 stability test (b) on the double S_Xi; unstable draws are excluded
         call stab(real(sxi(dd%S),QP),d2r(dd),.true.,res)
         if (res%b) then
            nunst=nunst+1; cycle
         end if
         call refs(dd,Sq,0,30,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnm)
         if (.not.(all(abs(dxe2).lt.hugeWP).and.all(abs(dxm2).lt.hugeWP).and.all(abs(dxe1).lt.hugeWP).and.all(abs(dxm1).lt.hugeWP).and.all(abs(wq).lt.hugeWP))) then
            nrefbad=nrefbad+1; cycle
         end if
         do i=1,4
            s(i)=max(abs(real(dxe2(i),WP)),abs(real(dxm2(i),WP)),abs(real(wq(i),WP)),tinyv)
         end do
         ! Truth self-check (3 more halvings, Taylor order 40) every nsc-th reference draw
         rel=.true.
         if (mod(nused,nsc).eq.0) then
            call refs(dd,Sq,3,40,a2e,a2m,a1e,a1m,a2w,a2Mq,gn2)
            nself=nself+1
            rc=0.0_WP
            do i=1,4
               rc=max(rc,real(abs(a2e(i)-dxe2(i)),WP)/s(i),real(abs(a2m(i)-dxm2(i)),WP)/s(i))
            end do
            if (rc.gt.1.0e-9_WP) rel=.false.
            if (rel) rcmax=max(rcmax,rc)
         end if
         lmax=maxval(hypot(res%wr,res%wi)); lmin=minval(res%wr)
         b1=min(NB1,max(1,int(floor(log10(max(lmax,1.0e-300_WP))))+9))
         if (.not.rel) then
            nunrel=nunrel+1; nunrb(b1)=nunrb(b1)+1; cycle
         end if
         nrel=nrel+1
         call cand_A(dd,.false.,.false.,dxe(:,1),dxm(:,1))
         call cand_AX(dd,dxe(:,2),dxm(:,2))
         call cand_G(dd,dxe(:,3),dxm(:,3))
         fl1=0.0_WP
         do i=1,4
            fl1=max(fl1,real(abs(dxe1(i)-dxe2(i)),WP)/s(i),real(abs(dxm1(i)-dxm2(i)),WP)/s(i))
         end do
         flmax=max(flmax,fl1)
         ! S_Xi^-1 in real(16) and the real(16) transfers of R2, double S_Xi for the methods
         do k=1,4
            do b=1,4
               Sxq(b,k)=Sq(ix(b),ix(k)); Sxd(b,k)=dd%S(ix(b),ix(k))
            end do
         end do
         call qp_solve(4,Sxq,eye,4,Sinv)
         Jref=matmul(Sinv,dxe2)
         do i=1,4
            sc(i)=0.0_WP
            do k=1,4
               sc(i)=sc(i)+real(abs(Sinv(i,k)),WP)*s(k)
            end do
         end do
         tolv=1.0e-9_WP*(dd%mv0+dd%ma0)
         xi2=Jref
         mvE=real(real(dd%mv0,QP)+xi2(3)+xi2(4),WP); maE=real(real(dd%ma0,QP)-xi2(4),WP)
         vs2=(mvE.lt.0.0_WP.or.maE.lt.0.0_WP); vt2=(mvE.lt.-tolv.or.maE.lt.-tolv)
         fr2=min(mvE,maE)/(dd%mv0+dd%ma0)
         lcC=log10(max(abs(dd%S(2,2))*dd%rC,1.0e-300_WP)); lcB=log10(max(abs(dd%S(5,5))*dd%rBv,1.0e-300_WP)); lcT=log10(max(abs(dd%S(1,1))*dd%rT,1.0e-300_WP))
         bS=min(NBS,max(1,int(floor(pr%lS))+5)); b3=min(NB3,max(1,int(floor(lcC))+9))
         bY=min(NBY,max(1,int(floor(log10(max(pr%Yv,1.0e-300_WP))))+7)); nYc(bY)=nYc(bY)+1; wY(bY)=min(wY(bY),fr2)
         nS(bS)=nS(bS)+1; nMc(b3)=nMc(b3)+1; wS(bS)=min(wS(bS),fr2); wM(b3)=min(wM(b3),fr2)
         k2=1
         if (vs2) then
            k2=2; nYv(bY)=nYv(bY)+1; nSv(bS)=nSv(bS)+1; nMv(b3)=nMv(b3)+1
            if (fr2.lt.topv(5)) then
               topv(5)=fr2; top(:,5)=[pr%S,pr%SB,pr%Yv,pr%YB,pr%VF,ax%Tl,ax%Tg,ax%pg,lcC,lcB,lcT,log10(max(lmax,1.0e-300_WP)),fr2,real(nused,WP)]
               do jj=5,2,-1
                  if (topv(jj).lt.topv(jj-1)) then
                     call swap(topv(jj),topv(jj-1))
                     do tt=1,14
                        call swap(top(tt,jj),top(tt,jj-1))
                     end do
                  end if
               end do
            end if
         end if
         nev(k2)=nev(k2)+1
         if (vs2) then
            nR2v(1)=nR2v(1)+1
            if (mvE.lt.0.0_WP) nR2mv=nR2mv+1
            if (maE.lt.0.0_WP) nR2ma=nR2ma+1
            lc=log10(max(abs(dd%S(2,2))*dd%rC,1.0e-300_WP))
            stv(1,1)=min(stv(1,1),dd%Yv0); stv(1,2)=max(stv(1,2),dd%Yv0)
            stv(2,1)=min(stv(2,1),dd%YB); stv(2,2)=max(stv(2,2),dd%YB)
            stv(3,1)=min(stv(3,1),lc); stv(3,2)=max(stv(3,2),lc)
            lc=log10(max(abs(dd%S(5,5))*dd%rBv,1.0e-300_WP))
            stv(4,1)=min(stv(4,1),lc); stv(4,2)=max(stv(4,2),lc)
         end if
         if (vt2) nR2v(2)=nR2v(2)+1
         ratio=max(lmin,1.0e-20_WP*lmax)/max(lmax,1.0e-300_WP)
         b2=min(NB2,max(1,int(floor(log10(ratio)))+21))
         thr=max(1.0e-8_WP,10.0_WP*fl1)
         if (lmin.ge.1.0e3_WP) n2=n2+1
         do m=1,NM
            nanf=any(.not.(abs(dxe(:,m)).le.hugeWP)).or.any(.not.(abs(dxm(:,m)).le.hugeWP))
            if (nanf) then
               nnan(m)=nnan(m)+1; cycle
            end if
            e(m)=0.0_WP
            do i=1,4
               e(m)=max(e(m),real(abs(real(dxe(i,m),QP)-dxe2(i)),WP)/s(i),real(abs(real(dxm(i,m),QP)-dxm2(i)),WP)/s(i))
            end do
            call dp_solve(4,Sxd,dxe(:,m),rj)
            eJ(m)=0.0_WP
            do i=1,4
               eJ(m)=max(eJ(m),real(abs(real(rj(i),QP)-Jref(i)),WP)/sc(i))
            end do
            maxe(m)=max(maxe(m),e(m)); maxeJ(m)=max(maxeJ(m),eJ(m)); maxrat(m)=max(maxrat(m),e(m)/thr)
            if (e(m).gt.thr) nviol1(m)=nviol1(m)+1
            emb1(m,b1)=max(emb1(m,b1),e(m)); emb2(m,b2)=max(emb2(m,b2),e(m))
            emb1x(m,b1,k2)=max(emb1x(m,b1,k2),e(m)); emb2x(m,b2,k2)=max(emb2x(m,b2,k2),e(m)); maxek(m,k2)=max(maxek(m,k2),e(m))
            if (lmin.ge.1.0e3_WP) then
               e2v=0.0_WP
               do i=1,4
                  e2v=max(e2v,real(abs(real(dxe(i,m),QP)-wq(i)),WP)/s(i))
               end do
               maxe2(m)=max(maxe2(m),e2v)
               if (e2v.gt.1.0e-10_WP) nviol2(m)=nviol2(m)+1
            end if
            mvE=dd%mv0+rj(3)+rj(4); maE=dd%ma0-rj(4)
            vs=(mvE.lt.0.0_WP.or.maE.lt.0.0_WP); vt=(mvE.lt.-tolv.or.maE.lt.-tolv)
            if (vs.and..not.vs2) nvb(m,1)=nvb(m,1)+1
            if (vt.and..not.vt2) nvb(m,2)=nvb(m,2)+1
         end do
         nb1c(b1)=nb1c(b1)+1; nb2c(b2)=nb2c(b2)+1; nb1x(b1,k2)=nb1x(b1,k2)+1; nb2x(b2,k2)=nb2x(b2,k2)+1
         flb1(b1)=max(flb1(b1),fl1); flb2(b2)=max(flb2(b2),fl1)
         eAXa(nrel)=e(2)
         recs(:,nrel)=[pr%VF,pr%Yv,lmax,lmin,fl1,abs(dd%S(2,2))*dd%rC,abs(dd%S(5,5))*dd%rBv,abs(dd%S(1,1))*dd%rT,real(nused,WP)]
      end do
      call system_clock(c1)
      t1=real(c1-c0,WP)/real(cr,WP)
      write(*,'(a,a,a,i0,a,i0,a,i0,a,f8.1,a)') 'SET ',trim(tag),' draws used=',nused,' skipped(scope)=',nscope,' skipped(get_state)=',nkan,' ; time ',t1,' s'
      write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') 'excluded: V6-unstable (b) = ',nunst,' ; non-finite reference = ',nrefbad,' ; truth-unreliable (self-check>1e-9 of scale) = ',nunrel,' ; evaluated (stable, reliable) = ',nrel,' ; self-checked draws = ',nself
      write(*,'(a,es10.2,a,es10.2)') 'max self-check difference over reliable checked draws = ',rcmax,' ; max floor |R1-R2| scaled = ',flmax
      write(*,'(a,i0)') 'draws with min Re(lam(M)) >= 1e3 (criterion 2) = ',n2
      write(*,'(a)') 'method  max e_Xi   max e_J   max e/thr  viol(1)  viol(2)   max e2    NaN  viol(3) strict/tol   pass(1) pass(2) pass(3) pass(4)'
      do m=1,NM
         write(*,'(2x,a4,3es11.3,i8,i9,es11.3,i6,2i8,4l8)') mname(m),maxe(m),maxeJ(m),maxrat(m),nviol1(m),nviol2(m),maxe2(m),nnan(m),nvb(m,1),nvb(m,2),nviol1(m).eq.0,nviol2(m).eq.0,(nvb(m,1).eq.0),nnan(m).eq.0
      end do
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'R2 (truth) violates bounds: strict = ',nR2v(1),' (m_v<0: ',nR2mv,' ; m_a<0: ',nR2ma,') ; with tol 1e-9 m_g0 = ',nR2v(2)
      if (nR2v(1).gt.0) write(*,'(a,2es10.2,a,2es10.2,a,2f8.2,a,2f8.2)') 'R2-violating draws: Y_v0 min,max = ',stv(1,:),' ; Y^B min,max = ',stv(2,:),' ; log10 mu_C min,max = ',stv(3,:),' ; log10 mu_Bv min,max = ',stv(4,:)
      write(*,'(a)') 'max e_Xi per decade of max|lam(M)| (dgeevx): decade, n, floor, A, AX, G, truth-unreliable n'
      do b=1,NB1
         if (nb1c(b).gt.0.or.nunrb(b).gt.0) write(*,'(2x,a,i4,i7,4es10.2,i7)') '1e',b-9,nb1c(b),flb1(b),emb1(:,b),nunrb(b)
      end do
      write(*,'(a)') 'max e_Xi per decade of min Re(lam)/max|lam| (floored at 1e-20): decade, n, floor, A, AX, G'
      do b=1,NB2
         if (nb2c(b).gt.0) write(*,'(2x,a,i4,i7,4es10.2)') '1e',b-21,nb2c(b),flb2(b),emb2(:,b)
      end do
      call worst3(nrel,eAXa,recs)
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'SAMPLER: skipped boiling p_v^e>=p_g = ',nboil(1),' ; skipped S*p_v^e or S^B*p_v^e >= p_g = ',nboil(2),' ; liquid outside NASG domain rho_l>=1/b = ',nboil(3),' ; evaluated draws keeping bounds = ',nev(1)
      write(*,'(a,es10.2,a,es10.2,a,es10.2)') 'self-check max |p_v/p_v^e/S-1| = ',ckS,' ; max |p_v^B/p_v^e/S^B-1| = ',ckSB,' ; max rel. change of p_v^e between trial Y_v=0.01 and the rebuilt state = ',ckdp
      write(*,'(a,i0,a,i0,a,i0)') 'R2 bound counts (evaluated draws): violating = ',nev(2),' ; keeping = ',nev(1),' ; of the violating draws m_v<0: ',nR2mv
      write(*,'(a)') 'R2 bounds per decade of S (bins -4..0.7): decade, n draws, n R2-violating, worst min(m_v,m_a)/(m_v0+m_a0)'
      do b=1,NBS
         if (nS(b).gt.0) write(*,'(2x,a,i3,2i8,es12.3)') '1e',b-5,nS(b),nSv(b),wS(b)
      end do
      write(*,'(a)') 'R2 bounds per decade of Y_v (first bin includes Y_v<1e-6): decade, n draws, n R2-violating, worst min(m_v,m_a)/(m_v0+m_a0)'
      do b=1,NBY
         if (nYc(b).gt.0) write(*,'(2x,a,i3,2i8,es12.3)') '1e',b-7,nYc(b),nYv(b),wY(b)
      end do
      write(*,'(a)') 'R2 bounds per decade of mu_C (|S_CC| r_C; bins clamp: first <=1e-8 incl. r_C=0, last >=1e15): decade, n draws, n R2-violating, worst min(m_v,m_a)/(m_v0+m_a0)'
      do b=1,NB3
         if (nMc(b).gt.0) write(*,'(2x,a,i4,2i8,es12.3)') '1e',b-9,nMc(b),nMv(b),wM(b)
      end do
      write(*,'(a,3es11.3,a,3es11.3)') 'max e_Xi on R2 bound-keeping draws (A,AX,G) = ',maxek(:,1),' ; on R2 bound-violating draws (A,AX,G) = ',maxek(:,2)
      do k2=1,2
         if (k2.eq.1) write(*,'(a)') 'KEEP draws (R2 keeps bounds): max e_Xi per decade of max|lam(M)|: decade, n, A, AX, G'
         if (k2.eq.2) write(*,'(a)') 'VIOLATING draws (R2 violates bounds): max e_Xi per decade of max|lam(M)|: decade, n, A, AX, G'
         do b=1,NB1
            if (nb1x(b,k2).gt.0) write(*,'(2x,a,i4,i7,3es10.2)') '1e',b-9,nb1x(b,k2),emb1x(:,b,k2)
         end do
         if (k2.eq.1) write(*,'(a)') 'KEEP draws: max e_Xi per decade of min Re(lam)/max|lam|: decade, n, A, AX, G'
         if (k2.eq.2) write(*,'(a)') 'VIOLATING draws: max e_Xi per decade of min Re(lam)/max|lam|: decade, n, A, AX, G'
         do b=1,NB2
            if (nb2x(b,k2).gt.0) write(*,'(2x,a,i4,i7,3es10.2)') '1e',b-21,nb2x(b,k2),emb2x(:,b,k2)
         end do
      end do
      write(*,'(a)') '5 worst R2-violating draws: S SB Yv YB VF Tl Tg pg log10mu_C log10mu_Bv log10mu_T log10max|lam| min(mv,ma)/(mv0+ma0) draw#'
      do jj=1,5
         if (topv(jj).lt.hugeWP) write(*,'(2x,13es10.2,f9.0)') top(1:13,jj),top(14,jj)
      end do
   end subroutine run_set

   subroutine worst3(n,ea,recs)
      integer,  intent(in) :: n
      real(WP), intent(in) :: ea(n),recs(9,n)
      integer :: i,j,idx(3)
      real(WP) :: best(3)
      best=-1.0_WP; idx=0
      do i=1,n
         if (ea(i).gt.best(3)) then
            best(3)=ea(i); idx(3)=i
            do j=3,2,-1
               if (best(j).gt.best(j-1)) then
                  call swap(best(j),best(j-1)); call swapi(idx(j),idx(j-1))
               end if
            end do
         end if
      end do
      write(*,'(a)') 'worst 3 draws of AX: e_Xi | VF Yv max|lam| minRe(lam) floor mu_C mu_Bv mu_T draw#'
      do j=1,3
         if (idx(j).gt.0) write(*,'(2x,es10.2,a,9es10.2)') best(j),' |',recs(:,idx(j))
      end do
   end subroutine worst3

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

   !> X set: C off and r_Bv=0, T rows of A, AX, G, R2 against cf_closed2
   subroutine run_X()
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax
      type(stres) :: res
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),detq
      real(WP) :: x0(7),gnm,dxe(4,3),dxm(4,3),Tlm,Tgm,Tl1,Tg1,Ql,Qg,rng,dmax(4),dif,a,b,c,dd2,detS
      integer :: nused,nscope,nkan,m,nuns,why
      logical :: ok
      character(len=4), parameter :: xn(4)=['A   ','AX  ','G   ','R2  ']
      nused=0; nscope=0; nkan=0; dmax=0.0_WP; nuns=0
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
         call cand_A(dd,.false.,.false.,dxe(:,1),dxm(:,1))
         call cand_AX(dd,dxe(:,2),dxm(:,2))
         call cand_G(dd,dxe(:,3),dxm(:,3))
         a=dd%S(3,3); b=dd%S(3,4); c=dd%S(4,3); dd2=dd%S(4,4)
         detq=real(a,QP)*real(dd2,QP)-real(b,QP)*real(c,QP)
         detS=real(detq,WP)
         call cf_closed2(a,b,c,dd2,detS,dd%S(1,1),dd%rT,dd%rBl,dd%rBg,dd%TBl,dd%TBg,dd%Tl0,dd%Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
         rng=max(dd%Tl0,dd%Tg0,dd%TBl,dd%TBg)-min(dd%Tl0,dd%Tg0,dd%TBl,dd%TBg)
         do m=1,4
            if (m.le.3) then
               dif=max(abs(dd%Tl0+dxe(1,m)-Tl1),abs(dd%Tg0+dxe(2,m)-Tg1),abs(dd%Tl0+dxm(1,m)-Tlm),abs(dd%Tg0+dxm(2,m)-Tgm))/rng
            else
               dif=max(abs(real(dxe2(1),WP)+dd%Tl0-Tl1),abs(real(dxe2(2),WP)+dd%Tg0-Tg1),abs(real(dxm2(1),WP)+dd%Tl0-Tlm),abs(real(dxm2(2),WP)+dd%Tg0-Tgm))/rng
            end if
            dmax(m)=max(dmax(m),dif)
         end do
      end do
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'SET X (C off, r_Bv=0) draws used=',nused,' skipped scope=',nscope,' get_state fail=',nkan,' ; V6-unstable/non-finite-reference draws skipped=',nuns
      write(*,'(a,i0,a,i0,a,i0,a,es10.2)') 'SAMPLER: skipped boiling = ',nboil(1),' ; skipped S*p_v^e>=p_g = ',nboil(2),' ; domain = ',nboil(3),' ; self-check max |p_v/p_v^e/S-1| = ',ckS
      write(*,'(a)') 'max |T_k-diff| / range(Tl0,Tg0,TBl,TBg) vs cf_closed2, end and mean of both phases: pass <=1e-10'
      do m=1,4
         write(*,'(2x,a4,es12.3,l6)') xn(m),dmax(m),dmax(m).le.1.0e-10_WP
      end do
   end subroutine run_X

   !> Timing per call (loop 1e5): A, AX, G, cf_closed2
   subroutine run_time()
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax
      real(QP) :: Sq(5,5)
      real(WP) :: x0(7),dxe(4),dxm(4),sink,Tlm,Tgm,Tl1,Tg1,Ql,Qg,a,b,c,dd2,detS
      integer :: k,why,nrun
      logical :: ok
      integer(8) :: c0,c1,cr
      do
         call make_draw('E',dd,Sq,pr,ax,x0,ok,why)
         if (ok.and.dd%rC.gt.0.0_WP.and.dd%rBl.gt.0.0_WP.and.dd%rBg.gt.0.0_WP.and.dd%rBv.gt.0.0_WP) exit
      end do
      nrun=100000; sink=0.0_WP
      call system_clock(c0,cr)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cand_A(dd,.false.,.false.,dxe,dxm); sink=sink+dxe(1)+dxm(2)
      end do
      call system_clock(c1); write(*,'(a,f10.1,a)') 'time per call A  = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns'
      call system_clock(c0)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cand_AX(dd,dxe,dxm); sink=sink+dxe(1)+dxm(2)
      end do
      call system_clock(c1); write(*,'(a,f10.1,a)') 'time per call AX = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns'
      call system_clock(c0)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cand_G(dd,dxe,dxm); sink=sink+dxe(1)+dxm(2)
      end do
      call system_clock(c1); write(*,'(a,f10.1,a)') 'time per call G  = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns'
      a=dd%S(3,3); b=dd%S(3,4); c=dd%S(4,3); dd2=dd%S(4,4); detS=a*dd2-b*c
      call system_clock(c0)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cf_closed2(a,b,c,dd2,detS,dd%S(1,1),dd%rT,dd%rBl,dd%rBg,dd%TBl,dd%TBg,dd%Tl0,dd%Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg); sink=sink+Tl1+Tgm
      end do
      call system_clock(c1); write(*,'(a,f10.1,a,es10.2)') 'time per call cf_closed2 = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns ; sink ',sink
   end subroutine run_time

end program vfc_t4s_lm
