!> vfc_stab: which entries make the frozen 4x4 system M=dt*S_Xi*L_Xi unstable (variants V0,V1,V3,V13,V4,V5 on the same draws)
!> Usage: vfc_stab <E|N|D|K> [ndraw]. EOS setup, draws, kan, forces: drivers/vapor_faces/vfc_eval/test_vfc_eval.f90 (same RNG stream)
program vfc_stab
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   implicit none

   integer,  parameter :: QP=selected_real_kind(30)
   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP,dt=1.0_WP
   integer,  parameter :: NV=11,NC=14
   integer,  parameter :: ix(4)=[3,4,2,5]
   character(len=4), parameter :: vname(NV)=['V0  ','V1  ','V3  ','V13 ','V4  ','V5  ','V6  ','V6z ','V7  ','V56z','V57 ']
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rl
   type :: auxt
      real(WP) :: pl,pg,Tl,Tg,vl,el,sl,vbar,sbar,epsB,dmu,Yv,mg,mu,hB,Dh
   end type auxt
   !> Random parameters of one draw
   type :: prm
      real(WP) :: VF,pl,pj,Tl,Tg,Yv,YB,dTh,dTBl,dTBg,mT,mBl,mBg,mBv,ratio,kap,u3,u4,u5
      logical  :: Pof,Cof
   end type prm
   !> Plane and face rates
   type :: rts
      real(WP) :: rT,rC,rCT,rTC,rBl,rBg,rBv
   end type rts
   !> Result of the three stability tests (a) det S_Xi<0, (b) Routh-Hurwitz unstable, (c) dgeevx unstable
   type :: stres
      logical  :: a,b,c,cplx
      integer  :: nz
      real(WP) :: wr(4),wi(4),zdev
   end type stres
   type :: dmp
      type(prm)  :: p
      type(rts)  :: r
      real(WP) :: Tl,Tg,ml,mg,FC,S0(4,4),S1(4,4),wr0(4),wi0(4),wr1(4),wi1(4),asym
   end type dmp
   external :: dgeevx
   !> Bins: groups |Tl-Tg|, log10 VF, log10(1-VF), log10 Yv, log10 Cvl/Cvg; dump of the first 5 unstable V0 draws of set E
   integer, parameter :: gnb(5)=[5,5,5,4,19]
   integer :: gn(5,19),gu(5,19,2),ndump
   type(dmp) :: dm(5),dm2(3,2)
   real(WP) :: sz3(2),szV(2),dck(3,2)
   integer :: nd2(2),b2nT(5),b2uT(2,5),b2nY(4),b2uY(2,4)

   character(len=8) :: tag
   character(len=16) :: arg
   integer :: nd,nseed
   integer, allocatable :: seed(:)
   integer :: sub(3,6,3),nsub(3)

   call get_command_argument(1,tag)
   nd=10000
   if (command_argument_count().ge.2) then
      call get_command_argument(2,arg); read(arg,*) nd
   end if
   call random_seed(size=nseed)
   allocate(seed(nseed)); seed=20261221
   call random_seed(put=seed)
   call gas%initialize(gamma=[1.4963_WP,1.1_WP],cv=[929.06_WP,1623.38_WP],q=[2.1442e6_WP,0.0_WP],qp=[1.9413e4_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.05183_WP,pinf=5.9319e7_WP,b=0.0_WP,cv=3821.2_WP,q=-1.1711e6_WP,qp=0.0_WP,name='liquid')
   liq%brhomax=1.0e10_WP
   call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
   rl%model=Prelax
   rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   rl%relax_near_pure=.true.
   call init_subsets()
   call run_set()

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
         p%Yv=lunif(-4.0_WP,-3.0_WP); p%YB=lunif(-2.0_WP,log10(0.5_WP))
      else
         p%Yv=lunif(-4.0_WP,log10(0.95_WP)); p%YB=lunif(-4.0_WP,log10(0.95_WP))
      end if
      p%dTh=unif(-20.0_WP,20.0_WP)
   end subroutine draw_state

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

   !> Relation T=B_g-B_l on row C: |K(3,2)-(K(3,5)-K(3,4))|/max|K(3,:)|
   real(WP) function relrow(K)
      real(WP), intent(in) :: K(6,6)
      relrow=abs(K(3,2)-(K(3,5)-K(3,4)))/maxval(abs(K(3,:)))
   end function relrow

   subroutine tally(cnt,res)
      integer,     intent(inout) :: cnt(NC)
      type(stres), intent(in)    :: res
      cnt(1)=cnt(1)+1
      if (res%a) cnt(2)=cnt(2)+1
      if (res%b) cnt(3)=cnt(3)+1
      if (res%c) cnt(4)=cnt(4)+1
      if (res%a.and.res%b) cnt(5)=cnt(5)+1
      if (res%a.and.res%c) cnt(6)=cnt(6)+1
      if (res%b.and.res%c) cnt(7)=cnt(7)+1
      if (res%a.and.res%b.and.res%c) cnt(8)=cnt(8)+1
      if (res%b.and..not.res%a) cnt(9)=cnt(9)+1
      if (res%a.and..not.res%b) cnt(10)=cnt(10)+1
      if (res%c.and..not.res%b) cnt(11)=cnt(11)+1
      if (res%b.and..not.res%c) cnt(12)=cnt(12)+1
      if (res%cplx) cnt(13)=cnt(13)+1
      if (res%nz.gt.0) cnt(14)=cnt(14)+1
   end subroutine tally

   !> Run of one set
   subroutine run_set()
      type(prm) :: pr
      type(rts) :: r0,r1,r3,r13,r4,r5,rr(NV)
      type(auxt) :: ax0,ax5
      type(stres) :: res(NV),resq
      real(WP) :: x0(7),x5(7),Ka0(6,6),Ka1(6,6),Ka5(6,6),S0(5,5),S1(5,5),S5(5,5),Sd(5,5,NV),FT
      real(QP) :: Sq0(5,5),Sq1(5,5),Sq5(5,5),Sx(4,4,NV)
      integer :: cnt(NC,NV),nused,nscope,nkan,n5skip,why,v,i,j,b
      integer :: ncq,nzbad,nz0b(NV),nc0draw(NV)
      real(WP) :: relmax(3),zmax(NV),dT5max,dTb,t0,t1,FC
      logical :: ok,ok5
      integer(8) :: c0,c1,cr
      ! bins: groups 1 |Tl-Tg|, 2 log10 VF, 3 log10(1-VF), 4 log10 Yv, 5 log10 Cvl/Cvg
      real(WP) :: cvr
      real(WP) :: Ka6(6,6),Ka56(6,6),Sdt(5,5),FC0,FC5,s3,sV,dchk(3),FT5
      real(QP) :: Sqt(5,5)
      integer :: k2

      cnt=0; nused=0; nscope=0; nkan=0; n5skip=0; ndump=0; ncq=0; nzbad=0; nz0b=0; nc0draw=0
      relmax=0.0_WP; zmax=0.0_WP; dT5max=0.0_WP
      nd2=0; b2nT=0; b2uT=0; b2nY=0; b2uY=0; sz3=0.0_WP; szV=0.0_WP; dck=0.0_WP
      gn=0; gu=0
      call system_clock(c0,cr)
      do while (nused.lt.nd)
         call draw_state(trim(tag),pr)
         call eval_state(pr,.false.,x0,ax0,Ka0,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         call draw_rates(trim(tag),pr)
         nused=nused+1
         ! V1: fixed-direction stiffness in row C
         Ka1=Ka0
         FT=ax0%Tl-ax0%Tg
         Ka1(3,4)=0.0_WP
         Ka1(3,2)=Ka1(3,2)-FT/(x0(3)*ax0%Tl)
         relmax(1)=max(relmax(1),relrow(Ka0)); relmax(2)=max(relmax(2),relrow(Ka1))
         call schur(Ka0,Sq0,S0)
         call schur(Ka1,Sq1,S1)
         r0=get_rates(pr,S0,ax0)
         r1=get_rates(pr,S1,ax0)
         r3=r0; r3%rBv=0.0_WP
         r13=r1; r13%rBv=0.0_WP
         r4=r0; r4%rC=0.0_WP; r4%rTC=0.0_WP; r4%rCT=0.0_WP
         ! V5: liquid at T_l=T_g
         call eval_state(pr,.true.,x5,ax5,Ka5,ok5,why)
         if (ok5) then
            relmax(3)=max(relmax(3),relrow(Ka5))
            call schur(Ka5,Sq5,S5)
            r5=get_rates(pr,S5,ax5)
            dT5max=max(dT5max,abs(ax5%Tl-ax5%Tg))
         else
            n5skip=n5skip+1
         end if
         Sx(:,:,1)=real(sxi(S0),QP); Sx(:,:,2)=real(sxi(S1),QP); Sx(:,:,3)=Sx(:,:,1); Sx(:,:,4)=Sx(:,:,2); Sx(:,:,5)=Sx(:,:,1)
         rr(1)=r0; rr(2)=r1; rr(3)=r3; rr(4)=r13; rr(5)=r4
         if (ok5) then
            Sx(:,:,6)=real(sxi(S5),QP); rr(6)=r5
         end if
         ! T1b: Op3 (C row in affinity form) and OpV (B_v law in affinity form) on K after V1, before the Schur step
         FC0=class_FC(x0,pr%pj)
         Ka6=Ka1; call kops(Ka6,x0,ax0,pr%pj,pr%pl,FC0,.false.,s3,sV,dchk)
         sz3(1)=max(sz3(1),s3); dck(:,1)=max(dck(:,1),dchk)
         call schur(Ka6,Sqt,Sdt); Sx(:,:,7)=real(sxi(Sdt),QP); Sx(:,:,8)=Sx(:,:,7)
         Ka6=Ka1; call kops(Ka6,x0,ax0,pr%pj,pr%pl,FC0,.true.,s3,sV,dchk)
         szV(1)=max(szV(1),sV)
         call schur(Ka6,Sqt,Sdt); Sx(:,:,9)=real(sxi(Sdt),QP)
         rr(7)=r0; rr(8)=r0; rr(8)%rBv=0.0_WP; rr(9)=r0
         if (ok5) then
            FC5=class_FC(x5,pr%pj)
            Ka56=Ka5; FT5=ax5%Tl-ax5%Tg
            Ka56(3,4)=0.0_WP; Ka56(3,2)=Ka56(3,2)-FT5/(x5(3)*ax5%Tl)
            Ka6=Ka56; call kops(Ka6,x5,ax5,pr%pj,pr%pl,FC5,.false.,s3,sV,dchk)
            sz3(2)=max(sz3(2),s3); dck(:,2)=max(dck(:,2),dchk)
            call schur(Ka6,Sqt,Sdt); Sx(:,:,10)=real(sxi(Sdt),QP)
            Ka6=Ka56; call kops(Ka6,x5,ax5,pr%pj,pr%pl,FC5,.true.,s3,sV,dchk)
            szV(2)=max(szV(2),sV)
            call schur(Ka6,Sqt,Sdt); Sx(:,:,11)=real(sxi(Sdt),QP)
            rr(10)=r5; rr(10)%rBv=0.0_WP; rr(11)=r5
         end if
         do v=1,NV
            if ((v.eq.6.or.v.ge.10).and..not.ok5) cycle
            call stab(Sx(:,:,v),rr(v),.true.,res(v))
            call tally(cnt(:,v),res(v))
            zmax(v)=max(zmax(v),res(v)%zdev)
         end do
         ! Bins of V6, V7 by |T_l-T_g| and Y_v decade
         b=binT(abs(ax0%Tl-ax0%Tg)); k2=max(1,min(4,int(floor(log10(pr%Yv)))+5))
         b2nT(b)=b2nT(b)+1; b2nY(k2)=b2nY(k2)+1
         do i=1,2
            v=merge(7,9,i.eq.1)
            if (res(v)%b) then
               b2uT(i,b)=b2uT(i,b)+1; b2uY(i,k2)=b2uY(i,k2)+1
            end if
         end do
         ! Dump of the first 3 unstable V56z, V57 draws
         if (ok5) then
            do i=1,2
               v=merge(10,11,i.eq.1)
               if (res(v)%b.and.nd2(i).lt.3) then
                  nd2(i)=nd2(i)+1
                  dm2(nd2(i),i)%p=pr; dm2(nd2(i),i)%r=rr(v)
                  dm2(nd2(i),i)%Tl=ax5%Tl; dm2(nd2(i),i)%Tg=ax5%Tg; dm2(nd2(i),i)%ml=x5(3); dm2(nd2(i),i)%mg=x5(6)+x5(7); dm2(nd2(i),i)%FC=FC5
                  dm2(nd2(i),i)%S0=real(Sx(:,:,v),WP)
                  dm2(nd2(i),i)%wr0=res(v)%wr; dm2(nd2(i),i)%wi0=res(v)%wi
                  dm2(nd2(i),i)%asym=asym3(dm2(nd2(i),i)%S0,ax5%Tl,ax5%Tg)
               end if
            end do
         end if
         ! V0 with the unrounded real(16) Schur (the S of the old vfc_eval run), set-E comparison only
         block
            real(QP) :: Sq4(4,4)
            do j=1,4
               do i=1,4
                  Sq4(i,j)=Sq0(ix(i),ix(j))
               end do
            end do
            call stab(Sq4,r0,.false.,resq)
            if (resq%b) ncq=ncq+1
         end block
         ! Bins (V0, V1)
         dTb=abs(ax0%Tl-ax0%Tg)
         cvr=cvl_of(x0)/cvg_of(x0)
         call addbin(1,binT(dTb),res(1)%b,res(2)%b)
         call addbin(2,max(1,min(5,int(floor(log10(pr%VF)))+6)),res(1)%b,res(2)%b)
         call addbin(3,max(1,min(5,int(floor(log10(1.0_WP-pr%VF)))+6)),res(1)%b,res(2)%b)
         call addbin(4,max(1,min(4,int(floor(log10(pr%Yv)))+5)),res(1)%b,res(2)%b)
         call addbin(5,min(19,max(1,int(floor(log10(cvr)))+10)),res(1)%b,res(2)%b)
         ! Dump
         if (trim(tag).eq.'E'.and.res(1)%b.and.ndump.lt.5) then
            ndump=ndump+1
            dm(ndump)%p=pr; dm(ndump)%r=r0
            dm(ndump)%Tl=ax0%Tl; dm(ndump)%Tg=ax0%Tg; dm(ndump)%ml=x0(3); dm(ndump)%mg=x0(6)+x0(7)
            dm(ndump)%FC=class_FC(x0,pr%pj)
            dm(ndump)%S0=real(Sx(:,:,1),WP); dm(ndump)%S1=real(Sx(:,:,2),WP)
            dm(ndump)%wr0=res(1)%wr; dm(ndump)%wi0=res(1)%wi; dm(ndump)%wr1=res(2)%wr; dm(ndump)%wi1=res(2)%wi
         end if
      end do
      call system_clock(c1)
      t1=real(c1-c0,WP)/real(cr,WP)
      ! Report
      write(*,'(a,a,a,i0,a,i0,a,i0,a,i0,a,f8.1,a)') 'SET ',trim(tag),': V0 draws used=',nused,' skipped(scope)=',nscope,' skipped(get_state)=',nkan,' ; V5 skipped (get_state/scope)=',n5skip,' ; time ',t1,' s'
      write(*,'(a,3es10.2,a,es10.2)') 'row-C relation max |K32-(K35-K34)|/max|K3:| (V0 as is, V1, V5): ',relmax,' ; V5 max |T_l-T_g| (K) = ',dT5max
      write(*,'(a)') 'variant      n       a       b       c      ab      ac      bc     abc    b!a     a!b     c!b     b!c   cplx   nz>0   | %a    %b    %c | zdev'
      do v=1,NV
         write(*,'(a4,i9,13i8,a,3f6.2,a,es9.2)') vname(v),cnt(:,v),' |',pct(cnt(2,v),cnt(1,v)),pct(cnt(3,v),cnt(1,v)),pct(cnt(4,v),cnt(1,v)),' |',zmax(v)
      end do
      write(*,'(a,i0,a,i0)') 'V0 (b) with the unrounded real(16) Schur S (old vfc_eval data): ',ncq,' of ',nused
      write(*,'(a)') '(b) = Routh-Hurwitz of the real(16) polynomial det(sI+M)=s^4+c3 s^3+c2 s^2+c1 s+c0, zero tolerance: unstable if any c_k<=0, c3c2-c1<=0 or c1(c3c2-c1)-c3^2c0<=0.'
      write(*,'(a)') '    c_k=E_{4-k}(M), E_k=sum of principal k-minors of S L (Cauchy-Binet, real(16)); zero roots (nullity of L from its rates: r_Bv=0, C off, both faces off) are divided out'
      write(*,'(a)') '    exactly (c_k=0 for k<nz), RH applied to the reduced polynomial of degree 4-nz; zdev=max |discarded E_k|/sum|terms| (should be ~1e-33). nz>0 column = draws with c0==0.'
      if (trim(tag).eq.'E') then
         call print_bins()
         call print_dump()
      end if
      call print_t1b()

   end subroutine run_set

   subroutine addbin(g,bi,b0,b1)
      integer, intent(in) :: g,bi
      logical, intent(in) :: b0,b1
      gn(g,bi)=gn(g,bi)+1
      if (b0) gu(g,bi,1)=gu(g,bi,1)+1
      if (b1) gu(g,bi,2)=gu(g,bi,2)+1
   end subroutine addbin

   integer function binT(d)
      real(WP), intent(in) :: d
      if (d.lt.5.0_WP) then
         binT=1
      else if (d.lt.20.0_WP) then
         binT=2
      else if (d.lt.50.0_WP) then
         binT=3
      else if (d.lt.100.0_WP) then
         binT=4
      else
         binT=5
      end if
   end function binT

   subroutine print_t1b()
      integer :: i,m,g
      character(len=4) :: nm(2)=['V56z','V57 ']
      write(*,'(a)') 'T1b: V6=V1+Op3, V6z=V6+Z(r_Bv=0), V7=V6+OpV (V0 state and rates); V56z, V57: V5 state, V1, Op3, +Z / +OpV, V5 rates. Table columns as above.'
      write(*,'(a,2es10.2,a,2es10.2)') 'size of Op3 max_draw max_b|dK3b|/max_b|K3b| (K after V1): V0 state, V5 state = ',sz3,' ; size of OpV max|dK6b|/max_b|K6b|: V0 state, V5 state = ',szV
      write(*,'(a,3es10.2,a,3es10.2)') 'dpg check max |dpg(b)-K(1,b)|/|K(1,b)| for b=C,Bg,Bv: V0 state ',dck(:,1),' ; V5 state ',dck(:,2)
      if (trim(tag).eq.'E') then
         write(*,'(a)') 'V6, V7 (b) unstable by |T_l-T_g| [K] bin (0-5,5-20,20-50,50-100,>100): n, V6 %, V7 %'
         do g=1,5
            write(*,'(2x,i2,i8,2(i8,f8.2))') g,b2nT(g),b2uT(1,g),pct(b2uT(1,g),b2nT(g)),b2uT(2,g),pct(b2uT(2,g),b2nT(g))
         end do
         write(*,'(a)') 'V6, V7 (b) unstable by log10 Y_v decade (-4..-1): n, V6 %, V7 %'
         do g=1,4
            write(*,'(2x,i3,i8,2(i8,f8.2))') g-5,b2nY(g),b2uY(1,g),pct(b2uY(1,g),b2nY(g)),b2uY(2,g),pct(b2uY(2,g),b2nY(g))
         end do
      end if
      do i=1,2
         if (nd2(i).gt.0) write(*,'(a,a,a)') 'OFFENDING DRAWS of ',nm(i),' (first 3): state, rates, S_Xi (Bl,Bg,C,Bv), eig(M), asymmetry of Wd^-1 S3'
         do m=1,nd2(i)
            write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' VF=',dm2(m,i)%p%VF,' p_l=',dm2(m,i)%p%pl,' T_l=',dm2(m,i)%Tl,' T_g=',dm2(m,i)%Tg,' Y_v=',dm2(m,i)%p%Yv
            write(*,'(a,es23.15,a,es23.15,a,es23.15)') ' m_l=',dm2(m,i)%ml,' m_g=',dm2(m,i)%mg,' F_C=',dm2(m,i)%FC
            write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' r_T=',dm2(m,i)%r%rT,' r_C=',dm2(m,i)%r%rC,' r_TC=',dm2(m,i)%r%rTC,' r_CT=',dm2(m,i)%r%rCT
            write(*,'(a,es23.15,a,es23.15,a,es23.15)') ' r_Bl=',dm2(m,i)%r%rBl,' r_Bg=',dm2(m,i)%r%rBg,' r_Bv=',dm2(m,i)%r%rBv
            do g=1,4
               write(*,'(4es24.15)') dm2(m,i)%S0(g,:)
            end do
            write(*,'(a,4(2es14.5,2x))') ' eig(M) (re,im):',(dm2(m,i)%wr0(g),dm2(m,i)%wi0(g),g=1,4)
            write(*,'(a,es10.2)') ' asymmetry max|(Wd^-1 S3)_ij-(Wd^-1 S3)_ji|/max|Wd^-1 S3| = ',dm2(m,i)%asym
         end do
      end do
   end subroutine print_t1b


   subroutine print_bins()
      character(len=24), parameter :: gl(5)=['|T_l-T_g| [K] bin       ','log10 VF decade         ','log10(1-VF) decade      ','log10 Y_v decade        ','log10 Cvl/Cvg decade    ']
      character(len=8), parameter :: tl(5)=['0-5     ','5-20    ','20-50   ','50-100  ','>100    ']
      integer :: g,bi
      write(*,'(a)') 'Unstable fraction by (b), V0 and V1, set E (n, unstable V0, %, unstable V1, %)'
      do g=1,5
         write(*,'(a)') trim(gl(g))
         do bi=1,gnb(g)
            if (gn(g,bi).eq.0) cycle
            if (g.eq.1) then
               write(*,'(2x,a8,i8,2(i8,f8.2))') tl(bi),gn(g,bi),gu(g,bi,1),pct(gu(g,bi,1),gn(g,bi)),gu(g,bi,2),pct(gu(g,bi,2),gn(g,bi))
            else if (g.eq.2.or.g.eq.3) then
               write(*,'(2x,a,i3,i8,2(i8,f8.2))') 'dec ',bi-6,gn(g,bi),gu(g,bi,1),pct(gu(g,bi,1),gn(g,bi)),gu(g,bi,2),pct(gu(g,bi,2),gn(g,bi))
            else if (g.eq.4) then
               write(*,'(2x,a,i3,i8,2(i8,f8.2))') 'dec ',bi-5,gn(g,bi),gu(g,bi,1),pct(gu(g,bi,1),gn(g,bi)),gu(g,bi,2),pct(gu(g,bi,2),gn(g,bi))
            else
               write(*,'(2x,a,i3,i8,2(i8,f8.2))') 'dec ',bi-10,gn(g,bi),gu(g,bi,1),pct(gu(g,bi,1),gn(g,bi)),gu(g,bi,2),pct(gu(g,bi,2),gn(g,bi))
            end if
         end do
      end do
   end subroutine print_bins

   subroutine print_dump()
      integer :: m,i
      write(*,'(a)') 'First 5 draws of set E unstable in V0 by (b)'
      do m=1,ndump
         write(*,'(a,i0)') 'DUMP ',m
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' VF=',dm(m)%p%VF,' p_l=',dm(m)%p%pl,' T_l=',dm(m)%Tl,' T_g=',dm(m)%Tg,' Y_v=',dm(m)%p%Yv
         write(*,'(a,es23.15,a,es23.15,a,es23.15)') ' m_l=',dm(m)%ml,' m_g=',dm(m)%mg,' F_C=',dm(m)%FC
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' r_T=',dm(m)%r%rT,' r_C=',dm(m)%r%rC,' r_TC=',dm(m)%r%rTC,' r_CT=',dm(m)%r%rCT
         write(*,'(a,es23.15,a,es23.15,a,es23.15,a,es23.15)') ' r_Bl=',dm(m)%r%rBl,' r_Bg=',dm(m)%r%rBg,' r_Bv=',dm(m)%r%rBv,' dt=',dt
         write(*,'(a)') ' S_Xi V0 (rows/cols Bl,Bg,C,Bv):'
         do i=1,4
            write(*,'(4es24.15)') dm(m)%S0(i,:)
         end do
         write(*,'(a)') ' S_Xi V1:'
         do i=1,4
            write(*,'(4es24.15)') dm(m)%S1(i,:)
         end do
         write(*,'(a)') ' eig(M) V0 (re, im):'
         write(*,'(4(2es14.5,2x))') (dm(m)%wr0(i),dm(m)%wi0(i),i=1,4)
         write(*,'(a)') ' eig(M) V1 (re, im):'
         write(*,'(4(2es14.5,2x))') (dm(m)%wr1(i),dm(m)%wi1(i),i=1,4)
      end do
   end subroutine print_dump

   real(WP) function pct(a,n)
      integer, intent(in) :: a,n
      pct=100.0_WP*real(a,WP)/real(max(n,1),WP)
   end function pct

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

end program vfc_stab
