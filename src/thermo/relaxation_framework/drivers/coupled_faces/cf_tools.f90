!> Face conduction inside the coupled step (sections/coupled_faces.tex): exponential of the frozen step, K^B and S^B, fixed-volume step
module cf_tools
   use precision, only: WP
   implicit none
   private

   public :: cf_expm,cf_phi1,cf_phi1_mean,cf_KB,cf_SB,cf_fixedV_step,cf_metzler,cf_m5_partA,cf_fault,cf_uscale
   public :: cf_closed,cf_mu,cf_ref16,cf_closed2,cf_coefs,cf_ref16b
   public :: cf_beta2,cf_ref16E,QPk

   !> Quad precision kind of the references (round 5)
   integer, parameter :: QPk=selected_real_kind(30)

   !> Planted fault of the verification (0 none): 1 S^B=K^B_FF, 2 sign of K_{M,B_g}, 3-5 in cf_net; round 2 (cf_closed): 11 sign of D_n,
   !> 12 phi_2 replaced by phi_1 in the mean, 13 det S = a*d, 14 direct phi formulas for all mu; round 3 (cf_coefs): 21 sign of b1,
   !> 22 divided difference at all d2 (no Jordan series), 23 c0 as 1-a0 (no expm1)
   integer :: cf_fault=0
   !> Diagnostic only (not in the class): scale the augmented matrix by max|F| for all rows instead of |F_k| per row
   logical :: cf_uscale=.false.

   !> expm1 of the C library (Fortran has no intrinsic)
   interface
      pure function expm1(x) bind(C,name='expm1')
         use, intrinsic :: iso_c_binding, only: c_double
         real(c_double), value :: x
         real(c_double) :: expm1
      end function expm1
   end interface

contains

   !> Matrix exponential by scaling and squaring, Taylor degree 16; verbatim copy of expm of relax_igmix_max_ent_finite_class
   pure subroutine cf_expm(n,A,E)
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
   end subroutine cf_expm

   !> dt*R*W*F, W=phi_1(-S*R*dt); verbatim copy of phi1_step of relax_igmix_max_ent_finite_class
   pure function cf_phi1(n,S,R,dt,F) result(dx)
      integer,                  intent(in) :: n
      real(WP), dimension(n,n), intent(in) :: S
      real(WP), dimension(n),   intent(in) :: R,F
      real(WP),                 intent(in) :: dt
      real(WP), dimension(n) :: dx,sf
      real(WP), dimension(n+1,n+1) :: A,E
      integer :: i,j
      sf=abs(F)
      if (cf_uscale) sf=maxval(sf)
      where (sf.eq.0.0_WP) sf=1.0_WP
      A=0.0_WP
      do j=1,n
         do i=1,n
            A(i,j)=-S(i,j)*R(j)*dt*sf(j)/sf(i)
         end do
      end do
      A(1:n,n+1)=F/sf
      call cf_expm(n+1,A,E)
      dx=R*dt*E(1:n,n+1)*sf
   end function cf_phi1

   !> W*F: the mean of the forces over the step (eq. transfers); as cf_phi1 without the factor dt*R
   pure function cf_phi1_mean(n,S,R,dt,F) result(Fm)
      integer,                  intent(in) :: n
      real(WP), dimension(n,n), intent(in) :: S
      real(WP), dimension(n),   intent(in) :: R,F
      real(WP),                 intent(in) :: dt
      real(WP), dimension(n) :: Fm,sf
      real(WP), dimension(n+1,n+1) :: A,E
      integer :: i,j
      sf=abs(F)
      if (cf_uscale) sf=maxval(sf)
      where (sf.eq.0.0_WP) sf=1.0_WP
      A=0.0_WP
      do j=1,n
         do i=1,n
            A(i,j)=-S(i,j)*R(j)*dt*sf(j)/sf(i)
         end do
      end do
      A(1:n,n+1)=F/sf
      call cf_expm(n+1,A,E)
      Fm=E(1:n,n+1)*sf
   end function cf_phi1_mean

   !> K^B of eq. cf_KB, rows and columns M,T,B_l,B_g; entries K_MM..K_TT from eqs. J_cols, dM_phase, dT_phase at a general p_I
   pure function cf_KB(pl,pg,pI,pj,Tl,Tg,Vl,Vg,Gl,Gg,Cvl,Cvg,Ksl,Ksg) result(K)
      real(WP), intent(in) :: pl,pg,pI,pj,Tl,Tg,Vl,Vg,Gl,Gg,Cvl,Cvg,Ksl,Ksg
      real(WP), dimension(4,4) :: K
      real(WP) :: dMTl,dMTg
      dMTl=(pl-pI)/Cvl-Gl*Tl/Vl
      dMTg=(pI-pj-pg)/Cvg+Gg*Tg/Vg
      K(1,1)=(Ksg+Gg*(pI-pj-pg))/Vg+(Ksl+Gl*(pI-pl))/Vl
      K(1,2)=Gg/Vg+Gl/Vl
      K(1,3)=-Gl/Vl
      K(1,4)=Gg/Vg
      K(2,1)=dMTg-dMTl
      K(2,2)=1.0_WP/Cvl+1.0_WP/Cvg
      K(2,3)=-1.0_WP/Cvl
      K(2,4)=1.0_WP/Cvg
      K(3,1)=dMTl
      K(3,2)=-1.0_WP/Cvl
      K(3,3)=1.0_WP/Cvl
      K(3,4)=0.0_WP
      K(4,1)=dMTg
      K(4,2)=1.0_WP/Cvg
      K(4,3)=0.0_WP
      K(4,4)=1.0_WP/Cvg
      if (cf_fault.eq.2) K(1,4)=-K(1,4)
   end function cf_KB

   !> S^B of eq. cf_SB in the order T,B_l,B_g (rows and columns 2:4 of K^B) after elimination of M
   pure function cf_SB(K) result(S)
      real(WP), dimension(4,4), intent(in) :: K
      real(WP), dimension(3,3) :: S
      integer :: i,j
      do j=1,3
         do i=1,3
            S(i,j)=K(1+i,1+j)-K(1+i,1)*K(1,1+j)/K(1,1)
         end do
      end do
      if (cf_fault.eq.1) S=K(2:4,2:4)
   end function cf_SB

   !> Eq. cf_fixedV (r_M=0) over dt by the frozen exponential: end temperatures, means over the step, heats given/received
   pure subroutine cf_fixedV_step(Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg,dt,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
      real(WP), intent(in)  :: Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg,dt
      real(WP), intent(out) :: Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg
      real(WP), dimension(3,3) :: S
      real(WP), dimension(3) :: R,F,dx,Fm
      S=reshape([1.0_WP/Cl+1.0_WP/Cg,-1.0_WP/Cl,1.0_WP/Cg, &
      &          -1.0_WP/Cl,1.0_WP/Cl,0.0_WP, &
      &          1.0_WP/Cg,0.0_WP,1.0_WP/Cg],[3,3])
      R=[rT,rBl,rBg]
      F=[Tl-Tg,TBl-Tl,TBg-Tg]
      dx=cf_phi1(3,S,R,dt,F)
      Fm=cf_phi1_mean(3,S,R,dt,F)
      dUT=dx(1); dUBl=dx(2); dUBg=dx(3)
      Tl1=Tl+(dUBl-dUT)/Cl
      Tg1=Tg+(dUBg+dUT)/Cg
      Tlm=TBl-Fm(2)
      Tgm=TBg-Fm(3)
   end subroutine cf_fixedV_step

   !> Conditions eq. cf_metzler of the frozen system with M held, S^B in the order T,B_l,B_g
   pure logical function cf_metzler(S,rT,rBl,rBg) result(ok)
      real(WP), dimension(3,3), intent(in) :: S
      real(WP),                 intent(in) :: rT,rBl,rBg
      ok=(rT*(S(2,2)-S(2,3)).ge.rBg*S(2,3)).and.(rT*(S(3,3)-S(3,2)).ge.rBl*S(3,2))
   end function cf_metzler

   !> Part A of the heat step, closed form tr_heat_sol: implicit face sums Hl,Hg (per unit time*dt), neighbour means TBl,TBg, HI=r_T*dt
   pure subroutine cf_m5_partA(Cl,Cg,Tl,Tg,HI,Hl,Hg,TBl,TBg,TAl,TAg,dUT)
      real(WP), intent(in)  :: Cl,Cg,Tl,Tg,HI,Hl,Hg,TBl,TBg
      real(WP), intent(out) :: TAl,TAg,dUT
      real(WP) :: al,ag,bl,bg
      al=Cl+Hl; ag=Cg+Hg
      bl=Cl*Tl+Hl*TBl; bg=Cg*Tg+Hg*TBg
      if (HI.le.0.0_WP) then
         dUT=0.0_WP
      else
         dUT=(bl/al-bg/ag)/(1.0_WP/HI+1.0_WP/al+1.0_WP/ag)
      end if
      TAl=(bl-dUT)/al
      TAg=(bg+dUT)/ag
   end subroutine cf_m5_partA

   !> phi_n(-mu), n=1,2 of eq. cf_cl_phi: direct formula with expm1 for mu>1, Taylor series for mu<=1 (fault 14: direct for all mu>0)
   pure function cf_phim(n,mu) result(f)
      integer,  intent(in) :: n
      real(WP), intent(in) :: mu
      real(WP) :: f,t
      integer :: k
      if (mu.le.0.0_WP) then
         f=merge(1.0_WP,0.5_WP,n.eq.1)
      else if (mu.gt.1.0_WP.or.cf_fault.eq.14) then
         if (n.eq.1) then
            f=-expm1(-mu)/mu
         else
            f=(expm1(-mu)+mu)/mu**2
         end if
      else
         t=merge(1.0_WP,0.5_WP,n.eq.1)
         f=t
         do k=1,24
            t=t*(-mu)/real(k+n,WP)
            f=f+t
         end do
      end if
   end function cf_phim

   !> M=dt*S*L and its eigenvalues mu1>=mu2>=0 of eq. cf_cl_mu (S=[[a,b],[c,d]], det S supplied)
   pure subroutine cf_mu(a,b,c,d,detS,rT,rBl,rBg,dt,M,mu1,mu2)
      real(WP), intent(in)  :: a,b,c,d,detS,rT,rBl,rBg,dt
      real(WP), intent(out) :: M(2,2),mu1,mu2
      real(WP) :: L11,L12,L22,detM,ds
      L11=rBl+rT; L12=-rT; L22=rBg+rT
      M(1,1)=dt*(a*L11+b*L12); M(1,2)=dt*(a*L12+b*L22)
      M(2,1)=dt*(c*L11+d*L12); M(2,2)=dt*(c*L12+d*L22)
      ds=detS
      if (cf_fault.eq.13) ds=a*d
      detM=dt**2*ds*(rBl*rBg+rT*(rBl+rBg))
      mu1=0.5_WP*(M(1,1)+M(2,2)+sqrt(max((M(1,1)-M(2,2))**2+4.0_WP*M(1,2)*M(2,1),0.0_WP)))
      mu2=0.0_WP
      if (mu1.gt.0.0_WP) mu2=detM/mu1
   end subroutine cf_mu

   !> Closed form of the frozen step for I={M} (eqs. cf_cl_ode..cf_cl_mu): end temperatures, means over the step, heats given/received.
   !> q0=g-L*T0 is evaluated as r_Bk(T^B_k-T_k0)-+r_T(T_l0-T_g0), the same quantity without the cancellation of the stiff terms.
   pure subroutine cf_closed(a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
      real(WP), intent(in)  :: a,b,c,d,detS,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt
      real(WP), intent(out) :: Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg
      real(WP) :: M(2,2),mu1,mu2,q1,q2,u1,u2,P1(2,2),P2(2,2),D1,D2,f1a,f1b,f2a,f2b
      call cf_mu(a,b,c,d,detS,rT,rBl,rBg,dt,M,mu1,mu2)
      q1=rBl*(TBl-Tl0)-rT*(Tl0-Tg0)
      q2=rBg*(TBg-Tg0)+rT*(Tl0-Tg0)
      u1=dt*(a*q1+b*q2)
      u2=dt*(c*q1+d*q2)
      if (mu1.le.0.0_WP.or.mu1.eq.mu2) then
         P1=0.0_WP; P2=0.0_WP
         P1(1,1)=cf_phim(1,mu1); P1(2,2)=P1(1,1)
         P2(1,1)=cf_phim(2,mu1); P2(2,2)=P2(1,1)
      else
         f1a=cf_phim(1,mu2); f1b=cf_phim(1,mu1)
         f2a=cf_phim(2,mu2); f2b=cf_phim(2,mu1)
         D1=(f1a-f1b)/(mu1-mu2)
         D2=(f2a-f2b)/(mu1-mu2)
         if (cf_fault.eq.11) then
            D1=-D1; D2=-D2
         end if
         P1(1,1)=f1a-D1*(M(1,1)-mu2); P1(1,2)=-D1*M(1,2)
         P1(2,1)=-D1*M(2,1);          P1(2,2)=f1a-D1*(M(2,2)-mu2)
         P2(1,1)=f2a-D2*(M(1,1)-mu2); P2(1,2)=-D2*M(1,2)
         P2(2,1)=-D2*M(2,1);          P2(2,2)=f2a-D2*(M(2,2)-mu2)
      end if
      Tl1=Tl0+P1(1,1)*u1+P1(1,2)*u2
      Tg1=Tg0+P1(2,1)*u1+P1(2,2)*u2
      if (cf_fault.eq.12) P2=P1
      Tlm=Tl0+P2(1,1)*u1+P2(1,2)*u2
      Tgm=Tg0+P2(2,1)*u1+P2(2,2)*u2
      dUBl=dt*rBl*(TBl-Tlm)
      dUBg=dt*rBg*(TBg-Tgm)
      dUT=dt*rT*(Tlm-Tgm)
   end subroutine cf_closed

   !> Reference means of the frozen step in real(16): augmented 4x4 matrix [[-dt*S*L,dt*S*q0,0],[0,0,1],[0,0,0]], scaling and squaring, Taylor order 30
   pure subroutine cf_ref16(a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tlm,Tgm)
      real(WP), intent(in)  :: a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt
      real(WP), intent(out) :: Tlm,Tgm
      integer, parameter :: QP=selected_real_kind(30)
      real(QP) :: S(2,2),L(2,2),q(2),T0(2),X(4,4),E(4,4),Tk(4,4),nrm
      integer :: k,i,s2
      S=reshape([real(a,QP),real(c,QP),real(b,QP),real(d,QP)],[2,2])
      L=reshape([real(rBl,QP)+real(rT,QP),-real(rT,QP),-real(rT,QP),real(rBg,QP)+real(rT,QP)],[2,2])
      T0=[real(Tl0,QP),real(Tg0,QP)]
      q=[real(rBl,QP)*real(TBl,QP),real(rBg,QP)*real(TBg,QP)]-matmul(L,T0)
      X=0.0_QP
      X(1:2,1:2)=-real(dt,QP)*matmul(S,L)
      X(1:2,3)=real(dt,QP)*matmul(S,q)
      X(3,4)=1.0_QP
      nrm=maxval(sum(abs(X),dim=2))
      s2=0
      do while (nrm/2.0_QP**s2.ge.0.5_QP)
         s2=s2+1
      end do
      X=X/2.0_QP**s2
      E=0.0_QP; Tk=0.0_QP
      do i=1,4
         E(i,i)=1.0_QP; Tk(i,i)=1.0_QP
      end do
      do k=1,30
         Tk=matmul(Tk,X)/real(k,QP)
         E=E+Tk
      end do
      do i=1,s2
         E=matmul(E,E)
      end do
      Tlm=real(T0(1)+E(1,4),WP)
      Tgm=real(T0(2)+E(2,4),WP)
   end subroutine cf_ref16

   !> As cf_ref16, with the end temperatures too: L and q0=g-L*T0 built from the double rates in real(16); means T0+E(1:2,4), ends T0+E(1:2,3)
   pure subroutine cf_ref16b(a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tlm,Tgm,Tl1,Tg1)
      real(WP), intent(in)  :: a,b,c,d,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt
      real(WP), intent(out) :: Tlm,Tgm,Tl1,Tg1
      integer, parameter :: QP=selected_real_kind(30)
      real(QP) :: S(2,2),L(2,2),q(2),T0(2),X(4,4),E(4,4),Tk(4,4),nrm
      integer :: k,i,s2
      S=reshape([real(a,QP),real(c,QP),real(b,QP),real(d,QP)],[2,2])
      L=reshape([real(rBl,QP)+real(rT,QP),-real(rT,QP),-real(rT,QP),real(rBg,QP)+real(rT,QP)],[2,2])
      T0=[real(Tl0,QP),real(Tg0,QP)]
      q=[real(rBl,QP)*real(TBl,QP),real(rBg,QP)*real(TBg,QP)]-matmul(L,T0)
      X=0.0_QP
      X(1:2,1:2)=-real(dt,QP)*matmul(S,L)
      X(1:2,3)=real(dt,QP)*matmul(S,q)
      X(3,4)=1.0_QP
      nrm=maxval(sum(abs(X),dim=2))
      s2=0
      do while (nrm/2.0_QP**s2.ge.0.5_QP)
         s2=s2+1
      end do
      X=X/2.0_QP**s2
      E=0.0_QP; Tk=0.0_QP
      do i=1,4
         E(i,i)=1.0_QP; Tk(i,i)=1.0_QP
      end do
      do k=1,30
         Tk=matmul(Tk,X)/real(k,QP)
         E=E+Tk
      end do
      do i=1,s2
         E=matmul(E,E)
      end do
      Tlm=real(T0(1)+E(1,4),WP)
      Tgm=real(T0(2)+E(2,4),WP)
      Tl1=real(T0(1)+E(1,3),WP)
      Tg1=real(T0(2)+E(2,3),WP)
   end subroutine cf_ref16b

   !> phi_n(z), n=1,2, real z: series (25 terms) for |z|<1, closed form otherwise
   pure function cf_rphi(n,z) result(f)
      integer,  intent(in) :: n
      real(WP), intent(in) :: z
      real(WP) :: f,t
      integer :: k
      if (abs(z).lt.1.0_WP) then
         t=merge(1.0_WP,0.5_WP,n.eq.1)
         f=t
         do k=1,24
            t=t*z/real(k+n,WP)
            f=f+t
         end do
      else if (n.eq.1) then
         f=(exp(z)-1.0_WP)/z
      else
         f=(exp(z)-1.0_WP-z)/z**2
      end if
   end function cf_rphi

   !> phi_n(z), n=1,2, complex z: series (25 terms) for |z|<1, closed form otherwise
   pure function cf_cphi(n,z) result(f)
      integer,     intent(in) :: n
      complex(WP), intent(in) :: z
      complex(WP) :: f,t
      integer :: k
      if (abs(z).lt.1.0_WP) then
         t=cmplx(merge(1.0_WP,0.5_WP,n.eq.1),0.0_WP,WP)
         f=t
         do k=1,24
            t=t*z/real(k+n,WP)
            f=f+t
         end do
      else if (n.eq.1) then
         f=(exp(z)-1.0_WP)/z
      else
         f=(exp(z)-1.0_WP-z)/z**2
      end if
   end function cf_cphi

   !> g_j(sigma)=int_0^1 t^j exp(-sigma t) dt, j=0..7: series (30 terms) for sigma<=1, upward recursion from -expm1(-sigma)/sigma otherwise
   pure subroutine cf_gj(sig,G)
      real(WP), intent(in)  :: sig
      real(WP), intent(out) :: G(0:7)
      real(WP) :: t,v,e
      integer :: j,n
      if (sig.le.1.0_WP) then
         do j=0,7
            G(j)=0.0_WP
            t=1.0_WP
            do n=0,29
               G(j)=G(j)+t/real(n+j+1,WP)
               t=t*(-sig)/real(n+1,WP)
            end do
         end do
      else
         v=-expm1(-sig)/sig
         e=exp(-sig)
         G(0)=v
         do j=1,7
            v=(real(j,WP)*v-e)/sig
            G(j)=v
         end do
      end if
   end subroutine cf_gj

   !> Coefficients of I-exp(-M)=c0*I+b0*N and I-phi_1(-M)=c1*I+b1*N for M=sigma*I+N, d2=N11^2+N12*N21 (any sign), det=det M
   pure subroutine cf_coefs(sig,d2,det,c0,b0,c1,b1)
      real(WP), intent(in)  :: sig,d2,det
      real(WP), intent(out) :: c0,b0,c1,b1
      real(WP) :: dl,m1,m2,ch,sh,chm1,e,wr,dmin2,G(0:7)
      complex(WP) :: z
      logical :: realbr,cplxbr
      ! exponential
      if (d2.gt.1.0_WP) then
         m1=sig+sqrt(d2)
         m2=det/m1
         dl=0.5_WP*(m1-m2)
         b0=(exp(-m2)-exp(-m1))/(2.0_WP*dl)
         c0=-0.5_WP*(expm1(-m1)+expm1(-m2))
         if (cf_fault.eq.23) c0=1.0_WP-0.5_WP*(exp(-m1)+exp(-m2))
      else
         if (d2.ge.0.0_WP) then
            dl=sqrt(d2)
            ch=cosh(dl)
            if (dl.gt.1.0e-4_WP) then
               sh=sinh(dl)/dl
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
            chm1=2.0_WP*sinh(0.5_WP*dl)**2
         else
            wr=sqrt(-d2)
            ch=cos(wr)
            if (wr.gt.1.0e-4_WP) then
               sh=sin(wr)/wr
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
            chm1=-2.0_WP*sin(0.5_WP*wr)**2
         end if
         e=exp(-sig)
         b0=e*sh
         c0=-expm1(-sig)*ch-chm1
         if (cf_fault.eq.23) c0=1.0_WP-e*ch
      end if
      ! phi_1
      dmin2=(1.0e-3_WP*max(1.0_WP,sig))**2
      realbr=d2.gt.dmin2
      cplxbr=d2.lt.-dmin2
      if (cf_fault.eq.22) then
         realbr=d2.ge.0.0_WP
         cplxbr=.not.realbr
      end if
      if (realbr) then
         m1=sig+sqrt(d2)
         m2=det/m1
         dl=0.5_WP*(m1-m2)
         b1=(cf_rphi(1,-m2)-cf_rphi(1,-m1))/(2.0_WP*dl)
         c1=0.5_WP*(m1*cf_rphi(2,-m1)+m2*cf_rphi(2,-m2))
      else if (cplxbr) then
         wr=sqrt(-d2)
         z=cmplx(-sig,-wr,WP)
         b1=-aimag(cf_cphi(1,z))/wr
         c1=real(-z*cf_cphi(2,z),WP)
      else
         call cf_gj(sig,G)
         b1=G(1)+d2*G(3)/6.0_WP+d2**2*G(5)/120.0_WP+d2**3*G(7)/5040.0_WP
         c1=sig*cf_rphi(2,-sig)-(d2*G(2)/2.0_WP+d2**2*G(4)/24.0_WP+d2**3*G(6)/720.0_WP)
      end if
      if (cf_fault.eq.21) b1=-b1
   end subroutine cf_coefs

   !> Unified real 2x2 closed form of the frozen step for I={M}: M=dt*S*L=sigma*I+N, mean and end temperatures from w=T_inf-T0, net heats Q=S^-1(T(dt)-T0);
   !> ST=S^B_TT; optional: d2=N11^2+N12*N21, sigma, max|N_ij| (diagnostics)
   pure subroutine cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg,d2o,sigo,Nmo)
      real(WP), intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt
      real(WP), intent(out) :: Tlm,Tgm,Tl1,Tg1,Ql,Qg
      real(WP), intent(out), optional :: d2o,sigo,Nmo
      real(WP) :: M(2,2),N(2,2),sig,det,dL,d2,Tinf(2),w(2),Nw(2),c0,b0,c1,b1,dTl,dTg
      M(1,1)=dt*(a*(rBl+rT)-b*rT); M(1,2)=dt*(-a*rT+b*(rBg+rT))
      M(2,1)=dt*(c*(rBl+rT)-d*rT); M(2,2)=dt*(-c*rT+d*(rBg+rT))
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      dL=rBl*rBg+rT*(rBl+rBg)
      det=dt*dt*detS*dL
      N(1,1)=0.5_WP*(M(1,1)-M(2,2)); N(1,2)=M(1,2); N(2,1)=M(2,1); N(2,2)=-N(1,1)
      d2=N(1,1)**2+M(1,2)*M(2,1)
      if (dL.gt.0.0_WP) then
         Tinf(1)=((rBg+rT)*rBl*TBl+rT*rBg*TBg)/dL
         Tinf(2)=(rT*rBl*TBl+(rBl+rT)*rBg*TBg)/dL
      else if (rT.gt.0.0_WP) then
         Tinf=Tl0
      else
         Tinf(1)=merge(TBl,Tl0,rBl.gt.0.0_WP)
         Tinf(2)=merge(TBg,Tg0,rBg.gt.0.0_WP)
      end if
      w=Tinf-[Tl0,Tg0]
      call cf_coefs(sig,d2,det,c0,b0,c1,b1)
      Nw=matmul(N,w)
      Tlm=Tl0+c1*w(1)+b1*Nw(1)
      Tgm=Tg0+c1*w(2)+b1*Nw(2)
      dTl=c0*w(1)+b0*Nw(1)
      dTg=c0*w(2)+b0*Nw(2)
      Tl1=Tl0+dTl
      Tg1=Tg0+dTg
      Ql=(d*dTl-b*dTg)/detS
      Qg=(-c*dTl+a*dTg)/detS
      if (present(d2o)) d2o=d2
      if (present(sigo)) sigo=sig
      if (present(Nmo)) Nmo=maxval(abs(N))
   end subroutine cf_closed2

   !> Round 5, eq. cf_beta: beta(k)=[exp(-M)]_kk, M=dt*S*L, same sigma, N, d2 and thresholds as cf_closed2; raw value (no clipping at 0)
   pure subroutine cf_beta2(a,b,c,d,detS,ST,rT,rBl,rBg,dt,beta)
      real(WP), intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,dt
      real(WP), intent(out) :: beta(2)
      real(WP) :: M11,M12,M21,M22,N11,Nk,sig,dL,det,d2,m1,m2,vp,f1,f2,ch,sh,wr
      integer :: k
      M11=dt*(a*(rBl+rT)-b*rT); M12=dt*(-a*rT+b*(rBg+rT))
      M21=dt*(c*(rBl+rT)-d*rT); M22=dt*(-c*rT+d*(rBg+rT))
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      dL=rBl*rBg+rT*(rBl+rBg)
      det=dt*dt*detS*dL
      N11=0.5_WP*(M11-M22)
      d2=N11**2+M12*M21
      if (d2.gt.1.0_WP) then
         m1=sig+sqrt(d2)
         m2=det/m1
         vp=0.5_WP*(m1-m2)
         do k=1,2
            Nk=merge(N11,-N11,k.eq.1)
            f1=1.0_WP+Nk/vp
            f2=1.0_WP-Nk/vp
            if (Nk.gt.0.0_WP) f2=M12*M21/(vp*(vp+Nk))
            if (Nk.lt.0.0_WP) f1=M12*M21/(vp*(vp-Nk))
            beta(k)=0.5_WP*(f2*exp(-m2)+f1*exp(-m1))
         end do
      else
         if (d2.ge.0.0_WP) then
            vp=sqrt(d2)
            ch=cosh(vp)
            if (vp.gt.1.0e-4_WP) then
               sh=sinh(vp)/vp
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
         else
            wr=sqrt(-d2)
            ch=cos(wr)
            if (wr.gt.1.0e-4_WP) then
               sh=sin(wr)/wr
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
         end if
         do k=1,2
            Nk=merge(N11,-N11,k.eq.1)
            beta(k)=exp(-sig)*(ch-Nk*sh)
         end do
      end if
   end subroutine cf_beta2

   !> Round 5: 2x2 part of the real(16) exponential exp(-dt*S*L), L built from the rates in real(16) (as cf_ref16b), scaling and squaring, Taylor degree 30
   pure subroutine cf_ref16E(a,b,c,d,rT,rBl,rBg,dt,E)
      real(WP),     intent(in)  :: a,b,c,d,rT,rBl,rBg,dt
      real(QPk),    intent(out) :: E(2,2)
      real(QPk) :: S(2,2),L(2,2),X(2,2),Tk(2,2),nrm
      integer :: k,i,s2
      S=reshape([real(a,QPk),real(c,QPk),real(b,QPk),real(d,QPk)],[2,2])
      L=reshape([real(rBl,QPk)+real(rT,QPk),-real(rT,QPk),-real(rT,QPk),real(rBg,QPk)+real(rT,QPk)],[2,2])
      X=-real(dt,QPk)*matmul(S,L)
      nrm=maxval(sum(abs(X),dim=2))
      s2=0
      do while (nrm/2.0_QPk**s2.ge.0.5_QPk)
         s2=s2+1
      end do
      X=X/2.0_QPk**s2
      E=0.0_QPk; Tk=0.0_QPk
      do i=1,2
         E(i,i)=1.0_QPk; Tk(i,i)=1.0_QPk
      end do
      do k=1,30
         Tk=matmul(Tk,X)/real(k,QPk)
         E=E+Tk
      end do
      do i=1,s2
         E=matmul(E,E)
      end do
   end subroutine cf_ref16E

end module cf_tools
