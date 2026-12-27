!> Similarity solutions of a planar liquid at T_I (no conduction) evaporating into, or condensing from, a vapor-air gas
module evap_ref
   use precision,      only: WP
   use material_class, only: material
   implicit none
   private

   public :: evap_sol,evap_YI

   !> Table points and span in eta from the interface into the gas
   integer,  parameter :: ntab=4001
   real(WP), parameter :: span=12.0_WP

   type :: evap_sol
      !> Problem data
      real(WP) :: p,TI,YI,Tinf,Yinf,L,cp,k,Le,rhoD,rhoL,rho0,a0
      !> Saturation pressure of the pure substance at TI (eq. I4' only)
      real(WP) :: psat
      !> Conventional (constant density) solution
      real(WP) :: lamc,Tinfc
      !> EOS-density solution: interface position and mass flux in similarity variables
      real(WP) :: lam,mI
      !> Interface position s0 at time t0, set by the caller
      real(WP) :: s0=0.0_WP,t0=0.0_WP
      !> Table of the EOS-density solution on uniform eta from lam-span to lam
      real(WP) :: h
      real(WP), dimension(ntab) :: eta,T,Y,m,U,dT,dY
      class(material), pointer :: gas=>null()
   contains
      procedure :: init
      procedure :: s_ref,s_conv,mdot_ref,mdot_conv,mass_ref,mass_conv,ul_ref
      procedure :: prof_ref,prof_conv
      procedure, private :: rho_gas,rhs,shoot
   end type evap_sol

contains

   !> Vapor mass fraction of the equilibrium g_l(p,TI)=g_v(p*x_v,TI)
   real(WP) function evap_YI(gas,liq,p,TI) result(YI)
      class(material), intent(in) :: gas,liq
      real(WP), intent(in) :: p,TI
      real(WP) :: Rv,Ra,xv
      ! Gas constants from the ideal-gas densities of the pure species
      Rv=p/(gas%get_rho_from_p_T(p=p,T=TI,y=[1.0_WP,0.0_WP])*TI)
      Ra=p/(gas%get_rho_from_p_T(p=p,T=TI,y=[0.0_WP,1.0_WP])*TI)
      xv=exp((liq%get_g_from_p_T(p=p,T=TI,y=[1.0_WP])-gas%get_g_from_p_T(p=p,T=TI,y=[1.0_WP,0.0_WP]))/(Rv*TI))
      YI=xv*Ra/(xv*Ra+(1.0_WP-xv)*Rv)
   end function evap_YI

   !> Both solutions for the interface state (p,TI,YI) and the far vapor mass fraction Yinf
   subroutine init(this,gas,liq,psat,p,TI,YI,Yinf,k,Le)
      use messager, only: die
      class(evap_sol), intent(inout) :: this
      class(material), target, intent(in) :: gas
      class(material), intent(in) :: liq
      real(WP), intent(in) :: psat,p,TI,YI,Yinf,k,Le
      real(WP), dimension(2) :: hk
      this%gas=>gas
      this%psat=psat; this%p=p; this%TI=TI; this%YI=YI; this%Yinf=Yinf; this%k=k; this%Le=Le
      ! Latent heat, gas heat capacity, densities and diffusivities at the interface state
      call gas%get_hk_from_p_T(p=p,T=TI,y=[YI,1.0_WP-YI],hk=hk)
      this%L=hk(1)-liq%get_h_from_p_T(p=p,T=TI,y=[1.0_WP])
      this%cp=0.5_WP*(gas%get_h_from_p_T(p=p,T=TI+1.0_WP,y=[YI,1.0_WP-YI])-gas%get_h_from_p_T(p=p,T=TI-1.0_WP,y=[YI,1.0_WP-YI]))
      this%rho0=gas%get_rho_from_p_T(p=p,T=TI,y=[YI,1.0_WP-YI])
      this%rhoL=liq%get_rho_from_p_T(p=p,T=TI,y=[1.0_WP])
      this%a0=k/(this%rho0*this%cp)
      this%rhoD=k/(this%cp*Le)

      ! Conventional solution: f(lamc*sqrt(Le))=(YI-Yinf)/(1-YI) by bisection
      conventional: block
         real(WP) :: a,b,c,Bm
         integer :: it
         Bm=(YI-Yinf)/(1.0_WP-YI)
         a=-6.0_WP; b=6.0_WP
         if (f(a).gt.Bm.or.f(b).lt.Bm) call die('[evap_ref] No conventional solution in the bracket')
         do it=1,200
            c=0.5_WP*(a+b)
            if (f(c).gt.Bm) then; b=c; else; a=c; end if
         end do
         this%lamc=0.5_WP*(a+b)/sqrt(Le)
         this%Tinfc=TI+f(this%lamc)*this%L/this%cp
      end block conventional

      ! EOS density: shoot from the interface, m_I such that Y at the far end is Yinf (Illinois regula falsi)
      shooting: block
         real(WP) :: a,b,c,fa,fb,fc,cold
         real(WP), dimension(5) :: zend
         integer :: it,side
         a=0.7_WP*this%lamc; b=1.3_WP*this%lamc
         call this%shoot(a,zend); fa=zend(4)-Yinf
         call this%shoot(b,zend); fb=zend(4)-Yinf
         if (fa*fb.gt.0.0_WP) call die('[evap_ref] m_I is not bracketed')
         side=0; c=huge(1.0_WP)
         do it=1,200
            cold=c
            c=(a*fb-b*fa)/(fb-fa)
            call this%shoot(c,zend); fc=zend(4)-Yinf
            if (fc.eq.0.0_WP.or.abs(c-cold).lt.1.0e-13_WP) exit
            if (fc*fb.gt.0.0_WP) then
               b=c; fb=fc
               if (side.eq.-1) fa=0.5_WP*fa
               side=-1
            else
               a=c; fa=fc
               if (side.eq.1) fb=0.5_WP*fb
               side=1
            end if
         end do
         if (it.gt.200) call die('[evap_ref] m_I did not converge')
         this%mI=c
      end block shooting

      ! Table of the converged solution, far gas at rest: m=rho*eta/rho0
      fill_table: block
         real(WP), dimension(5) :: zend
         real(WP) :: rho_end
         integer :: i
         call this%shoot(this%mI,zend,store=.true.)
         this%Tinf=this%T(1)
         rho_end=this%rho_gas(this%T(1),this%Y(1))
         this%lam=this%m(1)*this%rho0/rho_end+span
         this%h=span/real(ntab-1,WP)
         do i=1,ntab
            this%eta(i)=this%lam-span+real(i-1,WP)*this%h
            this%U(i)=this%eta(i)-this%m(i)*this%rho0/this%rho_gas(this%T(i),this%Y(i))
         end do
      end block fill_table

   contains

      !> f(z)=sqrt(pi)*z*exp(z^2)*(1+erf z)
      real(WP) function f(z)
         real(WP), intent(in) :: z
         f=sqrt(acos(-1.0_WP))*z*erfc_scaled(-z)
      end function f

   end subroutine init

   !> Gas density from the EOS at the solution pressure
   real(WP) function rho_gas(this,T,Y)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: T,Y
      rho_gas=this%gas%get_rho_from_p_T(p=this%p,T=T,y=[Y,1.0_WP-Y])
   end function rho_gas

   !> d/ds of z=[m,T,T',Y,Y'], s=lam-eta the distance into the gas (primes are d/deta)
   function rhs(this,z) result(dz)
      class(evap_sol), intent(in) :: this
      real(WP), dimension(5), intent(in) :: z
      real(WP), dimension(5) :: dz
      dz(1)=-this%rho_gas(z(2),z(4))/this%rho0
      dz(2)=-z(3)
      dz(3)= 2.0_WP*z(1)*z(3)
      dz(4)=-z(5)
      dz(5)= 2.0_WP*this%Le*z(1)*z(5)
   end function rhs

   !> RK4 from the interface into the gas for a trial m_I; stores the table (interface at the last point)
   subroutine shoot(this,mI,z,store)
      class(evap_sol), intent(inout) :: this
      real(WP), intent(in) :: mI
      real(WP), dimension(5), intent(out) :: z
      logical, intent(in), optional :: store
      real(WP), dimension(5) :: k1,k2,k3,k4
      real(WP) :: ds
      logical :: keep
      integer :: n,i
      keep=.false.; if (present(store)) keep=store
      ds=span/real(ntab-1,WP)
      z=[mI,this%TI,-2.0_WP*mI*this%L/this%cp,this%YI,2.0_WP*this%Le*mI*(1.0_WP-this%YI)]
      do n=0,ntab-1
         if (keep) then
            i=ntab-n
            this%m(i)=z(1); this%T(i)=z(2); this%dT(i)=z(3); this%Y(i)=z(4); this%dY(i)=z(5)
         end if
         if (n.eq.ntab-1) exit
         k1=this%rhs(z)
         k2=this%rhs(z+0.5_WP*ds*k1)
         k3=this%rhs(z+0.5_WP*ds*k2)
         k4=this%rhs(z+ds*k3)
         z=z+ds*(k1+2.0_WP*k2+2.0_WP*k3+k4)/6.0_WP
      end do
   end subroutine shoot

   !> Interface position of the EOS-density solution
   real(WP) function s_ref(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      s_ref=this%s0+2.0_WP*this%lam*sqrt(this%a0)*(sqrt(t)-sqrt(this%t0))
   end function s_ref

   !> Interface position of the conventional solution
   real(WP) function s_conv(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      s_conv=this%s0+2.0_WP*this%lamc*sqrt(this%a0)*(sqrt(t)-sqrt(this%t0))
   end function s_conv

   !> Mass flux (positive for evaporation)
   real(WP) function mdot_ref(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mdot_ref=this%rho0*this%mI*sqrt(this%a0/t)
   end function mdot_ref

   real(WP) function mdot_conv(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mdot_conv=this%rho0*this%lamc*sqrt(this%a0/t)
   end function mdot_conv

   !> Evaporated mass per area since t0
   real(WP) function mass_ref(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mass_ref=2.0_WP*this%rho0*this%mI*sqrt(this%a0)*(sqrt(t)-sqrt(this%t0))
   end function mass_ref

   real(WP) function mass_conv(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mass_conv=2.0_WP*this%rho0*this%lamc*sqrt(this%a0)*(sqrt(t)-sqrt(this%t0))
   end function mass_conv

   !> Liquid velocity: mass balance across the interface
   real(WP) function ul_ref(this,t)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: t
      ul_ref=this%lam*sqrt(this%a0/t)-this%mdot_ref(t)/this%rhoL
   end function ul_ref

   !> T, Y_v and u of the EOS-density solution (cubic Hermite); interface values past the interface
   subroutine prof_ref(this,x,t,Tg,Yg,u)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: x,t
      real(WP), intent(out) :: Tg,Yg,u
      real(WP) :: e,tau,h00,h10,h01,h11,m
      integer :: i
      e=(x-(this%s0-2.0_WP*this%lam*sqrt(this%a0*this%t0)))/(2.0_WP*sqrt(this%a0*t))
      ! Far gas at rest past the table
      if (e.lt.this%eta(1)) then
         Tg=this%T(1); Yg=this%Y(1); u=0.0_WP
         return
      end if
      e=min(e,this%lam)
      i=max(1,min(int((e-this%eta(1))/this%h)+1,ntab-1))
      tau=(e-this%eta(i))/this%h
      h00=(1.0_WP+2.0_WP*tau)*(1.0_WP-tau)**2; h10=tau*(1.0_WP-tau)**2
      h01=tau**2*(3.0_WP-2.0_WP*tau);          h11=tau**2*(tau-1.0_WP)
      Tg=h00*this%T(i)+h10*this%h*this%dT(i)+h01*this%T(i+1)+h11*this%h*this%dT(i+1)
      Yg=h00*this%Y(i)+h10*this%h*this%dY(i)+h01*this%Y(i+1)+h11*this%h*this%dY(i+1)
      m=h00*this%m(i)+h10*this%h*this%rho_gas(this%T(i),this%Y(i))/this%rho0 &
      &+h01*this%m(i+1)+h11*this%h*this%rho_gas(this%T(i+1),this%Y(i+1))/this%rho0
      u=sqrt(this%a0/t)*(e-m*this%rho0/this%rho_gas(Tg,Yg))
   end subroutine prof_ref

   !> T and Y_v of the conventional solution; interface values past the interface
   subroutine prof_conv(this,x,t,Tg,Yg)
      class(evap_sol), intent(in) :: this
      real(WP), intent(in) :: x,t
      real(WP), intent(out) :: Tg,Yg
      real(WP) :: e,sLe
      e=(x-(this%s0-2.0_WP*this%lamc*sqrt(this%a0*this%t0)))/(2.0_WP*sqrt(this%a0*t))
      e=min(e,this%lamc)
      sLe=sqrt(this%Le)
      ! 1+erf(z)=erfc(-z)
      Tg=this%Tinfc+(this%TI-this%Tinfc)*erfc(-e)/erfc(-this%lamc)
      Yg=this%Yinf+(this%YI-this%Yinf)*erfc(-sLe*e)/erfc(-sLe*this%lamc)
   end subroutine prof_conv

end module evap_ref
