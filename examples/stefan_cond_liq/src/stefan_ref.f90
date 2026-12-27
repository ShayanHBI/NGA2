!> Similarity solutions of the planar Stefan problem with a conducting liquid: hot wall, pure vapor, conduction in both phases
module stefan_ref
   use precision,      only: WP
   use material_class, only: material
   implicit none
   private

   public :: stefan_sol

   !> Table points and span in eta of the liquid table
   integer,  parameter :: ntab=4001
   real(WP), parameter :: span=8.0_WP

   type :: stefan_sol
      !> Problem data (alpha_v=a0, alpha_l=al at (p,TI))
      real(WP) :: p,TI,Tw,Tinf,L,cpv,cpl,kv,kl,rho0,rhoL,a0,al
      !> Wall position and start time, set by the caller
      real(WP) :: xw=0.0_WP,t0=0.0_WP
      !> Conventional (constant density) solution: lambda and lambda_l
      real(WP) :: lamc,lamlc
      !> EOS-density solution: lambda, m_I, T' at the interface (vapor, liquid) and at the wall
      real(WP) :: lam,mI,dTvI,dTlI,dTw
      class(material), pointer :: gas=>null()
      class(material), pointer :: liq=>null()
      !> T' of the conventional solution at the interface (vapor, liquid) and at the wall
      real(WP), private :: cTvI,cTlI,cTw
      !> Vapor table on uniform eta from 0 to lam
      real(WP), private :: hv
      real(WP), dimension(ntab), private :: vT,vdT,vm
      !> Liquid table on uniform eta from lam to lam+span
      real(WP), private :: hl
      real(WP), dimension(ntab), private :: lT,ldT,lm,lP,ldP
   contains
      procedure :: init
      procedure :: s_ref,s_conv,mass_ref,mass_conv,mdot_ref,mdot_conv
      procedure :: Qv_ref,Qv_conv,Ql_ref,Ql_conv,Qw_ref,Qw_conv
      procedure :: flux_ref,flux_conv
      procedure :: prof_ref,prof_conv,pliq
      procedure, private :: rho_phase,rhs,shoot_vap,shoot_liq,solve_vap
   end type stefan_sol

contains

   !> Both solutions for wall superheat dTw and far liquid superheat dTl over TI at pressure p
   subroutine init(this,gas,liq,p,TI,dTw,dTl,kv,kl)
      use messager, only: die
      class(stefan_sol), intent(inout) :: this
      class(material), target, intent(in) :: gas,liq
      real(WP), intent(in) :: p,TI,dTw,dTl,kv,kl
      real(WP), parameter :: Pi=acos(-1.0_WP)
      if (dTw.le.0.0_WP) call die('[stefan_ref] Wall superheat must be positive')
      this%gas=>gas; this%liq=>liq
      this%p=p; this%TI=TI; this%Tw=TI+dTw; this%Tinf=TI+dTl; this%kv=kv; this%kl=kl
      ! Latent heat, heat capacities, densities and diffusivities at (p,TI)
      this%L=gas%get_h_from_p_T(p=p,T=TI,y=[1.0_WP,0.0_WP])-liq%get_h_from_p_T(p=p,T=TI,y=[1.0_WP])
      this%cpv=0.5_WP*(gas%get_h_from_p_T(p=p,T=TI+1.0_WP,y=[1.0_WP,0.0_WP])-gas%get_h_from_p_T(p=p,T=TI-1.0_WP,y=[1.0_WP,0.0_WP]))
      this%cpl=0.5_WP*(liq%get_h_from_p_T(p=p,T=TI+1.0_WP,y=[1.0_WP])-liq%get_h_from_p_T(p=p,T=TI-1.0_WP,y=[1.0_WP]))
      this%rho0=gas%get_rho_from_p_T(p=p,T=TI,y=[1.0_WP,0.0_WP])
      this%rhoL=liq%get_rho_from_p_T(p=p,T=TI,y=[1.0_WP])
      this%a0=kv/(this%rho0*this%cpv)
      this%al=kl/(this%rhoL*this%cpl)

      ! Conventional solution: energy balance (I2) solved for lambda by bisection
      conventional: block
         real(WP) :: a,b,c,r
         integer :: it
         r=this%rho0/this%rhoL
         a=1.0e-6_WP; b=10.0_WP
         if (F(a).gt.0.0_WP.or.F(b).lt.0.0_WP) call die('[stefan_ref] No conventional solution in the bracket')
         do it=1,200
            c=0.5_WP*(a+b)
            if (F(c).gt.0.0_WP) then; b=c; else; a=c; end if
         end do
         this%lamc=0.5_WP*(a+b)
         this%lamlc=r*this%lamc*sqrt(this%a0/this%al)
         this%cTvI=-dTw*2.0_WP/sqrt(Pi)*exp(-this%lamc**2)/erf(this%lamc)
         this%cTw =-dTw*2.0_WP/sqrt(Pi)/erf(this%lamc)
         this%cTlI= dTl*2.0_WP/sqrt(Pi)*sqrt(this%a0/this%al)/erfc_scaled(this%lamlc)
      end block conventional

      ! EOS density: lambda such that T at the far end of the liquid is Tinf (Illinois regula falsi)
      shooting: block
         real(WP) :: a,b,c,fa,fb,fc,cold
         integer :: it,side
         a=0.6_WP*this%lamc; b=1.3_WP*this%lamc
         fa=miss(a); fb=miss(b)
         if (fa*fb.gt.0.0_WP) call die('[stefan_ref] lambda is not bracketed')
         side=0; c=huge(1.0_WP)
         do it=1,200
            cold=c
            c=(a*fb-b*fa)/(fb-fa)
            fc=miss(c)
            if (fc.eq.0.0_WP.or.abs(c-cold).le.1.0e-13_WP*abs(c)) exit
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
         if (it.gt.200) call die('[stefan_ref] lambda did not converge')
         this%lam=c
      end block shooting

      ! Tables of the converged solution
      fill_tables: block
         real(WP), dimension(4) :: z
         real(WP) :: g
         call this%solve_vap(this%lam,g,z)
         call this%shoot_vap(this%lam,g,z,store=.true.)
         this%dTw=g; this%mI=z(1); this%dTvI=z(3)
         this%dTlI=(2.0_WP*this%kv*this%L/this%cpv*this%mI+this%kv*this%dTvI)/this%kl
         call this%shoot_liq(this%lam,this%mI,this%dTlI,z,store=.true.)
      end block fill_tables

   contains

      !> Residual of (I2) for constant densities, increasing in lambda
      real(WP) function F(l)
         real(WP), intent(in) :: l
         real(WP) :: ll
         ll=this%rho0/this%rhoL*l*sqrt(this%a0/this%al)
         F=this%rho0*this%L*l*sqrt(this%a0)-this%kv*dTw*exp(-l*l)/(sqrt(Pi*this%a0)*erf(l))-this%kl*dTl/(sqrt(Pi*this%al)*erfc_scaled(ll))
      end function F

      !> Far liquid temperature error for a trial lambda, interface slope of the liquid from (I2)
      real(WP) function miss(lam)
         real(WP), intent(in) :: lam
         real(WP), dimension(4) :: z
         real(WP) :: g,mI,dTlI
         call this%solve_vap(lam,g,z)
         mI=z(1)
         dTlI=(2.0_WP*this%kv*this%L/this%cpv*mI+this%kv*z(3))/this%kl
         call this%shoot_liq(lam,mI,dTlI,z)
         miss=z(2)-this%Tinf
      end function miss

   end subroutine init

   !> Wall slope g such that T(lam)=TI, with the vapor state z at lam
   subroutine solve_vap(this,lam,g,z)
      use messager, only: die
      class(stefan_sol), intent(inout) :: this
      real(WP), intent(in) :: lam
      real(WP), intent(out) :: g
      real(WP), dimension(4), intent(out) :: z
      real(WP) :: a,b,c,fa,fb,fc,cold
      integer :: it,side
      a=-8.0_WP*(this%Tw-this%TI)/lam; b=-0.05_WP*(this%Tw-this%TI)/lam
      call this%shoot_vap(lam,a,z); fa=z(2)-this%TI
      call this%shoot_vap(lam,b,z); fb=z(2)-this%TI
      if (fa*fb.gt.0.0_WP) call die('[stefan_ref] Wall slope is not bracketed')
      side=0; c=huge(1.0_WP)
      do it=1,200
         cold=c
         c=(a*fb-b*fa)/(fb-fa)
         call this%shoot_vap(lam,c,z); fc=z(2)-this%TI
         if (fc.eq.0.0_WP.or.abs(c-cold).le.1.0e-13_WP*abs(c)) exit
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
      if (it.gt.200) call die('[stefan_ref] Wall slope did not converge')
      g=c
   end subroutine solve_vap

   !> Density of a phase from the EOS at the solution pressure
   real(WP) function rho_phase(this,liquid,Temp)
      class(stefan_sol), intent(in) :: this
      logical, intent(in) :: liquid
      real(WP), intent(in) :: Temp
      if (liquid) then
         rho_phase=this%liq%get_rho_from_p_T(p=this%p,T=Temp,y=[1.0_WP])
      else
         rho_phase=this%gas%get_rho_from_p_T(p=this%p,T=Temp,y=[1.0_WP,0.0_WP])
      end if
   end function rho_phase

   !> d/deta of z=[m,T,T',P] (P is the liquid pressure integral)
   function rhs(this,liquid,eta,z) result(dz)
      class(stefan_sol), intent(in) :: this
      logical, intent(in) :: liquid
      real(WP), intent(in) :: eta
      real(WP), dimension(4), intent(in) :: z
      real(WP), dimension(4) :: dz
      real(WP) :: rho,A,h,drho,U,dU
      rho=this%rho_phase(liquid,z(2))
      A=1.0_WP; if (liquid) A=this%cpl*this%kv/(this%cpv*this%kl)
      dz(1)=rho/this%rho0
      dz(2)=z(3)
      dz(3)=-2.0_WP*A*z(1)*z(3)
      dz(4)=0.0_WP
      if (liquid) then
         ! drho/deta from a 4th-order difference of the EOS density
         h=1.0e-3_WP*z(2)
         drho=(-this%rho_phase(liquid,z(2)+2.0_WP*h)+8.0_WP*this%rho_phase(liquid,z(2)+h) &
         &     -8.0_WP*this%rho_phase(liquid,z(2)-h)+this%rho_phase(liquid,z(2)-2.0_WP*h))/(12.0_WP*h)*z(3)
         U=eta-z(1)*this%rho0/rho
         dU=this%rho0*z(1)*drho/rho**2
         dz(4)=rho*(U+(eta-U)*dU)
      end if
   end function rhs

   !> RK4 across the vapor from the wall (slope g) to eta=lam
   subroutine shoot_vap(this,lam,g,z,store)
      class(stefan_sol), intent(inout) :: this
      real(WP), intent(in) :: lam,g
      real(WP), dimension(4), intent(out) :: z
      logical, intent(in), optional :: store
      real(WP), dimension(4) :: k1,k2,k3,k4
      real(WP) :: h,eta
      logical :: keep
      integer :: n
      keep=.false.; if (present(store)) keep=store
      h=lam/real(ntab-1,WP)
      if (keep) this%hv=h
      z=[0.0_WP,this%Tw,g,0.0_WP]
      do n=1,ntab
         if (keep) then
            this%vm(n)=z(1); this%vT(n)=z(2); this%vdT(n)=z(3)
         end if
         if (n.eq.ntab) exit
         eta=real(n-1,WP)*h
         k1=this%rhs(.false.,eta,z)
         k2=this%rhs(.false.,eta+0.5_WP*h,z+0.5_WP*h*k1)
         k3=this%rhs(.false.,eta+0.5_WP*h,z+0.5_WP*h*k2)
         k4=this%rhs(.false.,eta+h,z+h*k3)
         z=z+h*(k1+2.0_WP*k2+2.0_WP*k3+k4)/6.0_WP
      end do
   end subroutine shoot_vap

   !> RK4 across the liquid from the interface to eta=lam+span
   subroutine shoot_liq(this,lam,mI,dTlI,z,store)
      class(stefan_sol), intent(inout) :: this
      real(WP), intent(in) :: lam,mI,dTlI
      real(WP), dimension(4), intent(out) :: z
      logical, intent(in), optional :: store
      real(WP), dimension(4) :: k1,k2,k3,k4
      real(WP) :: h,eta
      logical :: keep
      integer :: n
      keep=.false.; if (present(store)) keep=store
      h=span/real(ntab-1,WP)
      if (keep) this%hl=h
      z=[mI,this%TI,dTlI,0.0_WP]
      do n=1,ntab
         eta=lam+real(n-1,WP)*h
         k1=this%rhs(.true.,eta,z)
         if (keep) then
            this%lm(n)=z(1); this%lT(n)=z(2); this%ldT(n)=z(3); this%lP(n)=z(4); this%ldP(n)=k1(4)
         end if
         if (n.eq.ntab) exit
         k2=this%rhs(.true.,eta+0.5_WP*h,z+0.5_WP*h*k1)
         k3=this%rhs(.true.,eta+0.5_WP*h,z+0.5_WP*h*k2)
         k4=this%rhs(.true.,eta+h,z+h*k3)
         z=z+h*(k1+2.0_WP*k2+2.0_WP*k3+k4)/6.0_WP
      end do
   end subroutine shoot_liq

   !> Interface position of the EOS-density solution
   real(WP) function s_ref(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      s_ref=this%xw+2.0_WP*this%lam*sqrt(this%a0*t)
   end function s_ref

   !> Interface position of the conventional solution
   real(WP) function s_conv(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      s_conv=this%xw+2.0_WP*this%lamc*sqrt(this%a0*t)
   end function s_conv

   !> Evaporated mass per area since t0
   real(WP) function mass_ref(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mass_ref=2.0_WP*this%rho0*this%mI*sqrt(this%a0)*(sqrt(t)-sqrt(this%t0))
   end function mass_ref

   real(WP) function mass_conv(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mass_conv=2.0_WP*this%rho0*this%lamc*sqrt(this%a0)*(sqrt(t)-sqrt(this%t0))
   end function mass_conv

   !> Mass flux (positive for evaporation)
   real(WP) function mdot_ref(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mdot_ref=this%rho0*this%mI*sqrt(this%a0/t)
   end function mdot_ref

   real(WP) function mdot_conv(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      mdot_conv=this%rho0*this%lamc*sqrt(this%a0/t)
   end function mdot_conv

   !> Heat arriving at the interface from the vapor side per area since t0
   real(WP) function Qv_ref(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      Qv_ref=-this%kv*this%dTvI*(sqrt(t)-sqrt(this%t0))/sqrt(this%a0)
   end function Qv_ref

   real(WP) function Qv_conv(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      Qv_conv=-this%kv*this%cTvI*(sqrt(t)-sqrt(this%t0))/sqrt(this%a0)
   end function Qv_conv

   !> Heat arriving at the interface from the liquid side per area since t0
   real(WP) function Ql_ref(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      Ql_ref=this%kl*this%dTlI*(sqrt(t)-sqrt(this%t0))/sqrt(this%a0)
   end function Ql_ref

   real(WP) function Ql_conv(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      Ql_conv=this%kl*this%cTlI*(sqrt(t)-sqrt(this%t0))/sqrt(this%a0)
   end function Ql_conv

   !> Wall heat per area since t0
   real(WP) function Qw_ref(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      Qw_ref=-this%kv*this%dTw*(sqrt(t)-sqrt(this%t0))/sqrt(this%a0)
   end function Qw_ref

   real(WP) function Qw_conv(this,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      Qw_conv=-this%kv*this%cTw*(sqrt(t)-sqrt(this%t0))/sqrt(this%a0)
   end function Qw_conv

   !> Instantaneous heat fluxes into the interface: qv=-kv T_x|v, ql=+kl T_x|l
   subroutine flux_ref(this,t,qv,ql)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      real(WP), intent(out) :: qv,ql
      qv=-this%kv*this%dTvI/(2.0_WP*sqrt(this%a0*t))
      ql= this%kl*this%dTlI/(2.0_WP*sqrt(this%a0*t))
   end subroutine flux_ref

   subroutine flux_conv(this,t,qv,ql)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: t
      real(WP), intent(out) :: qv,ql
      qv=-this%kv*this%cTvI/(2.0_WP*sqrt(this%a0*t))
      ql= this%kl*this%cTlI/(2.0_WP*sqrt(this%a0*t))
   end subroutine flux_conv

   !> T and u of the EOS-density solution in the vapor or liquid table (cubic Hermite)
   subroutine prof_ref(this,x,t,liquid,Temp,u)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: x,t
      logical, intent(in) :: liquid
      real(WP), intent(out) :: Temp,u
      real(WP) :: e,eta_i,tau,h,h00,h10,h01,h11,m
      integer :: i
      if (x.le.this%xw) then
         Temp=this%Tw; u=0.0_WP
         return
      end if
      e=(x-this%xw)/(2.0_WP*sqrt(this%a0*t))
      if (liquid) then
         e=max(e,this%lam)
         ! Far liquid past the table
         if (e.gt.this%lam+span) then
            Temp=this%Tinf
            u=sqrt(this%a0/t)*(this%lam+span-this%lm(ntab)*this%rho0/this%rho_phase(.true.,this%lT(ntab)))
            return
         end if
         h=this%hl
         i=max(1,min(int((e-this%lam)/h)+1,ntab-1))
         eta_i=this%lam+real(i-1,WP)*h
      else
         e=min(e,this%lam)
         h=this%hv
         i=max(1,min(int(e/h)+1,ntab-1))
         eta_i=real(i-1,WP)*h
      end if
      tau=(e-eta_i)/h
      h00=(1.0_WP+2.0_WP*tau)*(1.0_WP-tau)**2; h10=tau*(1.0_WP-tau)**2
      h01=tau**2*(3.0_WP-2.0_WP*tau);          h11=tau**2*(tau-1.0_WP)
      if (liquid) then
         Temp=h00*this%lT(i)+h10*h*this%ldT(i)+h01*this%lT(i+1)+h11*h*this%ldT(i+1)
         m=h00*this%lm(i)+h10*h*this%rho_phase(.true.,this%lT(i))/this%rho0 &
         &+h01*this%lm(i+1)+h11*h*this%rho_phase(.true.,this%lT(i+1))/this%rho0
      else
         Temp=h00*this%vT(i)+h10*h*this%vdT(i)+h01*this%vT(i+1)+h11*h*this%vdT(i+1)
         m=h00*this%vm(i)+h10*h*this%rho_phase(.false.,this%vT(i))/this%rho0 &
         &+h01*this%vm(i+1)+h11*h*this%rho_phase(.false.,this%vT(i+1))/this%rho0
      end if
      u=sqrt(this%a0/t)*(e-m*this%rho0/this%rho_phase(liquid,Temp))
   end subroutine prof_ref

   !> T and u of the conventional solution in the vapor or liquid
   subroutine prof_conv(this,x,t,liquid,Temp,u)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: x,t
      logical, intent(in) :: liquid
      real(WP), intent(out) :: Temp,u
      real(WP) :: e,r,z
      if (x.le.this%xw) then
         Temp=this%Tw; u=0.0_WP
         return
      end if
      e=(x-this%xw)/(2.0_WP*sqrt(this%a0*t))
      if (liquid) then
         e=max(e,this%lamc)
         r=this%rho0/this%rhoL
         z=sqrt(this%a0/this%al)*(e-(1.0_WP-r)*this%lamc)
         Temp=this%Tinf+(this%TI-this%Tinf)*erfc(z)/erfc(this%lamlc)
         u=(1.0_WP-r)*this%lamc*sqrt(this%a0/t)
      else
         e=min(e,this%lamc)
         Temp=this%Tw-(this%Tw-this%TI)*erf(e)/erf(this%lamc)
         u=0.0_WP
      end if
   end subroutine prof_conv

   !> Liquid pressure of the EOS-density solution, p at and left of the interface
   real(WP) function pliq(this,x,t)
      class(stefan_sol), intent(in) :: this
      real(WP), intent(in) :: x,t
      real(WP) :: e,tau,h,P_,rho_inf,U_inf,xend
      integer :: i
      pliq=this%p
      e=(x-this%xw)/(2.0_WP*sqrt(this%a0*t))
      if (e.le.this%lam) return
      h=this%hl
      if (e.gt.this%lam+span) then
         ! Past the table: linear in x with slope rho_inf u_inf/(2t)
         rho_inf=this%rho_phase(.true.,this%lT(ntab))
         U_inf=this%lam+span-this%lm(ntab)*this%rho0/rho_inf
         xend=this%xw+2.0_WP*sqrt(this%a0*t)*(this%lam+span)
         pliq=this%p+this%a0/t*this%lP(ntab)+rho_inf*sqrt(this%a0/t)*U_inf/(2.0_WP*t)*(x-xend)
         return
      end if
      i=max(1,min(int((e-this%lam)/h)+1,ntab-1))
      tau=(e-this%lam-real(i-1,WP)*h)/h
      P_=(1.0_WP+2.0_WP*tau)*(1.0_WP-tau)**2*this%lP(i)+tau*(1.0_WP-tau)**2*h*this%ldP(i) &
      &+tau**2*(3.0_WP-2.0_WP*tau)*this%lP(i+1)+tau**2*(tau-1.0_WP)*h*this%ldP(i+1)
      pliq=this%p+this%a0/t*P_
   end function pliq

end module stefan_ref
