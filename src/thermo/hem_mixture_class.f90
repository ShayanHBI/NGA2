!> Homogeneous-equilibrium liquid-vapor mixture (HEM) of a liquid and a vapor material (pure substances, ns=1).
!> State from (rho,e): pure vapor if not supersaturated, saturated mixture inside the dome, compressed liquid below it
!> (cj_evaporation_front.md Sec. 2). p_s(T) is tabulated at initialization on the lowest root of g_l=g_v.
module hem_mixture_class
   use precision,      only: WP
   use material_class, only: material
   implicit none
   private

   public :: hem_mixture

   !> Branch of a state
   integer, parameter, public :: HEM_VAPOR=1,HEM_DOME=2,HEM_LIQUID=3

   type, extends(material) :: hem_mixture
      class(material), pointer :: liq=>null()             !< Liquid EOS
      class(material), pointer :: vap=>null()             !< Vapor EOS
      integer :: nT=0                                      !< Saturation table size
      real(WP) :: Tmin,Tmax,dT                             !< Table range and step (Tmax: last T with a saturation root)
      real(WP), dimension(:), allocatable :: lnps          !< ln p_s on the table
   contains
      procedure :: initialize
      procedure :: psat
      procedure :: Tsat
      procedure :: flash
      procedure :: get_p_from_rho_e
      procedure :: get_T_from_rho_e
      procedure :: get_c_from_rho_e
      procedure :: get_cv_from_rho_e
      procedure :: get_gruneisen_from_rho_e
      procedure :: get_T_from_p_rho
      procedure :: get_c_from_p_rho
      procedure :: get_e_from_p_rho
      procedure :: get_rhoe_from_p_rho
      procedure :: get_e_from_p_T
      procedure :: get_rho_from_p_T
      procedure :: get_p_from_rho_T
      procedure :: get_cv_from_rho_T
      procedure :: get_h_from_p_T
      procedure :: get_hk_from_p_T
      procedure :: get_s_from_p_T
      procedure :: get_g_from_p_T
      procedure :: get_rhoe_from_p_T
      procedure :: print
      procedure :: finalize
   end type hem_mixture

   real(WP), dimension(1), parameter :: y1=[1.0_WP]
   real(WP), parameter :: hrel=1.0e-6_WP   !< Relative step of the finite-difference derivatives

contains

   !> Store the phase EOS and tabulate p_s(T) for T in [Tmin,Tmax] (truncated where (1) has no root)
   subroutine initialize(this,liq,vap,Tmin,Tmax,nT,name)
      use messager, only: die
      class(hem_mixture), intent(inout) :: this
      class(material), target, intent(in) :: liq,vap
      real(WP), intent(in) :: Tmin,Tmax
      integer, intent(in) :: nT
      character(len=*), intent(in), optional :: name
      integer :: n,last
      real(WP) :: T,ps
      logical :: ok
      if (liq%ns.ne.1.or.vap%ns.ne.1) call die('[hem_mixture initialize] liquid and vapor must be pure substances')
      this%liq=>liq; this%vap=>vap
      this%ns=1; this%name='hem_mixture'; if (present(name)) this%name=name
      if (allocated(this%species_names)) deallocate(this%species_names)
      allocate(this%species_names(1)); this%species_names(1)=this%name
      this%Tmin=Tmin; this%nT=nT; this%dT=(Tmax-Tmin)/real(nT-1,WP)
      if (allocated(this%lnps)) deallocate(this%lnps)
      allocate(this%lnps(nT))
      last=0
      do n=1,nT
         T=Tmin+real(n-1,WP)*this%dT
         call saturation_root(liq,vap,T,ps,ok)
         if (.not.ok) exit
         this%lnps(n)=log(ps); last=n
      end do
      if (last.lt.2) call die('[hem_mixture initialize] no saturation root in [Tmin,Tmax]')
      this%nT=last; this%Tmax=Tmin+real(last-1,WP)*this%dT
   end subroutine initialize

   !> Lowest root of g_l(p,T)=g_v(p,T): f=g_l-g_v falls with p until v_v=v_l, so the root lies below that pressure
   subroutine saturation_root(liq,vap,T,ps,ok)
      class(material), intent(in) :: liq,vap
      real(WP), intent(in) :: T
      real(WP), intent(out) :: ps
      logical, intent(out) :: ok
      real(WP) :: a,b,m
      integer :: it
      ! Pressure where the vapor becomes as dense as the liquid (ln p bisection)
      a=log(1.0e-40_WP); b=log(1.0e12_WP)
      do it=1,200
         m=0.5_WP*(a+b)
         if (vap%get_rho_from_p_T(exp(m),T,y1).lt.liq%get_rho_from_p_T(exp(m),T,y1)) then; a=m; else; b=m; end if
      end do
      ! Root of g_l-g_v between the lowest pressure and that point
      b=a; a=log(1.0e-40_WP); ok=.false.; ps=0.0_WP
      if (f(a).le.0.0_WP.or.f(b).ge.0.0_WP) return
      do it=1,200
         m=0.5_WP*(a+b)
         if (f(m).gt.0.0_WP) then; a=m; else; b=m; end if
      end do
      ps=exp(0.5_WP*(a+b)); ok=.true.
   contains
      real(WP) function f(lp)
         real(WP), intent(in) :: lp
         f=liq%get_g_from_p_T(exp(lp),T,y1)-vap%get_g_from_p_T(exp(lp),T,y1)
      end function f
   end subroutine saturation_root

   !> Saturation pressure (linear interpolation of ln p_s; extrapolated with the end slopes)
   real(WP) function psat(this,T)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: T
      real(WP) :: s
      integer :: n
      s=(T-this%Tmin)/this%dT
      n=max(1,min(this%nT-1,int(s)+1))
      s=s-real(n-1,WP)
      psat=exp(this%lnps(n)+s*(this%lnps(n+1)-this%lnps(n)))
   end function psat

   !> Saturation temperature (inverse of the monotone table)
   real(WP) function Tsat(this,p)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p
      real(WP) :: lp,s
      integer :: lo,hi,mid
      lp=log(max(p,tiny(1.0_WP)))
      lo=1; hi=this%nT
      if (lp.le.this%lnps(1)) then
         hi=2
      else if (lp.ge.this%lnps(this%nT)) then
         lo=this%nT-1
      else
         do while (hi-lo.gt.1)
            mid=(lo+hi)/2
            if (this%lnps(mid).le.lp) then; lo=mid; else; hi=mid; end if
         end do
      end if
      hi=lo+1
      s=(lp-this%lnps(lo))/(this%lnps(hi)-this%lnps(lo))
      Tsat=this%Tmin+(real(lo-1,WP)+s)*this%dT
   end function Tsat

   !> Equilibrium state (p,T,Y,branch) from (rho,e)
   subroutine flash(this,rho,e,p,T,Y,branch)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), intent(out) :: p,T,Y
      integer, intent(out) :: branch
      real(WP) :: v,Ta,Tb,ra,rb,Tc,rc
      integer :: it,side
      v=1.0_WP/rho
      ! Vapor branch: vapor that is not supersaturated
      T=this%vap%get_T_from_rho_e(rho,e,y1); p=this%vap%get_p_from_rho_e(rho,e,y1)
      if (T.gt.this%Tmax.or.(p.gt.0.0_WP.and.T.gt.0.0_WP.and.p.le.this%psat(T))) then
         Y=1.0_WP; branch=HEM_VAPOR; return
      end if
      ! Dome branch: root of r(T) (eq. 3) by the Illinois method on [Tmin,Tmax]
      Ta=this%Tmin; Tb=this%Tmax; ra=r(Ta); rb=r(Tb)
      if (rb.lt.0.0_WP) then
         ! Hotter than the top of the table: vapor
         Y=1.0_WP; branch=HEM_VAPOR; return
      end if
      if (ra.gt.0.0_WP) then
         ! Colder than the bottom of the table: compressed liquid if denser than saturated liquid, else mixture at Tmin
         T=this%Tmin; Y=mixY(T)
         if (Y.le.0.0_WP) then
            p=this%liq%get_p_from_rho_e(rho,e,y1); T=this%liq%get_T_from_rho_e(rho,e,y1); Y=0.0_WP; branch=HEM_LIQUID
         else
            p=this%psat(T); Y=min(Y,1.0_WP); branch=HEM_DOME
         end if
         return
      end if
      side=0
      do it=1,200
         Tc=(Ta*rb-Tb*ra)/(rb-ra); rc=r(Tc)
         if (abs(rc).le.1.0e-12_WP*abs(e)+1.0e-9_WP.or.Tb-Ta.lt.1.0e-12_WP*Tb) exit
         if (rc*rb.gt.0.0_WP) then
            Tb=Tc; rb=rc; if (side.eq.-1) ra=0.5_WP*ra; side=-1
         else
            Ta=Tc; ra=rc; if (side.eq.+1) rb=0.5_WP*rb; side=+1
         end if
      end do
      T=Tc; p=this%psat(T); Y=mixY(T)
      branch=HEM_DOME
      if (Y.lt.0.0_WP) then
         p=this%liq%get_p_from_rho_e(rho,e,y1); T=this%liq%get_T_from_rho_e(rho,e,y1); Y=0.0_WP; branch=HEM_LIQUID
      else if (Y.gt.1.0_WP) then
         p=this%vap%get_p_from_rho_e(rho,e,y1); T=this%vap%get_T_from_rho_e(rho,e,y1); Y=1.0_WP; branch=HEM_VAPOR
      end if
   contains
      real(WP) function mixY(TT)
         real(WP), intent(in) :: TT
         real(WP) :: ps,vl,vv
         ps=this%psat(TT)
         vl=1.0_WP/this%liq%get_rho_from_p_T(ps,TT,y1); vv=1.0_WP/this%vap%get_rho_from_p_T(ps,TT,y1)
         mixY=(v-vl)/(vv-vl)
      end function mixY
      real(WP) function r(TT)
         real(WP), intent(in) :: TT
         real(WP) :: ps,YY
         ps=this%psat(TT); YY=mixY(TT)
         r=YY*this%vap%get_e_from_p_T(ps,TT,y1)+(1.0_WP-YY)*this%liq%get_e_from_p_T(ps,TT,y1)-e
      end function r
   end subroutine flash

   real(WP) function get_p_from_rho_e(this,rho,e,y) result(p)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: T,Ym
      integer :: br
      call this%flash(rho,e,p,T,Ym,br)
   end function get_p_from_rho_e

   real(WP) function get_T_from_rho_e(this,rho,e,y) result(T)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: p,Ym
      integer :: br
      call this%flash(rho,e,p,T,Ym,br)
   end function get_T_from_rho_e

   !> c^2=(dp/drho)_e+p/rho^2 (dp/de)_rho: phase value outside the dome, centred differences inside it
   real(WP) function get_c_from_rho_e(this,rho,e,y) result(c)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: p,T,Ym,dr,de,dpdr,dpde
      integer :: br
      call this%flash(rho,e,p,T,Ym,br)
      select case (br)
      case (HEM_VAPOR);  c=this%vap%get_c_from_rho_e(rho,e,y1)
      case (HEM_LIQUID); c=this%liq%get_c_from_rho_e(rho,e,y1)
      case default
         dr=hrel*rho; de=hrel*max(abs(e),1.0_WP)
         dpdr=(this%get_p_from_rho_e(rho+dr,e,y1)-this%get_p_from_rho_e(rho-dr,e,y1))/(2.0_WP*dr)
         dpde=(this%get_p_from_rho_e(rho,e+de,y1)-this%get_p_from_rho_e(rho,e-de,y1))/(2.0_WP*de)
         c=sqrt(max(dpdr+p/rho**2*dpde,tiny(1.0_WP)))
      end select
   end function get_c_from_rho_e

   real(WP) function get_cv_from_rho_e(this,rho,e,y) result(cv)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: p,T,Ym,de
      integer :: br
      call this%flash(rho,e,p,T,Ym,br)
      select case (br)
      case (HEM_VAPOR);  cv=this%vap%get_cv_from_rho_e(rho,e,y1)
      case (HEM_LIQUID); cv=this%liq%get_cv_from_rho_e(rho,e,y1)
      case default
         de=hrel*max(abs(e),1.0_WP)
         cv=2.0_WP*de/(this%get_T_from_rho_e(rho,e+de,y1)-this%get_T_from_rho_e(rho,e-de,y1))
      end select
   end function get_cv_from_rho_e

   !> Gruneisen coefficient (1/rho)(dp/de)_rho
   real(WP) function get_gruneisen_from_rho_e(this,rho,e,y) result(G)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: p,T,Ym,de
      integer :: br
      call this%flash(rho,e,p,T,Ym,br)
      select case (br)
      case (HEM_VAPOR);  G=this%vap%get_gruneisen_from_rho_e(rho,e,y1)
      case (HEM_LIQUID); G=this%liq%get_gruneisen_from_rho_e(rho,e,y1)
      case default
         de=hrel*max(abs(e),1.0_WP)
         G=(this%get_p_from_rho_e(rho,e+de,y1)-this%get_p_from_rho_e(rho,e-de,y1))/(2.0_WP*de*rho)
      end select
   end function get_gruneisen_from_rho_e

   !> Specific internal energy from (p,rho): vapor if v>=v_v(p,Ts), liquid if v<=v_l(p,Ts), mixture between
   real(WP) function get_e_from_p_rho(this,p,rho,y) result(e)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: Ts,vl,vv,v,Ym
      v=1.0_WP/rho
      if (p.le.exp(this%lnps(1))) then
         e=this%vap%get_e_from_p_rho(p,rho,y1); return
      end if
      if (p.ge.exp(this%lnps(this%nT))) then
         if (this%vap%get_T_from_p_rho(p,rho,y1).gt.this%Tmax) then
            e=this%vap%get_e_from_p_rho(p,rho,y1)
         else
            e=this%liq%get_e_from_p_rho(p,rho,y1)
         end if
         return
      end if
      Ts=this%Tsat(p)
      vl=1.0_WP/this%liq%get_rho_from_p_T(p,Ts,y1); vv=1.0_WP/this%vap%get_rho_from_p_T(p,Ts,y1)
      if (v.ge.vv) then
         e=this%vap%get_e_from_p_rho(p,rho,y1)
      else if (v.le.vl) then
         e=this%liq%get_e_from_p_rho(p,rho,y1)
      else
         Ym=(v-vl)/(vv-vl)
         e=Ym*this%vap%get_e_from_p_T(p,Ts,y1)+(1.0_WP-Ym)*this%liq%get_e_from_p_T(p,Ts,y1)
      end if
   end function get_e_from_p_rho

   real(WP) function get_rhoe_from_p_rho(this,p,rho,y) result(rhoe)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      rhoe=rho*this%get_e_from_p_rho(p,rho,y1)
   end function get_rhoe_from_p_rho

   real(WP) function get_T_from_p_rho(this,p,rho,y) result(T)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      T=this%get_T_from_rho_e(rho,this%get_e_from_p_rho(p,rho,y1),y1)
   end function get_T_from_p_rho

   real(WP) function get_c_from_p_rho(this,p,rho,y) result(c)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      c=this%get_c_from_rho_e(rho,this%get_e_from_p_rho(p,rho,y1),y1)
   end function get_c_from_p_rho

   !> Phase stable at (p,T) off saturation: vapor above T_s(p), liquid below
   logical function vapor_at(this,p,T)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      vapor_at=T.ge.this%Tsat(p)
   end function vapor_at

   real(WP) function get_e_from_p_T(this,p,T,y) result(e)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      if (vapor_at(this,p,T)) then; e=this%vap%get_e_from_p_T(p,T,y1); else; e=this%liq%get_e_from_p_T(p,T,y1); end if
   end function get_e_from_p_T

   real(WP) function get_rho_from_p_T(this,p,T,y) result(rho)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      if (vapor_at(this,p,T)) then; rho=this%vap%get_rho_from_p_T(p,T,y1); else; rho=this%liq%get_rho_from_p_T(p,T,y1); end if
   end function get_rho_from_p_T

   real(WP) function get_h_from_p_T(this,p,T,y) result(h)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      if (vapor_at(this,p,T)) then; h=this%vap%get_h_from_p_T(p,T,y1); else; h=this%liq%get_h_from_p_T(p,T,y1); end if
   end function get_h_from_p_T

   subroutine get_hk_from_p_T(this,p,T,y,hk)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      real(WP), dimension(:), intent(out) :: hk
      hk(1)=this%get_h_from_p_T(p,T,y1)
   end subroutine get_hk_from_p_T

   real(WP) function get_s_from_p_T(this,p,T,y) result(s)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      if (vapor_at(this,p,T)) then; s=this%vap%get_s_from_p_T(p,T,y1); else; s=this%liq%get_s_from_p_T(p,T,y1); end if
   end function get_s_from_p_T

   real(WP) function get_g_from_p_T(this,p,T,y) result(g)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      g=min(this%vap%get_g_from_p_T(p,T,y1),this%liq%get_g_from_p_T(p,T,y1))
   end function get_g_from_p_T

   real(WP) function get_rhoe_from_p_T(this,p,T,y) result(rhoe)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      rhoe=this%get_rho_from_p_T(p,T,y1)*this%get_e_from_p_T(p,T,y1)
   end function get_rhoe_from_p_T

   !> Pressure from (rho,T): saturation pressure if 1/rho lies between v_l and v_v at (p_s(T),T)
   real(WP) function get_p_from_rho_T(this,rho,T,y) result(p)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,T
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: ps,vl,vv,v
      v=1.0_WP/rho
      if (T.ge.this%Tmax) then; p=this%vap%get_p_from_rho_T(rho,T,y1); return; end if
      ps=this%psat(T)
      vl=1.0_WP/this%liq%get_rho_from_p_T(ps,T,y1); vv=1.0_WP/this%vap%get_rho_from_p_T(ps,T,y1)
      if (v.ge.vv) then
         p=this%vap%get_p_from_rho_T(rho,T,y1)
      else if (v.le.vl) then
         p=this%liq%get_p_from_rho_T(rho,T,y1)
      else
         p=ps
      end if
   end function get_p_from_rho_T

   real(WP) function get_cv_from_rho_T(this,rho,T,y) result(cv)
      class(hem_mixture), intent(in) :: this
      real(WP), intent(in) :: rho,T
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: dT,ep,em
      dT=hrel*T
      ep=this%get_e_from_p_rho(this%get_p_from_rho_T(rho,T+dT,y1),rho,y1)
      em=this%get_e_from_p_rho(this%get_p_from_rho_T(rho,T-dT,y1),rho,y1)
      cv=(ep-em)/(2.0_WP*dT)
   end function get_cv_from_rho_T

   subroutine print(this)
      use messager, only: log
      use string,   only: str_long
      class(hem_mixture), intent(in) :: this
      character(len=str_long) :: msg
      write(msg,'(a,a)') '[material:hem_mixture] ',trim(this%name); call log(msg)
      write(msg,'(2x,a,a,a,a)') 'liquid = ',trim(this%liq%name),'  vapor = ',trim(this%vap%name); call log(msg)
      write(msg,'(2x,a,es12.5,a,es12.5,a,i0,a)') 'saturation table T in [',this%Tmin,',',this%Tmax,'] (',this%nT,' points)'; call log(msg)
      write(msg,'(2x,a,es12.5,a,es12.5)') 'p_s(Tmin) = ',exp(this%lnps(1)),'  p_s(Tmax) = ',exp(this%lnps(this%nT))
      call log(msg)
   end subroutine print

   subroutine finalize(this)
      class(hem_mixture), intent(inout) :: this
      if (allocated(this%lnps)) deallocate(this%lnps)
      if (allocated(this%species_names)) deallocate(this%species_names)
      this%liq=>null(); this%vap=>null()
   end subroutine finalize

end module hem_mixture_class
