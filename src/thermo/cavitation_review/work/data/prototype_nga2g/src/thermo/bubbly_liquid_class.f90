!> Liquid holding an empty dispersed void: specific volume v=v_l+w, with the void volume per liquid mass w=y(iw)/cw carried as a
!> passive species; every state is that of the base liquid at its true density rho_l=rho/(1-rho*w), derivatives at frozen w
module bubbly_liquid_class
   use precision,      only: WP
   use material_class, only: material
   implicit none
   private

   public :: bubbly_liquid

   type, extends(material) :: bubbly_liquid
      class(material), pointer :: base=>null()   !< Liquid EOS (pure substance)
      integer  :: iw=0                           !< Species index of the void
      real(WP) :: cw=1000.0_WP                   !< Species value per void volume per mass, y(iw)=cw*w [kg/m^3]
   contains
      procedure :: initialize
      procedure :: get_p_from_rho_e,get_T_from_p_rho,get_c_from_p_rho,get_e_from_p_rho,get_e_from_p_T,get_p_from_rho_T
      procedure :: get_rho_from_p_T,get_cv_from_rho_T,get_h_from_p_T,get_hk_from_p_T,get_s_from_p_T,get_g_from_p_T
      procedure :: get_gruneisen_from_rho_e,get_rhoe_from_p_rho,get_rhoe_from_p_T,get_T_from_rho_e,get_c_from_rho_e
      procedure :: get_cv_from_rho_e,get_rho_max,print,finalize
      procedure :: void
   end type bubbly_liquid

contains

   !> Wrap the base liquid; its species list (passive species last-but-carrier) is copied, the void is species iw
   subroutine initialize(this,base,iw,name)
      class(bubbly_liquid), intent(inout) :: this
      class(material), target, intent(in) :: base
      integer, intent(in) :: iw
      character(len=*), intent(in), optional :: name
      this%base=>base
      this%iw=iw
      this%ns=base%ns
      if (allocated(base%species_names)) this%species_names=base%species_names
      this%name=base%name
      if (present(name)) this%name=name
   end subroutine initialize

   !> Void volume per liquid mass from the composition (zero for a pure-substance composition)
   pure real(WP) function void(this,y) result(w)
      class(bubbly_liquid), intent(in) :: this
      real(WP), dimension(:), intent(in) :: y
      w=0.0_WP
      if (this%iw.ge.1.and.size(y).ge.this%iw) w=max(y(this%iw),0.0_WP)/this%cw
   end function void

   real(WP) function rl(this,rho,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho
      real(WP), dimension(:), intent(in) :: y
      rl=rho/(1.0_WP-rho*this%void(y))
   end function rl

   real(WP) function get_p_from_rho_e(this,rho,e,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      get_p_from_rho_e=this%base%get_p_from_rho_e(rho=rl(this,rho,y),e=e,y=[1.0_WP])
   end function get_p_from_rho_e

   real(WP) function get_T_from_p_rho(this,p,rho,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      get_T_from_p_rho=this%base%get_T_from_p_rho(p=p,rho=rl(this,rho,y),y=[1.0_WP])
   end function get_T_from_p_rho

   real(WP) function get_c_from_p_rho(this,p,rho,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: r
      r=rl(this,rho,y)
      get_c_from_p_rho=this%base%get_c_from_p_rho(p=p,rho=r,y=[1.0_WP])*r/rho
   end function get_c_from_p_rho

   real(WP) function get_e_from_p_rho(this,p,rho,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      get_e_from_p_rho=this%base%get_e_from_p_rho(p=p,rho=rl(this,rho,y),y=[1.0_WP])
   end function get_e_from_p_rho

   real(WP) function get_e_from_p_T(this,p,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      get_e_from_p_T=this%base%get_e_from_p_T(p=p,T=T,y=[1.0_WP])
   end function get_e_from_p_T

   real(WP) function get_p_from_rho_T(this,rho,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,T
      real(WP), dimension(:), intent(in) :: y
      get_p_from_rho_T=this%base%get_p_from_rho_T(rho=rl(this,rho,y),T=T,y=[1.0_WP])
   end function get_p_from_rho_T

   real(WP) function get_rho_from_p_T(this,p,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: r
      r=this%base%get_rho_from_p_T(p=p,T=T,y=[1.0_WP])
      get_rho_from_p_T=r/(1.0_WP+r*this%void(y))
   end function get_rho_from_p_T

   real(WP) function get_cv_from_rho_T(this,rho,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,T
      real(WP), dimension(:), intent(in) :: y
      get_cv_from_rho_T=this%base%get_cv_from_rho_T(rho=rl(this,rho,y),T=T,y=[1.0_WP])
   end function get_cv_from_rho_T

   real(WP) function get_h_from_p_T(this,p,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      get_h_from_p_T=this%base%get_h_from_p_T(p=p,T=T,y=[1.0_WP])+p*this%void(y)
   end function get_h_from_p_T

   subroutine get_hk_from_p_T(this,p,T,y,hk)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      real(WP), dimension(:), intent(out) :: hk
      hk=this%get_h_from_p_T(p,T,y)
   end subroutine get_hk_from_p_T

   real(WP) function get_s_from_p_T(this,p,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      get_s_from_p_T=this%base%get_s_from_p_T(p=p,T=T,y=[1.0_WP])
   end function get_s_from_p_T

   real(WP) function get_g_from_p_T(this,p,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      get_g_from_p_T=this%base%get_g_from_p_T(p=p,T=T,y=[1.0_WP])+p*this%void(y)
   end function get_g_from_p_T

   real(WP) function get_gruneisen_from_rho_e(this,rho,e,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: r
      r=rl(this,rho,y)
      get_gruneisen_from_rho_e=this%base%get_gruneisen_from_rho_e(rho=r,e=e,y=[1.0_WP])*r/rho
   end function get_gruneisen_from_rho_e

   real(WP) function get_rhoe_from_p_rho(this,p,rho,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,rho
      real(WP), dimension(:), intent(in) :: y
      get_rhoe_from_p_rho=rho*this%get_e_from_p_rho(p,rho,y)
   end function get_rhoe_from_p_rho

   real(WP) function get_rhoe_from_p_T(this,p,T,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: p,T
      real(WP), dimension(:), intent(in) :: y
      get_rhoe_from_p_T=this%get_rho_from_p_T(p,T,y)*this%base%get_e_from_p_T(p=p,T=T,y=[1.0_WP])
   end function get_rhoe_from_p_T

   real(WP) function get_T_from_rho_e(this,rho,e,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      get_T_from_rho_e=this%base%get_T_from_rho_e(rho=rl(this,rho,y),e=e,y=[1.0_WP])
   end function get_T_from_rho_e

   real(WP) function get_c_from_rho_e(this,rho,e,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: r
      r=rl(this,rho,y)
      get_c_from_rho_e=this%base%get_c_from_rho_e(rho=r,e=e,y=[1.0_WP])*r/rho
   end function get_c_from_rho_e

   real(WP) function get_cv_from_rho_e(this,rho,e,y)
      class(bubbly_liquid), intent(in) :: this
      real(WP), intent(in) :: rho,e
      real(WP), dimension(:), intent(in) :: y
      get_cv_from_rho_e=this%base%get_cv_from_rho_e(rho=rl(this,rho,y),e=e,y=[1.0_WP])
   end function get_cv_from_rho_e

   real(WP) function get_rho_max(this,y) result(rho_max)
      class(bubbly_liquid), intent(in) :: this
      real(WP), dimension(:), intent(in) :: y
      real(WP) :: r
      r=this%base%get_rho_max([1.0_WP])
      rho_max=r
      if (r.lt.huge(1.0_WP)) rho_max=r/(1.0_WP+r*this%void(y))
   end function get_rho_max

   subroutine print(this)
      use messager, only: log
      class(bubbly_liquid), intent(in) :: this
      call log('[bubbly_liquid] dispersed void carried as species '//trim(this%species_names(this%iw))//' over the base liquid:')
      call this%base%print()
   end subroutine print

   subroutine finalize(this)
      class(bubbly_liquid), intent(inout) :: this
      this%base=>null()
   end subroutine finalize

end module bubbly_liquid_class
