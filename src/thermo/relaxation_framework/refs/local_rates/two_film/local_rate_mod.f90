!> Sub-cell two-film interface solve at T_l=T_g=T: secant chemical rate nu=a_I*j/F_C
!> form=1 Fickian j=k_m*(c_I-c); form=2 Stefan j=rho_g*k_m*ln[(1-Y_v)/(1-Y_vI)]; pure vapor (Y_v=1): heat-limited, p_s(p_l,T_I)=p_g
module local_rate_mod
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   implicit none
   private
   public :: lr_init,psat,Tsat,interface_solve,FICK,STEFAN
   integer, parameter :: FICK=1,STEFAN=2
   class(nasg), pointer :: liq=>null()
   class(igmix), pointer :: gas=>null()
   real(WP) :: Rv,Ra
   ! Arguments of the residual
   real(WP) :: rpl,rpg,rT,rY,rrho,rhS,rkm
   integer :: rform
contains

   subroutine lr_init(l,g)
      class(nasg), target, intent(in) :: l
      class(igmix), target, intent(in) :: g
      liq=>l; gas=>g; Rv=gas%R(1); Ra=gas%R(2)
   end subroutine lr_init

   !> Vapor partial pressure in equilibrium with liquid at (p_l,T): g_v(p_s,T)=g_l(p_l,T), ideal vapor
   real(WP) function psat(pl,T)
      real(WP), intent(in) :: pl,T
      psat=1.0e5_WP*exp((liq%get_g_from_p_T(pl,T,[1.0_WP])-gas%get_g_from_p_T(1.0e5_WP,T,[1.0_WP,0.0_WP]))/(Rv*T))
   end function psat

   !> Temperature where p_s(p_l,T)=pv
   real(WP) function Tsat(pl,pv)
      real(WP), intent(in) :: pl,pv
      real(WP) :: lo,hi,mid
      integer :: it
      lo=150.0_WP; hi=900.0_WP
      do it=1,200
         mid=0.5_WP*(lo+hi)
         if (psat(pl,mid).lt.pv) then
            lo=mid
         else
            hi=mid
         end if
      end do
      Tsat=0.5_WP*(lo+hi)
   end function Tsat

   real(WP) function latent(pl,T)
      real(WP), intent(in) :: pl,T
      latent=gas%get_h_from_p_T(1.0e5_WP,T,[1.0_WP,0.0_WP])-liq%get_h_from_p_T(pl,T,[1.0_WP])
   end function latent

   !> Vapor mass flux leaving the interface per unit area at interface temperature TI
   real(WP) function jflux(TI)
      real(WP), intent(in) :: TI
      real(WP) :: xI,YI
      select case (rform)
      case (FICK)
         jflux=rkm*(psat(rpl,TI)/(Rv*TI)-rrho*rY)
      case default
         xI=psat(rpl,TI)/rpg
         if (xI.ge.1.0_WP) then
            jflux=huge(1.0_WP)
         else
            YI=xI*Ra/(xI*Ra+(1.0_WP-xI)*Rv)
            jflux=rrho*rkm*log((1.0_WP-rY)/(1.0_WP-YI))
         end if
      end select
   end function jflux

   real(WP) function res(TI)
      real(WP), intent(in) :: TI
      real(WP) :: j
      j=jflux(TI)
      if (j.ge.huge(1.0_WP)) then
         res=-huge(1.0_WP)
      else
         res=rhS*(rT-TI)-latent(rpl,TI)*j
      end if
   end function res

   !> Interface temperature TI and flux j for liquid at (pl,T), gas at (pg,T) with vapor mass fraction Yv and density rhog
   subroutine interface_solve(pl,pg,T,Yv,rhog,hS,km,form,TI,j)
      real(WP), intent(in) :: pl,pg,T,Yv,rhog,hS,km
      integer, intent(in) :: form
      real(WP), intent(out) :: TI,j
      real(WP) :: lo,hi,mid,pv,xv,Tdew,flo
      integer :: it
      rpl=pl; rpg=pg; rT=T; rY=Yv; rrho=rhog; rhS=hS; rkm=km; rform=form
      xv=Yv*Rv/(Yv*Rv+(1.0_WP-Yv)*Ra)
      ! Pure vapor: no diffusion resistance, the interface sits at p_s(p_l,T_I)=p_g
      if (form.eq.STEFAN.and.Yv.ge.1.0_WP) then
         TI=Tsat(pl,pg); j=hS*(T-TI)/latent(pl,TI)
         return
      end if
      pv=xv*pg; Tdew=Tsat(pl,pv)
      ! Bracket around the bulk temperature and the dew point; Stefan returns -huge where p_s(T_I)>=p_g
      lo=min(T,Tdew)-50.0_WP; hi=max(T,Tdew)+50.0_WP
      flo=res(lo)
      do it=1,200
         mid=0.5_WP*(lo+hi)
         if (sign(1.0_WP,res(mid)).eq.sign(1.0_WP,flo)) then
            lo=mid
         else
            hi=mid
         end if
      end do
      TI=0.5_WP*(lo+hi); j=jflux(TI)
   end subroutine interface_solve

end module local_rate_mod
