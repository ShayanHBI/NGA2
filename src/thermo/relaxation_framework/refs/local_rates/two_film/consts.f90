program consts
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   implicit none
   type(nasg) :: liq
   type(igmix) :: gas
   real(WP) :: p0,T0,ps,Rv,Ra,L,dT,psp,psm
   p0=1.0e5_WP; T0=300.0_WP
   call liq%initialize(gamma=1.187_WP,pinf=7028.0e5_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call gas%initialize(gamma=[1.467_WP,1.4_WP],cv=[955.0_WP,0.467_WP*955.0_WP*0.0180153_WP/(0.02897_WP*0.4_WP)],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP], &
   &                   species_names=['vapor','air  '],name='gas')
   Rv=(gas%gamma(1)-1.0_WP)*gas%cv(1); Ra=(gas%gamma(2)-1.0_WP)*gas%cv(2)
   ps=psat(p0,T0)
   L=gas%get_h_from_p_T(ps,T0,[1.0_WP,0.0_WP])-liq%get_h_from_p_T(p0,T0,[1.0_WP])
   print '(a,es23.15)','p0 ',p0
   print '(a,es23.15)','T0 ',T0
   print '(a,es23.15)','rho_l ',liq%get_rho_from_p_T(p0,T0,[1.0_WP])
   print '(a,es23.15)','cp_l ',liq%gamma*liq%cv
   print '(a,es23.15)','cv_l ',liq%cv
   print '(a,es23.15)','Rv ',Rv
   print '(a,es23.15)','Ra ',Ra
   print '(a,es23.15)','cv_a ',gas%cv(2)
   print '(a,es23.15)','cv_v ',gas%cv(1)
   print '(a,es23.15)','L0 ',L
   print '(a,es23.15)','ps0 ',ps
contains
   real(WP) function psat(pl,T)
      real(WP), intent(in) :: pl,T
      psat=1.0e5_WP*exp((liq%get_g_from_p_T(pl,T,[1.0_WP])-gas%get_g_from_p_T(1.0e5_WP,T,[1.0_WP,0.0_WP]))/(Rv*T))
   end function psat
end program consts
