!> Fundamental derivative beta=1+(rho/c)(dc/drho)_s of the NASG water of the Field/Sembian cases, from the class
program beta
   use precision, only: WP
   use nasg_class, only: nasg
   implicit none
   type(nasg) :: liq
   real(WP) :: rho,e,p,c,drho,rp,ep,cp,rm,em,cm,b
   real(WP), dimension(4) :: pl=[1.0e5_WP,1.0e7_WP,1.0e8_WP,-5.0e6_WP]
   integer :: i
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   do i=1,4
      rho=liq%get_rho_from_p_T(p=pl(i),T=300.0_WP,y=[1.0_WP]); e=liq%get_e_from_p_rho(p=pl(i),rho=rho,y=[1.0_WP])
      c=liq%get_c_from_rho_e(rho=rho,e=e,y=[1.0_WP])
      drho=1.0e-4_WP*rho
      ! isentrope: de=p/rho^2 drho (second-order midpoint step)
      rp=rho+drho; ep=e+pl(i)/rho**2*drho; cp=liq%get_c_from_rho_e(rho=rp,e=ep,y=[1.0_WP])
      rm=rho-drho; em=e-pl(i)/rho**2*drho; cm=liq%get_c_from_rho_e(rho=rm,e=em,y=[1.0_WP])
      b=1.0_WP+rho/c*(cp-cm)/(2.0_WP*drho)
      print '(a,es11.3,a,f9.3,a,f8.2,a,f7.3)','p=',pl(i),' rho=',rho,' c=',c,' beta=',b
   end do
end program beta
