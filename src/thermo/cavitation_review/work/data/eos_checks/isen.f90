!> Isentrope of the NASG water from (pL,300 K) down to 0.5 bar: p, rho, c and the Riemann invariant u(p)=int_p^pL dp/(rho c), RK2 in p
program isen
   use precision, only: WP
   use nasg_class, only: nasg
   implicit none
   type(nasg) :: liq
   real(WP) :: pL,p,rho,e,c,u,dp,rh,eh,ch,ph
   integer :: n,i
   character(len=32) :: arg
   call get_command_argument(1,arg); read(arg,*) pL
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   rho=liq%get_rho_from_p_T(p=pL,T=300.0_WP,y=[1.0_WP]); e=liq%get_e_from_p_rho(p=pL,rho=rho,y=[1.0_WP])
   p=pL; u=0.0_WP; n=20000; dp=(pL-0.5e5_WP)/real(n,WP)
   c=liq%get_c_from_rho_e(rho=rho,e=e,y=[1.0_WP])
   print '(4es24.15)',p,rho,c,u
   do i=1,n
      ! midpoint state along the isentrope: drho=dp/c^2, de=p/rho^2 drho
      ph=p-0.5_WP*dp; rh=rho-0.5_WP*dp/c**2; eh=e-p/rho**2*0.5_WP*dp/c**2
      ch=liq%get_c_from_rho_e(rho=rh,e=eh,y=[1.0_WP])
      u=u+dp/(rh*ch)
      rho=rho-dp/ch**2; e=e-ph/rh**2*dp/ch**2; p=p-dp
      c=liq%get_c_from_rho_e(rho=rho,e=e,y=[1.0_WP])
      if (mod(i,20).eq.0) print '(4es24.15)',p,rho,c,u
   end do
end program isen
