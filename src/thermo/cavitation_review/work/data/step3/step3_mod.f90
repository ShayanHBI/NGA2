!> Shared setup for the step-3 drivers: spall_stag EOS, CNT rate J(s,T) recovered from the class get_p_cav
module step3_mod
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_sg_class, only: CAV_CNT,Mv
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   real(WP), parameter :: Pi=3.1415926535897932385_WP,kB=1.380649e-23_WP,NA=6.02214076e23_WP
   real(WP), parameter :: Vt1=2.4e-18_WP,Vt2=2.4e-10_WP
contains
   subroutine setup(lam)
      real(WP), intent(in) :: lam
      logical, save :: done=.false.
      rm%cav_lambda=lam
      if (done) return
      done=.true.
      call gas%initialize(gamma=[1.37242_WP,1.4_WP],cv=[1237.81_WP,718.0_WP],q=[2.04109e6_WP,0.0_WP],qp=[17025.5_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
      liq%brhomax=1.0_WP
      call rm%initialize(liq=liq,gas=gas,indV=1,indA=2)
      rm%cav_model=CAV_CNT
      rm%cav_lambda=lam
   end subroutine setup
   !> CNT of the class: J=J0*exp(-B/s^2), s=p_sat-p; lnJ0 and B from get_p_cav at two Vtau (s^2*ln(J0*Vtau)=B)
   subroutine cnt_coef(T,psat,lnJ0,B)
      real(WP), intent(in) :: T
      real(WP), intent(out) :: psat,lnJ0,B
      real(WP) :: s1,s2
      logical :: conv
      call rm%get_psat(T,psat,conv)
      rm%cav_Vtau=Vt1; s1=psat-rm%get_p_cav(T)
      rm%cav_Vtau=Vt2; s2=psat-rm%get_p_cav(T)
      rm%cav_Vtau=Vt1
      lnJ0=(s2**2*log(Vt2)-s1**2*log(Vt1))/(s1**2-s2**2)
      B=s1**2*(lnJ0+log(Vt1))
   end subroutine cnt_coef
   !> Liquid density and isentropic bulk modulus at (p,T)
   subroutine liq_state(p,T,rho,K)
      real(WP), intent(in) :: p,T
      real(WP), intent(out) :: rho,K
      real(WP) :: e,c
      rho=liq%get_rho_from_p_T(p=p,T=T,y=[1.0_WP])
      e=liq%get_e_from_p_T(p=p,T=T,y=[1.0_WP])
      c=liq%get_c_from_rho_e(rho=rho,e=e,y=[1.0_WP])
      K=rho*c**2
   end subroutine liq_state
end module step3_mod
