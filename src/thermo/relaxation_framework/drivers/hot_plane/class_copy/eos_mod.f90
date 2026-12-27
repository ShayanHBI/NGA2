!> NASG water (unclamped) and vapor+air of test_class_C.f90, and a state per unit volume from (Tl,Tg,Y,p,VF)
module eos_mod
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite) :: r
   real(WP), parameter :: Gl=1.19_WP,Pinf=6.217e8_WP,Bl=6.7212e-4_WP,CvL=3610.0_WP,qliq=-1177788.0_WP
contains
   subroutine eos_init()
      call liq%initialize(gamma=Gl,pinf=Pinf,b=Bl,cv=CvL,q=qliq,qp=0.0_WP,name='liquid')
      liq%brhomax=1.0e10_WP
      call gas%initialize(gamma=[1.47_WP,1.4_WP],cv=[955.0_WP,717.5_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call r%initialize(liq=liq,gas=gas,indV=1,indA=2)
   end subroutine eos_init
   !> Both phases at p; Y the vapor mass fraction
   subroutine make_state(Tl,Tg,Y,p,VF,Q)
      real(WP), intent(in)  :: Tl,Tg,Y,p,VF
      real(WP), intent(out) :: Q(8)
      real(WP) :: v,e,rg,Rm
      v=(Gl-1.0_WP)*CvL*Tl/(p+Pinf)+Bl
      e=(p+Gl*Pinf)/(Gl-1.0_WP)*(v-Bl)+qliq
      Rm=Y*gas%R(1)+(1.0_WP-Y)*gas%R(2)
      rg=p/(Rm*Tg)
      Q=0.0_WP
      Q(1)=VF/v
      Q(2)=(1.0_WP-VF)*rg
      Q(3)=Q(1)*e
      Q(4)=Q(2)*((Y*gas%cv(1)+(1.0_WP-Y)*gas%cv(2))*Tg+Y*gas%q(1)+(1.0_WP-Y)*gas%q(2))
      Q(8)=Q(2)*Y
   end subroutine make_state
end module eos_mod
