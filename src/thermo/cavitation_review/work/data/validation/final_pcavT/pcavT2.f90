!> CNT p_cav of the class: lambda scan at 300 K (Field) and p_cav(T) for lambda=1, 0.22, 2.1
program pcavT
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_sg_class, only: CAV_CNT
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   real(WP) :: lam,T
   integer :: i
   call gas%initialize(gamma=[1.37242_WP,1.4_WP],cv=[1237.81_WP,718.0_WP],q=[2.04109e6_WP,0.0_WP],qp=[17025.5_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call rm%initialize(liq=liq,gas=gas,indV=1,indA=2); rm%cav_model=CAV_CNT; rm%cav_Vtau=2.4e-18_WP
   do i=0,60
      lam=1.5_WP+0.025_WP*real(i,WP); rm%cav_lambda=lam
      write(*,'(a,f7.3,es14.5)') 'LAM ',lam,rm%get_p_cav(300.0_WP)
   end do
   do i=0,90
      T=273.15_WP+1.0_WP*real(i,WP)
      write(*,'(a,f8.2)',advance='no') 'T ',T
      rm%cav_lambda=1.0_WP; write(*,'(es14.5)',advance='no') rm%get_p_cav(T)
      rm%cav_lambda=0.97_WP; write(*,'(es14.5)',advance='no') rm%get_p_cav(T)
      rm%cav_lambda=0.87_WP; write(*,'(es14.5)',advance='no') rm%get_p_cav(T)
      rm%cav_lambda=0.22_WP; write(*,'(es14.5)',advance='no') rm%get_p_cav(T)
      rm%cav_lambda=2.175_WP; write(*,'(es14.5)') rm%get_p_cav(T)
   end do
end program pcavT
