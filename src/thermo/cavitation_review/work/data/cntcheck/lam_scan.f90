!> p_cav(lambda) of the class at T=300.57 K (Sembian case liquid) and Vtau sensitivity
program lam_scan
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_sg_class, only: CAV_CNT
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   real(WP) :: lam,Vt(3)=[2.4e-19_WP,2.4e-18_WP,2.4e-17_WP]
   integer :: i,j
   call gas%initialize(gamma=[1.37242_WP,1.4_WP],cv=[1237.81_WP,718.0_WP],q=[2.04109e6_WP,0.0_WP],qp=[17025.5_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call rm%initialize(liq=liq,gas=gas,indV=1,indA=2); rm%cav_model=CAV_CNT
   do i=1,400
      lam=0.0025_WP*real(i,WP)
      rm%cav_lambda=lam
      write(*,'(f8.4)',advance='no') lam
      do j=1,3
         rm%cav_Vtau=Vt(j); write(*,'(es16.7)',advance='no') rm%get_p_cav(300.57_WP)
      end do
      write(*,*)
   end do
end program lam_scan
