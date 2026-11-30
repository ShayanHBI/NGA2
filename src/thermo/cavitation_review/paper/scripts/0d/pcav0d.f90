!> KCT p_cav(T) of the solver class: curves for lambda, lambda fits to measured thresholds, Vtau sensitivity
program pcav0d
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_sg_class, only: CAV_CNT
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   real(WP), parameter :: Vt=8.65e-17_WP
   real(WP) :: T,p,lo,hi,lam
   integer :: i,n
   real(WP), dimension(5), parameter :: lams=[1.0_WP,0.9_WP,0.95_WP,1.2_WP,1.3_WP]
   character(len=40) :: lab
   call gas%initialize(gamma=[1.37242_WP,1.4_WP],cv=[1237.81_WP,718.0_WP],q=[2.04109e6_WP,0.0_WP],qp=[17025.5_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call rm%initialize(liq=liq,gas=gas,indV=1,indA=2); rm%cav_model=CAV_CNT; rm%cav_Vtau=Vt
   ! Curves
   do i=0,18
      T=273.15_WP+0.1_WP+5.0_WP*real(i,WP)
      write(*,'(a,f8.2)',advance='no') 'CURVE ',T
      do n=1,5
         rm%cav_lambda=lams(n)
         write(*,'(es13.5)',advance='no') rm%get_p_cav(T)
      end do
      write(*,*)
   end do
   ! Vtau sensitivity at 20 C, lambda=1
   rm%cav_lambda=1.0_WP
   do i=-3,3
      rm%cav_Vtau=Vt*10.0_WP**i
      write(*,'(a,es11.3,es13.5)') 'VTAU ',rm%cav_Vtau,rm%get_p_cav(293.15_WP)
   end do
   rm%cav_Vtau=Vt
   ! lambda fits: read label, T [C], p [MPa] from stdin
   do
      read(*,*,end=10) lab,T,p
      T=T+273.15_WP; p=p*1.0e6_WP
      lo=0.2_WP; hi=3.0_WP
      do i=1,80
         lam=0.5_WP*(lo+hi); rm%cav_lambda=lam
         if (rm%get_p_cav(T).gt.p) then
            lo=lam
         else
            hi=lam
         end if
      end do
      write(*,'(a,1x,a,f8.2,f9.2,f9.4)') 'FIT',trim(lab),T-273.15_WP,p/1.0e6_WP,lam
   end do
10 continue
end program pcav0d
