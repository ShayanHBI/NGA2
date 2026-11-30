!> D4: CAV_NAG threshold of the (scratch) class vs the integrated NAG model (nag_mod, type-I + homogeneous, same parameters)
program nag_class_check
   use nag_mod
   use relax_igmix_sg_class, only: CAV_NAG
   implicit none
   real(WP), parameter :: hP=6.62607015e-34_WP
   real(WP) :: ed(8),smax,nmax,tpk,cerr,pc,sac,lnG
   integer :: i
   ed=[1.0e3_WP,5.0e4_WP,9.0e4_WP,1.0e5_WP,1.4e5_WP,1.0e6_WP,1.0e7_WP,3.0e7_WP]
   T=293.15_WP; taud=0.0_WP; ndiv=200.0_WP; tfac=5.0_WP
   call setup(1.0_WP); call liq_state(1.01325e5_WP,T,rho,K)
   call setup(2.5617_WP); call cnt_coef(T,psat,lnJ0h,Bh); call setup(1.0_WP)
   call cnt_coef(T,psat,lnJ0,B); sac=sqrt(B/(lnJ0+log(2.4e-18_WP)))
   n0=exp(log(1.4e16_WP)+(log(9.1e13_WP)-log(1.4e16_WP))*(T-273.25_WP)/80.0_WP)
   lnG=log(n0*kB*T/hP); lnJ0=lnG; B=sac**2*(lnG+log(2.4e-18_WP))
   rm%cav_model=CAV_NAG; rm%cav_Vtau=2.4e-18_WP; rm%p_cav=-1.0e30_WP
   write(*,'(a)') '#   edot   class s_cav[MPa]  integrated s_max[MPa]  rel.diff'
   do i=1,8
      edot=ed(i); call run(smax,nmax,tpk,cerr)
      rm%cav_edot=ed(i); pc=rm%get_p_cav(T)
      write(*,'(es10.2,2f12.3,f10.4)') ed(i),(psat-pc)*1e-6_WP,smax*1e-6_WP,(psat-pc)/smax-1.0_WP
   end do
end program nag_class_check
