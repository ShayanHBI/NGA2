!> D3 time-step check: test 2 peak tension at dt=theta/400 and theta/800, cohort sum vs M3
program nag_dtcheck
   use nag_mod
   implicit none
   real(WP) :: smax,nmax,tpk,cerr
   integer :: i
   taud=0.0_WP; T=293.15_WP; edot=9.0e4_WP
   call setup(1.0_WP); call cnt_coef(T,psat,lnJ0,B); call liq_state(1.01325e5_WP,T,rho,K)
   do i=1,3
      ndiv=200.0_WP*2.0_WP**i
      call run(smax,nmax,tpk,cerr)
      write(*,'(a,f6.0,a,f12.6,a,es12.5,a,es10.2)') 'theta/',ndiv,': smax',smax*1e-6_WP,' MPa n_pk',nmax,' cohort-M3 rel',cerr
   end do
end program nag_dtcheck
