!> D5: peak tension vs strain rate at 293.15 K for the NAGM rate law (type-I sites lambda=1 + homogeneous) and CNT (lambda=1, unlimited)
program nag_curve
   use nag_mod
   implicit none
   real(WP), parameter :: hP=6.62607015e-34_WP
   real(WP) :: smax,nmax,tpk,cerr,sac,lnJ0c,Bc,lnG,B1,ed
   integer :: i
   T=293.15_WP; taud=0.0_WP; ndiv=200.0_WP; tfac=5.0_WP
   call setup(1.0_WP); call liq_state(1.01325e5_WP,T,rho,K)
   call setup(2.5617_WP); call cnt_coef(T,psat,lnJ0h,Bh); call setup(1.0_WP)
   call cnt_coef(T,psat,lnJ0c,Bc); sac=sqrt(Bc/(lnJ0c+log(2.4e-18_WP)))
   n0=exp(log(1.4e16_WP)+(log(9.1e13_WP)-log(1.4e16_WP))*(T-273.25_WP)/80.0_WP)
   lnG=log(n0*kB*T/hP); B1=sac**2*(lnG+log(2.4e-18_WP))
   write(*,'(a,f9.4)') '# edot[1/s] s_NAGM[MPa] s_CNT[MPa]; threshold s_cav[MPa] =',sac*1e-6_WP
   do i=0,30
      ed=10.0_WP**(2.0_WP+0.2_WP*real(i,WP)); edot=ed
      lnJ0=lnG; B=B1; call run(smax,nmax,tpk,cerr); write(*,'(es12.4,f10.3)',advance='no') ed,smax*1e-6_WP
      n0=-1.0_WP; lnJ0=lnJ0c; B=Bc; Bh=-Bh
      call run(smax,nmax,tpk,cerr); write(*,'(f10.3)') smax*1e-6_WP
      n0=exp(log(1.4e16_WP)+(log(9.1e13_WP)-log(1.4e16_WP))*(T-273.25_WP)/80.0_WP); Bh=-Bh
   end do
end program nag_curve
