!> D3d: Herbert (2006) type-I law calibrated on Herbert's own data only: Gamma0=n0*kB*T/h (eq. 15), threshold Sigma=1/2 at
!> Vtau=1e-20 m^3 s (1 MHz, p. 041603-3), E_b=kB*T*ln(Gamma0*Vtau/ln2) (eq. 6), P_cav=-24 MPa at 20 C; spall rates, 293.15 K
program nag_herbert
   use nag_mod
   implicit none
   real(WP), parameter :: hP=6.62607015e-34_WP,VtH=1.0e-20_WP
   real(WP) :: smax,nmax,tpk,cerr,ed(6),sac(3)=[22.0e6_WP,24.0e6_WP,26.0e6_WP]
   integer :: i,j
   ed=[5.0e4_WP,9.0e4_WP,1.0e5_WP,1.4e5_WP,1.0e7_WP,3.0e7_WP]
   taud=0.0_WP; ndiv=200.0_WP; tfac=5.0_WP; T=293.15_WP
   call setup(1.0_WP); call liq_state(1.01325e5_WP,T,rho,K); call cnt_coef(T,psat,lnJ0,B)
   call setup(2.5617_WP); call cnt_coef(T,psat,lnJ0h,Bh); call setup(1.0_WP)
   n0=exp(log(1.4e16_WP)+(log(9.1e13_WP)-log(1.4e16_WP))*(T-273.25_WP)/80.0_WP)
   lnJ0=log(n0*kB*T/hP)
   write(*,'(a,es10.3,a,f7.2)') '# n0',n0,' m=2ln(Gamma0 Vtau/ln2)',2.0_WP*(lnJ0+log(VtH/log(2.0_WP)))
   write(*,'(a)') '# s_ac[MPa] | smax[MPa] at edot = 5e4 9e4 1e5 1.4e5 | 1e7 3e7 (with homogeneous branch)'
   do j=1,3
      B=sac(j)**2*(lnJ0+log(VtH/log(2.0_WP)))
      write(*,'(f6.1,a)',advance='no') sac(j)*1e-6_WP,' |'
      do i=1,6
         edot=ed(i); call run(smax,nmax,tpk,cerr)
         write(*,'(f9.2)',advance='no') smax*1e-6_WP
      end do
      write(*,*)
   end do
   write(*,'(a)') '# measured: Bogach 41/46, 42, 39, 44 MPa; Stan 137-152 MPa at ~1e7-3e7'
end program nag_herbert
