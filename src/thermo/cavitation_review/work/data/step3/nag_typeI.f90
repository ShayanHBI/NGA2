!> D3c: Herbert (2006) type-I intrinsic population: J=(n0-n)*nu0*exp(-B1/s^2), nu0=kB*T/h (assumed), n0(T) log-interpolated
!> from Herbert App. B (1.4e7 mm^-3 at 0.1 C, 9.1e4 mm^-3 at 80 C); B1 from the acoustic threshold s_ac at Vtau=2.4e-18 (first nucleus)
!> No fit to spall. Local exponent m=2*ln(n0*nu0*Vtau) vs Herbert's measured width xi=43-48
program nag_typeI
   use nag_mod
   implicit none
   real(WP), parameter :: hP=6.62607015e-34_WP
   real(WP) :: smax,nmax,tpk,cerr,nu0,n0T,sac(2)=[29.64e6_WP,24.0e6_WP],ed(8),ssa,Ta(2)=[293.15_WP,273.85_WP]
   real(WP) :: PB(5)=[42.0_WP,41.0_WP,46.0_WP,44.0_WP,39.0_WP]
   integer :: i,j,kt
   ed=[1.0e3_WP,5.0e4_WP,9.0e4_WP,1.0e5_WP,1.4e5_WP,1.0e6_WP,1.0e7_WP,3.0e7_WP]
   taud=0.0_WP; ndiv=200.0_WP; tfac=5.0_WP
   call setup(1.0_WP)
   do kt=1,2
      T=Ta(kt)
      call liq_state(1.01325e5_WP,T,rho,K); call cnt_coef(T,psat,lnJ0,B)
      ! homogeneous branch: class CNT at lambda_h=2.5617 (121 MPa at 293.15 K, D3b)
      call setup(2.5617_WP); call cnt_coef(T,psat,lnJ0h,Bh); call setup(1.0_WP)
      n0T=exp(log(1.4e16_WP)+(log(9.1e13_WP)-log(1.4e16_WP))*(T-273.25_WP)/80.0_WP)
      nu0=kB*T/hP
      do j=1,2
         n0=n0T; lnJ0=log(n0*nu0); B=sac(j)**2*(lnJ0+log(2.4e-18_WP))
         write(*,'(a,f7.2,a,es10.3,a,es10.3,a,f7.2,a,f7.2)') '# T',T,' n0',n0,' nu0',nu0,' s_ac[MPa]',sac(j)*1e-6_WP,' m=2ln(n0 nu0 Vtau)',2.0_WP*(lnJ0+log(2.4e-18_WP))
         write(*,'(a)') '#   edot     smax[MPa]  n_pk/n0   s_analytic(no depletion)'
         do i=1,8
            edot=ed(i); call run(smax,nmax,tpk,cerr); ssa=s_analytic()
            write(*,'(es10.2,f10.3,es11.3,f10.3)') edot,smax*1e-6_WP,nmax/n0,ssa*1e-6_WP
         end do
      end do
   end do
   write(*,'(a)') '# Bogach 293 K: 5e4: 41, 46; 9e4: 42; 1e5: 39; 1.4e5: 44 MPa. Sosikov 274 K: 20->50 MPa over 1.8e4->5.2e4. Stan: 137-152 MPa at ~3e7'
end program nag_typeI
