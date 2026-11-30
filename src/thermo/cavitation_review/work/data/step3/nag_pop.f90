!> D3b: finite intrinsic population n0 (depletion) + homogeneous branch (lambda_h giving -121 MPa at Vtau=2.4e-18)
!> peak tension at Bogach (9e4 1/s) and Stan 2016 (about 3e7 1/s) rates, T=293.15 K
program nag_pop
   use nag_mod
   implicit none
   real(WP) :: smax,nmax,tpk,cerr,lamh,lami,lo,hi,sh,ed(4)=[9.0e4_WP,1.0e6_WP,1.0e7_WP,3.0e7_WP]
   real(WP) :: n0s(4)=[-1.0_WP,1.4e16_WP,6.0e16_WP,6.0e17_WP]
   integer :: i,j,it
   T=293.15_WP; taud=0.0_WP; ndiv=200.0_WP
   call setup(1.0_WP); call liq_state(1.01325e5_WP,T,rho,K)
   ! homogeneous branch: lambda_h with s_th=121 MPa
   lo=1.0_WP; hi=4.0_WP
   do it=1,60
      lamh=0.5_WP*(lo+hi); call setup(lamh); call cnt_coef(T,psat,lnJ0h,Bh)
      sh=sqrt(Bh/(lnJ0h+log(2.4e-18_WP)))
      if (sh.gt.121.0e6_WP) then
         hi=lamh
      else
         lo=lamh
      end if
   end do
   write(*,'(a,f8.4,a,f9.3,a)') '# homogeneous branch lambda_h',lamh,' (s_th',sh*1e-6_WP,' MPa)'
   write(*,'(a)') '# lambda_int n0[1/m^3] | smax[MPa] at edot = 9e4 1e6 1e7 3e7 | n_int/n0 at 3e7'
   do j=1,2
      lami=1.0_WP
      if (j.eq.2) lami=1.1668_WP
      do i=1,4
         n0=n0s(i)
         write(*,'(f7.4,es10.2,a)',advance='no') lami,n0,' |'
         do it=1,4
            edot=ed(it); tfac=5.0_WP
            call setup(lami); call cnt_coef(T,psat,lnJ0,B)
            call run(smax,nmax,tpk,cerr)
            write(*,'(f9.3)',advance='no') smax*1e-6_WP
         end do
         write(*,*)
      end do
   end do
   write(*,'(a)') '# Stan 2016: -146, -137, -152 MPa at about 2 ns decompression (edot ~ 3e7 1/s)'
end program nag_pop
