program nag_ramp
   use nag_mod
   implicit none
   real(WP) :: smax,nmax,tpk,cerr,sth,lam,lo,hi,sa
   real(WP) :: eB(5)=[9.0e4_WP,5.0e4_WP,5.0e4_WP,1.4e5_WP,1.0e5_WP],PB(5)=[42.0_WP,41.0_WP,46.0_WP,44.0_WP,39.0_WP]
   character(len=2) :: tB(5)=['2 ','3 ','5 ','6 ','7 ']
   real(WP) :: eS(2)=[1.8e4_WP,5.2e4_WP],eF(6)=[1.0e3_WP,1.0e5_WP,1.0e6_WP,1.0e7_WP,3.0e7_WP,1.0e8_WP]
   integer :: i
   taud=0.0_WP
   T=293.15_WP; call set_T(1.0_WP)
   write(*,'(a,f8.2,a,f9.3,a,es11.4,a,f8.3,a)') '# T',T,' rho',rho,' K',K,' s_th(Vtau=2.4e-18)',sth_of()*1e-6_WP,' MPa'
   write(*,'(a)') '# Bogach & Utkin 2000, lambda=1: test edot smax[MPa] s_analytic n_pk[1/m^3] spacing[um] t(s_th->peak)[ns] cohort_err Ps_exp'
   do i=1,5
      edot=eB(i); call run(smax,nmax,tpk,cerr); sa=s_analytic()
      write(*,'(a4,es10.2,2f9.3,es11.3,f9.3,f9.3,es11.2,f7.1)') tB(i),edot,smax*1e-6_WP,sa*1e-6_WP,nmax,nmax**(-1.0_WP/3.0_WP)*1e6_WP,tpk*1e9_WP,cerr,PB(i)
   end do
   ! start-up delay of a nucleus (D2, viscous: about 1 ns at 30 MPa)
   do i=1,2
      taud=real(i,WP)*1.0e-9_WP; edot=9.0e4_WP; call run(smax,nmax,tpk,cerr)
      write(*,'(a,f5.1,a,f9.3,a)') '# test 2 with start-up delay',taud*1e9_WP,' ns: smax',smax*1e-6_WP,' MPa'
   end do
   taud=0.0_WP
   ! lambda giving 42 MPa at test 2
   lo=1.0_WP; hi=1.4_WP; edot=9.0e4_WP
   do i=1,40
      lam=0.5_WP*(lo+hi); call set_T(lam); call run(smax,nmax,tpk,cerr)
      if (smax.gt.42.0e6_WP) then
         hi=lam
      else
         lo=lam
      end if
   end do
   write(*,'(a,f8.4,a,f8.3,a,f8.3,a)') '# lambda for 42 MPa at test 2:',lam,' (smax',smax*1e-6_WP,' MPa; s_th at this lambda',sth_of()*1e-6_WP,' MPa)'
   write(*,'(a)') '# same lambda, all tests: test edot smax Ps_exp'
   do i=1,5
      edot=eB(i); call run(smax,nmax,tpk,cerr)
      write(*,'(a4,es10.2,f9.3,f7.1)') tB(i),edot,smax*1e-6_WP,PB(i)
   end do
   write(*,'(a)') '# rate scan at this lambda and lambda=1, 293 K: edot smax(lam) smax(1) n_pk(1) t(s_th->peak)(1)[ns]'
   do i=1,6
      edot=eF(i); call set_T(lam); call run(smax,nmax,tpk,cerr); sa=smax
      call set_T(1.0_WP); call run(smax,nmax,tpk,cerr)
      write(*,'(es10.2,2f9.3,es11.3,f10.3)') edot,sa*1e-6_WP,smax*1e-6_WP,nmax,tpk*1e9_WP
   end do
   ! Sosikov 2008: 0.7 C, Ps 20->50 MPa for edot 1.8e4->5.2e4
   T=273.85_WP
   write(*,'(a)') '# Sosikov 2008 (0.7 C): edot smax(lambda=1) smax(fitted lambda)'
   do i=1,2
      edot=eS(i); call set_T(1.0_WP); call run(smax,nmax,tpk,cerr); sa=smax
      call set_T(lam); call run(smax,nmax,tpk,cerr)
      write(*,'(es10.2,2f9.3)') edot,sa*1e-6_WP,smax*1e-6_WP
   end do
contains
   subroutine set_T(l)
      real(WP), intent(in) :: l
      call setup(l)
      call cnt_coef(T,psat,lnJ0,B)
      call liq_state(1.01325e5_WP,T,rho,K)
   end subroutine set_T
   real(WP) function sth_of()
      sth_of=sqrt(B/(lnJ0+log(2.4e-18_WP)))
   end function sth_of
end program nag_ramp
