!> D1: CNT rate of the class. Checks the two-Vtau recovery of J0 and B against a third Vtau and the direct
!> formula, and gives the local exponent m=dlnJ/dlns=2B/s^2 at the threshold
program cnt_rate
   use step3_mod
   implicit none
   real(WP) :: T(4)=[273.85_WP,283.15_WP,293.15_WP,313.15_WP],lam(3)=[1.0_WP,1.12_WP,1.25_WP]
   real(WP) :: psat,lnJ0,B,s3,s3c,Vt3,tau,sig,Psi,rhol,rhov,zeta,m,J0d,Bd,s,eps,mfd,y(2)
   integer :: i,j
   Vt3=3.0e-14_WP
   write(*,'(a)') '# lam T[K] lnJ0(class) lnJ0(direct) B(class) B(direct) s3(pred) s3(class) s*(Vt=2.4e-18)[MPa] m=2B/s^2 m(fd)'
   do j=1,3
      call setup(lam(j))
      do i=1,4
         call cnt_coef(T(i),psat,lnJ0,B)
         ! Third Vtau: prediction from the recovered coefficients vs the class
         s3=sqrt(B/(lnJ0+log(Vt3)))
         rm%cav_Vtau=Vt3; s3c=psat-rm%get_p_cav(T(i)); rm%cav_Vtau=Vt1
         ! Direct formula with the same ingredients as the class
         tau=1.0_WP-T(i)/647.096_WP
         sig=235.8e-3_WP*tau**1.256_WP*(1.0_WP-0.625_WP*tau)
         Psi=lam(j)*(0.4869_WP-6.1425e-4_WP*T(i))
         y=[1.0_WP,0.0_WP]
         rhol=liq%get_rho_from_p_T(p=psat,T=T(i),y=[1.0_WP])
         rhov=gas%get_rho_from_p_T(p=psat,T=T(i),y=y)
         zeta=1.0_WP-rhov/rhol+0.5_WP*(rhov/rhol)**2
         m=Mv/NA
         J0d=rhol/m*sqrt(2.0_WP*Psi*sig/(Pi*m))
         Bd=16.0_WP*Pi*(Psi*sig)**3/(3.0_WP*zeta*kB*T(i))
         ! Local exponent at the Vtau threshold, analytic and by finite difference of lnJ
         s=sqrt(B/(lnJ0+log(Vt1)))
         eps=1.0e-4_WP
         mfd=(B/s**2/(1.0_WP+eps)**2*(-1.0_WP)-B/s**2/(1.0_WP-eps)**2*(-1.0_WP))/(log(1.0_WP+eps)-log(1.0_WP-eps))
         write(*,'(f6.3,f8.2,2f10.4,2es14.6,2es14.6,f10.4,2f10.3)') lam(j),T(i),lnJ0,log(J0d),B,Bd,s3,s3c,s*1e-6_WP,2.0_WP*B/s**2,mfd
      end do
   end do
end program cnt_rate
