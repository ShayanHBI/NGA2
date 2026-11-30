!> D2: relief of a step tension s0 by n nuclei per volume born at t=0 (x=K*alpha/s0 the relieved fraction)
!> (a) Rdot=v0, (b) Rdot=v0*sqrt(1-x), (c) Rayleigh-Plesset with surface tension Psi*sigma and viscosity, from 1.05 R*
program relief_step
   use step3_mod
   implicit none
   real(WP) :: rho,K,s0,v0,R1,tr,cr,xs(4)=[0.1_WP,0.5_WP,0.9_WP,1.0_WP],tb(4),ta(4),tc(4)
   real(WP) :: n(4)=[1.0e14_WP,1.0e15_WP,1.0e16_WP,1.0e17_WP],sig,mu,T,tau
   integer :: i,j
   real(WP) :: nglob,sig0,mu0,Rst,Ust
   integer :: icase
   T=293.15_WP; mu=1.0e-3_WP; s0=30.0e6_WP
   call setup(1.0_WP)
   call liq_state(1.01325e5_WP,T,rho,K)
   tau=1.0_WP-T/647.096_WP
   sig=(0.4869_WP-6.1425e-4_WP*T)*235.8e-3_WP*tau**1.256_WP*(1.0_WP-0.625_WP*tau)
   v0=sqrt(2.0_WP*s0/(3.0_WP*rho))
   cr=(3.0_WP/(4.0_WP*Pi))**(1.0_WP/3.0_WP)*sqrt(1.5_WP)
   write(*,'(a,f9.3,a,es12.5,a,f8.3,a,es11.4,a,f8.5)') '# rho',rho,' K',K,' v0',v0,' Psi*sigma',sig,' cr=(3/4pi)^(1/3)(3/2)^(1/2)=',cr
   ! (a) closed form and (b) quadrature, in units of t_r=R1/v0
   do j=1,4
      ta(j)=xs(j)**(1.0_WP/3.0_WP)
      tb(j)=quad_b(xs(j))
   end do
   write(*,'(a,4f9.4)') '# x                       ',xs
   write(*,'(a,4f9.4)') '# (a) t/t_r, Rdot const   ',ta
   write(*,'(a,4f9.4)') '# (b) t/t_r, Rdot~sqrt(1-x)',tb
   write(*,'(a,4f9.4)') '# prefactor cr*t/t_r (a)  ',cr*ta
   write(*,'(a,4f9.4)') '# prefactor cr*t/t_r (b)  ',cr*tb
   write(*,'(a)') '# (c) Rayleigh-Plesset: n [1/m^3], t_r [s], t/t_r at x, delay t_c-t_b at x=0.9 [s], R1, max x'
   sig0=sig; mu0=mu
   do icase=1,3
      ! 1: inertia only from R=1e-4*R1 at Rdot=v0, 2: + surface tension from 1.05 R*, 3: + viscosity
      sig=0.0_WP; mu=0.0_WP
      if (icase.ge.2) sig=sig0
      if (icase.eq.3) mu=mu0
      write(*,'(a,i2,a,es10.3,a,es10.3)') '# case',icase,' Psi*sigma',sig,' mu',mu
      do i=1,4
         R1=(3.0_WP*s0/(4.0_WP*Pi*n(i)*K))**(1.0_WP/3.0_WP); tr=R1/v0
         nglob=n(i)
         if (icase.eq.1) then
            Rst=1.0e-4_WP*R1; Ust=v0
         else
            Rst=1.05_WP*2.0_WP*sig/s0; Ust=0.0_WP
         end if
         call rp(n(i),tc)
         write(*,'(es10.2,es12.4,4f9.4,es12.4,es11.3)') n(i),tr,tc/tr,(tc(3)-tb(3)*tr),R1
      end do
   end do
contains
   !> t/t_r for law (b): (1/3)*int_0^x u^(-2/3)(1-u)^(-1/2) du, with u=w^3 to remove the end singularity at 0
   real(WP) function quad_b(x) result(t)
      real(WP), intent(in) :: x
      integer, parameter :: nq=2000000
      real(WP) :: w,wx,dw
      integer :: k
      wx=x**(1.0_WP/3.0_WP); dw=wx/real(nq,WP); t=0.0_WP
      do k=1,nq
         w=(real(k,WP)-0.5_WP)*dw
         t=t+dw/sqrt(max(1.0_WP-w**3,1.0e-300_WP))
      end do
   end function quad_b
   !> Rayleigh-Plesset for identical bubbles, p_g=p_sat, tension s0*(1-x); times of first crossing of xs
   subroutine rp(nn,tx)
      real(WP), intent(in) :: nn
      real(WP), intent(out) :: tx(4)
      real(WP) :: R,U,t,dt,y(2),k1(2),k2(2),k3(2),k4(2),x,xmax
      integer :: jj
      R=Rst; U=Ust; t=0.0_WP; tx=-1.0_WP; jj=1; xmax=0.0_WP
      do while (jj.le.4.and.t.lt.1.0e-5_WP)
         dt=0.02_WP*min(R/max(abs(U),1.0e-3_WP),R*sqrt(rho/s0),rho*R**2/(4.0_WP*max(mu,1.0e-30_WP)))
         y=[R,U]
         k1=f(y); k2=f(y+0.5_WP*dt*k1); k3=f(y+0.5_WP*dt*k2); k4=f(y+dt*k3)
         y=y+dt*(k1+2.0_WP*k2+2.0_WP*k3+k4)/6.0_WP
         R=y(1); U=y(2); t=t+dt
         x=K/s0*4.0_WP*Pi/3.0_WP*nn*R**3; xmax=max(xmax,x)
         do while (jj.le.4)
            if (x.lt.xs(jj)) exit
            tx(jj)=t; jj=jj+1
         end do
         if (U.lt.0.0_WP) exit
      end do
   end subroutine rp
   function f(y) result(dy)
      real(WP), intent(in) :: y(2)
      real(WP) :: dy(2),x
      x=K/s0*4.0_WP*Pi/3.0_WP*n_cur()*y(1)**3
      dy(1)=y(2)
      dy(2)=((s0*(1.0_WP-x)-2.0_WP*sig/y(1)-4.0_WP*mu*y(2)/y(1))/rho-1.5_WP*y(2)**2)/y(1)
   end function f
   real(WP) function n_cur()
      n_cur=nglob
   end function n_cur
end program relief_step
