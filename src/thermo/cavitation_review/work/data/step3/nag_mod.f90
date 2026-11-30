!> D3: nucleation and growth (NAG) in a liquid stretched at a constant strain rate edot (0D, linear acoustics)
!> dp_l/dt=-K*(edot-dalpha/dt); nuclei born at the class CNT rate J(s), s=p_sat-p_l, grow at Rdot=sqrt(2s/(3rho))
!> alpha=(4pi/3)*M3 with moments dM0=J, dM1=Rdot*M0, dM2=2Rdot*M1, dM3=3Rdot*M2 (closed: Rdot is the same for all nuclei)
module nag_mod
   use step3_mod
   implicit none
   real(WP) :: T,rho,K,edot,psat,lnJ0,B,p0,taud,dtc,ndiv=400.0_WP,n0=-1.0_WP,tfac=0.6_WP,lnJ0h=0.0_WP,Bh=-1.0_WP
   real(WP), allocatable :: shist(:)
contains
   !> Intrinsic CNT rate, depleted as (1-n_int/n0) when n0>0
   real(WP) function Jrate(s,nint_)
      real(WP), intent(in) :: s,nint_
      Jrate=0.0_WP
      if (s.le.0.0_WP) return
      Jrate=exp(lnJ0-B/s**2)
      if (n0.gt.0.0_WP) Jrate=Jrate*max(1.0_WP-nint_/n0,0.0_WP)
   end function Jrate
   !> Homogeneous CNT rate (off when Bh<=0)
   real(WP) function Jhom(s)
      real(WP), intent(in) :: s
      Jhom=0.0_WP
      if (s.gt.0.0_WP.and.Bh.gt.0.0_WP) Jhom=exp(lnJ0h-Bh/s**2)
   end function Jhom
   !> Peak tension of the analytic estimate: J(s)=m^3*K^3*edot^4/(8*pi*v^3*s^3), m=2B/s^2, v=sqrt(2s/(3rho))
   real(WP) function s_analytic() result(s)
      real(WP) :: m,v
      integer :: it
      s=sqrt(B/(lnJ0+log(2.4e-18_WP)))
      do it=1,100
         m=2.0_WP*B/s**2; v=sqrt(2.0_WP*s/(3.0_WP*rho))
         s=sqrt(B/(lnJ0-log(m**3*K**3*edot**4/(8.0_WP*Pi*v**3*s**3))))
      end do
   end function s_analytic
   !> Integrate to the peak and past it; returns peak tension, nuclei density at the peak, time from J(s_th) to the peak
   subroutine run(smax,nmax,tpk,cohort_err)
      real(WP), intent(out) :: smax,nmax,tpk,cohort_err
      real(WP) :: y(6),k1(6),k2(6),k3(6),k4(6),t,dt,sth,th0,s,Lam,a3,sb0
      real(WP), allocatable :: born(:),Lb(:)
      integer :: i,nst,nd,ipk
      sth=sqrt(B/(lnJ0+log(2.4e-18_WP)))
      th0=sth/(2.0_WP*B/sth**2*K*edot)
      dt=th0/ndiv; dtc=dt
      nd=nint(taud/dt)
      ! start at 0.8*s_th: y=[p_l, M0, M1, M2, M3], plus Lambda=int Rdot dt for the cohort check
      p0=psat-0.8_WP*sth
      nst=nint((tfac*sth/(K*edot)+200.0_WP*th0)/dt)
      allocate(shist(0:nst),born(0:nst),Lb(0:nst))
      y=[p0,0.0_WP,0.0_WP,0.0_WP,0.0_WP,0.0_WP]; t=0.0_WP; Lam=0.0_WP
      smax=0.0_WP; ipk=0; shist=0.0_WP
      do i=0,nst-1
         s=psat-y(1); shist(i)=s
         sb0=s
         if (taud.gt.0.0_WP) sb0=sdel(i,0.0_WP)
         born(i)=(Jrate(sb0,y(6))+Jhom(sb0))*(1.0_WP-4.0_WP*Pi/3.0_WP*y(5))*dt; Lb(i)=Lam
         if (s.gt.smax) then
            smax=s; nmax=y(2); tpk=t; ipk=i
         end if
         if (i.gt.ipk+10.and.s.lt.0.5_WP*smax) exit
         k1=f(y,i,0.0_WP); k2=f(y+0.5_WP*dt*k1,i,0.5_WP); k3=f(y+0.5_WP*dt*k2,i,0.5_WP); k4=f(y+dt*k3,i,1.0_WP)
         Lam=Lam+dt*(rd(y(1))+2.0_WP*rd(y(1)+0.5_WP*dt*k1(1))+2.0_WP*rd(y(1)+0.5_WP*dt*k2(1))+rd(y(1)+dt*k3(1)))/6.0_WP
         y=y+dt*(k1+2.0_WP*k2+2.0_WP*k3+k4)/6.0_WP; t=t+dt
      end do
      ! cohort sum at the end vs the moment M3 (exact closure; difference is the quadrature of the births)
      a3=sum(born(0:i-1)*(Lam-Lb(0:i-1))**3)
      cohort_err=(a3-y(5))/max(y(5),1.0e-300_WP)
      tpk=tpk-(sth-0.8_WP*sth)/(K*edot)
      deallocate(shist,born,Lb)
   end subroutine run
   real(WP) function rd(pl)
      real(WP), intent(in) :: pl
      rd=sqrt(2.0_WP*max(psat-pl,0.0_WP)/(3.0_WP*rho))
   end function rd
   !> Tension taud earlier (start-up delay of a nucleus), from the stored history; fraction w of the step i
   real(WP) function sdel(i,w)
      integer, intent(in) :: i
      real(WP), intent(in) :: w
      integer :: j
      j=i-nint(taud/dtc)
      sdel=0.0_WP
      if (j.ge.0) sdel=shist(j)
      if (taud.eq.0.0_WP) sdel=-1.0_WP
   end function sdel
   function f(y,i,w) result(dy)
      real(WP), intent(in) :: y(6),w
      integer, intent(in) :: i
      real(WP) :: dy(6),v,s,sb
      s=psat-y(1); v=rd(y(1))
      sb=s
      if (taud.gt.0.0_WP) sb=sdel(i,w)
      dy(6)=Jrate(sb,y(6))*(1.0_WP-4.0_WP*Pi/3.0_WP*y(5))
      dy(2)=dy(6)+Jhom(sb)*(1.0_WP-4.0_WP*Pi/3.0_WP*y(5))
      dy(3)=v*y(2); dy(4)=2.0_WP*v*y(3); dy(5)=3.0_WP*v*y(4)
      dy(1)=-K*(edot-4.0_WP*Pi/3.0_WP*dy(5))
   end function f
end module nag_mod

