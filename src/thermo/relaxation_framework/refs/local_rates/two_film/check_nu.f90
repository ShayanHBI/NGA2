program check_nu
   use precision, only: WP
   use nasg_class, only: nasg
   use ideal_gas_class, only: ideal_gas
   implicit none
   type(nasg) :: liq
   type(ideal_gas) :: vap
   real(WP), parameter :: Ma=0.02897_WP,Mv=0.0180153_WP
   real(WP) :: Rv,Ra,cpv,cpa,y0(1)
   real(WP) :: T,p,dT,ps,psp,psm,L,fd,an
   real(WP) :: xv,pv,hl,hg,aI,dg,mlin,mex,TI,RD,RH,ratio,worst
   integer :: i,j,k,m
   real(WP) :: ep,eT,exv,ehs,ekm
   integer :: iphi
   character(len=8) :: arg
   real(WP) :: Tlist(4)=[300.0_WP,350.0_WP,400.0_WP,450.0_WP],plist(3)=[1.0e5_WP,1.0e6_WP,5.0e6_WP]
   real(WP) :: slist(9)=[0.01_WP,0.1_WP,0.5_WP,0.9_WP,0.99_WP,1.01_WP,1.1_WP,1.5_WP,2.0_WP]
   real(WP) :: hrat(3)=[0.1_WP,1.0_WP,10.0_WP]
   y0=0.0_WP
   call get_command_argument(1,arg); iphi=0; if (len_trim(arg).gt.0) read(arg,*) iphi
   call liq%initialize(gamma=1.187_WP,pinf=7028.0e5_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call vap%initialize(gamma=1.467_WP,cv=955.0_WP,q=2077616.0_WP,qp=14317.0_WP,name='vapor')
   Rv=(1.467_WP-1.0_WP)*955.0_WP; cpv=1.467_WP*955.0_WP
   Ra=Rv*Mv/Ma; cpa=3.5_WP*Ra
   ! Test 1: Clapeyron for the partial pressure in equilibrium with liquid at p_l
   print '(a)','Test 1: dps/dT (FD) vs L*ps/(Rv*T^2)'
   do i=1,4
      do j=1,3
         T=Tlist(i); p=plist(j); dT=1.0e-3_WP*T
         ps=psat(p,T); psp=psat(p,T+dT); psm=psat(p,T-dT)
         fd=(psp-psm)/(2.0_WP*dT)
         L=vap%get_h_from_p_T(ps,T,y0)-liq%get_h_from_p_T(p,T,y0)
         an=L*ps/(Rv*T**2)
         print '(a,f6.1,a,es9.2,a,es12.5,a,es9.2)','  T=',T,' p_l=',p,' ps=',ps,' rel.err=',abs(fd-an)/abs(an)
      end do
   end do
   ! Test 2: exact sub-cell interface solve vs linear series resistance
   print '(a)','Test 2: nu_exact/nu_lin (exact: Stefan log film + energy balance + g_l(p,T_I)=g_v(p_vI,T_I))'
   aI=1.0e3_WP; hg=1.0e3_WP
   worst=0.0_WP
   do m=1,3
      hl=hrat(m)*hg
      do i=1,4
         do j=1,3
            T=Tlist(i); p=plist(j)
            ps=psat(p,T); if (ps.ge.0.95_WP*p) cycle
            write(*,'(a,f5.1,a,f6.1,a,es8.1,a,f6.4,a)',advance='no') '  hl/hg=',hrat(m),' T=',T,' p=',p,' xs=',ps/p,' :'
            do k=1,9
               pv=slist(k)*ps; xv=pv/p
               if (xv.ge.0.999_WP) cycle
               dg=liq%get_g_from_p_T(p,T,y0)-vap%get_g_from_p_T(pv,T,y0)
               call lin(p,T,xv,hl,hg,mlin,RD,RH)
               call exact(p,T,xv,hl,hg,mex,TI)
               ratio=(mex*aI/dg)/(aI/(RD+RH))
               if (iphi.eq.1) ratio=ratio/((1.0_WP-exp(-dg/(Rv*T)))/(dg/(Rv*T)))
               if (iphi.eq.2) ratio=ratio/((RD*(1.0_WP-exp(-dg/(Rv*T)))/(dg/(Rv*T))+RH)/(RD+RH))
               if (abs(slist(k)-1.0_WP).lt.0.15_WP) worst=max(worst,abs(ratio-1.0_WP))
               write(*,'(f7.3)',advance='no') ratio
            end do
            write(*,'(a,f6.3)') '  RD/(RD+RH)=',RD/(RD+RH)
         end do
      end do
   end do
   print '(a,es10.3)','  worst |ratio-1| for |pv/ps-1|<=0.1: ',worst
   print '(a)','  columns pv/ps = 0.01 0.1 0.5 0.9 0.99 1.01 1.1 1.5 2.0 (skipped if xv>=0.999)'
contains
   real(WP) function psat(pl,T)
      real(WP), intent(in) :: pl,T
      ! ideal vapor: g_v(ps,T)=g_v(pref,T)+Rv*T*ln(ps/pref)=g_l(pl,T)
      psat=1.0e5_WP*exp((liq%get_g_from_p_T(pl,T,y0)-vap%get_g_from_p_T(1.0e5_WP,T,y0))/(Rv*T))
   end function psat
   subroutine film(p,T,xv,hg,km,rhoc)
      real(WP), intent(in) :: p,T,xv,hg
      real(WP), intent(out) :: km,rhoc
      real(WP) :: Yv,rho
      Yv=xv*Mv/(xv*Mv+(1.0_WP-xv)*Ma)
      rho=p/((Yv*Rv+(1.0_WP-Yv)*Ra)*T)
      rhoc=rho*(Yv*cpv+(1.0_WP-Yv)*cpa)
      km=hg/rhoc
   end subroutine film
   subroutine lin(p,T,xv,hl,hg,mdot,RD,RH)
      real(WP), intent(in) :: p,T,xv,hl,hg
      real(WP), intent(out) :: mdot,RD,RH
      real(WP) :: km,rhoc,ps,L
      call film(p,T,xv,hg,km,rhoc)
      ps=psat(p,T)
      L=vap%get_h_from_p_T(ps,T,y0)-liq%get_h_from_p_T(p,T,y0)
      RD=(Rv*T)**2*(1.0_WP-xv)/(ps*km)
      RH=L**2/(T*(hl+hg))
      mdot=0.0_WP
   end subroutine lin
   subroutine exact(p,T,xv,hl,hg,mdot,TI)
      real(WP), intent(in) :: p,T,xv,hl,hg
      real(WP), intent(out) :: mdot,TI
      real(WP) :: rhoc,a,b,fa,fm,c
      integer :: it
      ep=p; eT=T; exv=xv; ehs=hl+hg
      call film(p,T,xv,hg,ekm,rhoc)
      a=0.5_WP*T; b=1.5_WP*T
      fa=res(a)
      do it=1,200
         c=0.5_WP*(a+b); fm=res(c)
         if (sign(1.0_WP,fm).eq.sign(1.0_WP,fa)) then
            a=c; fa=fm
         else
            b=c
         end if
      end do
      TI=0.5_WP*(a+b); mdot=mheat(TI)
   end subroutine exact
   real(WP) function mheat(TI)
      real(WP), intent(in) :: TI
      real(WP) :: LI
      LI=vap%get_h_from_p_T(1.0e5_WP,TI,y0)-liq%get_h_from_p_T(ep,TI,y0)
      mheat=ehs*(eT-TI)/LI
   end function mheat
   real(WP) function res(TI)
      real(WP), intent(in) :: TI
      real(WP) :: xvI
      xvI=min(psat(ep,TI)/ep,1.0_WP-1.0e-14_WP)
      res=mheat(TI)-ekm*ep/(Rv*eT)*log((1.0_WP-exv)/(1.0_WP-xvI))
   end function res
end program check_nu
