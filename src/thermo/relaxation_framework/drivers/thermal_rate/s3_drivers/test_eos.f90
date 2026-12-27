!> T6 isolated cell and T7 random states: closed-form heat exchange with the NGA2 EOS, then the equal-pressure step (class apply, I={M})
program test_eos
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   use heat_step_tools,                       only: lr_exchange
   implicit none
   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rl

   call setup()
   call t6()
   call t7()

contains

   subroutine setup()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=424242
      call random_seed(put=seed)
      ! EOS of examples/gas_over_liq_drop/input
      call gas%initialize(gamma=[1.4963_WP,1.1_WP],cv=[929.06_WP,1623.38_WP],q=[2.1442e6_WP,0.0_WP],qp=[1.9413e4_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      call liq%initialize(gamma=1.05183_WP,pinf=5.9319e7_WP,b=0.0_WP,cv=3821.2_WP,q=-1.1711e6_WP,qp=0.0_WP,name='liquid')
      liq%brhomax=1.0e10_WP
      call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
      rl%model=Prelax
      rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   end subroutine setup

   real(WP) function unif(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: r
      call random_number(r)
      unif=a+(b-a)*r
   end function unif

   !> Two-phase cell from phasic (p,T), volume fraction and vapor mass fraction
   subroutine mkstate(VF,pl,pg,Tl,Tg,Yv,Q)
      real(WP), intent(in)  :: VF,pl,pg,Tl,Tg,Yv
      real(WP), intent(out) :: Q(8)
      Q=0.0_WP
      Q(1)=VF*liq%get_rho_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      Q(3)=VF*liq%get_rhoe_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      Q(2)=(1.0_WP-VF)*gas%get_rho_from_p_T(p=pg,T=Tg,y=[Yv,1.0_WP-Yv])
      Q(4)=(1.0_WP-VF)*gas%get_rhoe_from_p_T(p=pg,T=Tg,y=[Yv,1.0_WP-Yv])
      Q(8)=Yv*Q(2)
   end subroutine mkstate

   !> Phase temperatures at the fixed phase densities of Q
   subroutine temps(VF,Q,Yv,Tl,Tg)
      real(WP), intent(in)  :: VF,Q(8),Yv
      real(WP), intent(out) :: Tl,Tg
      Tl=liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
      Tg=gas%get_T_from_rho_e(rho=Q(2)/(1.0_WP-VF),e=Q(4)/Q(2),y=[Yv,1.0_WP-Yv])
   end subroutine temps

   !> Heat capacities per unit cell volume at fixed volume
   subroutine caps(VF,Q,Yv,Tl,Tg,Cl,Cg)
      real(WP), intent(in)  :: VF,Q(8),Yv,Tl,Tg
      real(WP), intent(out) :: Cl,Cg
      Cl=Q(1)*liq%get_cv_from_rho_T(rho=Q(1)/VF,T=Tl,y=[1.0_WP])
      Cg=Q(2)*gas%get_cv_from_rho_T(rho=Q(2)/(1.0_WP-VF),T=Tg,y=[Yv,1.0_WP-Yv])
   end subroutine caps

   subroutine t6()
      real(WP), parameter :: x(5)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP,1.0e8_WP]
      real(WP), parameter :: VF0=0.5_WP,p0=1.0e5_WP,Tl0=300.0_WP,Tg0=350.0_WP,Yv=0.02_WP
      real(WP) :: Q0(8),Q(8),Cl,Cg,HI,Qx,Tl,Tg,gap0,VF,E0,E1,E2,Tl2,Tg2,pl2,pg2
      type(phasic_state) :: st
      integer :: i,ier
      call mkstate(VF0,p0,p0,Tl0,Tg0,Yv,Q0)
      call caps(VF0,Q0,Yv,Tl0,Tg0,Cl,Cg)
      gap0=Tl0-Tg0
      print '(a)','== T6 isolated cell VF=0.5, p=1e5 Pa, T_l=300 K, T_g=350 K, Y_v=0.02, gas_over_liq_drop EOS, Pjump=0'
      print '(a,es11.4,a,es11.4,a,es11.4)','   C_v,l=',Cl,'  C_v,g=',Cg,'  gap0=',gap0
      print '(a)','   dt/tau      (a) |gap/gap0-1/(1+dt/tau)|   (b) gap_after_M/gap0   expected 1/(1+dt/tau)   |pl-pg|/p   dE_heat/E   dE_M/E   ierr'
      do i=1,5
         HI=x(i)/(1.0_WP/Cl+1.0_WP/Cg)
         Q=Q0
         Qx=lr_exchange(Cl,Cg,Tl0,Tg0,HI)
         Q(3)=Q(3)-Qx; Q(4)=Q(4)+Qx
         call temps(VF0,Q,Yv,Tl,Tg)
         E0=Q0(3)+Q0(4); E1=Q(3)+Q(4)
         VF=VF0
         call rl%apply(1.0_WP,VF,Q,0.0_WP,ier)
         call rl%get_state(VF,Q,0.0_WP,st,ier)
         Tl2=st%Tl; Tg2=st%Tg; pl2=st%pl; pg2=st%pg
         E2=Q(3)+Q(4)
         print '(es9.1,es26.3,es24.6,es20.6,es14.3,es12.3,es10.3,i5)',x(i),abs((Tl-Tg)/gap0-1.0_WP/(1.0_WP+x(i))),(Tl2-Tg2)/gap0,1.0_WP/(1.0_WP+x(i)),abs(pl2-pg2)/p0,abs(E1-E0)/(abs(Q0(3))+abs(Q0(4))),abs(E2-E1)/(abs(Q0(3))+abs(Q0(4))),ier
      end do
   end subroutine t6

   subroutine t7()
      integer, parameter :: NS=240000
      integer :: n,ier,ierh,nerr(0:20),noos,nin,nnon,nout,nsm,noutsm,nout3,noutsm3,k
      real(WP) :: VF,pl,pg,Tl,Tg,Yv,xdt,Q0(8),Q(8),Cl,Cg,HI,Qx,Tl1,Tg1,Tl2,Tg2,pl2,pg2,E0,E1,E2,Es,Tlo,Thi,ex,maxex
      real(WP) :: maxEh,maxEM,maxdp
      type(phasic_state) :: st,st0
      logical :: oos,admiss
      real(WP) :: VFh,pratio
      nerr=0; noos=0; nin=0; nnon=0; nout=0; nsm=0; noutsm=0; nout3=0; noutsm3=0; maxEh=0.0_WP; maxEM=0.0_WP; maxdp=0.0_WP; maxex=0.0_WP
      do n=1,NS
         VF=unif(0.05_WP,0.95_WP)
         pl=10.0_WP**unif(log10(3.0e4_WP),log10(3.0e6_WP)); pg=10.0_WP**unif(log10(3.0e4_WP),log10(3.0e6_WP))
         Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,700.0_WP); Yv=unif(0.0_WP,0.2_WP)
         xdt=10.0_WP**unif(-3.0_WP,8.0_WP)
         call mkstate(VF,pl,pg,Tl,Tg,Yv,Q0)
         call caps(VF,Q0,Yv,Tl,Tg,Cl,Cg)
         HI=xdt/(1.0_WP/Cl+1.0_WP/Cg)
         Q=Q0
         Qx=lr_exchange(Cl,Cg,Tl,Tg,HI)
         Q(3)=Q(3)-Qx; Q(4)=Q(4)+Qx
         call temps(VF,Q,Yv,Tl1,Tg1)
         E0=Q0(3)+Q0(4); E1=Q(3)+Q(4); Es=abs(Q0(3))+abs(Q0(4))
         ! out of scope: any phase temperature at or above critical at the start or after the heat step
         oos=(max(Tl,Tg,Tl1,Tg1).ge.Tcrit)
         VFh=VF
         call rl%admissible(VFh,Q,0.0_WP,ierh)
         admiss=(ierh.eq.RELAX_OK.and.Tl1.gt.0.0_WP.and.Tg1.gt.0.0_WP)
         call rl%get_state(VF,Q,0.0_WP,st0,ier)
         pratio=max(st0%pl,st0%pg)/min(st0%pl,st0%pg)
         call rl%apply(1.0_WP,VF,Q,0.0_WP,ier)
         if (ier.eq.RELAX_OK) then
            call rl%get_state(VF,Q,0.0_WP,st,ier)
            Tl2=st%Tl; Tg2=st%Tg; pl2=st%pl; pg2=st%pg
            if (max(Tl2,Tg2).ge.Tcrit) oos=.true.
         end if
         if (oos) then
            noos=noos+1
            cycle
         end if
         nin=nin+1
         if (.not.admiss) nnon=nnon+1
         nerr(min(ier,20))=nerr(min(ier,20))+1
         maxEh=max(maxEh,abs(E1-E0)/Es)
         if (ier.eq.RELAX_OK) then
            E2=Q(3)+Q(4)
            maxEM=max(maxEM,abs(E2-E1)/Es)
            maxdp=max(maxdp,abs(pl2-pg2)/max(pl2,pg2))
            Tlo=min(Tl,Tg,Tl1,Tg1); Thi=max(Tl,Tg,Tl1,Tg1)
            ex=max(Tlo-Tl2,Tl2-Thi,Tlo-Tg2,Tg2-Thi)
            if (ex.gt.0.0_WP) nout=nout+1
            if (ex.gt.1.0e-3_WP) nout3=nout3+1
            if (pratio.lt.1.2_WP) then
               nsm=nsm+1
               if (ex.gt.0.0_WP) noutsm=noutsm+1
               if (ex.gt.1.0e-3_WP) noutsm3=noutsm3+1
            end if
            maxex=max(maxex,ex)
         end if
      end do
      print '(/,a,i0,a)','== T7 random states (',NS,'): VF U(0.05,0.95), p_l,p_g log-uniform 3e4..3e6 Pa, T_l U(280,400), T_g U(280,700), Y_v U(0,0.2), dt/tau 10^U(-3,8)'
      print '(a,i0,a,i0)','   out of scope (some phase T>=647.096 K at the start, after heat or after M): ',noos,'   in scope: ',nin
      print '(a)','   in scope, ierr counts of the class apply (I={M}) by code 0..8:'
      print '(3x,9i8)',(nerr(k),k=0,8)
      print '(a,i0,a,i0)','   in scope, non-admissible after the heat step (T_l,T_g>0, rho_l<rho_max, VF in (0,1)): ',nnon,'   ierr>8: ',sum(nerr(9:20))
      print '(a,es10.3,a,es10.3)','   max relative energy change  heat step: ',maxEh,'   M step: ',maxEM
      print '(a,es10.3)','   max |p_l-p_g|/max(p_l,p_g) after M: ',maxdp
      print '(a,i0,a,i0,a,i0)','   subset with p_max/p_min < 1.2 after the heat step: states ',nsm,'  outside the range: ',noutsm,'  by more than 1e-3 K: ',noutsm3
      print '(a,i0)','   all in-scope states with a final T_k outside the range by more than 1e-3 K: ',nout3
      print '(a,i0,a,es10.3,a)','   final T_k outside [min,max] of the four start/after-heat temperatures: ',nout,'   max excess ',maxex,' K'
   end subroutine t7

end program test_eos
