!> Thermal-rate scaling of the split-remix reactor: whole cell vs reactor (scaled / unscaled rate), M instantaneous, T finite, C off
program test_sr_rate
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_sg_class,                  only: PTrelax
   implicit none
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rl
   integer,  dimension(2), parameter :: iL=[1,3]
   integer,  dimension(3), parameter :: iG=[2,4,8]
   real(WP), dimension(4), parameter :: VFs=[0.02_WP,0.1_WP,0.98_WP,0.9_WP]
   real(WP), dimension(5), parameter :: dts=[1.0e-3_WP,1.0e-2_WP,1.0e-1_WP,1.0_WP,10.0_WP]
   real(WP), parameter :: pp=1.0e5_WP,Tl0=300.0_WP,Tg0=1000.0_WP,Yv=0.01_WP
   real(WP) :: VF,Q0(8),Q(8),Qi(8),Qr(8),vr,rhol,rhog,Cl,Cg,Ceff,RT,vm,vd,Cm,Cd,Ceffr,dTT
   real(WP) :: dt,Hw,Hs,Hu,Hlin_c,Hlin_r,dEw,dEs,dEu,VFw,VFs_,VFu,VFr
   integer :: ic,id,ierrw,ierrs,ierru,ierr
   call liq%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0e10_WP
   call gas%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
   rl%model=PTrelax; rl%R_M=huge(1.0_WP); rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   rl%chem_guard=.false.
   dTT=Tg0-Tl0
   do ic=1,size(VFs)
      VF=VFs(ic)
      rhol=liq%get_rho_from_p_T(p=pp,T=Tl0,y=[1.0_WP])
      rhog=gas%get_rho_from_p_T(p=pp,T=Tg0,y=[Yv,1.0_WP-Yv])
      Q0=0.0_WP
      Q0(1)=VF*rhol; Q0(3)=VF*liq%get_rhoe_from_p_T(p=pp,T=Tl0,y=[1.0_WP])
      Q0(2)=(1.0_WP-VF)*rhog; Q0(4)=(1.0_WP-VF)*gas%get_rhoe_from_p_T(p=pp,T=Tg0,y=[Yv,1.0_WP-Yv]); Q0(8)=Yv*Q0(2)
      Cl=VF*rhol*liq%get_cv_from_rho_T(rho=rhol,T=Tl0,y=[1.0_WP])
      Cg=(1.0_WP-VF)*rhog*gas%get_cv_from_rho_T(rho=rhog,T=Tg0,y=[Yv,1.0_WP-Yv])
      Ceff=1.0_WP/(1.0_WP/Cl+1.0_WP/Cg); RT=Ceff
      vm=min(VF,1.0_WP-VF); vd=1.0_WP-vm
      if (VF.lt.0.5_WP) then
         Cm=Cl; Cd=Cg
      else
         Cm=Cg; Cd=Cl
      end if
      Ceffr=1.0_WP/(1.0_WP/Cm+vd/(vm*Cd))
      print '(/,a,f5.2,a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,f5.2)','VF=',VF,'  Cl=',Cl,'  Cg=',Cg,'  Ceff_c=',Ceff,'  Ceff_r=',Ceffr,'  vr=',2.0_WP*vm
      print '(a)','   dt       Hl_WHOLE      Hl_SCALED     Hl_UNSCALED   H_c_lin       H_r_lin     SCL/WH   UNS/WH   WH/Hc    dE_W/Hw   dE_S/Hs   dE_U/Hu  ierr(W,S,U)'
      do id=1,size(dts)
         dt=dts(id)
         ! WHOLE
         VFw=VF; Q=Q0; rl%R_T=RT
         call rl%apply(dt=dt,VF=VFw,Q=Q,Pjump=0.0_WP,ierr=ierrw)
         Hw=Q(3)-Q0(3); dEw=(Q(3)+Q(4))-(Q0(3)+Q0(4))
         ! SR (scaled, unscaled)
         call run_sr(RT,dt,Hu,dEu,ierru,vr)
         call run_sr(RT/vr,dt,Hs,dEs,ierrs,vr)
         Hlin_c=dTT*Ceff*(1.0_WP-exp(-dt*RT/Ceff))
         Hlin_r=dTT*Ceffr*(1.0_WP-exp(-dt*RT/Ceffr))
         print '(es8.1,5es14.5,3f9.4,3es10.2,3i3)',dt,Hw,Hs,Hu,Hlin_c,Hlin_r,Hs/Hw,Hu/Hw,Hw/Hlin_c,dEw/Hw,dEs/Hs,dEu/Hu,ierrw,ierrs,ierru
      end do
   end do
contains
   subroutine run_sr(Rrate,dt_,H,dE,ier,vr_)
      real(WP), intent(in)  :: Rrate,dt_
      real(WP), intent(out) :: H,dE,vr_
      integer,  intent(out) :: ier
      real(WP) :: VFq,VFrr
      real(WP) :: Qq(8)
      VFq=VF; Qq=Q0
      call split(VFq,Qq,Qi,Qr,vr_)
      VFrr=0.5_WP
      rl%R_T=Rrate
      call rl%apply(dt=dt_,VF=VFrr,Q=Qr,Pjump=0.0_WP,ierr=ier)
      call remix(VFq,Qq,Qi,Qr,VFrr,vr_)
      H=Qq(3)-Q0(3); dE=(Qq(3)+Qq(4))-(Q0(3)+Q0(4))
   end subroutine run_sr
   subroutine split(VF_,Q_,Qi_,Qr_,vr_)
      real(WP), intent(in) :: VF_
      real(WP), dimension(:), intent(in) :: Q_
      real(WP), dimension(:), intent(out) :: Qi_,Qr_
      real(WP), intent(out) :: vr_
      real(WP) :: vm_,vd_
      vm_=min(VF_,1.0_WP-VF_); vd_=1.0_WP-vm_; vr_=2.0_WP*vm_
      Qi_=0.0_WP; Qr_=0.0_WP
      if (VF_.lt.0.5_WP) then
         Qr_(iL)=Q_(iL)/vr_
         Qr_(iG)=Q_(iG)/(2.0_WP*vd_)
         Qi_(iG)=(1.0_WP-vm_/vd_)*Q_(iG)
      else
         Qr_(iG)=Q_(iG)/vr_
         Qr_(iL)=Q_(iL)/(2.0_WP*vd_)
         Qi_(iL)=(1.0_WP-vm_/vd_)*Q_(iL)
      end if
   end subroutine split
   subroutine remix(VF_,Q_,Qi_,Qr_,VFr_,vr_)
      real(WP), intent(inout) :: VF_
      real(WP), dimension(:), intent(inout) :: Q_
      real(WP), dimension(:), intent(in) :: Qi_,Qr_
      real(WP), intent(in) :: VFr_,vr_
      Q_(iL)=Qi_(iL)+vr_*Qr_(iL)
      Q_(iG)=Qi_(iG)+vr_*Qr_(iG)
      if (VF_.lt.0.5_WP) then
         VF_=vr_*VFr_
      else
         VF_=vr_*VFr_+1.0_WP-vr_
      end if
   end subroutine remix
end program test_sr_rate
