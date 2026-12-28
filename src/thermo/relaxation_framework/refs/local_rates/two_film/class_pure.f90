!> Closed cell, drops in their own vapor (air zero-mass carrier, as in the staggered cases): pTg, finite nu from the Stefan model
program class_pure
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use thermorelax_class, only: RELAX_OK
   use relax_igmix_sg_class, only: PTgrelax
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite,restore_faster_eq
   use local_rate_mod, only: lr_init,interface_solve,psat,STEFAN
   implicit none
   integer, parameter :: nQ=8
   real(WP), parameter :: pi=acos(-1.0_WP),k_l=0.61_WP,k_g=0.0196_WP,R0=20.0e-6_WP,alpha0=0.05_WP
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_finite), target :: mf
   type(phasic_state) :: st
   real(WP) :: Rv,nd,VF0,Q0(nQ),VF,Q(nQ),pg0,t,dt,nu,dg,Meq,Teq,tau,P
   real(WP) :: fac(5)=[0.001_WP,0.01_WP,0.1_WP,1.0_WP,10.0_WP],Pmid(5)
   integer :: ier,ifac,n,nfail,ns
   call liq%initialize(gamma=1.187_WP,pinf=7028.0e5_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call gas%initialize(gamma=[1.467_WP,1.4_WP],cv=[955.0_WP,0.467_WP*955.0_WP*0.0180153_WP/(0.02897_WP*0.4_WP)],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP], &
   &                   species_names=['vapor','air  '],name='gas')
   call mf%initialize(liq=liq,gas=gas,indV=1,indA=2)
   mf%model=PTgrelax; mf%closure=restore_faster_eq
   call lr_init(liq,gas)
   Rv=gas%R(1); nd=alpha0/(4.0_WP/3.0_WP*pi*R0**3)
   ! Liquid and pure vapor at 300 K and p_g=0.5 p_s(300 K)
   pg0=0.5_WP*psat(1.0e5_WP,300.0_WP)
   Q0=0.0_WP; VF0=alpha0
   Q0(1)=VF0*liq%get_rho_from_p_T(pg0,300.0_WP,[1.0_WP]); Q0(3)=Q0(1)*liq%get_e_from_p_T(pg0,300.0_WP,[1.0_WP])
   Q0(2)=(1.0_WP-VF0)*gas%get_rho_from_p_T(pg0,300.0_WP,[1.0_WP,0.0_WP]); Q0(4)=Q0(2)*gas%get_e_from_p_T(pg0,300.0_WP,[1.0_WP,0.0_WP])
   Q0(8)=Q0(2)
   VF=VF0; Q=Q0; mf%CRR=huge(1.0_WP); call mf%apply(1.0_WP,VF,Q,0.0_WP,ier); Meq=Q(8)
   call mf%get_state(VF,Q,0.0_WP,st,ier); Teq=st%Tl
   print '(a,es13.5,a,es13.5,a,f9.4,a,i0)','pure vapor: M0=',Q0(8),'  Meq=',Meq,'  Teq=',Teq,'  ierr=',ier
   ! tau_C from the first finite step at a tiny dt
   VF=VF0; Q=Q0; call mf%get_state(VF,Q,0.0_WP,st,ier); call rate(st,VF,nu,dg)
   mf%CRR=nu; call mf%apply(1.0e-12_WP,VF,Q,0.0_WP,ier); tau=mf%tauC_loc
   print '(a,es12.4,a,es12.4,a,es12.4)','first-step nu=',nu,'  K^C=',mf%KC,'  tau_C=',tau
   do ifac=1,5
      dt=fac(ifac)*tau; VF=VF0; Q=Q0; t=0.0_WP; nfail=0; Pmid(ifac)=-1.0_WP
      ns=int(8.0_WP/fac(ifac)+0.5_WP)
      do n=1,ns
         call mf%get_state(VF,Q,0.0_WP,st,ier); call rate(st,VF,nu,dg)
         mf%CRR=nu; call mf%apply(dt,VF,Q,0.0_WP,ier); t=t+dt
         if (ier.ne.RELAX_OK) nfail=nfail+1
         P=(Q(8)-Q0(8))/(Meq-Q0(8))
         if (abs(t-tau).lt.0.5_WP*dt) Pmid(ifac)=P
         if (P.gt.1.0_WP+1.0e-10_WP) print *,'overshoot P=',P,' step',n
      end do
      print '(a,f7.3,a,i6,a,f10.6,a,f10.6,a,i0)','dt/tau_C=',fac(ifac),'  steps=',ns,'  P(t=tau_C)=',Pmid(ifac),'  P(8tau_C)=',P,'  failures=',nfail
   end do
contains
   subroutine rate(s,VFc,nu,dg)
      type(phasic_state), intent(in) :: s
      real(WP), intent(in) :: VFc
      real(WP), intent(out) :: nu,dg
      real(WP) :: R,Rc,I,hl,hg,km,a,T,TI,j,rcv
      R=(3.0_WP*VFc/(4.0_WP*pi*nd))**(1.0_WP/3.0_WP); Rc=R/VFc**(1.0_WP/3.0_WP)
      I=(Rc**5-R**5)/10.0_WP-R**2*(Rc**3-R**3)/6.0_WP+Rc**3*((Rc**2-R**2)/2.0_WP-(Rc**3-R**3)/(3.0_WP*R))
      hl=5.0_WP*k_l/R; hg=k_g*(Rc**3-R**3)**2/(3.0_WP*R**2*abs(I))
      rcv=(s%mv*gas%cv(1)+s%ma*gas%cv(2))/s%Vg
      km=hg/rcv; a=3.0_WP*VFc/R; T=s%Tl
      dg=Rv*T*log(psat(s%pl,T)/s%pg)
      call interface_solve(s%pl,s%pg,T,s%mv/(s%mv+s%ma),(s%mv+s%ma)/s%Vg,hl+hg,km,STEFAN,TI,j)
      nu=a*j/dg
   end subroutine rate
end program class_pure
