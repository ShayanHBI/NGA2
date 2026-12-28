!> Test B through relax_igmix_max_ent_finite (model pTg, M and T instantaneous, finite nu set per step from the local-rate model)
program class_run
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use thermorelax_class, only: RELAX_OK
   use relax_igmix_sg_class, only: PTgrelax
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite,restore_faster_eq
   implicit none
   integer, parameter :: nQ=8
   real(WP), parameter :: pi=acos(-1.0_WP),k_l=0.61_WP,k_g=0.0263_WP,R0=20.0e-6_WP,alpha0=0.05_WP,tauC=3.6723576643298914e-05_WP
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_finite), target :: mf
   type(phasic_state) :: st
   real(WP) :: Rv,nd,VF0,Q0(nQ),VF,Q(nQ),c0,xv,Yv,y(2),t,dt,nu,dg,Meq,Mrat
   real(WP) :: fac(4)=[0.01_WP,0.1_WP,1.0_WP,10.0_WP]
   integer :: ier,ifac,n,nex,u
   character(len=64) :: fname
   real(WP) :: fhs,fT,fkm,fc,fpl
   call liq%initialize(gamma=1.187_WP,pinf=7028.0e5_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call gas%initialize(gamma=[1.467_WP,1.4_WP],cv=[955.0_WP,0.467_WP*955.0_WP*0.0180153_WP/(0.02897_WP*0.4_WP)],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP], &
   &                   species_names=['vapor','air  '],name='gas')
   call mf%initialize(liq=liq,gas=gas,indV=1,indA=2)
   mf%model=PTgrelax; mf%closure=restore_faster_eq
   Rv=gas%R(1); nd=alpha0/(4.0_WP/3.0_WP*pi*R0**3)
   ! Initial state: 300 K, 1e5 Pa, VF=0.05, vapor partial density 0.2 c_sat(300 K)
   c0=0.2_WP*psat(1.0e5_WP,300.0_WP)/(Rv*300.0_WP)
   xv=c0*Rv*300.0_WP/1.0e5_WP; Yv=xv*Rv**(-1)/(xv/Rv+(1.0_WP-xv)/gas%R(2)); y=[Yv,1.0_WP-Yv]
   Q0=0.0_WP; VF0=alpha0
   Q0(1)=VF0*liq%get_rho_from_p_T(1.0e5_WP,300.0_WP,[1.0_WP]); Q0(3)=Q0(1)*liq%get_e_from_p_T(1.0e5_WP,300.0_WP,[1.0_WP])
   Q0(2)=(1.0_WP-VF0)*gas%get_rho_from_p_T(1.0e5_WP,300.0_WP,y); Q0(4)=Q0(2)*gas%get_e_from_p_T(1.0e5_WP,300.0_WP,y)
   Q0(8)=Yv*Q0(2)
   print '(a,es14.6,a,es14.6)','initial vapor per cell volume M0=',Q0(8),'  (ST: ',0.95_WP*c0,')'
   ! Instantaneous pTg end state of the class
   VF=VF0; Q=Q0; mf%CRR=huge(1.0_WP); call mf%apply(1.0_WP,VF,Q,0.0_WP,ier); Meq=Q(8)
   call mf%get_state(VF,Q,0.0_WP,st,ier)
   print '(a,es14.6,a,f10.5,a,i0)','class equilibrium Meq=',Meq,'  T=',st%Tl,'  ierr=',ier
   do ifac=1,4
      dt=fac(ifac)*tauC
      write(fname,'(a,es8.2,a)') 'class_dt',fac(ifac),'.csv'
      open(newunit=u,file=trim(adjustl(fname)),status='replace')
      write(u,'(a)') 't,M,T,nu,KC,chem_exact,ierr'
      VF=VF0; Q=Q0; t=0.0_WP; nex=0
      call mf%get_state(VF,Q,0.0_WP,st,ier)
      write(u,'(5(es23.15,","),i0,",",i0)') t,Q(8),st%Tl,0.0_WP,0.0_WP,0,0
      do n=1,int(8.0_WP/fac(ifac)+0.5_WP)
         call mf%get_state(VF,Q,0.0_WP,st,ier)
         call rate(st,VF,nu,dg)
         mf%CRR=nu
         call mf%apply(dt,VF,Q,0.0_WP,ier)
         t=t+dt; if (mf%chem_exact) nex=nex+1
         call mf%get_state(VF,Q,0.0_WP,st,ier)
         write(u,'(5(es23.15,","),i0,",",i0)') t,Q(8),st%Tl,nu,mf%KC,merge(1,0,mf%chem_exact),ier
         if (ier.ne.RELAX_OK) print *,'ierr',ier,' at step',n
      end do
      close(u)
      Mrat=(Q(8)-Q0(8))/(Meq-Q0(8))
      print '(a,f6.2,a,i5,a,i5,a,f10.6)','dt/tauC=',fac(ifac),'  steps=',n-1,'  exact-integral steps=',nex,'  end progress=',Mrat
   end do
contains
   real(WP) function psat(pl,T)
      real(WP), intent(in) :: pl,T
      psat=1.0e5_WP*exp((liq%get_g_from_p_T(pl,T,[1.0_WP])-gas%get_g_from_p_T(1.0e5_WP,T,[1.0_WP,0.0_WP]))/(Rv*T))
   end function psat
   !> Local-rate model: film conductances of the sphere-in-cell, interface solve at T_l=T_g=T, nu=a*j/dg
   subroutine rate(s,VFc,nu,dg)
      type(phasic_state), intent(in) :: s
      real(WP), intent(in) :: VFc
      real(WP), intent(out) :: nu,dg
      real(WP) :: R,Rc,I,hl,hg,km,a,c,T,lo,hi,mid,j,rcv
      integer :: it
      R=(3.0_WP*VFc/(4.0_WP*pi*nd))**(1.0_WP/3.0_WP); Rc=R/VFc**(1.0_WP/3.0_WP)
      I=(Rc**5-R**5)/10.0_WP-R**2*(Rc**3-R**3)/6.0_WP+Rc**3*((Rc**2-R**2)/2.0_WP-(Rc**3-R**3)/(3.0_WP*R))
      hl=5.0_WP*k_l/R; hg=k_g*(Rc**3-R**3)**2/(3.0_WP*R**2*abs(I))
      rcv=(s%mv*gas%cv(1)+s%ma*gas%cv(2))/s%Vg
      km=hg/rcv; a=3.0_WP*VFc/R
      T=s%Tl; c=s%mv/s%Vg
      fhs=hl+hg; fT=T; fkm=km; fc=c; fpl=s%pl
      dg=Rv*T*log(psat(s%pl,T)/(c*Rv*T))
      lo=T-80.0_WP; hi=T+80.0_WP
      do it=1,200
         mid=0.5_WP*(lo+hi)
         if (f(mid)*f(lo).gt.0.0_WP) then
            lo=mid
         else
            hi=mid
         end if
      end do
      j=km*(psat(s%pl,mid)/(Rv*mid)-c)
      nu=a*j/dg
   end subroutine rate
   real(WP) function f(TI)
      real(WP), intent(in) :: TI
      real(WP) :: LI
      LI=gas%get_h_from_p_T(1.0e5_WP,TI,[1.0_WP,0.0_WP])-liq%get_h_from_p_T(fpl,TI,[1.0_WP])
      f=fhs*(fT-TI)-LI*fkm*(psat(fpl,TI)/(Rv*TI)-fc)
   end function f
end program class_run
