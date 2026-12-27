program nuc
   use precision,        only: WP
   use nasg_class,       only: nasg
   use igmix_class,      only: igmix
   use relax_igmix_sg_class, only: PTgrelax
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg),  target :: water
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite) :: r
   real(WP) :: CvA,pG2,TL,p,rl,rg,Y
   CvA=1.0_WP/(1.3_WP*1.95_WP**2)/0.3_WP
   call gas%initialize(gamma=[1.3115622_WP,1.3_WP],cv=[1.0448401_WP,CvA],q=[1.5987106_WP,0.0_WP],qp=[2.8517267_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call water%initialize(gamma=1.4592522_WP,pinf=54.360449_WP,b=0.0036532648_WP,cv=2.084228_WP,q=0.0_WP,qp=6.211819_WP,name='water')
   water%brhomax=1.0e10_WP
   call r%initialize(liq=water,gas=gas,indV=1,indA=2)
   r%model=PTgrelax; r%p_cav=-0.8_WP*54.360449_WP; r%Tctol=0.1_WP
   TL=0.206653_WP
   call run('pure liquid p=-50 (cavitation)     ',1.0_WP,-50.0_WP,TL,0.0_WP)
   call run('near-pure liquid VF=0.999 p=-50    ',0.999_WP,-50.0_WP,TL,0.0_WP)
   call run('pure liquid p=-30 (above p_cav)    ',1.0_WP,-30.0_WP,TL,0.0_WP)
   call run('interfacial VF=0.5 p=0.5           ',0.5_WP,0.5_WP,TL,0.0_WP)
   call run('pure vapor p=0.5 T=0.6 (condens.)  ',0.0_WP,0.5_WP,0.6_WP,1.0_WP)
   call run('pure vapor p=0.5 T=0.3 (condens.)  ',0.0_WP,0.5_WP,0.3_WP,1.0_WP)
contains
   subroutine run(name,VF0,p0,T,Yv)
      character(len=*), intent(in) :: name
      real(WP), intent(in) :: VF0,p0,T,Yv
      real(WP) :: VF,Q0(8),Q(8),VFoff,Qoff(8),rhol,rhog
      integer :: ier,n0,ieroff
      Q0=0.0_WP
      if (VF0.gt.0.0_WP) then
         rhol=water%get_rho_from_p_T(p=p0,T=T,y=[1.0_WP])
         Q0(1)=VF0*rhol; Q0(3)=Q0(1)*water%get_e_from_p_T(p=p0,T=T,y=[1.0_WP])
      end if
      if (VF0.lt.1.0_WP) then
         rhog=gas%get_rho_from_p_T(p=max(p0,0.00684_WP),T=T,y=[Yv,1.0_WP-Yv])
         Q0(2)=(1.0_WP-VF0)*rhog; Q0(4)=Q0(2)*gas%get_e_from_p_T(p=max(p0,0.00684_WP),T=T,y=[Yv,1.0_WP-Yv])
         Q0(8)=Yv*Q0(2)
      end if
      r%R_M=huge(1.0_WP); r%R_T=0.0_WP; r%R_C=0.0_WP; r%tau_T=-1.0_WP; r%tauC=-1.0_WP
      r%nucleate_inst=.false.; VFoff=VF0; Qoff=Q0
      call r%apply(dt=1.5e-3_WP,VF=VFoff,Q=Qoff,Pjump=0.0_WP,ierr=ieroff)
      r%nucleate_inst=.true.; n0=r%n_nuc; VF=VF0; Q=Q0
      call r%apply(dt=1.5e-3_WP,VF=VF,Q=Q,Pjump=0.0_WP,ierr=ier)
      print '(a,a,i0,a,l1,a,i0,a,es13.6,a,es13.6,a,i0,a,es9.2)',name,' ierr=',ier,' nucleated=',r%nucleated,' count+',r%n_nuc-n0,' VF on=',VF,' off=',VFoff,' ierr_off=',ieroff,' max|on-off|=',maxval(abs(Q-Qoff))
      print '(a,3es10.2,a,4es11.3,a,l1)','     on: rel. change of mass,energy,gas+liq vapor',(sum(Q(1:2))-sum(Q0(1:2)))/sum(Q0(1:2)),(sum(Q(3:4))-sum(Q0(3:4)))/abs(sum(Q0(3:4))),(Q(1)+Q(8))-(Q0(1)+Q0(8)), &
      &     ' masses l,g,v,E=',Q(1),Q(2),Q(8),sum(Q(3:4)),' rates restored=',r%R_M.ge.huge(1.0_WP).and.r%R_T.eq.0.0_WP.and.r%R_C.eq.0.0_WP.and.r%do_nucleate.and.r%tauC.lt.0.0_WP
   end subroutine run
end program nuc
