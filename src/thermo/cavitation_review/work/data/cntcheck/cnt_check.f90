!> CNT p_cav check: class get_p_cav vs De Andrade eq. 11 (python), nondimensional scaling, and nucleation gate in apply
program cnt_check
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_sg_class, only: PTgrelax,CAV_CNT
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg), target :: liq,liqn
   type(igmix), target :: gas,gasn
   type(relax_igmix_nasg_max_ent_finite), target :: rm,rmn
   real(WP), dimension(4) :: TC=[10.0_WP,20.0_WP,40.0_WP,80.0_WP]
   real(WP), dimension(4) :: lam=[1.0_WP,0.87_WP,0.30_WP,0.17_WP]
   real(WP) :: T,psat,rl,rv,pc,Q(8),VF,rho,e,pt,pG1,rG1,TG,PU,TU,RU
   logical :: conv
   integer :: i,j,ierr
   ! field_impact_stag EOS (SI)
   call gas%initialize(gamma=[1.37242_WP,1.4_WP],cv=[1237.81_WP,718.0_WP],q=[2.04109e6_WP,0.0_WP],qp=[17025.5_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call rm%initialize(liq=liq,gas=gas,indV=1,indA=2)
   rm%model=PTgrelax; rm%cav_model=CAV_CNT; rm%cav_Vtau=2.4e-18_WP
   print '(a)','# SI: lambda TC psat rhol rhov pcav'
   do j=1,4
      rm%cav_lambda=lam(j)
      do i=1,4
         T=TC(i)+273.15_WP
         call rm%get_psat(T,psat,conv)
         rl=liq%get_rho_from_p_T(p=psat,T=T,y=[1.0_WP]); rv=gas%get_rho_from_p_T(p=psat,T=T,y=[1.0_WP,0.0_WP])
         pc=rm%get_p_cav(T)
         print '(f6.3,f7.2,4es24.15)',lam(j),TC(i),psat,rl,rv,pc
      end do
   end do
   ! Nucleation gate at 20 C, lambda=1: pure liquid 0.1 MPa above and below p_cav
   rm%cav_lambda=1.0_WP; T=293.15_WP; pc=rm%get_p_cav(T)
   print '(a)','# gate: dp pL VF_after ierr nucleated'
   do i=1,2
      pt=pc+merge(1.0e5_WP,-1.0e5_WP,i.eq.1)
      rho=liq%get_rho_from_p_T(p=pt,T=T,y=[1.0_WP]); e=liq%get_e_from_p_rho(p=pt,rho=rho,y=[1.0_WP])
      Q=0.0_WP; Q(1)=rho; Q(3)=rho*e; VF=1.0_WP
      call rm%apply(1.0e-9_WP,VF,Q,0.0_WP,ierr)
      print '(f6.2,es14.6,es14.6,i4,l3)',merge(0.1_WP,-0.1_WP,i.eq.1),pt,VF,ierr,rm%nucleated
   end do
   ! amrcomp_impact_stag EOS (code units) with its scales from the SI pre-shock state
   block
      real(WP) :: gA,M2,pG2,A,B,C,u1,CvA
      gA=1.3_WP; M2=1.95_WP; pG2=1.0_WP/(gA*M2**2)
      A=2.0_WP*gA*pG2+(gA-1.0_WP); B=4.0_WP*gA*pG2+(gA+1.0_WP); C=2.0_WP*gA*pG2
      rG1=(B-sqrt(B**2-4.0_WP*A*C))/(2.0_WP*A); pG1=pG2-rG1/(1.0_WP-rG1)
      CvA=pG2/(gA-1.0_WP); TG=pG1/(rG1*(gA-1.0_WP)*CvA)
      call gasn%initialize(gamma=[1.3115622_WP,gA],cv=[1.0448401_WP,CvA],q=[1.5987106_WP,0.0_WP],qp=[2.8517267_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   end block
   call liqn%initialize(gamma=1.4592522_WP,pinf=54.360449_WP,b=0.0036532648_WP,cv=2.084228_WP,q=0.0_WP,qp=6.211819_WP,name='water')
   liqn%brhomax=1.0e10_WP
   call rmn%initialize(liq=liqn,gas=gasn,indV=1,indA=2)
   rmn%cav_model=CAV_CNT; rmn%cav_Vtau=2.4e-18_WP
   PU=101325.0_WP/pG1; TU=297.0_WP/TG; RU=1.1887_WP/rG1
   rmn%cav_pref=PU; rmn%cav_Tref=TU; rmn%cav_rhoref=RU
   print '(a,3es14.6)','# code units: PU TU RU',PU,TU,RU
   print '(a)','# nondim: TC psat_SI rhol_SI rhov_SI pcav_SI'
   do i=1,4
      T=(TC(i)+273.15_WP)/TU
      call rmn%get_psat(T,psat,conv)
      rl=liqn%get_rho_from_p_T(p=psat,T=T,y=[1.0_WP]); rv=gasn%get_rho_from_p_T(p=psat,T=T,y=[1.0_WP,0.0_WP])
      print '(f7.2,4es24.15)',TC(i),psat*PU,rl*RU,rv*RU,rmn%get_p_cav(T)*PU
   end do
end program cnt_check
