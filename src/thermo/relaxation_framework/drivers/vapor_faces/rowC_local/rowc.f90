program rowc
   ! Row C of coupled_coefs against central differences of T_g0*F_C/T_g along the directions fixed at the start
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class, only: phasic_state
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite) :: r
   type(phasic_state) :: st,s1
   real(WP) :: Kf(3,3),Q(8),VF,D(3,3),K(3,3),Kn(3),Q1(8),VF1,f(2),h,dx(3),s(7,4),w,wo,Ko(3)
   integer :: i,j,m,ierr
   call liq%initialize(gamma=1.19_WP,pinf=6.217e8_WP,b=6.7212e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='l')
   liq%brhomax=1.0e10_WP
   call gas%initialize(gamma=[1.47_WP,1.4_WP],cv=[955.0_WP,717.5_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['v','a'],name='g')
   call r%initialize(liq=liq,gas=gas,indV=1,indA=2)
   ! VF,Yv,Tl,Tg,pg,pj
   s(1:6,1)=[0.5_WP,0.3_WP,330.0_WP,350.0_WP,1.0e5_WP,0.0_WP]
   s(1:6,2)=[1.0e-3_WP,1.0e-3_WP,300.0_WP,360.0_WP,1.0e5_WP,2.0e3_WP]
   s(1:6,3)=[0.999_WP,0.6_WP,370.0_WP,340.0_WP,2.0e5_WP,0.0_WP]
   s(1:6,4)=[0.9_WP,0.05_WP,290.0_WP,600.0_WP,5.0e4_WP,1.0e3_WP]
   do i=1,4
      associate (Yv=>s(2,i),Tl=>s(3,i),Tg=>s(4,i),pg=>s(5,i),pj=>s(6,i))
      VF=s(1,i); Q=0.0_WP
      Q(1)=VF*liq%get_rho_from_p_T(p=pg+pj,T=Tl,y=[1.0_WP]); Q(3)=Q(1)*liq%get_e_from_p_T(p=pg+pj,T=Tl,y=[1.0_WP])
      Q(2)=(1.0_WP-VF)*gas%get_rho_from_p_T(p=pg,T=Tg,y=[Yv,1.0_WP-Yv]); Q(4)=Q(2)*gas%get_e_from_p_T(p=pg,T=Tg,y=[Yv,1.0_WP-Yv]); Q(8)=Yv*Q(2)
      call r%get_state(VF,Q,pj,st,ierr)
      call r%coupled_coefs(st,pj,D,K)
      Kf=-r%get_jac(st,D,pj); Ko=Kf(3,:)
      w=0.0_WP; wo=0.0_WP
      do j=1,3
         h=1.0e-5_WP*merge(min(VF,1.0_WP-VF)*1.0e-2_WP,merge(Q(2)*700.0_WP*Tg*1.0e-1_WP,min(Q(8),Q(1)),j.eq.2),j.eq.1)
         do m=1,2
            dx=0.0_WP; dx(j)=h*real(3-2*m,WP); VF1=VF; Q1=Q
            call r%transfer(D,dx,pj,VF1,Q1)
            call r%get_state(VF1,Q1,pj,s1,ierr)
            f(m)=st%Tg*(((s1%pg+pj)*st%Vl/st%ml+st%El/st%ml-s1%gv)/s1%Tg-st%sl)
         end do
         Kn(j)=-(f(1)-f(2))/(2.0_WP*h)
         w=max(w,abs(Kn(j)/K(3,j)-1.0_WP)); wo=max(wo,abs(Kn(j)/Ko(j)-1.0_WP))
      end do
      write(*,'(a,i2,a,es9.2,a,3es12.4,a,3es12.4,a,2es9.1)') 'state',i,' F_C/(RvTg)',st%F(3)/(448.85_WP*st%Tg),' K_C new',K(3,:),' FD',Kn,' max rel diff new, former',w,wo
      end associate
   end do
end program rowc
