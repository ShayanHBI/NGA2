program replay
   use precision, only: WP
   use igmix_class, only: igmix
   use nasg_class, only: nasg
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_finite_class, only: face_C_input,face_C_output
   implicit none
   type(igmix), target :: gas
   type(nasg), target :: water
   type(relax_igmix_nasg_max_ent_finite) :: rlx
   type(face_C_input) :: in
   real(WP) :: VF0,Pj,dt,Q0(11),CvA
   integer :: k
   real(WP), parameter :: frac(10)=[1.0e-3_WP,1.0e-2_WP,0.05_WP,0.1_WP,0.2_WP,0.4_WP,0.7_WP,1.0_WP,3.0_WP,10.0_WP]
   CvA=(1.0_WP/(1.3_WP*1.95_WP**2))/0.3_WP
   call gas%initialize(gamma=[1.3115622_WP,1.3_WP],cv=[1.0448401_WP,CvA],q=[1.5987106_WP,0.0_WP],qp=[2.8517267_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call water%initialize(gamma=1.4592522_WP,pinf=54.360449_WP,b=0.0036532648_WP,cv=2.084228_WP,q=0.0_WP,qp=6.211819_WP,name='water')
   water%brhomax=1e10_WP
   call rlx%initialize(liq=water,gas=gas,indV=1,indA=2)
   rlx%accom=1.0_WP; rlx%N_sub=1; rlx%R_T=0.0_WP; rlx%R_C=0.0_WP; rlx%tau_T=-1.0_WP; rlx%tauC=-1.0_WP
   ! Traced inputs: cell (237,254), step 137, sub-iteration 2, call with faces
   VF0=1.7594196963996987E-10_WP; Pj=5.2655055486536740E-06_WP; dt=1.5e-3_WP
   Q0=0.0_WP
   Q0(1)=2.4208597015882165E-08_WP; Q0(2)=1.7866356243528043_WP; Q0(3)=1.5243498387718432E-08_WP
   Q0(4)=2.2733923731145333_WP; Q0(8)=4.5425230527051785E-03_WP
   in%plane=.true.
   in%AUl=1.0882105342482149_WP; in%AUg=8.3806981172557149E-06_WP; in%AUC=0.0_WP
   in%A=1.9260431240338454E-03_WP; in%kap=5.2398474616367910E-03_WP
   in%rBl=3.2288314186684523E-06_WP; in%rBg=1.1327287394611262E-02_WP; in%rBv=1.4114366458055364E-02_WP
   in%TBl=2.0763247143308627E-01_WP; in%TBg=1.8111015664025547_WP; in%YvB=1.9230822675817408E-03_WP
   in%hB=2.4994195849825860_WP; in%Hrec=1.2786516617718615E-05_WP; in%Yrec=2.5424953723502679E-03_WP
   print '(a)','traced run, closed=F: ierr=0 outcome=0 dm=4.5715281627552769E-09 dUT=-8.4114597603954916E-09 T=3.3809883385585693E-01'
   call one(dt,1,'replay dt, N=1')
   call one(dt,100,'replay dt, N=100')
   call one(dt,10000,'replay dt, N=1e4')
   print '(a)','--- liquid temperature against step length (fraction of dt, N=1000)'
   do k=1,size(frac)
      call one(frac(k)*dt,1000,'')
   end do
   wetbulb: block
      real(WP) :: p,Yv,T,lo,hi,m,f,flo
      integer :: it
      p=0.67995_WP; Yv=2.5424963191924468E-03_WP
      lo=0.21_WP; hi=0.60_WP
      flo=bal(lo,p,Yv,1.8783_WP,m)
      do it=1,100
         T=0.5_WP*(lo+hi)
         f=bal(T,p,Yv,1.8783_WP,m)
         if (f*flo.gt.0.0_WP) then
            lo=T; flo=f
         else
            hi=T
         end if
      end do
      print '(a,f10.6,a,es12.4,a,es12.4)','independent wet bulb (liquid at its own T): T=',T,'  m per volume=',m,'  m*dt=',m*dt
      call satT(p,T)
      print '(a,f10.6)','boiling temperature at p_g: ',T
   end block wetbulb
contains
   subroutine one(h,N,lab)
      real(WP), intent(in) :: h
      integer, intent(in) :: N
      character(len=*), intent(in) :: lab
      type(face_C_output) :: out
      real(WP) :: VF,Q(11),hs,Tl,dm,dUT
      integer :: ierr,i,nbad
      VF=VF0; Q=Q0; hs=h/real(N,WP); dm=0.0_WP; dUT=0.0_WP; nbad=0; Tl=0.0_WP
      do i=1,N
         call rlx%coupled_face_step_C(VF,Q,Pj,in=in,dt=hs,out=out,ierr=ierr)
         if (ierr.ne.0.or.out%outcome.ne.0) then
            nbad=nbad+1; exit
         end if
         dm=dm+out%dm; dUT=dUT+out%dUT; Tl=out%T(1)
      end do
      print '(a18,a,f8.4,a,f10.6,a,es17.9,a,es17.9,a,es12.4,a,es12.4,a,i3)',lab,' t/dt=',h/dt,' T_l=',Tl,' dm=',dm,' dUT=',dUT,' VF=',VF,' Q1=',Q(1),' bad=',nbad
   end subroutine one
   ! Gas conduction with Stefan flow minus latent heat, at interface temperature T
   real(WP) function bal(T,p,Yv,Tg,m) result(f)
      real(WP), intent(in) :: T,p,Yv,Tg
      real(WP), intent(out) :: m
      real(WP) :: pv,xs,Wv,Wa,YI,cpv,z,b,hv,hl
      Wv=1.0_WP/gas%R(1); Wa=1.0_WP/gas%R(2); cpv=gas%cp(1)
      pv=psat(T,p); xs=min(pv/p,0.999999_WP)
      YI=xs*Wv/(xs*Wv+(1.0_WP-xs)*Wa)
      m=in%A*in%kap*log((1.0_WP-Yv)/(1.0_WP-YI))
      z=m*cpv/in%AUg
      b=in%AUg*z/(exp(z)-1.0_WP)
      hv=cpv*T+gas%q(1)
      hl=water%get_h_from_p_T(p,T,[1.0_WP])
      f=b*(Tg-T)-m*(hv-hl)
   end function bal
   ! Vapor pressure from mu_v(p_v,T)=mu_l(p,T)
   real(WP) function psat(T,p) result(pv)
      real(WP), intent(in) :: T,p
      real(WP) :: gl,cpv
      cpv=gas%cp(1)
      gl=water%get_g_from_p_T(p,T,[1.0_WP])
      pv=exp((gl-(cpv*T+gas%q(1))+T*(cpv*log(T)+gas%qp(1)))/(gas%R(1)*T))
   end function psat
   subroutine satT(p,T)
      real(WP), intent(in) :: p
      real(WP), intent(out) :: T
      real(WP) :: lo,hi
      integer :: it
      lo=0.21_WP; hi=2.0_WP
      do it=1,100
         T=0.5_WP*(lo+hi)
         if (psat(T,p).gt.p) then
            hi=T
         else
            lo=T
         end if
      end do
   end subroutine satT
end program replay
