!> Check of the similarity solutions of evap_ref with the solver's EOS and relaxation routines
program evap_check
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use evap_ref, only: evap_sol,evap_YI
   implicit none
   real(WP), parameter :: p=1.0e5_WP,TI=500.0_WP,pvI=4.0e4_WP,rhoL_t=1000.0_WP,k=1.0_WP,Le=0.85_WP,s0=4.0e-3_WP,l0=5.0e-4_WP
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   type(evap_sol) :: sol
   real(WP) :: cvV,gV,gL,cvL,pinfL,qpL,psat,YI,Rv,Ra,t0
   logical :: conv

   ! Fluid of RESULTS.md Section 5
   fluid: block
      real(WP) :: RL
      gV=2000.0_WP/1960.0_WP; cvV=1960.0_WP
      call gas%initialize(gamma=[gV,gV],cv=[cvV,cvV],q=[1.0e5_WP,0.0_WP],qp=[0.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      gL=1.04_WP; cvL=2000.0_WP/1.04_WP; RL=(gL-1.0_WP)*cvL
      pinfL=rhoL_t*RL*TI-p
      call liq%initialize(gamma=gL,pinf=pinfL,b=0.0_WP,cv=cvL,q=0.0_WP,qp=0.0_WP,name='liquid')
      ! g_l(p,TI)=g_v(pvI,TI), g_l linear in qp
      qpL=(liq%get_g_from_p_T(p,TI,[1.0_WP])-gas%get_g_from_p_T(pvI,TI,[1.0_WP,0.0_WP]))/TI
      call liq%finalize()
      call liq%initialize(gamma=gL,pinf=pinfL,b=0.0_WP,cv=cvL,q=0.0_WP,qp=qpL,name='liquid')
      liq%brhomax=1.0_WP
      Rv=gas%R(1); Ra=gas%R(2)
      write(*,'(a)') '=== Fluid (input values) ==='
      write(*,'(a,es24.16)') 'Vapor gamma  : ',gas%gamma(1)
      write(*,'(a,es24.16)') 'Vapor cv     : ',gas%cv(1)
      write(*,'(a,es24.16)') 'Vapor q      : ',gas%q(1)
      write(*,'(a,es24.16)') 'Vapor qp     : ',gas%qp(1)
      write(*,'(a,es24.16)') 'Air gamma    : ',gas%gamma(2)
      write(*,'(a,es24.16)') 'Air cv       : ',gas%cv(2)
      write(*,'(a,es24.16)') 'Liquid gamma : ',liq%gamma
      write(*,'(a,es24.16)') 'Liquid pinf  : ',liq%pinf
      write(*,'(a,es24.16)') 'Liquid cv    : ',liq%cv
      write(*,'(a,es24.16)') 'Liquid q     : ',liq%q
      write(*,'(a,es24.16)') 'Liquid qp    : ',liq%qp
      write(*,'(a,2es24.16)') 'R_v, R_a     : ',Rv,Ra
      write(*,'(a,2es24.16)') 'rho_l(p,TI), c_l : ',liq%get_rho_from_p_T(p,TI,[1.0_WP]),liq%get_c_from_p_rho(p,liq%get_rho_from_p_T(p,TI,[1.0_WP]),[1.0_WP])
   end block fluid

   ! Saturation state and equilibrium through the relaxation class
   equilibrium: block
      real(WP) :: Q(8),VF,rhoL,rhoG,y(2)
      type(phasic_state) :: st
      integer :: ierr
      call rm%initialize(liq=liq,gas=gas,indV=1,indA=2)
      call rm%get_psat(TI,psat,conv)
      write(*,'(a)') '=== Equilibrium ==='
      write(*,'(a,es24.16,l3)') 'p_sat(500) from get_psat : ',psat,conv
      YI=evap_YI(gas,liq,p,TI)
      y=[YI,1.0_WP-YI]
      write(*,'(a,es24.16,a,es10.2)') 'Y_I at (p,TI) from I4    : ',YI,'  Y_I-0.4 = ',YI-0.4_WP
      VF=0.5_WP; Q=0.0_WP
      rhoL=liq%get_rho_from_p_T(p,TI,[1.0_WP]); rhoG=gas%get_rho_from_p_T(p,TI,y)
      Q(1)=VF*rhoL; Q(3)=Q(1)*liq%get_e_from_p_T(p,TI,[1.0_WP])
      Q(2)=(1.0_WP-VF)*rhoG; Q(4)=Q(2)*gas%get_e_from_p_T(p,TI,y); Q(8)=Q(2)*YI
      call rm%get_state(VF,Q,0.0_WP,st,ierr)
      write(*,'(a,i3,a,4es24.16)') 'get_state ierr=',ierr,'  p_l,p_g,T_l,T_g: ',st%pl,st%pg,st%Tl,st%Tg
      write(*,'(a,es14.6,a,es14.6)') 'F_C=g_l|g-g_v [J/kg] : ',st%F(3),'   F_C/(R_v T_I) : ',st%F(3)/(Rv*TI)
   end block equilibrium

   call run_case('evap',0.0_WP,[0.2598944641_WP,0.2887716267_WP,537.2562798_WP,0.2924756413_WP,537.2939593_WP])
   call run_case('cond',0.7_WP,[-0.4273458663_WP,-0.4748287404_WP,473.7100648_WP,-0.4693850129_WP,473.7212089_WP])

contains

   !> Residuals, interface balances, global balances and the comparison with design.py for one far-field Y_v
   subroutine run_case(name,Yinf,ref)
      character(len=*), intent(in) :: name
      real(WP), intent(in) :: Yinf
      real(WP), dimension(5), intent(in) :: ref
      real(WP), dimension(5) :: got
      integer :: n
      character(len=8), dimension(5) :: lab
      call sol%init(gas,liq,psat,p,TI,YI,Yinf,k,Le)
      sol%s0=s0; t0=l0**2/(4.0_WP*sol%a0); sol%t0=t0
      write(*,'(/,3a,f4.1,a)') '################ case ',name,'  Y_inf=',Yinf,' ################'
      write(*,'(a,6es15.7)') 'L, cp, rho0, rhoL, a0, t0 : ',sol%L,sol%cp,sol%rho0,sol%rhoL,sol%a0,sol%t0
      write(*,'(a,3es24.16)') 'EOS  lam, m_I, Tinf : ',sol%lam,sol%mI,sol%Tinf
      write(*,'(a,2es24.16)') 'conv lamc, Tinfc    : ',sol%lamc,sol%Tinfc
      write(*,'(a,2es12.3)') 'table far end: |T''|, |Y''| : ',abs(sol%dT(1)),abs(sol%dY(1))
      write(*,'(a,4es14.6)') 's_ref,s_conv at 4 t0, mass_ref, mass_conv : ',sol%s_ref(4.0_WP*t0),sol%s_conv(4.0_WP*t0),sol%mass_ref(4.0_WP*t0),sol%mass_conv(4.0_WP*t0)
      call residuals(0.04_WP)
      call residuals(0.02_WP)
      call interface_balances(0.04_WP)
      call interface_balances(0.02_WP)
      call global_balances()
      got=[sol%lam,sol%mI,sol%Tinf,sol%lamc,sol%Tinfc]
      lab=['lam     ','m_I     ','Tinf    ','lamc    ','Tinfc   ']
      write(*,'(a)') '--- 4. against design.py (accept |rel| <= 1e-7)'
      do n=1,5
         write(*,'(2x,a,2es20.10,a,es10.2,1x,a)') lab(n),ref(n),got(n),'  rel ',got(n)/ref(n)-1.0_WP,merge('pass','FAIL',abs(got(n)/ref(n)-1.0_WP).le.1.0e-7_WP)
      end do
      supersat: block
         real(WP) :: ps,pv,xv
         xv=sol%Yinf*Rv/(sol%Yinf*Rv+(1.0_WP-sol%Yinf)*Ra); pv=p*xv
         call rm%get_psat(sol%Tinf,ps,conv)
         write(*,'(a,3es14.6,l3)') 'p_v,inf, p_sat(T_inf), p_v,inf/p_sat : ',pv,ps,pv/ps,conv
      end block supersat
   end subroutine run_case

   !> Gas equations in (x,t) by 4th-order central differences with steps dx=H*2 sqrt(a0 t), dt=H t/4
   subroutine residuals(H)
      real(WP), intent(in) :: H
      integer, parameter :: np=401
      real(WP), dimension(3) :: r_ref,r_conv
      real(WP) :: r_eos,rho_err,t,x,eta,lo,hi,dx,dt,v_u
      real(WP), dimension(2,3) :: big,bigc
      real(WP), dimension(3) :: res,resc
      integer :: it,j,n
      r_ref=0.0_WP; r_conv=0.0_WP; r_eos=0.0_WP; rho_err=0.0_WP
      do it=0,2
         t=t0*2.0_WP**it
         res=0.0_WP; resc=0.0_WP; big=0.0_WP; bigc=0.0_WP; v_u=0.0_WP
         do j=1,2
            ! Reference (j=1) and conventional (j=2), each sampled up to 0.2 (in eta) from its own interface
            if (j.eq.1) then; hi=sol%lam-0.2_WP; lo=sol%lam-6.0_WP; else; hi=sol%lamc-0.2_WP; lo=sol%lamc-6.0_WP; end if
            do n=1,np
               eta=lo+(hi-lo)*real(n-1,WP)/real(np-1,WP)
               if (j.eq.1) then
                  x=sol%s0+2.0_WP*sqrt(sol%a0)*(eta*sqrt(t)-sol%lam*sqrt(t0))
               else
                  x=sol%s0+2.0_WP*sqrt(sol%a0)*(eta*sqrt(t)-sol%lamc*sqrt(t0))
               end if
               dx=H*2.0_WP*sqrt(sol%a0*t); dt=H*t/4.0_WP
               call point(j,x,t,dx,dt,res,resc,big,bigc,v_u)
            end do
         end do
         do n=1,3
            r_ref(n) =max(r_ref(n),res(n)/max(big(1,n),big(2,n),tiny(1.0_WP)))
         end do
         do n=2,3
            r_conv(n)=max(r_conv(n),resc(n)/max(bigc(1,n),bigc(2,n),tiny(1.0_WP)))
         end do
         ! Constant density at rest: both continuity terms vanish, so scale by rho0/t
         r_conv(1)=max(r_conv(1),resc(1)*t/sol%rho0)
         r_eos=max(r_eos,v_u*t/sol%rho0)
      end do
      do j=1,2001
         eta=sol%lamc-6.0_WP+6.0_WP*real(j-1,WP)/2000.0_WP
         x=sol%s0+2.0_WP*sqrt(sol%a0)*(eta*sqrt(t0)-sol%lamc*sqrt(t0))
         density: block
            real(WP) :: T1,Y1
            call sol%prof_conv(x,t0,T1,Y1)
            rho_err=max(rho_err,abs(gas%get_rho_from_p_T(p,T1,[Y1,1.0_WP-Y1])/sol%rho0-1.0_WP))
         end block density
      end do
      write(*,'(a,f6.3,a)') '--- 1. gas equations, H=',H,' (max residual / largest term, over t0, 2t0, 4t0)'
      write(*,'(a,3es11.3)') '  EOS solution    continuity, energy, vapor : ',r_ref
      write(*,'(a,3es11.3)') '  conventional    continuity (x t/rho0), energy, vapor : ',r_conv
      write(*,'(a,es11.3,a,es11.3)') '  conventional with EOS density: max|rho_t| t/rho0 : ',r_eos,'   max|rho_EOS/rho0-1| : ',rho_err
   end subroutine residuals

   !> Residuals at one (x,t): j=1 reference, j=2 conventional (rho0, u=0)
   subroutine point(j,x,t,dx,dt,res,resc,big,bigc,v_u)
      integer, intent(in) :: j
      real(WP), intent(in) :: x,t,dx,dt
      real(WP), dimension(3), intent(inout) :: res,resc
      real(WP), dimension(2,3), intent(inout) :: big,bigc
      real(WP), intent(inout) :: v_u
      real(WP), dimension(-2:2) :: Tx,Yx,ux,rx,Tt,Yt,rt,rex
      real(WP) :: T0_,Y0_,u0_,rho,T_t,T_x,T_xx,Y_t,Y_x,Y_xx,r_t,ru_x,a,b,c
      integer :: m
      do m=-2,2
         call state(j,x+real(m,WP)*dx,t,Tx(m),Yx(m),ux(m),rx(m),rex(m))
         call state(j,x,t+real(m,WP)*dt,Tt(m),Yt(m),u0_,rt(m),rex(m))
      end do
      T0_=Tx(0); Y0_=Yx(0); u0_=ux(0); rho=rx(0)
      T_t=d1(Tt,dt); T_x=d1(Tx,dx); T_xx=d2(Tx,dx)
      Y_t=d1(Yt,dt); Y_x=d1(Yx,dx); Y_xx=d2(Yx,dx)
      r_t=d1(rt,dt); ru_x=d1(rx*ux,dx)
      if (j.eq.1) then
         call accum(res,big,1,r_t,ru_x,0.0_WP)
         call accum(res,big,2,rho*sol%cp*T_t,rho*sol%cp*u0_*T_x,-k*T_xx)
         call accum(res,big,3,rho*Y_t,rho*u0_*Y_x,-sol%rhoD*Y_xx)
      else
         call accum(resc,bigc,1,r_t,ru_x,0.0_WP)
         call accum(resc,bigc,2,rho*sol%cp*T_t,rho*sol%cp*u0_*T_x,-k*T_xx)
         call accum(resc,bigc,3,rho*Y_t,rho*u0_*Y_x,-sol%rhoD*Y_xx)
         ! Continuity with the EOS density, gas at rest
         do m=-2,2
            call state(j,x,t+real(m,WP)*dt,Tt(m),Yt(m),u0_,a,rt(m))
         end do
         v_u=max(v_u,abs(d1(rt,dt)))
      end if
   end subroutine point

   !> Fields of solution j at (x,t): T, Y, u, density of the solution and EOS density
   subroutine state(j,x,t,Tg,Yg,u,rho,rho_eos)
      integer, intent(in) :: j
      real(WP), intent(in) :: x,t
      real(WP), intent(out) :: Tg,Yg,u,rho,rho_eos
      if (j.eq.1) then
         call sol%prof_ref(x,t,Tg,Yg,u)
      else
         call sol%prof_conv(x,t,Tg,Yg); u=0.0_WP
      end if
      rho_eos=gas%get_rho_from_p_T(p,Tg,[Yg,1.0_WP-Yg])
      rho=rho_eos; if (j.eq.2) rho=sol%rho0
   end subroutine state

   subroutine accum(res,big,n,a,b,c)
      real(WP), dimension(3), intent(inout) :: res
      real(WP), dimension(2,3), intent(inout) :: big
      integer, intent(in) :: n
      real(WP), intent(in) :: a,b,c
      res(n)=max(res(n),abs(a+b+c))
      big(1,n)=max(big(1,n),abs(a),abs(b))
      big(2,n)=max(big(2,n),abs(c))
   end subroutine accum

   !> 4th-order central first and second differences
   real(WP) function d1(f,d)
      real(WP), dimension(-2:2), intent(in) :: f
      real(WP), intent(in) :: d
      d1=(-f(2)+8.0_WP*f(1)-8.0_WP*f(-1)+f(-2))/(12.0_WP*d)
   end function d1

   real(WP) function d2(f,d)
      real(WP), dimension(-2:2), intent(in) :: f
      real(WP), intent(in) :: d
      d2=(-f(2)+16.0_WP*f(1)-30.0_WP*f(0)+16.0_WP*f(-1)-f(-2))/(12.0_WP*d**2)
   end function d2

   !> Interface balances I1 to I4 and I4', derivatives from 4th-order one-sided differences on the gas side
   subroutine interface_balances(H)
      real(WP), intent(in) :: H
      real(WP), dimension(6) :: r,rc
      integer :: it
      r=0.0_WP; rc=0.0_WP
      do it=0,2
         call one_time(1,t0*2.0_WP**it,H,r)
         call one_time(2,t0*2.0_WP**it,H,rc)
      end do
      write(*,'(a,f6.3,a)') '--- 2. interface balances, H=',H,' (relative, max over t0, 2t0, 4t0)'
      write(*,'(a)') '                     I1 gas     I1 liquid     I2 air     I3 energy    I4 g_l=g_v   I4'' p_sat'
      write(*,'(a,6es13.3)') '  EOS solution  ',r
      write(*,'(a,6es13.3)') '  conventional  ',rc
   end subroutine interface_balances

   subroutine one_time(j,t,H,r)
      integer, intent(in) :: j
      real(WP), intent(in) :: t,H
      real(WP), dimension(6), intent(inout) :: r
      real(WP), dimension(0:4) :: Tn,Yn
      real(WP), dimension(-2:2) :: sn
      real(WP) :: s,dx,dt,uI,rhoI,rhoE,mdot,sp,ul,Tx,Yx,hk(2),hv,hl,xv,dg,TIn,YIn,u
      integer :: m
      dx=H*2.0_WP*sqrt(sol%a0*t); dt=H*t/4.0_WP
      do m=-2,2
         if (j.eq.1) then; sn(m)=sol%s_ref(t+real(m,WP)*dt); else; sn(m)=sol%s_conv(t+real(m,WP)*dt); end if
      end do
      s=sn(0); sp=d1(sn,dt)
      do m=0,4
         call state(j,s-real(m,WP)*dx,t,Tn(m),Yn(m),u,rhoI,rhoE)
         if (m.eq.0) then; uI=u; end if
      end do
      Tx=(25.0_WP*Tn(0)-48.0_WP*Tn(1)+36.0_WP*Tn(2)-16.0_WP*Tn(3)+3.0_WP*Tn(4))/(12.0_WP*dx)
      Yx=(25.0_WP*Yn(0)-48.0_WP*Yn(1)+36.0_WP*Yn(2)-16.0_WP*Yn(3)+3.0_WP*Yn(4))/(12.0_WP*dx)
      TIn=Tn(0); YIn=Yn(0)
      rhoI=gas%get_rho_from_p_T(p,TIn,[YIn,1.0_WP-YIn]); if (j.eq.2) rhoI=sol%rho0
      if (j.eq.1) then
         mdot=sol%mdot_ref(t); ul=sol%ul_ref(t)
      else
         mdot=sol%mdot_conv(t); ul=(1.0_WP-sol%rho0/sol%rhoL)*sp
      end if
      call gas%get_hk_from_p_T(p=p,T=TIn,y=[YIn,1.0_WP-YIn],hk=hk); hv=hk(1)
      hl=liq%get_h_from_p_T(p=p,T=TIn,y=[1.0_WP])
      xv=YIn*Rv/(YIn*Rv+(1.0_WP-YIn)*Ra)
      dg=liq%get_g_from_p_T(p,TIn,[1.0_WP])-gas%get_g_from_p_T(p*xv,TIn,[1.0_WP,0.0_WP])
      r(1)=max(r(1),abs(rhoI*(sp-uI)-mdot)/abs(mdot))
      r(2)=max(r(2),abs(sol%rhoL*(sp-ul)-mdot)/abs(mdot))
      r(3)=max(r(3),abs(mdot*(1.0_WP-YIn)-sol%rhoD*Yx)/abs(mdot*(1.0_WP-YIn)))
      r(4)=max(r(4),abs(mdot*(hv-hl)+k*Tx)/abs(mdot*(hv-hl)))
      r(5)=max(r(5),abs(dg)/(Rv*TIn))
      r(6)=max(r(6),abs(p*xv-sol%psat)/sol%psat)
   end subroutine one_time

   !> Vapor mass and enthalpy of the gas from t0 to 4 t0 against the evaporated mass and h_l times it
   subroutine global_balances()
      real(WP), dimension(2) :: I0,I1
      real(WP) :: xfar,hl,dm,dmc
      integer :: j
      hl=liq%get_h_from_p_T(p=p,T=TI,y=[1.0_WP])
      xfar=sol%s0-2.0_WP*sol%lam*sqrt(sol%a0*t0)-20.0_WP*sqrt(sol%a0*4.0_WP*t0)
      write(*,'(a)') '--- 3. global balances over t0 to 4 t0 (relative)'
      do j=1,2
         call integrals(j,t0,xfar,I0); call integrals(j,4.0_WP*t0,xfar,I1)
         if (j.eq.1) then; dm=sol%mass_ref(4.0_WP*t0); else; dm=sol%mass_conv(4.0_WP*t0); end if
         dmc=I1(1)-I0(1)
         write(*,'(2x,a,a,es20.12,a,es20.12,a,es10.2)') merge('EOS solution','conventional',j.eq.1),' vapor mass  integral ',dmc,'  flux ',dm,'  rel ',dmc/dm-1.0_WP
         write(*,'(2x,a,a,es20.12,a,es20.12,a,es10.2)') merge('EOS solution','conventional',j.eq.1),' enthalpy    integral ',I1(2)-I0(2),'  flux ',hl*dm,'  rel ',(I1(2)-I0(2))/(hl*dm)-1.0_WP
      end do
   end subroutine global_balances

   !> int rho Y dx and int rho h dx from xfar to the interface (composite Simpson)
   subroutine integrals(j,t,xfar,val)
      integer, intent(in) :: j
      real(WP), intent(in) :: t,xfar
      real(WP), dimension(2), intent(out) :: val
      integer, parameter :: ni=2**18
      real(WP) :: s,dx,x,T1,Y1,u,rho,rhoE,w
      integer :: n
      if (j.eq.1) then; s=sol%s_ref(t); else; s=sol%s_conv(t); end if
      dx=(s-xfar)/real(ni,WP)
      val=0.0_WP
      do n=0,ni
         x=xfar+real(n,WP)*dx
         call state(j,x,t,T1,Y1,u,rho,rhoE)
         w=merge(4.0_WP,2.0_WP,mod(n,2).eq.1); if (n.eq.0.or.n.eq.ni) w=1.0_WP
         val(1)=val(1)+w*rho*Y1
         val(2)=val(2)+w*rho*gas%get_h_from_p_T(p,T1,[Y1,1.0_WP-Y1])
      end do
      val=val*dx/3.0_WP
   end subroutine integrals

end program evap_check
