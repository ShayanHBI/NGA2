!> Check of the two-phase Stefan similarity solutions of stefan_ref with the solver's EOS and relaxation routines
program stefan_check
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use stefan_ref, only: stefan_sol
   implicit none
   real(WP), parameter :: p=1.0e5_WP,TI=500.0_WP,dTw=60.0_WP,kv=1.0_WP,kl=5.0_WP,t0=6.25e-4_WP,xw=3.125e-5_WP
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   type(stefan_sol) :: sol
   real(WP) :: psat,Rv
   logical :: conv

   ! Fluid of SPEC.md, liquid qp from g_l(p,TI)=g_v(p,TI)
   fluid: block
      real(WP) :: cvV,gV,gL,cvL,pinfL,qpL
      gV=2000.0_WP/1960.0_WP; cvV=1960.0_WP
      call gas%initialize(gamma=[gV,gV],cv=[cvV,cvV],q=[1.0e5_WP,0.0_WP],qp=[0.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
      gL=1.04_WP; cvL=1923.0769230769231_WP; pinfL=1.823076923076923e6_WP
      call liq%initialize(gamma=gL,pinf=pinfL,b=0.0_WP,cv=cvL,q=0.0_WP,qp=0.0_WP,name='liquid')
      ! g_l is linear in qp
      qpL=(liq%get_g_from_p_T(p,TI,[1.0_WP])-gas%get_g_from_p_T(p,TI,[1.0_WP,0.0_WP]))/TI
      call liq%finalize()
      call liq%initialize(gamma=gL,pinf=pinfL,b=0.0_WP,cv=cvL,q=0.0_WP,qp=qpL,name='liquid')
      liq%brhomax=1.0_WP
      Rv=gas%R(1)
      write(*,'(a)') '=== Fluid (input values) ==='
      write(*,'(a,es23.15)') 'Vapor gamma  : ',gas%gamma(1)
      write(*,'(a,es23.15)') 'Vapor cv     : ',gas%cv(1)
      write(*,'(a,es23.15)') 'Vapor q      : ',gas%q(1)
      write(*,'(a,es23.15)') 'Vapor qp     : ',gas%qp(1)
      write(*,'(a,es23.15)') 'Liquid gamma : ',liq%gamma
      write(*,'(a,es23.15)') 'Liquid pinf  : ',liq%pinf
      write(*,'(a,es23.15)') 'Liquid cv    : ',liq%cv
      write(*,'(a,es23.15)') 'Liquid q     : ',liq%q
      write(*,'(a,es23.15)') 'Liquid qp    : ',liq%qp
      write(*,'(a,2es23.15)') 'R_v, rho_l(p,TI) : ',Rv,liq%get_rho_from_p_T(p,TI,[1.0_WP])
   end block fluid

   call rm%initialize(liq=liq,gas=gas,indV=1,indA=2)
   call rm%get_psat(TI,psat,conv)
   write(*,'(a,es23.15,a,es10.2,a,l2)') 'p_sat(500) from get_psat : ',psat,'   psat/p-1 = ',psat/p-1.0_WP,'   conv =',conv

   call run_case('hot ',3.0_WP,[0.777543200481_WP,0.802297524633_WP,0.761822386915_WP,-49.2885680671_WP,5.3787341249_WP])
   call run_case('cold',-3.0_WP,[0.573841223553_WP,0.588294001970_WP,0.557246228722_WP,-81.8561894984_WP,-5.2263133252_WP])

contains

   !> All checks of one far-field liquid superheat
   subroutine run_case(name,dTl,expected)
      character(len=*), intent(in) :: name
      real(WP), intent(in) :: dTl
      real(WP), dimension(5), intent(in) :: expected
      real(WP) :: Tv,Tl,Te,u
      call sol%init(gas,liq,p,TI,dTw,dTl,kv,kl)
      sol%xw=xw; sol%t0=t0
      write(*,'(/,3a,f5.1,a)') '################ case ',name,'  far superheat=',dTl,' K ################'
      write(*,'(a,6es15.7)') 'L, cpv, cpl, rho0, rhoL        : ',sol%L,sol%cpv,sol%cpl,sol%rho0,sol%rhoL
      write(*,'(a,4es15.7)') 'a0, al, xw (items 1-3), t0      : ',sol%a0,sol%al,sol%xw,sol%t0
      write(*,'(a,3es23.15)') 'EOS  lam, m_I, T''_wall         : ',sol%lam,sol%mI,sol%dTw
      write(*,'(a,2es23.15)') 'EOS  T''_v(I), T''_l(I)          : ',sol%dTvI,sol%dTlI
      write(*,'(a,2es23.15)') 'conv lamc, lambda_l             : ',sol%lamc,sol%lamlc
      call sol%prof_ref(sol%s_ref(t0),t0,.false.,Tv,u)
      call sol%prof_ref(sol%s_ref(t0),t0,.true.,Tl,u)
      call sol%prof_ref(sol%xw+2.0_WP*sqrt(sol%a0*t0)*(sol%lam+8.0_WP),t0,.true.,Te,u)
      write(*,'(a,3es11.2)') 'table ends: T_v(lam)-TI, T_l(lam)-TI, T_l(lam+8)-Tinf : ',Tv-TI,Tl-TI,Te-sol%Tinf
      write(*,'(a,6es14.6)') 's_ref,s_conv(4t0), mass_ref,mass_conv(4t0), u_l far ref (t0), u_l conv (t0) : ',sol%s_ref(4.0_WP*t0),sol%s_conv(4.0_WP*t0), &
      & sol%mass_ref(4.0_WP*t0),sol%mass_conv(4.0_WP*t0),u,(1.0_WP-sol%rho0/sol%rhoL)*sol%lamc*sqrt(sol%a0/t0)
      call residuals(0.04_WP)
      call residuals(0.02_WP)
      call interface_balances(0.04_WP)
      call interface_balances(0.02_WP)
      call integral_balances(2**16)
      call integral_balances(2**18)
      sol%xw=0.0_WP
      call momentum(0.04_WP)
      call momentum(0.02_WP)
      write(*,'(a,es23.15,a,es14.6)') '  pliq-p at x=4e-3, t=t0 (xw=0) : ',sol%pliq(4.0e-3_WP,t0)-p,' Pa    eta there = ',4.0e-3_WP/(2.0_WP*sqrt(sol%a0*t0))
      call against_design(expected)
   end subroutine run_case

   !> Fields of solution j (1 EOS, 2 conventional) in one phase at (x,t)
   subroutine state(j,liquid,x,t,Temp,u,rho,h)
      integer, intent(in) :: j
      logical, intent(in) :: liquid
      real(WP), intent(in) :: x,t
      real(WP), intent(out) :: Temp,u,rho,h
      if (j.eq.1) then
         call sol%prof_ref(x,t,liquid,Temp,u)
      else
         call sol%prof_conv(x,t,liquid,Temp,u)
      end if
      if (liquid) then
         rho=liq%get_rho_from_p_T(p,Temp,[1.0_WP]); h=liq%get_h_from_p_T(p,Temp,[1.0_WP])
         if (j.eq.2) rho=sol%rhoL
      else
         rho=gas%get_rho_from_p_T(p,Temp,[1.0_WP,0.0_WP]); h=gas%get_h_from_p_T(p,Temp,[1.0_WP,0.0_WP])
         if (j.eq.2) rho=sol%rho0
      end if
   end subroutine state

   !> Mass and energy in (x,t) by 4th-order central differences with steps dx=H*2 sqrt(a0 t), dt=H t/4
   subroutine residuals(H_)
      real(WP), intent(in) :: H_
      integer, parameter :: np=801
      real(WP), dimension(-2:2) :: Tx,ux,rx,hx,Tt,ut,rt,ht
      real(WP) :: t,x,eta,lo,hi,dx,dt,lam,k,cp,a,b,c,r_mass,r_en
      real(WP) :: res1,res2,big1,big2a,big2b
      real(WP), dimension(2,2,2) :: out
      logical :: liquid
      integer :: it,j,n,m,ph
      out=0.0_WP
      do j=1,2
         do ph=1,2
            liquid=ph.eq.2
            lam=sol%lam; if (j.eq.2) lam=sol%lamc
            ! Sampled up to 0.1 in eta from the wall and the interface
            if (liquid) then; lo=lam+0.1_WP; hi=lam+6.0_WP; k=kl; cp=sol%cpl; else; lo=0.1_WP; hi=lam-0.1_WP; k=kv; cp=sol%cpv; end if
            do it=0,2
               t=t0*2.0_WP**it
               dx=H_*2.0_WP*sqrt(sol%a0*t); dt=H_*t/4.0_WP
               res1=0.0_WP; res2=0.0_WP; big1=0.0_WP; big2a=0.0_WP; big2b=0.0_WP
               do n=1,np
                  eta=lo+(hi-lo)*real(n-1,WP)/real(np-1,WP)
                  x=sol%xw+2.0_WP*sqrt(sol%a0*t)*eta
                  do m=-2,2
                     call state(j,liquid,x+real(m,WP)*dx,t,Tx(m),ux(m),rx(m),hx(m))
                     call state(j,liquid,x,t+real(m,WP)*dt,Tt(m),ut(m),rt(m),ht(m))
                  end do
                  a=d1(rt,dt); b=d1(rx*ux,dx)
                  r_mass=a+b
                  res1=max(res1,abs(r_mass)); big1=max(big1,abs(a),abs(b))
                  if (j.eq.1) then
                     a=rx(0)*d1(ht,dt); b=rx(0)*ux(0)*d1(hx,dx)
                  else
                     a=rx(0)*cp*d1(Tt,dt); b=rx(0)*cp*ux(0)*d1(Tx,dx)
                  end if
                  c=-k*d2(Tx,dx)
                  r_en=a+b+c
                  res2=max(res2,abs(r_en)); big2a=max(big2a,abs(a),abs(b)); big2b=max(big2b,abs(c))
               end do
               ! Constant density: both continuity terms vanish, so scale by rho/t
               if (j.eq.1) then
                  out(1,ph,j)=max(out(1,ph,j),res1/big1)
               else
                  out(1,ph,j)=max(out(1,ph,j),res1*t/merge(sol%rhoL,sol%rho0,liquid))
               end if
               out(2,ph,j)=max(out(2,ph,j),res2/max(big2a,big2b))
            end do
         end do
      end do
      write(*,'(a,f6.3,a)') '--- 1. residuals, H=',H_,' (max residual / largest term, over t0, 2t0, 4t0)'
      write(*,'(a)') '                   mass vapor  energy vapor  mass liquid  energy liquid'
      write(*,'(a,4es13.3)') '  EOS solution  ',out(1,1,1),out(2,1,1),out(1,2,1),out(2,2,1)
      write(*,'(a,4es13.3)') '  conventional  ',out(1,1,2),out(2,1,2),out(1,2,2),out(2,2,2)
   end subroutine residuals

   !> I1 to I3 and the flux, heat and mass functions of the module against differences
   subroutine interface_balances(H_)
      real(WP), intent(in) :: H_
      real(WP), dimension(9,2) :: r
      integer :: it,j
      r=0.0_WP
      do j=1,2
         do it=0,2
            call one_time(j,t0*2.0_WP**it,H_,r(:,j))
         end do
      end do
      write(*,'(a,f6.3,a)') '--- 2. interface balances, H=',H_,' (relative, max over t0, 2t0, 4t0)'
      write(*,'(a)') '                    I1 vapor    I1 liquid    I2 energy    I3 T_v-TI    I3 T_l-TI    I3 g_l-g_v'
      write(*,'(a,6es13.3)') '  EOS solution  ',r(1:6,1)
      write(*,'(a,6es13.3)') '  conventional  ',r(1:6,2)
      write(*,'(a)') '  module functions: flux_(qv,ql) and dQv,dQl/dt vs differences | dQw/dt vs wall difference | dmass/dt vs mdot'
      write(*,'(a,3es13.3)') '  EOS solution  ',r(7:9,1)
      write(*,'(a,3es13.3)') '  conventional  ',r(7:9,2)
   end subroutine interface_balances

   subroutine one_time(j,t,H_,r)
      integer, intent(in) :: j
      real(WP), intent(in) :: t,H_
      real(WP), dimension(9), intent(inout) :: r
      real(WP), dimension(0:4) :: Tv,Tl,Tw_
      real(WP), dimension(-2:2) :: sn,Mn,Qvn,Qln,Qwn
      real(WP) :: s,dx,dt,uv,ul,u,rho,rhov,rhol,hv,hl,h,mdot,sp,Txv,Txl,Txw,qv,ql,dg,tm
      integer :: m
      dx=H_*2.0_WP*sqrt(sol%a0*t); dt=H_*t/4.0_WP
      do m=-2,2
         tm=t+real(m,WP)*dt
         if (j.eq.1) then
            sn(m)=sol%s_ref(tm); Mn(m)=sol%mass_ref(tm); Qvn(m)=sol%Qv_ref(tm); Qln(m)=sol%Ql_ref(tm); Qwn(m)=sol%Qw_ref(tm)
         else
            sn(m)=sol%s_conv(tm); Mn(m)=sol%mass_conv(tm); Qvn(m)=sol%Qv_conv(tm); Qln(m)=sol%Ql_conv(tm); Qwn(m)=sol%Qw_conv(tm)
         end if
      end do
      s=sn(0); sp=d1(sn,dt)
      do m=0,4
         call state(j,.false.,s-real(m,WP)*dx,t,Tv(m),u,rho,h)
         if (m.eq.0) then; uv=u; rhov=rho; hv=h; end if
         call state(j,.true.,s+real(m,WP)*dx,t,Tl(m),u,rho,h)
         if (m.eq.0) then; ul=u; rhol=rho; hl=h; end if
         call state(j,.false.,sol%xw+real(m,WP)*dx,t,Tw_(m),u,rho,h)
      end do
      Txv= (25.0_WP*Tv(0)-48.0_WP*Tv(1)+36.0_WP*Tv(2)-16.0_WP*Tv(3)+3.0_WP*Tv(4))/(12.0_WP*dx)
      Txl=-(25.0_WP*Tl(0)-48.0_WP*Tl(1)+36.0_WP*Tl(2)-16.0_WP*Tl(3)+3.0_WP*Tl(4))/(12.0_WP*dx)
      Txw=-(25.0_WP*Tw_(0)-48.0_WP*Tw_(1)+36.0_WP*Tw_(2)-16.0_WP*Tw_(3)+3.0_WP*Tw_(4))/(12.0_WP*dx)
      if (j.eq.1) then
         mdot=sol%mdot_ref(t); call sol%flux_ref(t,qv,ql)
      else
         mdot=sol%mdot_conv(t); call sol%flux_conv(t,qv,ql)
      end if
      dg=liq%get_g_from_p_T(p,Tv(0),[1.0_WP])-gas%get_g_from_p_T(p,Tv(0),[1.0_WP,0.0_WP])
      r(1)=max(r(1),abs(rhov*(sp-uv)-mdot)/abs(mdot))
      r(2)=max(r(2),abs(rhol*(sp-ul)-mdot)/abs(mdot))
      r(3)=max(r(3),abs(mdot*(hv-hl)-(-kv*Txv+kl*Txl))/abs(mdot*(hv-hl)))
      r(4)=max(r(4),abs(Tv(0)-TI)/TI)
      r(5)=max(r(5),abs(Tl(0)-TI)/TI)
      r(6)=max(r(6),abs(dg)/(Rv*TI))
      r(7)=max(r(7),abs(qv/(-kv*Txv)-1.0_WP),abs(ql/(kl*Txl)-1.0_WP),abs(d1(Qvn,dt)/(-kv*Txv)-1.0_WP),abs(d1(Qln,dt)/(kl*Txl)-1.0_WP))
      r(8)=max(r(8),abs(d1(Qwn,dt)/(-kv*Txw)-1.0_WP))
      r(9)=max(r(9),abs(d1(Mn,dt)/mdot-1.0_WP))
   end subroutine one_time

   !> Heat of the two sides over t0 to 4 t0 from the integrated profiles (RESULTS.md Sec. 5)
   subroutine integral_balances(ni)
      integer, intent(in) :: ni
      real(WP), dimension(3) :: I0,I1
      real(WP) :: xfar,M,Mv,Qv,Ql,Qv_m,Ql_m,Qw_m
      integer :: j
      xfar=sol%xw+2.0_WP*sqrt(sol%a0*4.0_WP*t0)*(sol%lam+8.0_WP)
      write(*,'(a,i7,a)') '--- 3. integral balances t0 to 4 t0, Simpson intervals =',ni,' (relative)'
      write(*,'(a)') '                     Qv/Qv_ref-1  Ql/Ql_ref-1  (Qv+Ql)/(M L)-1  vapor mass/M-1'
      do j=1,2
         call integrals(j,t0,xfar,ni,I0); call integrals(j,4.0_WP*t0,xfar,ni,I1)
         if (j.eq.1) then
            M=sol%mass_ref(4.0_WP*t0); Qv_m=sol%Qv_ref(4.0_WP*t0); Ql_m=sol%Ql_ref(4.0_WP*t0); Qw_m=sol%Qw_ref(4.0_WP*t0)
         else
            M=sol%mass_conv(4.0_WP*t0); Qv_m=sol%Qv_conv(4.0_WP*t0); Ql_m=sol%Ql_conv(4.0_WP*t0); Qw_m=sol%Qw_conv(4.0_WP*t0)
         end if
         Qv=Qw_m-(I1(1)-I0(1))
         Ql=-(I1(2)-I0(2))-M*sol%cpl*(TI-sol%Tinf)
         Mv=I1(3)-I0(3)
         write(*,'(2x,a,3es13.3,es16.3)') merge('EOS solution    ','conventional    ',j.eq.1),Qv/Qv_m-1.0_WP,Ql/Ql_m-1.0_WP,(Qv+Ql)/(M*sol%L)-1.0_WP,Mv/M-1.0_WP
         write(*,'(4x,a,4es15.7)') 'Qv, Ql, Qw [J/m2], M [kg/m2] : ',Qv,Ql,Qw_m,M
      end do
   end subroutine integral_balances

   !> int rho_v cp_v (T-TI) dx, int rho_l cp_l (T-Tinf) dx and vapor mass (composite Simpson)
   subroutine integrals(j,t,xfar,ni,val)
      integer, intent(in) :: j,ni
      real(WP), intent(in) :: t,xfar
      real(WP), dimension(3), intent(out) :: val
      real(WP) :: s,dx,x,T1,u,rho,h,w,a,b,sumv,suml,summ
      integer :: n
      if (j.eq.1) then; s=sol%s_ref(t); else; s=sol%s_conv(t); end if
      sumv=0.0_WP; summ=0.0_WP; suml=0.0_WP
      a=sol%xw; b=s; dx=(b-a)/real(ni,WP)
      do n=0,ni
         x=a+real(n,WP)*dx
         call state(j,.false.,x,t,T1,u,rho,h)
         w=merge(4.0_WP,2.0_WP,mod(n,2).eq.1); if (n.eq.0.or.n.eq.ni) w=1.0_WP
         sumv=sumv+w*rho*sol%cpv*(T1-TI)*dx/3.0_WP
         summ=summ+w*rho*dx/3.0_WP
      end do
      a=s; b=xfar; dx=(b-a)/real(ni,WP)
      do n=0,ni
         x=a+real(n,WP)*dx
         call state(j,.true.,x,t,T1,u,rho,h)
         w=merge(4.0_WP,2.0_WP,mod(n,2).eq.1); if (n.eq.0.or.n.eq.ni) w=1.0_WP
         suml=suml+w*rho*sol%cpl*(T1-sol%Tinf)*dx/3.0_WP
      end do
      val=[sumv,suml,summ]
   end subroutine integrals

   !> dp_l/dx against -rho Du/Dt in the liquid, out past the table end
   subroutine momentum(H_)
      real(WP), intent(in) :: H_
      integer, parameter :: np=1001
      real(WP), dimension(-2:2) :: px,ux,ut
      real(WP) :: t,x,eta,dx,dt,lo,hi,Temp,u,rho,a,b,c,res,big,out
      integer :: it,n,m
      out=0.0_WP
      lo=sol%lam+0.1_WP; hi=sol%lam+9.0_WP
      do it=0,2
         t=t0*2.0_WP**it
         dx=H_*2.0_WP*sqrt(sol%a0*t); dt=H_*t/4.0_WP
         res=0.0_WP; big=0.0_WP
         do n=1,np
            eta=lo+(hi-lo)*real(n-1,WP)/real(np-1,WP)
            x=sol%xw+2.0_WP*sqrt(sol%a0*t)*eta
            do m=-2,2
               px(m)=sol%pliq(x+real(m,WP)*dx,t)
               call sol%prof_ref(x+real(m,WP)*dx,t,.true.,Temp,ux(m))
               call sol%prof_ref(x,t+real(m,WP)*dt,.true.,Temp,ut(m))
            end do
            call sol%prof_ref(x,t,.true.,Temp,u)
            rho=liq%get_rho_from_p_T(p,Temp,[1.0_WP])
            a=d1(px,dx); b=rho*d1(ut,dt); c=rho*u*d1(ux,dx)
            res=max(res,abs(a+b+c)); big=max(big,abs(a),abs(b),abs(c))
         end do
         out=max(out,res/big)
      end do
      write(*,'(a,f6.3,a,es11.3)') '--- 4. momentum p_x+rho Du/Dt, H=',H_,' (relative) : ',out
   end subroutine momentum

   !> Expected values of design.py and the error of constant densities
   subroutine against_design(expected)
      real(WP), dimension(5), intent(in) :: expected
      real(WP), dimension(5) :: got
      character(len=10), dimension(5) :: lab
      real(WP) :: x,Temp,u,r,vmin,vmax,lmin,lmax
      integer :: n
      got=[sol%lamc,sol%lam,sol%mI,sol%dTvI,sol%dTlI]
      lab=['lamc      ','lam       ','m_I       ','T''_v(I)   ','T''_l(I)   ']
      write(*,'(a)') '--- 5. against design.py (accept |rel| <= 1e-8)'
      do n=1,5
         write(*,'(2x,a,2es22.12,a,es10.2,1x,a)') lab(n),expected(n),got(n),'  rel ',got(n)/expected(n)-1.0_WP,merge('pass','FAIL',abs(got(n)/expected(n)-1.0_WP).le.1.0e-8_WP)
      end do
      vmin=huge(1.0_WP); vmax=-huge(1.0_WP); lmin=huge(1.0_WP); lmax=-huge(1.0_WP)
      do n=0,4000
         x=sol%xw+2.0_WP*sqrt(sol%a0*t0)*sol%lam*real(n,WP)/4000.0_WP
         call sol%prof_ref(x,t0,.false.,Temp,u)
         r=gas%get_rho_from_p_T(p,Temp,[1.0_WP,0.0_WP])/sol%rho0
         vmin=min(vmin,r); vmax=max(vmax,r)
         x=sol%xw+2.0_WP*sqrt(sol%a0*t0)*(sol%lam+8.0_WP*real(n,WP)/4000.0_WP)
         call sol%prof_ref(x,t0,.true.,Temp,u)
         r=liq%get_rho_from_p_T(p,Temp,[1.0_WP])/sol%rhoL
         lmin=min(lmin,r); lmax=max(lmax,r)
      end do
      write(*,'(a,2f12.7,a,2f12.7)') '  rho/rho0 min,max (vapor) : ',vmin,vmax,'   rho/rhoL min,max (liquid) : ',lmin,lmax
   end subroutine against_design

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

end program stefan_check
