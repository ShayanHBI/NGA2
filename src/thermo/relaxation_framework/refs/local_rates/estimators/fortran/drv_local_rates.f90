!> Initial-rate identities of the local rate model against the finite-rate max-ent classes (checks C1-C4)
program drv_local_rates
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_max_ent_finite_class,      only: relax_igmix_max_ent_finite
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: PTgrelax
   use thermorelax_class,                     only: RELAX_OK
   implicit none
   integer,  parameter :: NS=50
   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pvcrit=22.064e6_WP
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_finite),      target :: rA
   type(relax_igmix_nasg_max_ent_finite), target :: rN
   class(relax_igmix_max_ent_finite), pointer :: rp
   real(WP) :: VFs(NS),Qs(8,NS),Pjs(NS),pl0(NS),pg0(NS),Tl0(NS),Tg0(NS),Yv0(NS)
   real(WP) :: seed
   integer  :: io,i,iu,nout,nerr
   character(len=8), dimension(2), parameter :: oname=['agnostic','NASG    ']

   call liq%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0e10_WP
   call gas%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call rA%initialize(liq=liq,gas=gas,indV=1,indA=2)
   call rN%initialize(liq=liq,gas=gas,indV=1,indA=2)
   seed=12345.0_WP
   call make_states()
   open(newunit=iu,file='c4_table.txt',status='replace')
   write(iu,'(a)') '# class state Tl-Tg[K] F_C[J/kg] Phi_C[J/kg] Phi_C/F_C  (state after the instantaneous M stage, T not equilibrated)'
   do io=1,2
      if (io.eq.1) then
         rp=>rA
      else
         rp=>rN
      end if
      print '(/,a,a)','################ class: ',oname(io)
      call run_all(rp,io,iu)
   end do
   close(iu)

contains

   real(WP) function rnd()
      seed=mod(seed*16807.0_WP,2147483647.0_WP)
      rnd=seed/2147483647.0_WP
   end function rnd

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

   !> Independent forces from the material API only: F_C=g_l-mu_v, Phi_C=e_l+(p_g+p_j)v_l-T_g s_l-mu_v; mu_v=dG/dm_v at fixed p,T,m_a (4th-order stencil)
   subroutine indep(VF,Q,Pj,pl,Tl,pg,Tg,FC,PhiC,pv,muan,mufd)
      real(WP), intent(in)  :: VF,Q(8),Pj
      real(WP), intent(out) :: pl,Tl,pg,Tg,FC,PhiC,pv,muan,mufd
      real(WP) :: rho,el,sl,gl,vl,mg,mv,ma,y(2),eg,h,Rv,Ra,xv
      rho=Q(1)/VF; el=Q(3)/Q(1); vl=1.0_WP/rho
      pl=liq%get_p_from_rho_e(rho=rho,e=el,y=[1.0_WP]); Tl=liq%get_T_from_rho_e(rho=rho,e=el,y=[1.0_WP])
      sl=liq%get_s_from_p_T(p=pl,T=Tl,y=[1.0_WP]); gl=liq%get_g_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      mg=Q(2); mv=min(Q(8),Q(2)); ma=mg-mv; y=[mv/mg,ma/mg]
      eg=Q(4)/mg
      pg=gas%get_p_from_rho_e(rho=mg/(1.0_WP-VF),e=eg,y=y); Tg=gas%get_T_from_rho_e(rho=mg/(1.0_WP-VF),e=eg,y=y)
      Rv=gas%R(1); Ra=gas%R(2); xv=mv*Rv/(mv*Rv+ma*Ra); pv=xv*pg
      ! analytic species potential: pure-vapor entropy at the partial pressure
      muan=gas%cp(1)*Tg+gas%q(1)-Tg*gas%get_s_from_p_T(p=pv,T=Tg,y=[1.0_WP,0.0_WP])
      h=1.0e-3_WP*mv
      mufd=(-gG(mv+2.0_WP*h,ma,pg,Tg)+8.0_WP*gG(mv+h,ma,pg,Tg)-8.0_WP*gG(mv-h,ma,pg,Tg)+gG(mv-2.0_WP*h,ma,pg,Tg))/(12.0_WP*h)
      FC=gl-mufd
      PhiC=el+(pg+Pj)*vl-Tg*sl-mufd
   end subroutine indep

   real(WP) function gG(mv,ma,p,T)
      real(WP), intent(in) :: mv,ma,p,T
      gG=(mv+ma)*gas%get_g_from_p_T(p=p,T=T,y=[mv/(mv+ma),ma/(mv+ma)])
   end function gG

   subroutine make_states()
      integer :: k,j
      real(WP) :: pl,pg,Tl,Tg,dT,lo,hi,mid,Q(8),f,y0,pv,a,b,c,d,e,ff,pp
      do k=1,NS
         pl=10.0_WP**(5.0_WP+2.2_WP*rnd())
         pg=min(pl*10.0_WP**(-0.15_WP+0.3_WP*rnd()),2.0e7_WP)
         Tl=290.0_WP+230.0_WP*rnd()
         dT=5.0_WP+95.0_WP*rnd(); if (rnd().lt.0.5_WP) dT=-dT
         Tg=Tl+dT
         if (Tg.gt.600.0_WP.or.Tg.lt.280.0_WP) Tg=Tl-dT
         ! Yv with F_C=0 at the start state (bisection in log Yv), scaled by a factor away from saturation
         lo=-12.0_WP; hi=-1.0e-3_WP
         call mkstate(0.5_WP,pl,pg,Tl,Tg,10.0_WP**lo,Q); call indep(0.5_WP,Q,0.0_WP,a,b,c,d,ff,e,pv,pp,f)
         if (ff.lt.0.0_WP) then
            y0=1.0e-12_WP
         else
            call mkstate(0.5_WP,pl,pg,Tl,Tg,10.0_WP**hi,Q); call indep(0.5_WP,Q,0.0_WP,a,b,c,d,ff,e,pv,pp,f)
            if (ff.gt.0.0_WP) then
               y0=-1.0_WP
            else
               do j=1,60
                  mid=0.5_WP*(lo+hi)
                  call mkstate(0.5_WP,pl,pg,Tl,Tg,10.0_WP**mid,Q); call indep(0.5_WP,Q,0.0_WP,a,b,c,d,ff,e,pv,pp,f)
                  if (ff.gt.0.0_WP) then; lo=mid; else; hi=mid; end if
               end do
               y0=10.0_WP**(0.5_WP*(lo+hi))
            end if
         end if
         f=10.0_WP**((0.2_WP+1.3_WP*rnd())*merge(1.0_WP,-1.0_WP,rnd().lt.0.5_WP))
         if (y0.lt.0.0_WP) then
            Yv0(k)=10.0_WP**(-4.0_WP+3.5_WP*rnd())
         else
            Yv0(k)=min(y0*f,0.99_WP)
         end if
         VFs(k)=0.5_WP; pl0(k)=pl; pg0(k)=pg; Tl0(k)=Tl; Tg0(k)=Tg
         Pjs(k)=merge(0.01_WP*pl,0.0_WP,mod(k,4).eq.0)
         call mkstate(VFs(k),pl,pg,Tl,Tg,Yv0(k),Qs(:,k))
      end do
   end subroutine make_states

   subroutine do_apply(rp,RM,RT,RC,dt,VF,Q,Pj,ier)
      class(relax_igmix_max_ent_finite), intent(inout) :: rp
      real(WP), intent(in)    :: RM,RT,RC,dt,Pj
      real(WP), intent(inout) :: VF,Q(8)
      integer,  intent(out)   :: ier
      rp%model=PTgrelax; rp%R_M=RM; rp%R_T=RT; rp%R_C=RC; rp%tauT=-1.0_WP; rp%tauC=-1.0_WP
      call rp%apply(dt,VF,Q,Pj,ierr=ier)
   end subroutine do_apply

   logical function in_scope(VF,Q,Pj)
      real(WP), intent(in) :: VF,Q(8),Pj
      real(WP) :: pl,Tl,pg,Tg,FC,PhiC,pv,a,b
      call indep(VF,Q,Pj,pl,Tl,pg,Tg,FC,PhiC,pv,a,b)
      in_scope=(Tl.lt.Tcrit.and.Tg.lt.Tcrit.and.pv.lt.pvcrit)
   end function in_scope

   subroutine run_all(rp,io,iu)
      class(relax_igmix_max_ent_finite), intent(inout) :: rp
      integer, intent(in) :: io,iu
      real(WP), parameter :: tgt(3)=[1.0e-5_WP,1.0e-4_WP,1.0e-3_WP]
      real(WP) :: VF,Q(8),VFm,Qm(8),VFs2,Qs2(8),Pj,dt,KT,KC,RT,RC,Ha,Hb,Hexp,pl,Tl,pg,Tg,FC,PhiC,pv,mua,muf,rk,rate,mdot
      real(WP) :: mu_dev,ph_dev,ratio(NS),rkact,dFC(NS),FCs(NS),Tdif(NS)
      integer  :: i,it,ier,n1,n2,n3,n4,nsc,nout,nerr,tm,npos,nneg,k
      type(phasic_state) :: st
      real(WP) :: a(NS)
      real(WP), parameter :: dt0=1.0e-4_WP
      ! error accumulators
      real(WP) :: m1A(3),m1B(3),m1r(3),m2a,m2ar,m2b(3),m2br(3),m3(3,3),m3r(3,3),mdmin,mdmax,mdl
      mdmin=hugeWP; mdmax=0; m1A=0; m1B=0; m1r=0; m2a=0; m2ar=0; m2b=0; m2br=0; m3=0; m3r=0
      mu_dev=0; ph_dev=0; nout=0; nerr=0; n4=0; npos=0; nneg=0
      do i=1,NS
         Pj=Pjs(i)
         ! scope: start state and after the M stage
         VFm=VFs(i); Qm=Qs(:,i)
         call rp%relax_M(VFm,Qm,Pj,ier)
         if (ier.ne.RELAX_OK) then; nerr=nerr+1; print '(a,i0,a,i0)','   state ',i,' relax_M ierr=',ier; cycle; end if
         if (.not.in_scope(VFs(i),Qs(:,i),Pj).or..not.in_scope(VFm,Qm,Pj)) then; nout=nout+1; cycle; end if
         call indep(VFm,Qm,Pj,pl,Tl,pg,Tg,FC,PhiC,pv,mua,muf)
         mu_dev=max(mu_dev,abs(mua-muf)/abs(muf))
         call rp%get_state(VFm,Qm,Pj,st,ier)
         ph_dev=max(ph_dev,abs(st%F(3)-st%Vl/st%ml*st%F(1)+st%sl*st%F(2)-PhiC)/abs(PhiC))
         ! ---- C1: thermal rate, R_M huge, R_T finite, R_C off, state after the M stage
         do it=1,3
            VF=VFs(i); Q=Qs(:,i)
            call do_apply(rp,hugeWP,1.0e-30_WP,0.0_WP,dt0,VF,Q,Pj,ier); KT=rp%KT
            RT=tgt(it)/(KT*dt0)
            VF=VFs(i); Q=Qs(:,i)
            call do_apply(rp,hugeWP,RT,0.0_WP,dt0,VF,Q,Pj,ier)
            if (ier.ne.RELAX_OK) then; nerr=nerr+1; print '(a,i0,a,i0)','   C1 state ',i,' ierr=',ier; cycle; end if
            Hexp=RT*(Tg-Tl)
            Ha=(Q(3)-Qm(3))/dt0
            Hb=(Q(3)-Qm(3)+pl*(VF-VFm))/dt0
            rk=RT*KT*dt0
            m1A(it)=max(m1A(it),abs(Ha-Hexp)/abs(Hexp)); m1B(it)=max(m1B(it),abs(Hb-Hexp)/abs(Hexp))
            m1r(it)=max(m1r(it),abs(Hb-Hexp)/abs(Hexp)/rk)
         end do
         ! ---- C2a: R_M,R_T huge, R_C finite, state after M+T stage
         VF=VFs(i); Q=Qs(:,i)
         call do_apply(rp,hugeWP,hugeWP,0.0_WP,dt0,VF,Q,Pj,ier)
         VFs2=VF; Qs2=Q
         call indep(VFs2,Qs2,Pj,pl,Tl,pg,Tg,FC,PhiC,pv,mua,muf)
         VF=VFs(i); Q=Qs(:,i)
         call do_apply(rp,hugeWP,hugeWP,1.0e-30_WP,dt0,VF,Q,Pj,ier); KC=rp%KC
         RC=1.0e-6_WP/(KC*dt0)
         VF=VFs(i); Q=Qs(:,i)
         call do_apply(rp,hugeWP,hugeWP,RC,dt0,VF,Q,Pj,ier)
         if (ier.ne.RELAX_OK) then; nerr=nerr+1; print '(a,i0,a,i0)','   C2a state ',i,' ierr=',ier; cycle; end if
         rate=(Q(1)-Qs2(1))/dt0
         m2a=max(m2a,abs(rate+RC*PhiC)/abs(RC*PhiC))
         m2ar=max(m2ar,abs(FC-PhiC)/abs(PhiC))
         ! ---- C2b: R_M huge, T off (tm=1) or T finite with R_T K_T dt=0.3 (tm=2): force Phi_C at the state the C step starts from
         do tm=1,3
            ! tm=1: T off, tm=2: T finite 1e-6, tm=3: T finite 0.3
            VF=VFs(i); Q=Qs(:,i)
            RT=0.0_WP
            if (tm.gt.1) then
               call do_apply(rp,hugeWP,1.0e-30_WP,0.0_WP,dt0,VF,Q,Pj,ier); KT=rp%KT
               RT=merge(1.0e-6_WP,0.3_WP,tm.eq.2)/(KT*dt0)
               VF=VFs(i); Q=Qs(:,i)
            end if
            call do_apply(rp,hugeWP,RT,0.0_WP,dt0,VF,Q,Pj,ier)
            VFs2=VF; Qs2=Q
            call indep(VFs2,Qs2,Pj,pl,Tl,pg,Tg,FC,PhiC,pv,mua,muf)
            if (tm.eq.1) then
               n4=n4+1; ratio(n4)=PhiC/FC; dFC(n4)=abs(PhiC-FC)/abs(FC); FCs(n4)=FC*PhiC; Tdif(n4)=abs(Tl-Tg)
               write(iu,'(a,1x,i3,1x,f8.2,3es14.6)') oname(io),i,Tl-Tg,FC,PhiC,PhiC/FC
            end if
            VF=VFs(i); Q=Qs(:,i)
            call do_apply(rp,hugeWP,RT,1.0e-30_WP,dt0,VF,Q,Pj,ier); KC=rp%KC
            RC=1.0e-6_WP/(KC*dt0)
            VF=VFs(i); Q=Qs(:,i)
            call do_apply(rp,hugeWP,RT,RC,dt0,VF,Q,Pj,ier)
            if (ier.ne.RELAX_OK) then; nerr=nerr+1; print '(a,i0,a,i0,a,i0)','   C2b state ',i,' tm ',tm,' ierr=',ier; cycle; end if
            rate=(Q(1)-Qs2(1))/dt0
            m2b(tm)=max(m2b(tm),abs(rate+RC*PhiC)/abs(RC*PhiC))
            m2br(tm)=max(m2br(tm),abs(FC-PhiC)/abs(PhiC))
            if (tm.eq.1.and.PhiC.gt.0.0_WP) npos=npos+1
            if (tm.eq.1.and.PhiC.lt.0.0_WP) nneg=nneg+1
            ! ---- C3: prescribed flux mdot=sign(Phi_C)*|mdot|, R_C=mdot/Phi_C, fixed dt0; |mdot| from the R K dt target
            do it=1,3
               mdot=sign(1.0_WP,PhiC)*tgt(it)*abs(PhiC)/(KC*dt0)
               RC=mdot/PhiC
               VF=VFs(i); Q=Qs(:,i)
               call do_apply(rp,hugeWP,RT,RC,dt0,VF,Q,Pj,ier)
               if (ier.ne.RELAX_OK) then; nerr=nerr+1; cycle; end if
               rate=(Q(1)-Qs2(1))/dt0
               rkact=RC*KC*dt0
               m3(tm,it)=max(m3(tm,it),abs(rate+mdot)/abs(mdot))
               m3r(tm,it)=max(m3r(tm,it),abs(rate+mdot)/abs(mdot)/rkact)
               if (tm.eq.1.and.it.eq.2) then; mdl=abs(mdot); mdmin=min(mdmin,mdl); mdmax=max(mdmax,mdl); end if
            end do
         end do
      end do
      k=n4
      print '(a,i0,a,i0,a,i0)','states in scope: ',NS-nout-nerr,'  out of scope (not tested): ',nout,'  ierr!=0: ',nerr
      print '(a,es9.2,a,es9.2)','sanity: mu_v analytic vs 4th-order dG/dm_v max rel diff ',mu_dev,';  class Phi_C (F_C-vl*F_M+sl*F_T) vs driver max rel diff ',ph_dev
      print '(a)','C1 thermal  (R_M huge, R_T finite, R_C=0; liquid energy gain/dt vs R_T(Tg-Tl) at the after-M state)'
      print '(a,3es10.2)','   R_T*K_T*dt targets          : ',tgt
      print '(a,3es10.2)','   max rel diff, dEl/dt (Q3 only): ',m1A
      print '(a,3es10.2)','   max rel diff, (dQ3+p_l dVF)/dt: ',m1B
      print '(a,3es10.2)','   same / (R K dt)               : ',m1r
      print '(a)','C2a chemical, T instantaneous (R_M,R_T huge, R_C finite, RKdt=1e-6, roundoff-limited; dm_l/dt vs -R_C Phi_C at the after-M+T state)'
      print '(a,es10.2,a,es10.2)','   max rel diff ',m2a,'   (|F_C-Phi_C|/|Phi_C| max ',m2ar,')'
      print '(a)','C2b chemical, T not equilibrated (R_M huge, R_C finite, RKdt_C=1e-6)'
      print '(a,es10.2,a,es10.2)','   T off          : max rel diff ',m2b(1),'   (|F_C-Phi_C|/|Phi_C| max ',m2br(1)
      print '(a,es10.2,a,es10.2)','   T finite 1e-6  : max rel diff ',m2b(2),'   (|F_C-Phi_C|/|Phi_C| max ',m2br(2)
      print '(a,es10.2,a,es10.2)','   T finite 0.3   : max rel diff ',m2b(3),'   (|F_C-Phi_C|/|Phi_C| max ',m2br(3)
      print '(a)','C3 recast R_C=mdot/Phi_C, mdot=sign(Phi_C)*|mdot|: max rel diff of dm_l/dt vs -mdot; targets RKdt=1e-5,1e-4,1e-3 (|mdot| at 1e-4 in kg/m3/s: min/max in next line)'
      do tm=1,3
         print '(a,i0,a,3es10.2,a,3es10.2)','   T mode ',tm,' (1 off, 2 fin 1e-6, 3 fin 0.3): ',m3(tm,:),'   /RKdt: ',m3r(tm,:)
      end do
      print '(a,2es10.2)','   |mdot| range at RKdt=1e-4: ',mdmin,mdmax
      print '(a,i0,a,i0)','   T-off states with Phi_C>0 (evaporating): ',npos,'  Phi_C<0 (condensing): ',nneg
      print '(a,i0,a,i0)','   sign(Phi_C) /= sign(F_C) in ',count(FCs(1:k).lt.0.0_WP),' of ',k
      print '(a,2es10.2,a,2f7.1)','   |Phi_C-F_C|/|F_C|: min, max ',minval(dFC(1:k)),maxval(dFC(1:k)),'   |Tl-Tg| range [K] ',minval(Tdif(1:k)),maxval(Tdif(1:k))
      call summary(ratio(1:k),k)
   end subroutine run_all

   subroutine summary(r,n)
      real(WP), intent(inout) :: r(:)
      integer, intent(in) :: n
      real(WP) :: t
      integer :: i,j
      do i=1,n-1
         do j=i+1,n
            if (r(j).lt.r(i)) then; t=r(i); r(i)=r(j); r(j)=t; end if
         end do
      end do
      print '(a,i0,a,3es11.3)','C4 Phi_C/F_C over ',n,' states (T off, M inst): min, median, max = ',r(1),r(max(1,(n+1)/2)),r(n)
   end subroutine summary

end program drv_local_rates
