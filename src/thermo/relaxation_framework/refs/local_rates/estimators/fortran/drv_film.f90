!> Film model of relax_igmix_max_ent_finite (hAl,hAg,nC_clip,film_evap): checks F1-F5
program drv_film
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_max_ent_finite_class,      only: relax_igmix_max_ent_finite
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: PTgrelax
   use thermorelax_class,                     only: RELAX_OK
   implicit none
   integer,  parameter :: NS=60,NP=8
   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pvcrit=22.064e6_WP
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_max_ent_finite),      target :: rA
   type(relax_igmix_nasg_max_ent_finite), target :: rN
   class(relax_igmix_max_ent_finite), pointer :: rp
   real(WP) :: VFs(NS),Qs(8,NS),Pjs(NS),VFp(NP),Qp(8,NP),Pjp(NP)
   real(WP) :: seed
   integer  :: io
   real(WP) :: fpl,fTl,fpg,fTg,fYv,fhAl,fhAg
   logical  :: fpure
   character(len=8), dimension(2), parameter :: oname=['agnostic','NASG    ']
   real(WP), parameter :: ratio(3)=[1.0_WP,1.0e3_WP,1.0e-3_WP]

   call liq%initialize(gamma=1.19_WP,pinf=7.028e8_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0e10_WP
   call gas%initialize(gamma=[1.47_WP,1.40_WP],cv=[955.0_WP,718.0_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call rA%initialize(liq=liq,gas=gas,indV=1,indA=2)
   call rN%initialize(liq=liq,gas=gas,indV=1,indA=2)
   seed=12345.0_WP
   call make_states()
   call make_pure()
   do io=1,2
      if (io.eq.1) then
         rp=>rA
      else
         rp=>rN
      end if
      print '(/,a,a)','################ class: ',oname(io)
      call run_film(rp,NS,VFs,Qs,Pjs,'air+vapor gas, 50 T_l/=T_g states + 10 T_l=T_g states')
      call run_film(rp,NP,VFp,Qp,Pjp,'pure vapor gas (F3)')
      call run_F4(rp)
   end do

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

   real(WP) function gG(mv,ma,p,T)
      real(WP), intent(in) :: mv,ma,p,T
      gG=(mv+ma)*gas%get_g_from_p_T(p=p,T=T,y=[mv/(mv+ma),ma/(mv+ma)])
   end function gG

   !> Independent state readout (material API): liquid p,T,e,h,s,v; gas p,T,Y_v,mu_v (dG/dm_v), F_C, Phi_C, p_v
   subroutine indep(VF,Q,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
      real(WP), intent(in)  :: VF,Q(8),Pj
      real(WP), intent(out) :: pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv
      real(WP) :: rho,el,sl,gl,vl,mg,mv,ma,y(2),eg,h,Rv,Ra,xv,mufd
      rho=Q(1)/VF; el=Q(3)/Q(1); vl=1.0_WP/rho
      pl=liq%get_p_from_rho_e(rho=rho,e=el,y=[1.0_WP]); Tl=liq%get_T_from_rho_e(rho=rho,e=el,y=[1.0_WP])
      sl=liq%get_s_from_p_T(p=pl,T=Tl,y=[1.0_WP]); gl=liq%get_g_from_p_T(p=pl,T=Tl,y=[1.0_WP]); hl=el+pl*vl
      mg=Q(2); mv=min(Q(8),Q(2)); ma=mg-mv; y=[mv/mg,ma/mg]; Yv=y(1)
      eg=Q(4)/mg
      pg=gas%get_p_from_rho_e(rho=mg/(1.0_WP-VF),e=eg,y=y); Tg=gas%get_T_from_rho_e(rho=mg/(1.0_WP-VF),e=eg,y=y)
      Rv=gas%cp(1)-gas%cv(1); Ra=gas%cp(2)-gas%cv(2)
      xv=mv*Rv/(mv*Rv+ma*Ra); pv=xv*pg
      if (ma.gt.0.0_WP) then
         h=1.0e-3_WP*mv
         mufd=(-gG(mv+2.0_WP*h,ma,pg,Tg)+8.0_WP*gG(mv+h,ma,pg,Tg)-8.0_WP*gG(mv-h,ma,pg,Tg)+gG(mv-2.0_WP*h,ma,pg,Tg))/(12.0_WP*h)
      else
         mufd=gas%cp(1)*Tg+gas%q(1)-Tg*(gas%cp(1)*log(Tg)-Rv*log(pg)+gas%qp(1))
      end if
      FC=gl-mufd
      PhiC=el+(pg+Pj)*vl-Tg*sl-mufd
   end subroutine indep

   !> Own interface solve: saturation pressure by bisection on g_v(p,T)=g_l(p_l,T), interface balance by bisection in T
   subroutine own_film(pl,Tl,pg,Tg,Yv,pure,hAl,hAg,Jev,TI,ok)
      real(WP), intent(in)  :: pl,Tl,pg,Tg,Yv,hAl,hAg
      logical,  intent(in)  :: pure
      real(WP), intent(out) :: Jev,TI
      logical,  intent(out) :: ok
      real(WP) :: Ta,Tb,bl,bh
      integer :: it
      fpl=pl; fTl=Tl; fpg=pg; fTg=Tg; fYv=Yv; fpure=pure; fhAl=hAl; fhAg=hAg
      Ta=200.0_WP; Tb=700.0_WP
      bl=bal(Ta); bh=bal(Tb)
      ok=(bl.gt.0.0_WP.and.bh.lt.0.0_WP)
      Jev=0.0_WP; TI=0.0_WP
      if (.not.ok) return
      do it=1,200
         TI=0.5_WP*(Ta+Tb)
         if (bal(TI).gt.0.0_WP) then; Ta=TI; else; Tb=TI; end if
      end do
      TI=0.5_WP*(Ta+Tb)
      if (pure) then
         Jev=(hAl*(Tl-TI)+hAg*(Tg-TI))/lat(TI)
      else
         Jev=jflux(TI)
      end if
   end subroutine own_film

   real(WP) function psat(T)
      real(WP), intent(in) :: T
      real(WP) :: gl,lo,hi,mid,gv,Rv
      integer :: k
      Rv=gas%cp(1)-gas%cv(1)
      gl=liq%get_h_from_p_T(p=fpl,T=T,y=[1.0_WP])-T*liq%get_s_from_p_T(p=fpl,T=T,y=[1.0_WP])
      lo=log(1.0e-12_WP); hi=log(1.0e13_WP)
      do k=1,200
         mid=0.5_WP*(lo+hi)
         gv=gas%cp(1)*T+gas%q(1)-T*(gas%cp(1)*log(T)-Rv*mid+gas%qp(1))
         if (gv.gt.gl) then; hi=mid; else; lo=mid; end if
      end do
      psat=exp(0.5_WP*(lo+hi))
   end function psat

   real(WP) function lat(T)
      real(WP), intent(in) :: T
      lat=gas%cp(1)*T+gas%q(1)-liq%get_h_from_p_T(p=fpl,T=T,y=[1.0_WP])
   end function lat

   real(WP) function jflux(T)
      real(WP), intent(in) :: T
      real(WP) :: x,YI,Rv,Ra,cpg
      Rv=gas%cp(1)-gas%cv(1); Ra=gas%cp(2)-gas%cv(2)
      cpg=fYv*gas%cp(1)+(1.0_WP-fYv)*gas%cp(2)
      x=psat(T)/fpg
      if (x.ge.1.0_WP) then; jflux=hugeWP; return; end if
      YI=x*(1.0_WP/Rv)/(x/Rv+(1.0_WP-x)/Ra)
      jflux=fhAg/cpg*log((1.0_WP-fYv)/(1.0_WP-YI))
   end function jflux

   real(WP) function bal(T)
      real(WP), intent(in) :: T
      real(WP) :: J
      if (fpure) then
         bal=fpg-psat(T)
         return
      end if
      J=jflux(T)
      if (J.ge.hugeWP) then; bal=-hugeWP; else; bal=fhAl*(fTl-T)+fhAg*(fTg-T)-lat(T)*J; end if
   end function bal

   subroutine make_states()
      integer :: k,j
      real(WP) :: pl,pg,Tl,Tg,dT,lo,hi,mid,Q(8),f,y0,pv,a,b,c,d,e,ff,Yv
      do k=1,NS
         pl=10.0_WP**(5.0_WP+2.2_WP*rnd())
         pg=min(pl*10.0_WP**(-0.15_WP+0.3_WP*rnd()),2.0e7_WP)
         Tl=290.0_WP+230.0_WP*rnd()
         dT=5.0_WP+95.0_WP*rnd(); if (rnd().lt.0.5_WP) dT=-dT
         Tg=Tl+dT
         if (Tg.gt.600.0_WP.or.Tg.lt.280.0_WP) Tg=Tl-dT
         if (k.gt.50) Tg=Tl
         lo=-12.0_WP; hi=-1.0e-3_WP
         call mkstate(0.5_WP,pl,pg,Tl,Tg,10.0_WP**lo,Q); call indep(0.5_WP,Q,0.0_WP,a,b,c,d,e,Yv,ff,f,pv)
         if (ff.lt.0.0_WP) then
            y0=1.0e-12_WP
         else
            call mkstate(0.5_WP,pl,pg,Tl,Tg,10.0_WP**hi,Q); call indep(0.5_WP,Q,0.0_WP,a,b,c,d,e,Yv,ff,f,pv)
            if (ff.gt.0.0_WP) then
               y0=-1.0_WP
            else
               do j=1,60
                  mid=0.5_WP*(lo+hi)
                  call mkstate(0.5_WP,pl,pg,Tl,Tg,10.0_WP**mid,Q); call indep(0.5_WP,Q,0.0_WP,a,b,c,d,e,Yv,ff,f,pv)
                  if (ff.gt.0.0_WP) then; lo=mid; else; hi=mid; end if
               end do
               y0=10.0_WP**(0.5_WP*(lo+hi))
            end if
         end if
         f=10.0_WP**((0.2_WP+1.3_WP*rnd())*merge(1.0_WP,-1.0_WP,rnd().lt.0.5_WP))
         if (y0.lt.0.0_WP) then
            Yv=10.0_WP**(-4.0_WP+3.5_WP*rnd())
         else
            Yv=min(y0*f,0.99_WP)
         end if
         VFs(k)=0.5_WP; Pjs(k)=merge(0.01_WP*pl,0.0_WP,mod(k,4).eq.0)
         call mkstate(VFs(k),pl,pg,Tl,Tg,Yv,Qs(:,k))
      end do
   end subroutine make_states

   !> Air-free gas states: p_g=p_l, T_g above and below own T_sat(p_g), T_l random
   subroutine make_pure()
      real(WP), parameter :: pgs(NP)=[1.0e5_WP,3.0e5_WP,1.0e6_WP,3.0e6_WP,8.0e6_WP,1.0e5_WP,1.0e6_WP,5.0e6_WP]
      real(WP), parameter :: dTs(NP)=[30.0_WP,-20.0_WP,50.0_WP,-40.0_WP,15.0_WP,-60.0_WP,-10.0_WP,25.0_WP]
      integer :: k
      real(WP) :: J,TI,Tl,Tg
      logical :: ok
      do k=1,NP
         call own_film(pgs(k),300.0_WP,pgs(k),300.0_WP,1.0_WP,.true.,1.0_WP,1.0_WP,J,TI,ok)
         Tg=TI+dTs(k)
         Tl=TI-100.0_WP+160.0_WP*rnd()
         if (Tl.lt.285.0_WP) Tl=285.0_WP+20.0_WP*rnd()
         if (abs(Tl-Tg).lt.5.0_WP) Tl=Tg-30.0_WP
         VFp(k)=0.5_WP; Pjp(k)=0.0_WP
         call mkstate(VFp(k),pgs(k),pgs(k),Tl,Tg,1.0_WP,Qp(:,k))
      end do
   end subroutine make_pure

   subroutine do_film(rp,hAl,hAg,dt,VF,Q,Pj,ier)
      class(relax_igmix_max_ent_finite), intent(inout) :: rp
      real(WP), intent(in)    :: hAl,hAg,dt,Pj
      real(WP), intent(inout) :: VF,Q(8)
      integer,  intent(out)   :: ier
      rp%model=PTgrelax; rp%R_M=hugeWP; rp%R_T=0.0_WP; rp%R_C=0.0_WP; rp%tauT=-1.0_WP; rp%tauC=-1.0_WP
      rp%hAl=hAl; rp%hAg=hAg
      call rp%apply(dt,VF,Q,Pj,ierr=ier)
      rp%hAl=-1.0_WP; rp%hAg=-1.0_WP
   end subroutine do_film

   subroutine do_plain(rp,RM,RT,RC,dt,VF,Q,Pj,ier)
      class(relax_igmix_max_ent_finite), intent(inout) :: rp
      real(WP), intent(in)    :: RM,RT,RC,dt,Pj
      real(WP), intent(inout) :: VF,Q(8)
      integer,  intent(out)   :: ier
      rp%model=PTgrelax; rp%R_M=RM; rp%R_T=RT; rp%R_C=RC; rp%tauT=-1.0_WP; rp%tauC=-1.0_WP
      rp%hAl=-1.0_WP; rp%hAg=-1.0_WP
      call rp%apply(dt,VF,Q,Pj,ierr=ier)
   end subroutine do_plain

   logical function in_scope(VF,Q,Pj)
      real(WP), intent(in) :: VF,Q(8),Pj
      real(WP) :: pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv
      call indep(VF,Q,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
      in_scope=(Tl.lt.Tcrit.and.Tg.lt.Tcrit.and.pv.lt.pvcrit)
   end function in_scope

   subroutine run_film(rp,n,VF0,Q0,Pj0,title)
      class(relax_igmix_max_ent_finite), intent(inout) :: rp
      integer, intent(in) :: n
      real(WP), intent(in) :: VF0(n),Q0(8,n),Pj0(n)
      character(len=*), intent(in) :: title
      real(WP) :: VF,Q(8),VFm,Qm(8),VFq,Qq(8),Pj,dt,hAl,hAg,RT,rkT,rkC,Jown,TI,Jcls,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv,Heat,Hexp,dm,clip0
      real(WP) :: sc,eRT(3),wJ(3,6),wH(3,6),wM(3,6),eJ(3),TImin,TImax,eH(3),eM(3),eMr(3),eHr(3),rkTmin(3),rkCmin(3),minrkC
      integer :: i,c,ier,nout,nerr,nbadroot,nfit(3),nclip(3),nmass(3),nclipbad(3),nlow(3),nhot,nhuge(3)
      type(phasic_state) :: st
      logical :: ok
      character(len=40) :: line
      eJ=0; eH=0; eM=0; eMr=0; eHr=0; TImin=hugeWP; TImax=0; nout=0; nerr=0; nbadroot=0; nfit=0; nhuge=0; nclip=0; nmass=0; nclipbad=0; nlow=0
      rkTmin=hugeWP; rkCmin=hugeWP; wJ=0; wH=0; wM=0; eRT=0
      print '(/,a,a)','--- F1/F2/F3: ',title
      do i=1,n
         Pj=Pj0(i)
         VFm=VF0(i); Qm=Q0(:,i)
         call rp%relax_M(VFm,Qm,Pj,ier)
         if (ier.ne.RELAX_OK) then; nerr=nerr+1; cycle; end if
         if (.not.in_scope(VF0(i),Q0(:,i),Pj).or..not.in_scope(VFm,Qm,Pj)) then; nout=nout+1; cycle; end if
         call indep(VFm,Qm,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
         do c=1,3
            hAg=1.0e7_WP; hAl=ratio(c)*hAg
            RT=hAl*hAg/(hAl+hAg)
            dt=1.0e-4_WP
            VF=VF0(i); Q=Q0(:,i)
            call do_film(rp,hAl,hAg,dt,VF,Q,Pj,ier)
            ! trial applies are at film state; reuse the rates stored in rp
            rkT=rp%R_T*rp%KT*dt; rkC=rp%R_C*rp%KC*dt
            if (ier.ne.RELAX_OK) then; nerr=nerr+1; print '(a,i0,a,i0,a,i0)','   trial ierr state ',i,' cfg ',c,' ierr=',ier; cycle; end if
            dt=dt*1.0e-4_WP/max(rkT,rkC,tiny(1.0_WP))
            ! pre-state: M then thermal film step only (plain R_T=hAl*hAg/(hAl+hAg), R_C=0), as at the C step start
            VFq=VF0(i); Qq=Q0(:,i)
            call do_plain(rp,hugeWP,RT,0.0_WP,dt,VFq,Qq,Pj,ier)
            call indep(VFq,Qq,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
            call rp%get_state(VFq,Qq,Pj,st,ier)
            rp%hAl=hAl; rp%hAg=hAg
            Jcls=rp%film_evap(st)
            rp%hAl=-1.0_WP; rp%hAg=-1.0_WP
            call own_film(pl,Tl,pg,Tg,Yv,(Qq(2)-min(Qq(8),Qq(2))).le.0.0_WP,hAl,hAg,Jown,TI,ok)
            if (.not.ok) then; nbadroot=nbadroot+1; cycle; end if
            if (Jcls.ge.1.0e300_WP) then
               nhuge(c)=nhuge(c)+1
               print '(a,i0,a,i0,a,es10.3,a,f8.3,a,es10.3)','   film_evap returned huge: state ',i,' cfg ',c,'  own J=',Jown,'  own T_I=',TI,'  1-x_vI at root<=',1.0_WP
               cycle
            end if
            TImin=min(TImin,TI); TImax=max(TImax,TI)
            if (abs(Jown).gt.0.0_WP) then
               if (abs(Jcls-Jown)/abs(Jown).gt.eJ(c)) wJ(c,:)=[real(i,WP),Jcls,Jown,TI,Tl,Tg]
               eJ(c)=max(eJ(c),abs(Jcls-Jown)/abs(Jown))
            end if
            ! full film apply
            VF=VF0(i); Q=Q0(:,i)
            clip0=rp%nC_clip
            call do_film(rp,hAl,hAg,dt,VF,Q,Pj,ier)
            if (ier.ne.RELAX_OK) then; nerr=nerr+1; print '(a,i0,a,i0,a,i0)','   film ierr state ',i,' cfg ',c,' ierr=',ier; cycle; end if
            nfit(c)=nfit(c)+1
            rkT=RT*rp%KT*dt
            ! (a) heat to the liquid: thermal part of the Q3 change, mass-transfer enthalpy h_l*dm_l removed
            call indep(VFm,Qm,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
            Hexp=RT*(Tg-Tl)
            dm=Q(1)-Qm(1)
            Heat=(Q(3)-Qm(3)+pl*(VF-VFm)-hl*dm)/dt
            if (abs(Hexp).gt.0.0_WP) then
               sc=abs(Hexp)+abs(hl*dm)/dt
               if (abs(Heat-Hexp)/sc.gt.eH(c)) wH(c,:)=[real(i,WP),rkT,rp%R_C*rp%KC*dt,Heat,Hexp,Tl-Tg]
               eH(c)=max(eH(c),abs(Heat-Hexp)/sc); eHr(c)=max(eHr(c),abs(Heat-Hexp)/sc/max(rkT,rp%R_C*rp%KC*dt,tiny(1.0_WP)))
               eRT(c)=max(eRT(c),abs(rp%R_T-RT)/RT)
            end if
            ! (b) mass change at the state of the C step start
            call indep(VFq,Qq,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
            dm=Q(1)-Qq(1)
            if (Jown*PhiC.gt.0.0_WP) then
               nmass(c)=nmass(c)+1
               rkC=rp%R_C*rp%KC*dt
               rkCmin(c)=min(rkCmin(c),rkC)
               if (abs(dm/dt+Jown)/abs(Jown).gt.eM(c)) wM(c,:)=[real(i,WP),rkT,rkC,dm/dt,Jown,Jcls]
               eM(c)=max(eM(c),abs(dm/dt+Jown)/abs(Jown))
               if (rkC.gt.1.0e-6_WP) eMr(c)=max(eMr(c),abs(dm/dt+Jown)/abs(Jown)/rkC)
               if (abs(rp%nC_clip-clip0).gt.0.5_WP) nclipbad(c)=nclipbad(c)+1
            else if (Jown.ne.0.0_WP) then
               nclip(c)=nclip(c)+1
               if (dm.ne.0.0_WP.or.abs(rp%nC_clip-clip0-1.0_WP).gt.0.5_WP) nclipbad(c)=nclipbad(c)+1
               print '(a,i0,a,i0,a,f8.2,a,2es10.2,a,es10.2)','   clipped state ',i,' cfg ',c,'  Tl-Tg=',Tl-Tg,'  sign J, sign Phi_C = ',sign(1.0_WP,Jown),sign(1.0_WP,PhiC),'  dm_l=',dm
            end if
         end do
      end do
      print '(a,i0,a,i0,a,i0,a,i0)','states: ',n,'  out of scope ',nout,'  ierr (relax_M/apply) ',nerr,'  no interface root (own) ',nbadroot
      print '(a,2es10.2)','T_I range [K]: ',TImin,TImax
      do c=1,3
         print '(a,es8.1,5(a,es9.2),4(a,i0))','cfg hAl/hAg=',ratio(c),'  F1 max|Jcls-Jown|/|Jown| ',eJ(c),'  F2a heat err/(|Hexp|+|h_l dm/dt|) max ',eH(c),' (/max(rkT,rkC) ',eHr(c),')  F2b mass max rel ',eM(c),' (/RKdt ',eMr(c),')  #mass-checked ',nmass(c),'  #clipped ',nclip(c),'  #bad clip/dm ',nclipbad(c),'  #huge J skipped ',nhuge(c)
         print '(a,6es11.3)','      worst F1 [i,Jcls,Jown,TI,Tl,Tg]: ',wJ(c,:)
         print '(a,6es11.3)','      worst F2a [i,rkT,rkC,Heat,Hexp,Tl-Tg]: ',wH(c,:)
         print '(a,6es11.3)','      worst F2b [i,rkT,rkC,dm/dt,Jown,Jcls]: ',wM(c,:)
         print '(a,es9.2)','      max |R_T-hAl*hAg/(hAl+hAg)|/R_T ',eRT(c)
         print '(a,es9.2)','      min R_C K_C dt over mass-checked states ',rkCmin(c)
      end do
   end subroutine run_film

   subroutine run_F4(rp)
      class(relax_igmix_max_ent_finite), intent(inout) :: rp
      real(WP) :: VF,Q(8),VFr,Qr(8),Pj,dmax,mmax,dQ,Tmax,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv,pl2,Tl2,hl2,pg2,Tg2,Yv2,VFn(3),Qn(8,3),VFx,Qx(8),VFy,Qy(8)
      integer :: i,ier,ierr_n,nn,j,nuc
      dmax=0.0_WP; mmax=0.0_WP; Tmax=0.0_WP
      do i=1,NS
         Pj=Pjs(i)
         VFr=VFs(i); Qr=Qs(:,i)
         call do_plain(rp,hugeWP,0.0_WP,0.0_WP,1.0e-4_WP,VFr,Qr,Pj,ier)
         VF=VFs(i); Q=Qs(:,i)
         call do_film(rp,0.0_WP,0.0_WP,1.0e-4_WP,VF,Q,Pj,ier)
         if (ier.ne.RELAX_OK) print '(a,i0,a,i0)','   F4 ierr state ',i,' ',ier
         dmax=max(dmax,abs(VF-VFr)); dQ=maxval(abs(Q-Qr)); dmax=max(dmax,dQ)
         mmax=max(mmax,abs(Q(1)-Qr(1))/Q(1),abs(Q(2)-Qr(2))/Q(2),abs(Q(8)-Qs(8,i))/Qs(8,i),abs(Q(2)-Qs(2,i))/Qs(2,i),abs(Q(1)-Qs(1,i))/Qs(1,i))
         call indep(VF,Q,Pj,pl,Tl,hl,pg,Tg,Yv,FC,PhiC,pv)
         call indep(VFr,Qr,Pj,pl2,Tl2,hl2,pg2,Tg2,Yv2,FC,PhiC,pv)
         Tmax=max(Tmax,abs(Tl-Tl2)/Tl,abs(Tg-Tg2)/Tg)
      end do
      print '(/,a)','--- F4: hAl=hAg=0 vs M-stage-only reference (plain R_M=huge, R_T=0, R_C=0)'
      print '(a,es9.2,a,es9.2,a,es9.2)','   max abs diff of (VF,Q) ',dmax,'  max rel mass change vs initial ',mmax,'  max rel T_l,T_g diff ',Tmax
      ! near-pure cells: film hAl=hAg=0 must not seed
      nuc=0; ierr_n=0
      call mkstate(0.999_WP,1.0e5_WP,1.0e5_WP,420.0_WP,420.0_WP,1.0e-3_WP,Qn(:,1)); VFn(1)=0.999_WP
      call mkstate(0.995_WP,2.0e5_WP,2.0e5_WP,450.0_WP,450.0_WP,0.5_WP,Qn(:,2)); VFn(2)=0.995_WP
      call mkstate(0.005_WP,1.0e5_WP,1.0e5_WP,330.0_WP,330.0_WP,0.05_WP,Qn(:,3)); VFn(3)=0.005_WP
      do j=1,3
         VFx=VFn(j); Qx=Qn(:,j)
         call do_film(rp,0.0_WP,0.0_WP,1.0e-4_WP,VFx,Qx,0.0_WP,ier)
         if (rp%nucleated) nuc=nuc+1
         VFy=VFn(j); Qy=Qn(:,j)
         call do_plain(rp,hugeWP,hugeWP,1.0e6_WP,1.0e-4_WP,VFy,Qy,0.0_WP,ier)
         print '(a,i0,a,i0,a,es9.2,a,l1,a,es9.2,a,l1)','   near-pure cell ',j,': film 0,0 ierr=',ier,' max|dQ|=',maxval(abs(Qx-Qn(:,j))),' nucleated=',.false.,'; reference (R_C=1e6, nucleation on) max|dQ|=',maxval(abs(Qy-Qn(:,j))),rp%nucleated
      end do
      print '(a,i0,a)','   film 0,0 nucleation count: ',nuc,' of 3'
   end subroutine run_F4

end program drv_film
