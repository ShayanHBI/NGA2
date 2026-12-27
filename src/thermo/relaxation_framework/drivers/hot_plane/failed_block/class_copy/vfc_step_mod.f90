!> One-cell implicit step with C on: sections/vapor_faces.tex (sec_vf_C) and sections/chemical_rate.tex (cr_UC), SPEC_VFC_F90.md
module vfc_step_mod
   use precision,                           only: WP
   use nasg_class,                          only: nasg
   use igmix_class,                         only: igmix
   use relax_igmix_nasg_max_ent_inst_class, only: relax_igmix_nasg_max_ent_inst
   use thermorelax_class,                   only: RELAX_OK
   implicit none
   private

   public :: vfc_input,vfc_output,vfc_start,vfc_trial,vfc_sub
   public :: vfc_init,start_state,end_state,solve_step,vfc_step,rec_cap,get_UC,plane_force

   integer, parameter, public :: VFC_BOTH=0,VFC_COND=1,VFC_EVAP=2,VFC_FAIL=3
   integer, parameter :: VFC_REFUSED=-1

   ! Residual kinds of the bracketed iteration
   integer, parameter :: RES_W=1,RES_DM=2,RES_COND=3,RES_EVAP=4,RES_CAP=5,RES_FILM=6
   ! Residual of a trial without state, and size beyond which Brent only bisects
   real(WP), parameter :: big=1.0e300_WP,Fbis=1.0e100_WP

   class(nasg),  pointer :: liq=>null()
   class(igmix), pointer :: gas=>null()
   type(relax_igmix_nasg_max_ent_inst) :: mech

   !> Inputs fixed over the whole step
   type :: vfc_input
      real(WP) :: AUl=0.0_WP,AUg=0.0_WP,AUC=0.0_WP
      real(WP) :: rBl=0.0_WP,rBg=0.0_WP,rBv=0.0_WP
      real(WP) :: TBl=0.0_WP,TBg=0.0_WP,YvB=0.0_WP
      real(WP) :: hB=0.0_WP,pj=0.0_WP,Hrec=0.0_WP
   end type vfc_input

   !> Start state (superscript 0) and eq. vfc_res
   type :: vfc_start
      real(WP) :: Vl,Ul,ml,Vg,Ug,mv,ma,mg
      real(WP) :: v,e,pl,Tl,Gl,Ks,sl,cl
      real(WP) :: Yv,Tg,pg,Cvg,ev,ea,xv,muv,sbar
      real(WP) :: f,lam,invrC,Ah
   end type vfc_start

   !> End state of one trial
   type :: vfc_trial
      real(WP) :: mg=0.0_WP,dm=0.0_WP,dB=0.0_WP,Yv=0.0_WP,mv=0.0_WP,ma=0.0_WP
      real(WP) :: Tl=0.0_WP,Tg=0.0_WP,dTlg=0.0_WP,pg=0.0_WP,dV=0.0_WP,Vg=0.0_WP,hl=0.0_WP
   end type vfc_trial

   !> Result of one sub-step
   type :: vfc_sub
      integer  :: outcome=VFC_FAIL
      real(WP) :: x(7)=0.0_WP,dtp=0.0_WP
      logical  :: held=.false.
      real(WP) :: dUBl=0.0_WP,dUBg=0.0_WP,dmBv=0.0_WP
      real(WP) :: Tl=0.0_WP,Tg=0.0_WP,pg=0.0_WP,mg=0.0_WP,Yv=0.0_WP
      real(WP) :: dm=0.0_WP,dB=0.0_WP,pl_cond=0.0_WP
   end type vfc_sub

   !> Result of a call; dm,dB,pl_cond are diagnostics of the last sub-step solve
   type :: vfc_output
      real(WP) :: x(7)=0.0_WP
      integer  :: outcome=VFC_FAIL
      real(WP) :: dtp=0.0_WP
      integer  :: nheld=0,nsub=0
      real(WP) :: dUBl=0.0_WP,dUBg=0.0_WP,dmBv=0.0_WP
      real(WP) :: Tl=0.0_WP,Tg=0.0_WP,pg=0.0_WP,mg=0.0_WP,Yv=0.0_WP
      real(WP) :: dm=0.0_WP,dB=0.0_WP,pl_cond=0.0_WP
   end type vfc_output

   !> Data of a residual
   type :: ctx_t
      type(vfc_start) :: s
      type(vfc_input) :: in
      real(WP) :: dt=0.0_WP,lb=0.0_WP,tleft=0.0_WP,Y0=0.0_WP
      real(WP) :: Tl=0.0_WP,Tg=0.0_WP,Y=0.0_WP,p=0.0_WP,AUl=0.0_WP,AUg=0.0_WP,kap=0.0_WP,eps=0.0_WP
      real(WP) :: FC=0.0_WP,sig=0.0_WP,pv=0.0_WP
   end type ctx_t

contains

   !> Store the EOS objects (species 1 vapor, 2 air)
   subroutine vfc_init(liq_in,gas_in)
      type(nasg),  target, intent(in) :: liq_in
      type(igmix), target, intent(in) :: gas_in
      liq=>liq_in
      gas=>gas_in
      call mech%initialize(liq=liq,gas=gas,indV=1,indA=2)
   end subroutine vfc_init

   !> All quantities with superscript 0 and eq. vfc_res
   subroutine start_state(x,in,s)
      real(WP),        intent(in)  :: x(7)
      type(vfc_input), intent(in)  :: in
      type(vfc_start), intent(out) :: s
      real(WP) :: rho,c,rhog,eg,y(2),hk(2)
      s%Vl=x(1); s%Ul=x(2); s%ml=x(3)
      s%Vg=x(4); s%Ug=x(5); s%mv=x(6); s%ma=x(7)
      liquid: block
         s%v=s%Vl/s%ml
         s%e=s%Ul/s%ml
         rho=s%ml/s%Vl
         s%pl=liq%get_p_from_rho_e(rho=rho,e=s%e,y=[1.0_WP])
         s%Tl=liq%get_T_from_rho_e(rho=rho,e=s%e,y=[1.0_WP])
         s%Gl=liq%get_gruneisen_from_rho_e(rho=rho,e=s%e,y=[1.0_WP])
         c=liq%get_c_from_rho_e(rho=rho,e=s%e,y=[1.0_WP])
         s%Ks=rho*c**2
         s%sl=liq%get_s_from_p_T(p=s%pl,T=s%Tl,y=[1.0_WP])
         s%cl=liq%cv
      end block liquid
      vapor_air: block
         s%mg=s%mv+s%ma
         s%Yv=s%mv/s%mg
         y=[s%Yv,1.0_WP-s%Yv]
         rhog=s%mg/s%Vg
         eg=s%Ug/s%mg
         s%Tg=gas%get_T_from_rho_e(rho=rhog,e=eg,y=y)
         s%pg=gas%get_p_from_rho_T(rho=rhog,T=s%Tg,y=y)
         s%Cvg=s%mg*gas%get_cv_from_rho_T(rho=rhog,T=s%Tg,y=y)
         call gas%get_hk_from_p_T(p=s%pg,T=s%Tg,y=y,hk=hk)
         s%ev=hk(1)-gas%R(1)*s%Tg
         s%ea=hk(2)-gas%R(2)*s%Tg
         s%xv=mole_fraction(s%Yv,1.0_WP-s%Yv)
         s%muv=gas%get_g_from_p_T(p=s%xv*s%pg,T=s%Tg,y=[1.0_WP,0.0_WP])
         s%sbar=gas%get_s_from_p_T(p=s%xv*s%pg,T=s%Tg,y=[1.0_WP,0.0_WP])
      end block vapor_air
      rates: block
         real(WP) :: sig,wl
         sig=s%sbar-s%sl
         wl=in%AUl/(in%AUl+in%AUg)
         ! eq. vfc_res: r_CT/r_C, r_TC/r_C, 1/r_C, and Ah
         s%f=wl*sig
         s%lam=s%Tl*s%f
         s%invrC=1.0_WP/in%AUC+s%Tl*sig**2/(in%AUl+in%AUg)
         s%Ah=wl*in%AUg
      end block rates
   end subroutine start_state

   !> Vapor mole fraction from the two mass fractions
   real(WP) function mole_fraction(Yv,Ya) result(xv)
      real(WP), intent(in) :: Yv,Ya
      xv=Yv*gas%R(1)/(Yv*gas%R(1)+Ya*gas%R(2))
   end function mole_fraction

   !> One trial (mg',dm_l,dt): eqs. vfc_comp, vfc_heat, vfc_vol, vfc_root; G = left minus right side of vfc_root
   subroutine end_state(s,in,mg,dm,dt,G,t)
      type(vfc_start), intent(in)  :: s
      type(vfc_input), intent(in)  :: in
      real(WP),        intent(in)  :: mg,dm,dt
      real(WP),        intent(out) :: G
      type(vfc_trial), intent(out) :: t
      real(WP) :: x,bl,bg,a,om,ml,Cvl,Cv,Rm,W,A1,A2,det,epsB,Vle
      real(WP) :: r1,r2,s1,s2,t0(3),t1(3),H0,H1
      real(WP) :: aP,P0,dVm,Vm,Pm,Tm,B,D,yy,xv,mu,FC
      t%mg=mg
      t%dm=dm
      ml=s%ml-dm
      if (ml.le.0.0_WP) then
         G=big
         return
      end if
      x=dt*in%rBv
      bl=dt*in%rBl
      bg=dt*in%rBg
      a=dt*s%Ah
      composition: block
         ! eq. vfc_comp: 1-Y' and Y' from their own numerators, 0/0 gives Y'=1
         om=0.0_WP
         if (mg+x.gt.0.0_WP) om=(s%ma+x*(1.0_WP-in%YvB))/(mg+x)
         t%Yv=1.0_WP
         if (x+s%ma.gt.0.0_WP.and.mg+x.gt.0.0_WP) t%Yv=(mg-(s%ma-x*in%YvB))/(mg+x)
         t%ma=om*mg
         t%mv=t%Yv*mg
         ! delta m_Bv from the air
         t%dB=s%ma-t%ma
      end block composition
      if (t%Yv.le.0.0_WP) then
         G=-big
         return
      end if
      temperatures: block
         Cv=t%mv*gas%cv(1)+t%ma*gas%cv(2)
         Rm=t%mv*gas%R(1)+t%ma*gas%R(2)
         W=s%Vg+s%v*dm
         Cvl=ml*s%cl
         epsB=in%hB-s%ev+s%ea
         ! eq. vfc_heat, expanded determinant, unknowns T'-T_g0; r: at dV=0, s: per unit dV
         A1=Cvl+bl
         A2=Cv+bg
         det=A1*A2+a*(A1+A2)
         r1=Cvl*(s%Tl-s%Tg)+bl*(in%TBl-s%Tg)-s%lam*dm
         r2=bg*(in%TBg-s%Tg)+(s%lam+s%e+in%pj*s%v-s%ev)*dm+epsB*t%dB
         s1=-s%Gl*s%Tl*s%cl/s%v
         ! p_g0 of eq. vfc_heat written as p_I-p_j (equal at F_M=0)
         s2=s%pl-in%pj
         ! Third component T_l'-T_g' from its own numerator
         t0=[((A2+a)*r1+a*r2)/det,(a*r1+(A1+a)*r2)/det,(A2*r1-A1*r2)/det]
         t1=[((A2+a)*s1+a*s2)/det,(a*s1+(A1+a)*s2)/det,(A2*s1-A1*s2)/det]
      end block temperatures
      volume: block
         ! dt*h_l from the energy balance of the liquid, H0+H1*dV
         H0=Cvl*(t0(1)-(s%Tl-s%Tg))
         H1=Cvl*t1(1)-s1
         ! eq. vfc_vol: p_g'=P0-aP*dV
         Vle=ml*s%v
         aP=s%Ks/Vle-s%Gl/Vle*H1
         P0=s%pl-in%pj+s%Gl/Vle*H0
         ! dV relative to the value dVm at which p_g' or V_g' first reaches zero
         if (P0.ge.aP*W) then
            dVm=W
            Vm=0.0_WP
            Pm=P0-aP*W
         else
            dVm=P0/aP
            Vm=W-dVm
            Pm=0.0_WP
         end if
         Tm=s%Tg+t0(2)+t1(2)*dVm
         if (Tm.le.0.0_WP) then
            G=big
            return
         end if
         B=aP*Vm+Pm+Rm*t1(2)
         D=sqrt(B*B+4.0_WP*aP*Rm*Tm)
         if (B.gt.0.0_WP) then
            yy=2.0_WP*Rm*Tm/(B+D)
         else
            yy=(D-B)/(2.0_WP*aP)
         end if
         t%dV=dVm-yy
         t%Vg=Vm+yy
         t%pg=Pm+aP*yy
         t%Tl=s%Tg+t0(1)+t1(1)*t%dV
         t%Tg=s%Tg+t0(2)+t1(2)*t%dV
         t%dTlg=t0(3)+t1(3)*t%dV
         t%hl=H0+H1*t%dV
      end block volume
      if (t%Tg.le.0.0_WP) then
         G=big
         return
      end if
      if (t%pg.le.0.0_WP) then
         G=-big
         return
      end if
      root: block
         ! eq. vfc_root
         xv=mole_fraction(t%Yv,om)
         mu=gas%get_g_from_p_T(p=xv*t%pg,T=t%Tg,y=[1.0_WP,0.0_WP])
         FC=s%Tg*(((t%pg+in%pj)*s%v+s%e-mu)/t%Tg-s%sl)
         G=dm*s%invrC/dt-FC-s%f*t%dTlg
      end block root
   end subroutine end_state

   !> Limit m_l'->0 at dt'=dt: eqs. vfc_evap, vfc_evapTg, vfc_evaproot; F = left minus right side of vfc_evaproot
   subroutine evap_state(s,in,dt,F,t)
      type(vfc_start), intent(in)  :: s
      type(vfc_input), intent(in)  :: in
      real(WP),        intent(in)  :: dt
      real(WP),        intent(out) :: F
      type(vfc_trial), intent(out) :: t
      real(WP) :: mg,x,om,Cv,Rm,Dl,w,k,epsB,xv,mu,FC
      mg=s%mg+s%ml
      x=dt*in%rBv
      t%mg=mg
      t%dm=s%ml
      ! eq. vfc_evap
      om=(s%ma+x*(1.0_WP-in%YvB))/(mg+x)
      t%Yv=1.0_WP
      if (x+s%ma.gt.0.0_WP) t%Yv=(mg-(s%ma-x*in%YvB))/(mg+x)
      t%ma=om*mg
      t%mv=t%Yv*mg
      t%dB=s%ma-t%ma
      Cv=t%mv*gas%cv(1)+t%ma*gas%cv(2)
      Rm=t%mv*gas%R(1)+t%ma*gas%R(2)
      epsB=in%hB-s%ev+s%ea
      Dl=in%rBl+s%Ah
      w=0.0_WP
      k=0.0_WP
      if (Dl.gt.0.0_WP) then
         w=in%rBl/Dl
         k=in%rBl*s%Ah/Dl
      end if
      ! eq. vfc_evapTg
      t%Tg=s%Tg+(dt*in%rBg*(in%TBg-s%Tg)+dt*k*(in%TBl-s%Tg)+epsB*t%dB+(w*s%lam+s%e+in%pj*s%v-s%ev)*s%ml)/(Cv+dt*(in%rBg+k))
      if (t%Tg.le.0.0_WP) then
         F=big
         return
      end if
      t%Vg=s%Vl+s%Vg
      t%pg=Rm*t%Tg/t%Vg
      t%dTlg=0.0_WP
      if (Dl.gt.0.0_WP) t%dTlg=(in%rBl*(in%TBl-t%Tg)-s%lam*s%ml/dt)/Dl
      t%Tl=t%Tg+t%dTlg
      ! eq. vfc_evaproot
      xv=mole_fraction(t%Yv,om)
      mu=gas%get_g_from_p_T(p=xv*t%pg,T=t%Tg,y=[1.0_WP,0.0_WP])
      FC=s%Tg*(((t%pg+in%pj)*s%v+s%e-mu)/t%Tg-s%sl)
      if (Dl.gt.0.0_WP) then
         F=s%ml/dt*(s%invrC+s%Tl*s%f**2/Dl)-FC-s%f*w*(in%TBl-t%Tg)
      else if (s%f.gt.0.0_WP) then
         F=big
      else
         F=s%ml/dt*s%invrC-FC
      end if
   end subroutine evap_state

   !> Residuals of the bracketed iterations
   real(WP) function resid(kind,c,x) result(r)
      integer,     intent(in) :: kind
      type(ctx_t), intent(in) :: c
      real(WP),    intent(in) :: x
      type(vfc_trial) :: t
      real(WP) :: mg,xr,om,Y,f,m,FCI,TI,pe,YI,xI
      select case (kind)
      case (RES_W)
         ! Unknown: logarithm of the distance of m_g' from its lower bound
         mg=c%lb+(c%s%mg-c%lb)*exp(x)
         call end_state(c%s,c%in,mg,mg-c%s%mg,c%dt,r,t)
      case (RES_DM)
         call end_state(c%s,c%in,c%s%mg+x,x,c%dt,r,t)
      case (RES_COND)
         call end_state(c%s,c%in,0.0_WP,-c%s%mg,x,r,t)
      case (RES_EVAP)
         call evap_state(c%s,c%in,x,r,t)
      case (RES_CAP)
         ! eqs. vfc_rec, vfc_recsub at m_g'=x, t'=tleft
         xr=c%dt*c%in%rBv
         om=(c%s%ma+xr*(1.0_WP-c%in%YvB))/(x+xr)
         Y=1.0_WP
         if (xr+c%s%ma.gt.0.0_WP) Y=(x-(c%s%ma-xr*c%in%YvB))/(x+xr)
         f=c%in%Hrec*exp(min(c%in%rBv*c%tleft/x,600.0_WP))
         r=Y*x-c%Y0*f
         ! An air condition that reads 0>=0 for every m_g' does not bound it
         if (c%s%ma+xr*(1.0_WP-c%in%YvB).gt.0.0_WP.or.(1.0_WP-c%Y0)*c%in%Hrec.gt.0.0_WP) r=min(r,om*x-(1.0_WP-c%Y0)*f)
      case (RES_FILM)
         ! eqs. cr_FCm, cr_pve, cr_dif, cr_kin at the flux m
         m=x
         FCI=c%FC+c%AUl*c%sig/(c%AUl+c%AUg)*(c%Tl-c%Tg)-c%Tl*c%sig**2/(c%AUl+c%AUg)*m
         TI=c%Tg+(FCI-c%FC)/c%sig
         pe=exp(log(c%pv)+FCI/(gas%R(1)*TI))
         xI=1.0_WP
         if (c%Y.lt.1.0_WP) then
            YI=1.0_WP-(1.0_WP-c%Y)*exp(min(-m/c%kap,600.0_WP))
            xI=0.0_WP
            if (YI.ge.0.0_WP) xI=mole_fraction(YI,1.0_WP-YI)
         end if
         r=m-2.0_WP*c%eps/(2.0_WP-c%eps)*(pe-xI*c%p)/sqrt(2.0_WP*acos(-1.0_WP)*gas%R(1)*c%Tg)
      end select
   end function resid

   !> Brent's bracketed root, relative tolerance 4 epsilon, at most 200 evaluations; ierr=1 on failure
   subroutine brent(kind,c,xa,xb,fxa,fxb,root,ierr)
      integer,     intent(in)  :: kind
      type(ctx_t), intent(in)  :: c
      real(WP),    intent(in)  :: xa,xb,fxa,fxb
      real(WP),    intent(out) :: root
      integer,     intent(out) :: ierr
      real(WP) :: a,b,cc,fa,fb,fc,d,e,tol,xm,p,q,r,s
      logical :: interp
      integer :: it
      a=xa; fa=fxa
      b=xb; fb=fxb
      cc=a; fc=fa
      d=b-a; e=d
      ierr=1
      root=b
      if ((fa.gt.0.0_WP.and.fb.gt.0.0_WP).or.(fa.lt.0.0_WP.and.fb.lt.0.0_WP)) return
      do it=1,200
         if ((fb.gt.0.0_WP.and.fc.gt.0.0_WP).or.(fb.lt.0.0_WP.and.fc.lt.0.0_WP)) then
            cc=a; fc=fa
            d=b-a; e=d
         end if
         if (abs(fc).lt.abs(fb)) then
            a=b; b=cc; cc=a
            fa=fb; fb=fc; fc=fa
         end if
         tol=2.0_WP*epsilon(1.0_WP)*abs(b)+tiny(1.0_WP)
         xm=0.5_WP*(cc-b)
         if (abs(xm).le.tol.or.fb.eq.0.0_WP) then
            ierr=0
            exit
         end if
         interp=abs(e).ge.tol.and.abs(fa).gt.abs(fb).and.max(abs(fa),abs(fc)).lt.Fbis
         if (interp) then
            s=fb/fa
            if (a.eq.cc) then
               p=2.0_WP*xm*s
               q=1.0_WP-s
            else
               q=fa/fc
               r=fb/fc
               p=s*(2.0_WP*xm*q*(q-r)-(b-a)*(r-1.0_WP))
               q=(q-1.0_WP)*(r-1.0_WP)*(s-1.0_WP)
            end if
            if (p.gt.0.0_WP) q=-q
            p=abs(p)
            if (2.0_WP*p.lt.min(3.0_WP*xm*q-abs(tol*q),abs(e*q))) then
               e=d
               d=p/q
            else
               d=xm
               e=d
            end if
         else
            d=xm
            e=d
         end if
         a=b; fa=fb
         if (abs(d).gt.tol) then
            b=b+d
         else
            b=b+sign(tol,xm)
         end if
         fb=resid(kind,c,b)
      end do
      root=b
   end subroutine brent

   !> End-state conditions of the phases present
   logical function end_ok(x,has_l,has_g) result(ok)
      real(WP), intent(in) :: x(7)
      logical,  intent(in) :: has_l,has_g
      real(WP) :: rho,e,mg,y(2),T,p
      ok=.false.
      if (has_l) then
         if (x(1).le.0.0_WP.or.x(3).le.0.0_WP) return
         rho=x(3)/x(1)
         if (.not.(rho.lt.liq%get_rho_max(y=[1.0_WP]))) return
         e=x(2)/x(3)
         T=liq%get_T_from_rho_e(rho=rho,e=e,y=[1.0_WP])
         if (.not.(T.gt.0.0_WP)) return
      end if
      if (has_g) then
         if (x(4).le.0.0_WP.or.x(6).lt.0.0_WP.or.x(7).lt.0.0_WP) return
         mg=x(6)+x(7)
         if (.not.(mg.gt.0.0_WP)) return
         y=[x(6)/mg,x(7)/mg]
         rho=mg/x(4)
         T=gas%get_T_from_rho_e(rho=rho,e=x(5)/mg,y=y)
         if (.not.(T.gt.0.0_WP)) return
         p=gas%get_p_from_rho_T(rho=rho,T=T,y=y)
         if (.not.(p.gt.0.0_WP)) return
      end if
      ok=.true.
   end function end_ok

   !> Acceptance of eq. vfc_condU: a state of the EOS, p_l>p_j, and a vapor seed at (p_l-p_j,T_l) does not grow
   logical function cond_ok(x,pj,pv) result(ok)
      real(WP), intent(in)  :: x(7),pj
      real(WP), intent(out) :: pv
      real(WP) :: rho,e,p,T
      ok=.false.
      pv=0.0_WP
      rho=x(3)/x(1)
      if (.not.(rho.lt.liq%get_rho_max(y=[1.0_WP]))) return
      e=x(2)/x(3)
      p=liq%get_p_from_rho_e(rho=rho,e=e,y=[1.0_WP])
      T=liq%get_T_from_rho_e(rho=rho,e=e,y=[1.0_WP])
      pv=p-pj
      if (.not.(T.gt.0.0_WP.and.pv.gt.0.0_WP)) return
      ok=gas%get_g_from_p_T(p=pv,T=T,y=[1.0_WP,0.0_WP]).ge.liq%get_g_from_p_T(p=p,T=T,y=[1.0_WP])
   end function cond_ok

   !> One sub-step of length dt, tleft = time left after it, Y0 = Y_v at the start of the call
   subroutine solve_step(x,in,dt,tleft,Y0,r)
      real(WP),        intent(in)  :: x(7),dt,tleft,Y0
      type(vfc_input), intent(in)  :: in
      type(vfc_sub),   intent(out) :: r
      type(ctx_t)     :: c
      type(vfc_trial) :: t
      real(WP) :: mg0,G0,F,root
      integer  :: ierr
      r%x=x
      r%dtp=dt
      r%outcome=VFC_FAIL
      if (x(1).le.0.0_WP.or.x(3).le.0.0_WP.or.x(4).le.0.0_WP.or.x(6)+x(7).le.0.0_WP) return
      if (in%AUC.le.0.0_WP.or.in%AUl+in%AUg.le.0.0_WP) return
      call start_state(x,in,c%s)
      c%in=in
      c%dt=dt
      c%tleft=tleft
      c%Y0=Y0
      mg0=c%s%mg
      ! (a) G at m_g'=m_g0
      call end_state(c%s,in,mg0,0.0_WP,dt,G0,t)
      if (G0.lt.0.0_WP) then
         ! (b) evaporates at its start: test of complete evaporation at dt'=dt
         if (.not.(in%rBl+c%s%Ah.le.0.0_WP.and.c%s%f.gt.0.0_WP)) then
            call evap_state(c%s,in,dt,F,t)
            if (t%Tg.gt.0.0_WP.and.F.le.0.0_WP) then
               call complete_evap(c,F,r)
               return
            end if
         end if
         evaporation: block
            real(WP) :: lo,flo,h,fh
            integer :: it
            lo=0.0_WP
            flo=G0
            h=1.0e-3_WP*mg0
            do it=1,200
               fh=resid(RES_DM,c,h)
               if (fh.ge.0.0_WP) exit
               lo=h
               flo=fh
               h=4.0_WP*h
            end do
            if (fh.lt.0.0_WP) return
            call brent(RES_DM,c,lo,h,flo,fh,root,ierr)
            if (ierr.ne.0) return
            call end_state(c%s,in,mg0+root,root,dt,F,t)
         end block evaporation
      else
         ! (c) condenses
         c%lb=max(0.0_WP,c%s%ma-dt*in%rBv*in%YvB)
         if (in%Hrec.gt.0.0_WP) then
            receiver: block
               real(WP) :: c0,lo,hi,flo,fhi,mmin,wmin,Gmin
               integer :: it
               ! m_g,min' of eqs. vfc_rec, vfc_recsub
               c0=resid(RES_CAP,c,mg0)
               if (c0.le.0.0_WP) then
                  if (c0.lt.-1.0e-15_WP*mg0) return
                  mmin=mg0
               else
                  hi=mg0
                  fhi=c0
                  mmin=c%lb
                  do it=1,200
                     lo=c%lb+(mg0-c%lb)*0.5_WP**it
                     if (lo.le.c%lb) exit
                     flo=resid(RES_CAP,c,lo)
                     if (flo.lt.0.0_WP) then
                        call brent(RES_CAP,c,lo,hi,flo,fhi,mmin,ierr)
                        if (ierr.ne.0) return
                        exit
                     end if
                     hi=lo
                     fhi=flo
                  end do
               end if
               if (mmin.gt.c%lb) then
                  call end_state(c%s,in,mmin,mmin-mg0,dt,Gmin,t)
                  if (Gmin.ge.0.0_WP) then
                     r%held=.true.
                  else
                     ! Root between m_g,min' and m_g0
                     wmin=log((mmin-c%lb)/(mg0-c%lb))
                     call brent(RES_W,c,wmin,0.0_WP,Gmin,G0,root,ierr)
                     if (ierr.ne.0) return
                     call end_state(c%s,in,c%lb+(mg0-c%lb)*exp(root),c%lb+(mg0-c%lb)*exp(root)-mg0,dt,F,t)
                  end if
               else
                  call solve_log(c,G0,t,ierr)
                  if (ierr.ne.0) return
               end if
            end block receiver
         else
            if (c%lb.le.0.0_WP) then
               call end_state(c%s,in,0.0_WP,-mg0,dt,F,t)
               if (F.ge.0.0_WP) then
                  call complete_cond(c,F,r)
                  return
               end if
            end if
            call solve_log(c,G0,t,ierr)
            if (ierr.ne.0) return
         end if
      end if
      update: block
         real(WP) :: hg,dlt,xn(7)
         r%dUBl=dt*in%rBl*(in%TBl-t%Tl)
         r%dUBg=dt*in%rBg*(in%TBg-t%Tg)
         ! dt*h_g=dUBg+Q_l with Q_l=dUBl-dt*h_l
         hg=r%dUBg+(r%dUBl-t%hl)
         dlt=t%dV-c%s%v*t%dm
         ! eq. vfc_update
         xn(1)=c%s%Vl+dlt
         xn(2)=c%s%Ul-c%s%pl*t%dV+t%hl-c%s%e*t%dm
         xn(3)=c%s%ml-t%dm
         xn(4)=c%s%Vg-dlt
         xn(5)=c%s%Ug+(c%s%pl-in%pj)*t%dV+hg+(c%s%e+in%pj*c%s%v)*t%dm+in%hB*t%dB
         xn(6)=c%s%mv+t%dm+t%dB
         xn(7)=c%s%ma-t%dB
         if (.not.end_ok(xn,.true.,.true.)) return
         r%x=xn
      end block update
      r%outcome=VFC_BOTH
      r%dmBv=t%dB
      r%Tl=t%Tl
      r%Tg=t%Tg
      r%pg=t%pg
      r%mg=t%mg
      r%Yv=t%Yv
      r%dm=t%dm
      r%dB=t%dB
   end subroutine solve_step

   !> Root on the logarithm of the distance of m_g' from its lower bound, G0>=0 at m_g0
   subroutine solve_log(c,G0,t,ierr)
      type(ctx_t),     intent(in)  :: c
      real(WP),        intent(in)  :: G0
      type(vfc_trial), intent(out) :: t
      integer,         intent(out) :: ierr
      real(WP) :: w0,f0,root,mg,G
      ierr=1
      w0=-1.0_WP
      f0=resid(RES_W,c,w0)
      do while (f0.gt.0.0_WP.and.w0.gt.-1000.0_WP)
         w0=2.0_WP*w0
         f0=resid(RES_W,c,w0)
      end do
      if (f0.gt.0.0_WP) return
      call brent(RES_W,c,w0,0.0_WP,f0,G0,root,ierr)
      if (ierr.ne.0) return
      mg=c%lb+(c%s%mg-c%lb)*exp(root)
      call end_state(c%s,c%in,mg,mg-c%s%mg,c%dt,G,t)
   end subroutine solve_log

   !> Gas vanishes within the sub-step: eqs. vfc_cond, vfc_condY, vfc_condU; Gdt = G(m_g'=0) at dt
   subroutine complete_cond(c,Gdt,r)
      type(ctx_t),   intent(in)    :: c
      real(WP),      intent(in)    :: Gdt
      type(vfc_sub), intent(inout) :: r
      type(vfc_trial) :: t
      real(WP) :: tlo,dtp,G,xn(7)
      integer  :: ierr
      tlo=0.0_WP
      if (c%s%ma.gt.0.0_WP) tlo=c%s%ma/(c%in%rBv*c%in%YvB)
      ! The left side is the smaller one at the lower end of dt'
      call brent(RES_COND,c,tlo,c%dt,-big,Gdt,dtp,ierr)
      if (ierr.ne.0) return
      call end_state(c%s,c%in,0.0_WP,-c%s%mg,dtp,G,t)
      r%dtp=dtp
      r%dUBl=dtp*c%in%rBl*(c%in%TBl-t%Tl)
      r%dUBg=dtp*c%in%rBg*(c%in%TBg-t%Tg)
      r%dmBv=c%s%ma
      ! eq. vfc_condU
      xn=0.0_WP
      xn(1)=c%s%Vl+c%s%Vg
      xn(3)=c%s%ml+c%s%mg
      xn(2)=c%s%Ul+c%s%Ug-c%in%pj*c%s%Vg+r%dUBl+r%dUBg+c%in%hB*c%s%ma
      r%Tl=t%Tl
      r%Tg=t%Tg
      r%pg=t%pg
      r%mg=0.0_WP
      r%Yv=t%Yv
      r%dm=-c%s%mg
      r%dB=c%s%ma
      if (.not.cond_ok(xn,c%in%pj,r%pl_cond)) then
         r%outcome=VFC_REFUSED
         return
      end if
      r%x=xn
      r%outcome=VFC_COND
   end subroutine complete_cond

   !> Liquid used up within the sub-step: eqs. vfc_evaproot, vfc_evapU; Fdt = residual at dt'=dt (<=0)
   subroutine complete_evap(c,Fdt,r)
      type(ctx_t),   intent(in)    :: c
      real(WP),      intent(in)    :: Fdt
      type(vfc_sub), intent(inout) :: r
      type(vfc_trial) :: t
      real(WP) :: lo,hi,flo,fhi,dtp,F,xn(7)
      integer  :: ierr,it
      ! Halve from dt until the left side is larger or T_g'<=0, then bracketed
      lo=c%dt
      flo=Fdt
      hi=lo
      fhi=flo
      do it=1,1000
         if (flo.gt.0.0_WP) exit
         hi=lo
         fhi=flo
         lo=0.5_WP*lo
         flo=resid(RES_EVAP,c,lo)
      end do
      if (flo.le.0.0_WP) return
      call brent(RES_EVAP,c,lo,hi,flo,fhi,dtp,ierr)
      if (ierr.ne.0) return
      call evap_state(c%s,c%in,dtp,F,t)
      r%dtp=dtp
      r%dUBl=dtp*c%in%rBl*(c%in%TBl-t%Tl)
      r%dUBg=dtp*c%in%rBg*(c%in%TBg-t%Tg)
      r%dmBv=t%dB
      ! eq. vfc_evapU
      xn=0.0_WP
      xn(4)=c%s%Vl+c%s%Vg
      xn(5)=c%s%Ul+c%s%Ug+c%in%pj*c%s%Vl+r%dUBl+r%dUBg+c%in%hB*t%dB
      xn(6)=c%s%mv+c%s%ml+t%dB
      xn(7)=c%s%ma-t%dB
      if (.not.end_ok(xn,.false.,.true.)) return
      r%x=xn
      r%Tl=t%Tl
      r%Tg=t%Tg
      r%pg=t%pg
      r%mg=t%mg
      r%Yv=t%Yv
      r%dm=t%dm
      r%dB=t%dB
      r%outcome=VFC_EVAP
   end subroutine complete_evap

   !> Rest of the step of a pure liquid, eq. vfc_condT
   subroutine cond_rest(x,in,trest,dUBl)
      real(WP),        intent(inout) :: x(7)
      type(vfc_input), intent(in)    :: in
      real(WP),        intent(in)    :: trest
      real(WP),        intent(inout) :: dUBl
      real(WP) :: Cl,T,xr,Tn
      Cl=x(3)*liq%cv
      T=liq%get_T_from_rho_e(rho=x(3)/x(1),e=x(2)/x(3),y=[1.0_WP])
      xr=trest*in%rBl/Cl
      Tn=(T+xr*in%TBl)/(1.0_WP+xr)
      x(2)=x(2)+Cl*(Tn-T)
      dUBl=dUBl+Cl*(Tn-T)
   end subroutine cond_rest

   !> Rest of the step of a pure gas, eq. vfc_evapT
   subroutine evap_rest(x,in,trest,dUBg,dmBv)
      real(WP),        intent(inout) :: x(7)
      type(vfc_input), intent(in)    :: in
      real(WP),        intent(in)    :: trest
      real(WP),        intent(inout) :: dUBg,dmBv
      real(WP) :: mg,Y,Yn,rho,T,p,hk(2),epsB,xr,bg,dB,Cv,Tn,dU
      mg=x(6)+x(7)
      Y=x(6)/mg
      rho=mg/x(4)
      T=gas%get_T_from_rho_e(rho=rho,e=x(5)/mg,y=[Y,1.0_WP-Y])
      p=gas%get_p_from_rho_T(rho=rho,T=T,y=[Y,1.0_WP-Y])
      call gas%get_hk_from_p_T(p=p,T=T,y=[Y,1.0_WP-Y],hk=hk)
      epsB=in%hB-(hk(1)-gas%R(1)*T)+(hk(2)-gas%R(2)*T)
      xr=trest*in%rBv
      bg=trest*in%rBg
      Yn=(mg*Y+xr*in%YvB)/(mg+xr)
      dB=mg*(Yn-Y)
      Cv=mg*gas%get_cv_from_rho_T(rho=rho,T=T,y=[Yn,1.0_WP-Yn])
      Tn=T+(bg*(in%TBg-T)+epsB*dB)/(Cv+bg)
      dU=bg*(in%TBg-Tn)
      x(5)=x(5)+dU+in%hB*dB
      x(6)=x(6)+dB
      x(7)=x(7)-dB
      dUBg=dUBg+dU
      dmBv=dmBv+dB
   end subroutine evap_rest

   !> F_M=0 restored by NGA2's mechanical relaxation
   subroutine restore(x,pj,ierr)
      real(WP), intent(inout) :: x(7)
      real(WP), intent(in)    :: pj
      integer,  intent(out)   :: ierr
      real(WP) :: V,VF,Q(8)
      V=x(1)+x(4)
      VF=x(1)/V
      Q=0.0_WP
      Q(1)=x(3)/V
      Q(2)=(x(6)+x(7))/V
      Q(3)=x(2)/V
      Q(4)=x(5)/V
      Q(8)=x(6)/V
      call mech%relax_M(VF=VF,Q=Q,Pjump=pj,ierr=ierr)
      if (ierr.ne.RELAX_OK) return
      x(1)=VF*V
      x(4)=(1.0_WP-VF)*V
      x(2)=Q(3)*V
      x(5)=Q(4)*V
   end subroutine restore

   !> N_sub equal sub-steps; a refused complete condensation doubles N_sub, at most 16 times the input
   subroutine vfc_step(x,in,dt,N_sub,restore_M,out)
      real(WP),         intent(in)  :: x(7),dt
      type(vfc_input),  intent(in)  :: in
      integer,          intent(in)  :: N_sub
      logical,          intent(in)  :: restore_M
      type(vfc_output), intent(out) :: out
      type(vfc_sub) :: r
      real(WP) :: y(7),Y0,h,trest
      integer  :: N,i,ierr
      logical  :: failed,refused
      N=N_sub
      attempt: do
         out=vfc_output()
         out%nsub=N
         out%dtp=dt
         y=x
         failed=.false.
         refused=.false.
         Y0=x(6)/(x(6)+x(7))
         h=dt/real(N,WP)
         if (restore_M) then
            call restore(y,in%pj,ierr)
            failed=ierr.ne.RELAX_OK
         end if
         if (.not.failed) then
            substeps: do i=1,N
               call solve_step(y,in,h,h*real(N-i,WP),Y0,r)
               if (r%outcome.eq.VFC_FAIL) then
                  failed=.true.
                  exit substeps
               end if
               if (r%outcome.eq.VFC_REFUSED) then
                  refused=.true.
                  out%pl_cond=r%pl_cond
                  exit substeps
               end if
               y=r%x
               out%outcome=r%outcome
               if (r%held) out%nheld=out%nheld+1
               out%dUBl=out%dUBl+r%dUBl
               out%dUBg=out%dUBg+r%dUBg
               out%dmBv=out%dmBv+r%dmBv
               out%Tl=r%Tl
               out%Tg=r%Tg
               out%pg=r%pg
               out%mg=r%mg
               out%Yv=r%Yv
               out%dm=r%dm
               out%dB=r%dB
               out%pl_cond=r%pl_cond
               if (r%outcome.ne.VFC_BOTH) then
                  out%dtp=h*real(i-1,WP)+r%dtp
                  ! Time left of the whole step
                  trest=h*real(N-i,WP)+(h-r%dtp)
                  if (r%outcome.eq.VFC_COND) call cond_rest(y,in,trest,out%dUBl)
                  if (r%outcome.eq.VFC_EVAP) call evap_rest(y,in,trest,out%dUBg,out%dmBv)
                  exit substeps
               end if
               if (restore_M) then
                  call restore(y,in%pj,ierr)
                  if (ierr.ne.RELAX_OK) then
                     failed=.true.
                     exit substeps
                  end if
               end if
            end do substeps
         end if
         if (refused.and.2*N.le.16*N_sub) then
            N=2*N
            cycle attempt
         end if
         exit attempt
      end do attempt
      if (failed.or.refused) then
         ! Start state returned
         out%outcome=VFC_FAIL
         out%x=x
         out%nheld=0
         out%dUBl=0.0_WP
         out%dUBg=0.0_WP
         out%dmBv=0.0_WP
      else
         out%x=y
      end if
   end subroutine vfc_step

   !> Receiver cap: beta_v (vf_beta), eqs. vfc_FCI0, vfc_reccap
   real(WP) function rec_cap(x,in,dt,HFrec,no_condlim,chi,beta) result(Hrec)
      real(WP),        intent(in)            :: x(7),dt,HFrec
      type(vfc_input), intent(in)            :: in
      logical,         intent(in),  optional :: no_condlim
      real(WP),        intent(out), optional :: chi,beta
      type(vfc_start) :: s
      real(WP) :: bv,FCI0,arg,ch
      logical :: skip
      call start_state(x,in,s)
      bv=exp(-in%rBv*dt/s%mg)
      ! eq. vfc_FCI0 with F_C=h_l-T_g*s_l-mu_v
      FCI0=(s%e+s%pl*s%v-s%Tg*s%sl-s%muv)+s%f*(s%Tl-s%Tg)
      arg=FCI0/(gas%R(1)*s%Tg)
      ch=1.0_WP
      if (arg.lt.0.0_WP) ch=exp(arg)
      Hrec=min(HFrec,bv*s%mg*ch)
      skip=.false.
      if (present(no_condlim)) skip=no_condlim
      ! eq. vfc_condlim taken as a sharp test (lead's choice)
      if (.not.skip.and.s%Vg/(s%Vl+s%Vg).le.(s%pl-in%pj)/s%Ks) Hrec=0.0_WP
      if (present(chi)) chi=ch
      if (present(beta)) beta=bv
   end function rec_cap

   !> Film-state quantities of chemical_rate.tex with p_l=p_g
   subroutine film_ctx(Tl,Tg,Yv,pg,AUl,AUg,kap,eps,c,F0)
      real(WP),    intent(in)  :: Tl,Tg,Yv,pg,AUl,AUg,kap,eps
      type(ctx_t), intent(out) :: c
      real(WP),    intent(out) :: F0
      real(WP) :: xv,hl,sl,muv,sbar
      c%Tl=Tl; c%Tg=Tg; c%Y=Yv; c%p=pg
      c%AUl=AUl; c%AUg=AUg; c%kap=kap; c%eps=eps
      xv=mole_fraction(Yv,1.0_WP-Yv)
      c%pv=max(xv*pg,tiny(1.0_WP))
      hl=liq%get_h_from_p_T(p=pg,T=Tl,y=[1.0_WP])
      sl=liq%get_s_from_p_T(p=pg,T=Tl,y=[1.0_WP])
      muv=gas%get_g_from_p_T(p=c%pv,T=Tg,y=[1.0_WP,0.0_WP])
      sbar=gas%get_s_from_p_T(p=c%pv,T=Tg,y=[1.0_WP,0.0_WP])
      c%sig=sbar-sl
      c%FC=hl-Tg*sl-muv
      ! eq. cr_FCm at zero flux
      F0=c%FC+AUl*c%sig/(AUl+AUg)*(Tl-Tg)
   end subroutine film_ctx

   !> F_C,I at zero mass flux
   real(WP) function plane_force(Tl,Tg,Yv,pg,AUl,AUg) result(F0)
      real(WP), intent(in) :: Tl,Tg,Yv,pg,AUl,AUg
      type(ctx_t) :: c
      call film_ctx(Tl,Tg,Yv,pg,AUl,AUg,1.0_WP,1.0_WP,c,F0)
   end function plane_force

   !> Mass flux at the plane, Upsilon_C and T_I: eqs. cr_FCm, cr_pve, cr_dif, cr_kin, cr_UC; series limit at small force
   subroutine get_UC(Tl,Tg,Yv,pg,AUl,AUg,kap,eps,mdot,UC,TI,ierr,force_limit)
      real(WP), intent(in)  :: Tl,Tg,Yv,pg,AUl,AUg,kap,eps
      real(WP), intent(out) :: mdot,UC,TI
      integer,  intent(out) :: ierr
      logical,  intent(in), optional :: force_limit
      type(ctx_t) :: c
      real(WP) :: F0,FCI,mF,lo,hi,T0,xv,Rv
      logical :: limit
      Rv=gas%R(1)
      call film_ctx(Tl,Tg,Yv,pg,AUl,AUg,kap,eps,c,F0)
      limit=abs(F0).le.1.0e-7_WP*Rv*Tg
      if (present(force_limit)) limit=limit.or.force_limit
      ierr=0
      if (limit) then
         ! departure from cr_series: T_I (tex to be corrected)
         T0=Tg+(F0-c%FC)/c%sig
         xv=mole_fraction(Yv,1.0_WP-Yv)
         UC=1.0_WP/(Rv*T0*(sqrt(2.0_WP*acos(-1.0_WP)*Rv*Tg)*(2.0_WP-eps)/(2.0_WP*eps*c%pv)+(1.0_WP-xv)/(kap*Yv)))
         mdot=F0/(1.0_WP/UC+Tl*c%sig**2/(AUl+AUg))
      else
         ! Bracket between zero flux and the flux at which F_C,I=0
         mF=F0*(AUl+AUg)/(Tl*c%sig**2)
         lo=min(0.0_WP,mF)
         hi=max(0.0_WP,mF)
         call brent(RES_FILM,c,lo,hi,resid(RES_FILM,c,lo),resid(RES_FILM,c,hi),mdot,ierr)
      end if
      FCI=F0-Tl*c%sig**2/(AUl+AUg)*mdot
      ! eq. cr_UC
      if (.not.limit) UC=mdot/FCI
      TI=Tg+(FCI-c%FC)/c%sig
   end subroutine get_UC

end module vfc_step_mod
