p='/private/tmp/claude-501/s594638233470/scratchpad/hotclass/relax_igmix_max_ent_finite_class.f90'
s=open(p).read()
def rep(old,new):
    global s
    assert s.count(old)==1,(s.count(old),old)
    s=s.replace(old,new)
def cut(a,b,new):
    global s
    i=s.index(a); j=s.index(b,i)
    s=s[:i]+new+s[j:]
# inputs
rep("""      logical  :: block=.false.                      !< True: use Ah,f,invrC of get_plane instead of AUl,AUg,AUC
      real(WP) :: Ah=0.0_WP,f=0.0_WP,invrC=0.0_WP    !< A*(r_T-r_TC*r_CT/r_C), r_CT/r_C, 1/(A*r_C); invrC=0 is no chemical rate
""","""      logical  :: plane=.false.                      !< True: plane solved at the end state from AUl,AUg,A,kap, AUC unused
      real(WP) :: A=0.0_WP,kap=0.0_WP                !< Interface area per volume, rho_g*D_v/d_v per unit area
""")
rep("""      ! Plane model of get_UpsilonC, per unit area
""","""      ! Plane model of get_UpsilonC and get_plane per unit area; with in%plane, AUl and AUg are per volume
""")
rep("""Tl=0.0_WP,Tg=0.0_WP,dTlg=0.0_WP,pg=0.0_WP,dV=0.0_WP,hl=0.0_WP
""","""Tl=0.0_WP,Tg=0.0_WP,dTlg=0.0_WP,pg=0.0_WP,dV=0.0_WP,hl=0.0_WP
      real(WP) :: Ql=0.0_WP   !< Heat from the liquid to the plane per unit time, in%plane only
""")
# coefficients
cut("         ! Nonlinear plane: the block of get_plane, fixed over the step\n","      end associate\n   end subroutine vfc_coefs","""         ! Plane at the end state: only the conductances are fixed over the step
         if (in%plane) then
            c%AUl=in%AUl; c%AUg=in%AUg; c%kap=in%kap
            c%chem=in%AUl+in%AUg.gt.0.0_WP.and.(in%kap.gt.0.0_WP.or.st%ma.le.0.0_WP)
            c%Ah=0.0_WP; c%f=0.0_WP; c%lam=0.0_WP; c%invrC=0.0_WP
         end if
""")
# accumulate
rep("""      out%dUT=out%dUT+h*c%Ah*t%dTlg+c%lam*t%dm
""","""      if (c%in%plane) then
         out%dUT=out%dUT+h*t%Ql
      else
         out%dUT=out%dUT+h*c%Ah*t%dTlg+c%lam*t%dm
      end if
""")
# evaporation gate
rep("""      logical :: ok
      outcome=FACE_C_FAIL
      dtp=h
      held=.false.""","""      logical :: ok,gate
      outcome=FACE_C_FAIL
      dtp=h
      held=.false.""")
rep("""         if (in%rBl+c%Ah.gt.0.0_WP.or.c%f.le.0.0_WP) then
""","""         gate=in%rBl+c%Ah.gt.0.0_WP.or.c%f.le.0.0_WP
         if (in%plane) gate=in%rBl+in%AUg.gt.0.0_WP.or.in%AUl.le.0.0_WP
         if (gate) then
""")
# end state and evaporated liquid: dispatched to separate routines, so that the present code path compiles as before
rep("""      associate (st=>c%st,in=>c%in)
         t%dm=dm
         ml=st%ml-dm""","""      if (c%in%plane) then
         call vfc_end_plane(this,c,mg,dm,dt,G,t)
         return
      end if
      associate (st=>c%st,in=>c%in)
         t%dm=dm
         ml=st%ml-dm""")
rep("""      real(WP) :: mg,Ya,Cv,Rm,Dl,w,k,epsB,FC
      associate (st=>c%st,in=>c%in)
""","""      real(WP) :: mg,Ya,Cv,Rm,Dl,w,k,epsB,FC
      if (c%in%plane) then
         call vfc_evap_plane(this,c,dt,F,t)
         return
      end if
      associate (st=>c%st,in=>c%in)
""")
rep("""   !> Residuals of the bracketed iterations of the step with C on
""",open('/private/tmp/claude-501/s594638233470/scratchpad/hotclass/plane_states.f90').read()+"""   !> Residuals of the bracketed iterations of the step with C on
""")
# get_plane: heat and flux only
rep("""   !> Nonlinear interface plane per unit area (drivers/hot_plane): flux mdot, temperature TI, liquid heat Ql and the block
   !> Ahp=r_T-r_TC*r_CT/r_C, fp=r_CT/r_C, invrCp=1/r_C (0 without chemical rate); AI0 the force of the plane at zero flux
   subroutine get_plane(this,VF,Q,Pjump,Ul,Ug,kap,ierr,mdot,TI,Ql,Ahp,fp,invrCp,AI0)""","""   !> Plane coefficients of the face step at the flux m per volume: al=AUl*b/den, alp=AUl*(b+m*cp_v)/den, Lam=AUl*(cp_v*Tg+q_v-h0)/den
   subroutine plane_coefs(this,c,m,al,alp,Lam,b,den)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: m
      real(WP),                          intent(out) :: al,alp,Lam,b,den
      real(WP) :: cpv
      al=0.0_WP; alp=0.0_WP; Lam=0.0_WP; b=0.0_WP; den=0.0_WP
      ! Without chemical rate the two phases conduct in series
      if (.not.c%chem) then
         if (c%AUl+c%AUg.gt.0.0_WP) al=c%AUl*c%AUg/(c%AUl+c%AUg)
         alp=al
         return
      end if
      call plane_cond(this,c,m,b,den)
      if (.not.den.gt.0.0_WP) return
      cpv=this%gas%cp(this%indV)
      al=c%AUl*b/den
      alp=c%AUl*(b+m*cpv)/den
      Lam=c%AUl*(cpv*c%st%Tg+this%gas%q(this%indV)-c%e-(c%st%pg+c%pj)*c%v)/den
   end subroutine plane_coefs

   !> Kinetic law at the plane temperature of the end state t of a trial at the flux m per volume, in J/kg, negative if m is too small
   real(WP) function plane_G(this,c,m,b,den,t,Ya) result(G)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in) :: this
      type(vfc_ctx),                     intent(in) :: c
      real(WP),                          intent(in) :: m,b,den,Ya
      type(vfc_trial),                   intent(in) :: t
      real(WP) :: TI,xI,YI,z,arg
      associate (gs=>this%gas,i=>this%indV)
         TI=(c%AUl*t%Tl+b*t%Tg-m*(gs%q(i)-c%e-(c%st%pg+c%pj)*c%v))/den
         if (.not.TI.gt.0.0_WP) then
            G=sign(big,m)
            return
         end if
         ! x_v at Y_I, 1-Y_I=(1-Y_v)*exp(-m/(A*kap))
         xI=1.0_WP
         if (c%kap.gt.0.0_WP.and.Ya.gt.0.0_WP) then
            z=min(-m/(c%in%A*c%kap),500.0_WP)
            YI=t%Yv-Ya*expm1(z)
            xI=0.0_WP
            if (YI.gt.0.0_WP) xI=vfc_xv(this,YI,Ya*exp(z))
         end if
         arg=xI*t%pg+m*sqrt(TI)/(c%in%A*plane_K(this,c))
         if (.not.arg.gt.0.0_WP) then
            G=-big
            return
         end if
         G=gs%R(i)*TI*log(arg)-(TI*(gs%cp(i)*log(TI)+gs%qp(i)-c%st%sl)-(gs%cp(i)*TI+gs%q(i)-c%e-(t%pg+c%pj)*c%v))
      end associate
   end function plane_G

   !> Nonlinear interface plane per unit area at the start state (drivers/hot_plane): flux mdot, temperature TI, liquid heat Ql,
   !> AI0 the force of the plane at zero flux
   subroutine get_plane(this,VF,Q,Pjump,Ul,Ug,kap,ierr,mdot,TI,Ql,AI0)""")
rep("""      real(WP),                          intent(out)   :: mdot,TI,Ql,Ahp,fp,invrCp
""","""      real(WP),                          intent(out)   :: mdot,TI,Ql
""")
rep("""      real(WP) :: VFc,Y0,Rv,T0,A0,m,AI,UC,b,den,ds
      mdot=0.0_WP; TI=0.0_WP; Ql=0.0_WP; Ahp=0.0_WP; fp=0.0_WP; invrCp=0.0_WP
""","""      real(WP) :: VFc,Y0,T0,A0,m,AI,b,den
      mdot=0.0_WP; TI=0.0_WP; Ql=0.0_WP
""")
i=s.index("   subroutine get_plane(this")
j=s.index("      Rv=this%gas%R(this%indV)\n",i)
s=s[:j]+s[j+len("      Rv=this%gas%R(this%indV)\n"):]
rep("""         Ql=Ul*(c%st%Tl-T0)
         Ahp=Ul*Ug/(Ul+Ug)
         return""","""         Ql=Ul*(c%st%Tl-T0)
         return""")
cut("      ! UC=m/A_I, series of the kinetic","   end subroutine get_plane","")
open(p,'w').write(s)
