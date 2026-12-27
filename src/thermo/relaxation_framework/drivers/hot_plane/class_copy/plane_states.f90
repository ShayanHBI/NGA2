   !> vfc_end_state with the plane at the end state: heat system with al,alp,Lam of the flux dm/dt, G = the kinetic law at T_I
   subroutine vfc_end_plane(this,c,mg,dm,dt,G,t)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: mg,dm,dt
      real(WP),                          intent(out) :: G
      type(vfc_trial),                   intent(out) :: t
      real(WP) :: bl,bg,Ya,ml,Cvl,Cv,Rm,W,A1,A2,det,epsB,m,al,alp,Lam,b,den,a,ap,xl
      real(WP) :: r1,r2,s1,s2,t01,t02,t03,t11,t12,t13,H0,H1,Kv,P0,dVm,Vm,Pm,Tm,Bv,Dq,yy
      associate (st=>c%st,in=>c%in)
         t%dm=dm
         ml=st%ml-dm
         if (ml.le.0.0_WP) then
            G=big
            return
         end if
         bl=dt*in%rBl
         bg=dt*in%rBg
         call vfc_comp(c,mg,dt,t%Yv,Ya)
         if (.not.c%chem) t%Yv=max(t%Yv,0.0_WP)
         if (c%chem.and.t%Yv.le.0.0_WP) then
            G=-big
            return
         end if
         t%mv=t%Yv*mg
         t%ma=Ya*mg
         t%dB=st%ma-t%ma
         m=dm/dt
         call plane_coefs(this,c,m,al,alp,Lam,b,den)
         if (c%chem.and..not.den.gt.0.0_WP) then
            G=sign(big,dm)
            return
         end if
         a=dt*al
         ap=dt*alp
         temperatures: block
            Cv=t%mv*this%gas%cv(this%indV)+t%ma*this%gas%cv(this%indA)
            Rm=t%mv*this%gas%R(this%indV)+t%ma*this%gas%R(this%indA)
            W=st%Vg+c%v*dm
            Cvl=ml*c%cvl
            epsB=in%hB-c%ev+c%ea
            ! [A1+ap,-a;-ap,A2+a]*[x_l;x_g]=[r1+s1*dV;r2+s2*dV], x_k=T_k'-T_g0
            A1=Cvl+bl
            A2=Cv+bg
            det=A1*A2+a*A1+ap*A2
            r1=Cvl*(st%Tl-st%Tg)+bl*(in%TBl-st%Tg)-Lam*dm
            r2=bg*(in%TBg-st%Tg)+(Lam+c%e+c%pj*c%v-c%ev)*dm+epsB*t%dB
            s1=-c%Gl*st%Tl*c%cvl/c%v
            s2=st%pl-c%pj
            if (det.le.0.0_WP) then
               G=big
               if (r2+s2*W.gt.0.0_WP) G=-big
               return
            end if
            t01=((A2+a)*r1+a*r2)/det
            t02=(ap*r1+(A1+ap)*r2)/det
            t11=((A2+a)*s1+a*s2)/det
            t12=(ap*s1+(A1+ap)*s2)/det
            ! x_l-x_g from its own numerator, ap-a=dt*AUl*m*cp_v/den
            t03=((A2-(ap-a))*r1-(A1+(ap-a))*r2)/det
            t13=((A2-(ap-a))*s1-(A1+(ap-a))*s2)/det
         end block temperatures
         ! Volume and pressure as in vfc_end_state
         volume: block
            H0=Cvl*(t01-(st%Tl-st%Tg))
            H1=Cvl*t11-s1
            Kv=(c%Ks-c%Gl*H1)/(ml*c%v)
            P0=st%pl-c%pj+c%Gl*H0/(ml*c%v)
            if (P0.ge.Kv*W) then
               dVm=W
               Vm=0.0_WP
               Pm=P0-Kv*W
            else
               dVm=P0/Kv
               Vm=W-dVm
               Pm=0.0_WP
            end if
            Tm=st%Tg+t02+t12*dVm
            if (Tm.le.0.0_WP) then
               G=big
               return
            end if
            Bv=Kv*Vm+Pm+Rm*t12
            Dq=sqrt(Bv*Bv+4.0_WP*Kv*Rm*Tm)
            if (Bv.gt.0.0_WP) then
               yy=2.0_WP*Rm*Tm/(Bv+Dq)
            else
               yy=(Dq-Bv)/(2.0_WP*Kv)
            end if
            t%dV=dVm-yy
            t%pg=Pm+Kv*yy
            xl=t01+t11*t%dV
            t%Tl=st%Tg+xl
            t%Tg=st%Tg+t02+t12*t%dV
            t%dTlg=t03+t13*t%dV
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
         t%ok=.true.
         G=0.0_WP
         t%Ql=al*t%dTlg
         if (.not.c%chem) return
         ! Q_l=al*(x_l-x_g)+(alp-al)*x_l+Lam*m
         t%Ql=t%Ql+c%AUl*m*(this%gas%cp(this%indV)*t%Tl+this%gas%q(this%indV)-c%e-(st%pg+c%pj)*c%v)/den
         G=plane_G(this,c,m,b,den,t,Ya)
      end associate
   end subroutine vfc_end_plane

   !> vfc_evap_state with the plane at the end state: limit m_l'->0 at the flux ml/dt
   subroutine vfc_evap_plane(this,c,dt,F,t)
      implicit none
      class(relax_igmix_max_ent_finite), intent(in)  :: this
      type(vfc_ctx),                     intent(in)  :: c
      real(WP),                          intent(in)  :: dt
      real(WP),                          intent(out) :: F
      type(vfc_trial),                   intent(out) :: t
      real(WP) :: mg,Ya,Cv,Rm,Dl,w,k,epsB,m,al,alp,Lam,b,den,xl,xg
      associate (st=>c%st,in=>c%in)
         mg=c%mg+st%ml
         t%dm=st%ml
         call vfc_comp(c,mg,dt,t%Yv,Ya)
         t%mv=t%Yv*mg
         t%ma=Ya*mg
         t%dB=st%ma-t%ma
         Cv=t%mv*this%gas%cv(this%indV)+t%ma*this%gas%cv(this%indA)
         Rm=t%mv*this%gas%R(this%indV)+t%ma*this%gas%R(this%indA)
         epsB=in%hB-c%ev+c%ea
         m=st%ml/dt
         call plane_coefs(this,c,m,al,alp,Lam,b,den)
         if (c%chem.and..not.den.gt.0.0_WP) then
            F=big
            return
         end if
         ! Without liquid heat capacity; Dl=0 only with AUl=0 and rBl=0, then Q_l=0 and x_l=x_g
         Dl=in%rBl+alp
         w=0.0_WP
         k=0.0_WP
         if (Dl.gt.0.0_WP) then
            w=in%rBl/Dl
            k=in%rBl*al/Dl
         end if
         xg=(dt*in%rBg*(in%TBg-st%Tg)+epsB*t%dB+(c%e+c%pj*c%v-c%ev)*st%ml+dt*w*(alp*(in%TBl-st%Tg)+Lam*m))/(Cv+dt*(in%rBg+k))
         xl=xg
         if (Dl.gt.0.0_WP) xl=(in%rBl*(in%TBl-st%Tg)+al*xg-Lam*m)/Dl
         t%Tg=st%Tg+xg
         if (t%Tg.le.0.0_WP) then
            F=big
            return
         end if
         t%pg=Rm*t%Tg/(st%Vl+st%Vg)
         t%Tl=st%Tg+xl
         t%dTlg=xl-xg
         t%Ql=alp*xl-al*xg+Lam*m
         t%ok=.true.
         F=0.0_WP
         if (c%chem) F=plane_G(this,c,m,b,den,t,Ya)
      end associate
   end subroutine vfc_evap_plane

