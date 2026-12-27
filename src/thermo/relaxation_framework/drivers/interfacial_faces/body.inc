   pure function cf_rphi(n,z) result(f)
      implicit none
      integer,  intent(in) :: n
      real(WP), intent(in) :: z
      real(WP) :: f,t
      integer :: k
      if (abs(z).lt.1.0_WP) then
         t=merge(1.0_WP,0.5_WP,n.eq.1)
         f=t
         do k=1,24
            t=t*z/real(k+n,WP)
            f=f+t
         end do
      else if (n.eq.1) then
         f=(exp(z)-1.0_WP)/z
      else
         f=(exp(z)-1.0_WP-z)/z**2
      end if
   end function cf_rphi

   !> phi_n(z), n=1,2, complex z: series (25 terms) for |z|<1, closed form otherwise
   pure function cf_cphi(n,z) result(f)
      implicit none
      integer,     intent(in) :: n
      complex(WP), intent(in) :: z
      complex(WP) :: f,t
      integer :: k
      if (abs(z).lt.1.0_WP) then
         t=cmplx(merge(1.0_WP,0.5_WP,n.eq.1),0.0_WP,WP)
         f=t
         do k=1,24
            t=t*z/real(k+n,WP)
            f=f+t
         end do
      else if (n.eq.1) then
         f=(exp(z)-1.0_WP)/z
      else
         f=(exp(z)-1.0_WP-z)/z**2
      end if
   end function cf_cphi
   pure subroutine cf_gj(sig,G)
      implicit none
      real(WP),                 intent(in)  :: sig
      real(WP), dimension(0:7), intent(out) :: G
      real(WP) :: t,v,e
      integer :: j,n
      if (sig.le.1.0_WP) then
         do j=0,7
            G(j)=0.0_WP
            t=1.0_WP
            do n=0,29
               G(j)=G(j)+t/real(n+j+1,WP)
               t=t*(-sig)/real(n+1,WP)
            end do
         end do
      else
         v=-expm1(-sig)/sig
         e=exp(-sig)
         G(0)=v
         do j=1,7
            v=(real(j,WP)*v-e)/sig
            G(j)=v
         end do
      end if
   end subroutine cf_gj

   !> Coefficients of I-exp(-M)=c0*I+b0*N and I-phi_1(-M)=c1*I+b1*N for M=sigma*I+N, d2=N11^2+N12*N21 (any sign), det=det M
   pure subroutine cf_coefs(sig,d2,det,c0,b0,c1,b1)
      implicit none
      real(WP), intent(in)  :: sig,d2,det
      real(WP), intent(out) :: c0,b0,c1,b1
      real(WP) :: dl,m1,m2,ch,sh,chm1,e,wr,dmin2,G(0:7)
      complex(WP) :: z
      logical :: realbr,cplxbr
      ! Exponential
      if (d2.gt.1.0_WP) then
         m1=sig+sqrt(d2)
         m2=det/m1
         dl=0.5_WP*(m1-m2)
         b0=(exp(-m2)-exp(-m1))/(2.0_WP*dl)
         c0=-0.5_WP*(expm1(-m1)+expm1(-m2))
      else
         if (d2.ge.0.0_WP) then
            dl=sqrt(d2)
            ch=cosh(dl)
            if (dl.gt.1.0e-4_WP) then
               sh=sinh(dl)/dl
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
            chm1=2.0_WP*sinh(0.5_WP*dl)**2
         else
            wr=sqrt(-d2)
            ch=cos(wr)
            if (wr.gt.1.0e-4_WP) then
               sh=sin(wr)/wr
            else
               sh=1.0_WP+d2/6.0_WP+d2*d2/120.0_WP
            end if
            chm1=-2.0_WP*sin(0.5_WP*wr)**2
         end if
         e=exp(-sig)
         b0=e*sh
         c0=-expm1(-sig)*ch-chm1
      end if
      ! phi_1
      dmin2=(1.0e-3_WP*max(1.0_WP,sig))**2
      realbr=d2.gt.dmin2
      cplxbr=d2.lt.-dmin2
      if (realbr) then
         m1=sig+sqrt(d2)
         m2=det/m1
         dl=0.5_WP*(m1-m2)
         b1=(cf_rphi(1,-m2)-cf_rphi(1,-m1))/(2.0_WP*dl)
         c1=0.5_WP*(m1*cf_rphi(2,-m1)+m2*cf_rphi(2,-m2))
      else if (cplxbr) then
         wr=sqrt(-d2)
         z=cmplx(-sig,-wr,WP)
         b1=-aimag(cf_cphi(1,z))/wr
         c1=real(-z*cf_cphi(2,z),WP)
      else
         call cf_gj(sig,G)
         b1=G(1)+d2*G(3)/6.0_WP+d2**2*G(5)/120.0_WP+d2**3*G(7)/5040.0_WP
         c1=sig*cf_rphi(2,-sig)-(d2*G(2)/2.0_WP+d2**2*G(4)/24.0_WP+d2**3*G(6)/720.0_WP)
      end if
   end subroutine cf_coefs

   !> Unified real 2x2 closed form of the frozen step for I={M}: M=dt*S*L=sigma*I+N, mean and end temperatures from w=T_inf-T0, net heats Q=S^-1(T(dt)-T0);
   !> ST=S^B_TT
   pure subroutine cf_closed2(a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
      implicit none
      real(WP), intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,TBl,TBg,Tl0,Tg0,dt
      real(WP), intent(out) :: Tlm,Tgm,Tl1,Tg1,Ql,Qg
      real(WP) :: M(2,2),N(2,2),sig,det,dL,d2,Tinf(2),w(2),Nw(2),c0,b0,c1,b1,dTl,dTg
      M(1,1)=dt*(a*(rBl+rT)-b*rT); M(1,2)=dt*(-a*rT+b*(rBg+rT))
      M(2,1)=dt*(c*(rBl+rT)-d*rT); M(2,2)=dt*(-c*rT+d*(rBg+rT))
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      dL=rBl*rBg+rT*(rBl+rBg)
      det=dt*dt*detS*dL
      N(1,1)=0.5_WP*(M(1,1)-M(2,2)); N(1,2)=M(1,2); N(2,1)=M(2,1); N(2,2)=-N(1,1)
      d2=N(1,1)**2+M(1,2)*M(2,1)
      if (dL.gt.0.0_WP) then
         Tinf(1)=((rBg+rT)*rBl*TBl+rT*rBg*TBg)/dL
         Tinf(2)=(rT*rBl*TBl+(rBl+rT)*rBg*TBg)/dL
      else if (rT.gt.0.0_WP) then
         Tinf=Tl0
      else
         Tinf(1)=merge(TBl,Tl0,rBl.gt.0.0_WP)
         Tinf(2)=merge(TBg,Tg0,rBg.gt.0.0_WP)
      end if
      w=Tinf-[Tl0,Tg0]
      call cf_coefs(sig,d2,det,c0,b0,c1,b1)
      Nw=matmul(N,w)
      Tlm=Tl0+c1*w(1)+b1*Nw(1)
      Tgm=Tg0+c1*w(2)+b1*Nw(2)
      dTl=c0*w(1)+b0*Nw(1)
      dTg=c0*w(2)+b0*Nw(2)
      Tl1=Tl0+dTl
      Tg1=Tg0+dTg
      Ql=(d*dTl-b*dTg)/detS
      Qg=(-c*dTl+a*dTg)/detS
   end subroutine cf_closed2

   !> Changes X1*q of the end and X2*q of the mean temperatures by heats q received at a constant rate over the step (eq. ii_Phi):
   !> X1=phi_1(-M)*S, X2=phi_2(-M)*S, dX=det X1; M=sigma*I+N as in cf_closed2
   pure subroutine cf_response(a,b,c,d,detS,ST,rT,rBl,rBg,dt,X1,X2,dX)
      implicit none
      real(WP),                 intent(in)  :: a,b,c,d,detS,ST,rT,rBl,rBg,dt
      real(WP), dimension(2,2), intent(out) :: X1,X2
      real(WP),                 intent(out) :: dX
      real(WP) :: S(2,2),N(2,2),NS(2,2),G(0:7),sig,det,d2,m1,m2,dl,wr,p1,p2,q1,q2,f1,g1,f2,g2
      complex(WP) :: z,zp
      S(1,1)=a; S(1,2)=b; S(2,1)=c; S(2,2)=d
      sig=0.5_WP*dt*(a*rBl+d*rBg+rT*ST)
      det=dt*dt*detS*(rBl*rBg+rT*(rBl+rBg))
      N(1,1)=0.5_WP*dt*(a*(rBl+rT)-b*rT+c*rT-d*(rBg+rT)); N(2,2)=-N(1,1)
      N(1,2)=dt*(-a*rT+b*(rBg+rT)); N(2,1)=dt*(c*(rBl+rT)-d*rT)
      d2=N(1,1)**2+N(1,2)*N(2,1)
      ! phi_n(-M)=f_n*I+g_n*N, branches as in cf_coefs
      if (d2.gt.(1.0e-3_WP*max(1.0_WP,sig))**2) then
         m1=sig+sqrt(d2); m2=det/m1
         dl=0.5_WP*(m1-m2)
         p1=cf_rphi(1,-m1); p2=cf_rphi(1,-m2)
         q1=cf_rphi(2,-m1); q2=cf_rphi(2,-m2)
         f1=0.5_WP*(p1+p2); g1=(p1-p2)/(2.0_WP*dl)
         f2=0.5_WP*(q1+q2); g2=(q1-q2)/(2.0_WP*dl)
         dX=p1*p2*detS
      else if (d2.lt.-(1.0e-3_WP*max(1.0_WP,sig))**2) then
         wr=sqrt(-d2)
         z=cmplx(-sig,-wr,WP)
         zp=cf_cphi(1,z); f1=real(zp,WP); g1=aimag(zp)/wr
         dX=(f1**2-d2*g1**2)*detS
         zp=cf_cphi(2,z); f2=real(zp,WP); g2=aimag(zp)/wr
      else
         call cf_gj(sig,G)
         f1=G(0)+d2*G(2)/2.0_WP+d2**2*G(4)/24.0_WP+d2**3*G(6)/720.0_WP
         g1=-(G(1)+d2*G(3)/6.0_WP+d2**2*G(5)/120.0_WP+d2**3*G(7)/5040.0_WP)
         f2=G(0)-G(1)+d2*(G(2)-G(3))/2.0_WP+d2**2*(G(4)-G(5))/24.0_WP+d2**3*(G(6)-G(7))/720.0_WP
         g2=-(G(1)-G(2)+d2*(G(3)-G(4))/6.0_WP+d2**2*(G(5)-G(6))/120.0_WP)
         dX=(f1**2-d2*g1**2)*detS
      end if
      NS=matmul(N,S)
      X1=f1*S+g1*NS
      X2=f2*S+g2*NS
   end subroutine cf_response
