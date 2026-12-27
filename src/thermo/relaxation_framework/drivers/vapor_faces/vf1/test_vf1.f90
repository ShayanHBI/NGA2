program test_vf1
   use precision, only: WP
   use igmix_class, only: igmix
   implicit none
   type(igmix) :: gas
   real(WP), parameter :: V=1.0e-9_WP
   integer, parameter :: N=10000
   real(WP) :: Rk(2)
   integer :: ir

   call gas%initialize(gamma=[1.3115622_WP,1.4_WP],cv=[1482.33_WP,717.5_WP],q=[3.2656e6_WP,0.0_WP],qp=[4045.78_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   Rk=gas%R
   write(*,'(a)') 'vf1 verification: igmix, V=1e-9 m3, N=10000 states per case, fixed default RNG seed'
   write(*,'(a)') 'Yv sampling: 50% log-uniform in [1e-4,0.1], 50% uniform in [0.1,0.99]'
   call check1(1.0e-5_WP)
   call check1(1.0e-6_WP)
   call check1(1.0e-7_WP)
   call check2(1)
   call check2(2)
   call check2(3)

contains

   real(WP) function rnd(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: u
      call random_number(u)
      rnd=a+(b-a)*u
   end function rnd

   real(WP) function rndY()
      real(WP) :: u
      call random_number(u)
      if (u.lt.0.5_WP) then
         rndY=10.0_WP**rnd(-4.0_WP,-1.0_WP)
      else
         rndY=rnd(0.1_WP,0.99_WP)
      end if
   end function rndY

   ! Parcel state from masses, energy, volume
   subroutine pstate(mv,ma,U,Vp,T,p,Y)
      real(WP), intent(in) :: mv,ma,U,Vp
      real(WP), intent(out) :: T,p,Y
      real(WP) :: m,rho,e,yy(2)
      m=mv+ma; rho=m/Vp; e=U/m; yy=[mv/m,ma/m]
      T=gas%get_T_from_rho_e(rho,e,yy)
      p=gas%get_p_from_rho_e(rho,e,yy)
      Y=yy(1)
   end subroutine pstate

   real(WP) function pentropy(mv,ma,U,Vp)
      real(WP), intent(in) :: mv,ma,U,Vp
      real(WP) :: T,p,Y
      call pstate(mv,ma,U,Vp,T,p,Y)
      pentropy=(mv+ma)*gas%get_s_from_p_T(p,T,[Y,1.0_WP-Y])
   end function pentropy

   subroutine check1(dr)
      real(WP), intent(in) :: dr
      integer :: i
      real(WP) :: p,T,Yv,Tf,y(2),rho,m,mv,ma,U,e,hk(2),hB,ev,ea,Cvg,Gam,del
      real(WP) :: Tp,Tm,pp,pm,Yp,Ym,dT_fd,dp_fd,dY_fd,dT_ex,dp_ex,dY_ex
      real(WP) :: eT,ep,eY,mT,mp,mY,mdev,yerr,derr,dd,Yn,mn
      integer :: j
      eT=0; ep=0; eY=0; mdev=0; yerr=0
      do i=1,N
         p=rnd(5.0e4_WP,5.0e5_WP); T=rnd(280.0_WP,400.0_WP); Yv=rndY()
         y=[Yv,1.0_WP-Yv]
         rho=gas%get_rho_from_p_T(p,T,y); m=rho*V; mv=Yv*m; ma=m-mv
         e=gas%get_e_from_p_T(p,T,y); U=m*e
         Tf=T+rnd(-20.0_WP,20.0_WP)
         call gas%get_hk_from_p_T(p,Tf,y,hk); hB=hk(1)-hk(2)
         call gas%get_hk_from_p_T(p,T,y,hk)
         ev=hk(1)-Rk(1)*T; ea=hk(2)-Rk(2)*T
         Cvg=m*gas%get_cv_from_rho_e(rho,e,y)
         Gam=gas%get_gruneisen_from_rho_e(rho,e,y)
         del=dr*m
         call pstate(mv+del,ma-del,U+hB*del,V,Tp,pp,Yp)
         call pstate(mv-del,ma+del,U-hB*del,V,Tm,pm,Ym)
         dT_fd=(Tp-Tm)/(2*del); dp_fd=(pp-pm)/(2*del); dY_fd=(Yp-Ym)/(2*del)
         dT_ex=(hB-ev+ea)/Cvg
         dp_ex=((Rk(1)-Rk(2))*T+Gam*(hB-ev+ea))/V
         dY_ex=1.0_WP/m
         eT=max(eT,abs(dT_fd-dT_ex)/abs(dT_ex)); ep=max(ep,abs(dp_fd-dp_ex)/abs(dp_ex)); eY=max(eY,abs(dY_fd-dY_ex)/abs(dY_ex))
         ! finite swap exactness for several delta up to 0.5*min(mv,ma)
         do j=1,5
            dd=0.5_WP*min(mv,ma)*real(j,WP)/5.0_WP
            if (mod(i,2).eq.0) dd=-dd
            mn=(mv+dd)+(ma-dd)
            Yn=(mv+dd)/mn
            mdev=max(mdev,abs(mn-m)/m)
            yerr=max(yerr,abs(Yn-(Yv+dd/m))/max(Yv,1.0e-30_WP))
         end do
      end do
      write(*,'(a,es8.1,a,3es11.3,a,2es11.3)') 'CHECK1 rel step dr=',dr,'  max rel err dT,dp,dY =',eT,ep,eY,'  | finite swap: max|m-m0|/m0, max|Yv-(Yv0+d/m)|/Yv0 =',mdev,yerr
   end subroutine check1

   ! Partial specific Gibbs energy by central FD of G=m*g(p,T,y) wrt m_k at fixed p,T
   subroutine pgibbs(p,T,mv,ma,gk)
      real(WP), intent(in) :: p,T,mv,ma
      real(WP), intent(out) :: gk(2)
      real(WP) :: h,Gp,Gm,m
      h=1.0e-3_WP*mv; m=mv+ma
      Gp=(m+h)*gas%get_g_from_p_T(p,T,[(mv+h)/(m+h),ma/(m+h)])
      Gm=(m-h)*gas%get_g_from_p_T(p,T,[(mv-h)/(m-h),ma/(m-h)])
      gk(1)=(Gp-Gm)/(2*h)
      h=1.0e-3_WP*ma
      Gp=(m+h)*gas%get_g_from_p_T(p,T,[mv/(m+h),(ma+h)/(m+h)])
      Gm=(m-h)*gas%get_g_from_p_T(p,T,[mv/(m-h),(ma-h)/(m-h)])
      gk(2)=(Gp-Gm)/(2*h)
   end subroutine pgibbs

   ! total entropy change of cell+reservoir for signed delta
   real(WP) function dStot(c,r,hB,del)
      real(WP), intent(in) :: c(3),r(3),hB,del   ! (mv,ma,U) cell and reservoir
      dStot=pentropy(c(1)+del,c(2)-del,c(3)+hB*del,V)-pentropy(c(1),c(2),c(3),V) &
      &    +pentropy(r(1)-del,r(2)+del,r(3)-hB*del,1.0e6_WP*V)-pentropy(r(1),r(2),r(3),1.0e6_WP*V)
   end function dStot

   subroutine check2(icase)
      integer, intent(in) :: icase
      integer :: i,iset,nneg,nneg2,nnegc,nnegf,nsgn,nbig,nused
      real(WP) :: p,T,Yv,p0,T0,Yv0,y(2),y0(2),rho,m,mv,ma,U,rho0,m0,mv0,ma0,U0,hk(2),hB,Tf
      real(WP) :: gc(2),gr(2),sgn,del,del2,sig_f,sig_c,scale,dY,mnorm,errs,errr,errr_big,erra
      real(WP) :: c(3),r(3)
      character(len=60) :: lbl
      select case (icase)
      case (1); lbl='(a) T0=T, p0=p'
      case (2); lbl='(b) T0=T+dT, dT in [-30,30] K, p0=p'
      case (3); lbl='(c) p0=p(1+dp), dp in [-0.05,0.05], T0=T'
      end select
      do iset=1,2
         if (iset.eq.2.and.icase.eq.1) cycle
         nneg=0; nneg2=0; nnegc=0; nnegf=0; nsgn=0; nbig=0; nused=0
         mnorm=huge(1.0_WP); errs=0; errr=0; errr_big=0; erra=0
         do i=1,N
            p=rnd(5.0e4_WP,5.0e5_WP); T=rnd(280.0_WP,400.0_WP); Yv=rndY()
            T0=T; p0=p
            if (icase.eq.2) T0=T+rnd(-30.0_WP,30.0_WP)
            if (icase.eq.3) p0=p*(1.0_WP+rnd(-0.05_WP,0.05_WP))
            if (iset.eq.1) then
               Yv0=rndY()
               if (Yv0.eq.Yv) cycle
            else
               dY=10.0_WP**rnd(-6.0_WP,-3.0_WP)
               if (rnd(0.0_WP,1.0_WP).lt.0.5_WP) dY=-dY
               Yv0=Yv+dY
               if (Yv0.lt.1.0e-4_WP.or.Yv0.gt.0.99_WP) cycle
            end if
            nused=nused+1
            y=[Yv,1.0_WP-Yv]; y0=[Yv0,1.0_WP-Yv0]
            rho=gas%get_rho_from_p_T(p,T,y); m=rho*V; mv=Yv*m; ma=m-mv; U=m*gas%get_e_from_p_T(p,T,y)
            rho0=gas%get_rho_from_p_T(p0,T0,y0); m0=rho0*1.0e6_WP*V; mv0=Yv0*m0; ma0=m0-mv0; U0=m0*gas%get_e_from_p_T(p0,T0,y0)
            c=[mv,ma,U]; r=[mv0,ma0,U0]
            Tf=0.5_WP*(T+T0)
            call gas%get_hk_from_p_T(p,Tf,y,hk); hB=hk(1)-hk(2)
            call pgibbs(p,T,mv,ma,gc); call pgibbs(p0,T0,mv0,ma0,gr)
            sgn=sign(1.0_WP,Yv0-Yv)
            del =min(1.0e-3_WP*m,0.05_WP*min(mv,ma))
            del2=min(1.0e-5_WP*m,0.05_WP*min(mv,ma))
            sig_f=sgn*((gr(1)-gr(2)-hB)/T0-(gc(1)-gc(2)-hB)/T)
            scale=abs((gr(1)-gr(2)-hB)/T0)+abs((gc(1)-gc(2)-hB)/T)
            sig_c=(4.0_WP*(dStot(c,r,hB,del)-dStot(c,r,hB,-del))/(2*del) &
            &     -(dStot(c,r,hB,2*del)-dStot(c,r,hB,-2*del))/(4*del))/3.0_WP*sgn
            if (dStot(c,r,hB,sgn*del).lt.0.0_WP) nneg=nneg+1
            if (dStot(c,r,hB,sgn*del2).lt.0.0_WP) nneg2=nneg2+1
            if (sig_c.lt.0.0_WP) nnegc=nnegc+1
            if (sig_f.lt.0.0_WP) nnegf=nnegf+1
            if (abs(sig_f).gt.1.0e-3_WP*scale) then
               if (sig_c*sig_f.lt.0.0_WP) nsgn=nsgn+1
            end if
            errs=max(errs,abs(sig_c-sig_f)/scale)
            errr=max(errr,abs(sig_c-sig_f)/abs(sig_f))
            if (iset.eq.1.and.abs(Yv0-Yv).gt.0.05_WP) errr_big=max(errr_big,abs(sig_c-sig_f)/abs(sig_f))
            mnorm=min(mnorm,dStot(c,r,hB,sgn*del2)/(del2*abs(Yv0-Yv)))
         end do
         if (iset.eq.1) then
            write(*,'(a,a)') 'CHECK2 ',trim(lbl)
            write(*,'(a,i0,a)') '   draws used = ',nused,' (delta=min(1e-3*m,0.05*min(mv,ma)); delta2=min(1e-5*m,..); Gibbs FD step 1e-3*m_k; sigma_num = Richardson-extrapolated central dStot/d(delta) times sgn)'
         else
            write(*,'(a,a,a,i0,a)') '   SMALL |dY| in [1e-6,1e-3] set, ',trim(lbl),'  draws used = ',nused,' (same delta rules)'
         end if
         write(*,'(a,es10.3,a,es10.3,a,es10.3)') '   |sig_num-sig_f|/(|res term|+|cell term|) max =',errs,' ; plain rel err max =',errr,' ; plain rel err max for |dY|>0.05 =',errr_big
         write(*,'(a,i0,a,i0,a,i0,a,i0)') '   count dS_tot<0: one-sided delta =',nneg,', delta2 =',nneg2,' ; sigma_num<0 =',nnegc,' ; sigma_formula<0 =',nnegf
         write(*,'(a,i0,a,es10.3)') '   sign mismatches (|sig_f|>1e-3*scale) = ',nsgn,' ; min dS_tot(delta2)/(delta2*|dY|) =',mnorm
      end do
   end subroutine check2

end program test_vf1
