!> 0D TNP intrinsic branch: liquid stretched at constant volumetric strain rate, ds/dt=K*(eps_dot-dalpha/dt), nucleation rate of the
!> solver class (nag_rate), common wall velocity (inertial, exact at frozen R32 and s), moments; peak tension vs strain rate
program ramp0d
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use relax_igmix_sg_class, only: CAV_CNT
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rm
   real(WP), parameter :: Pi=3.1415926535897932385_WP,T0=293.15_WP,p0=101325.0_WP
   real(WP) :: rho,K,psat,ed,lam,s,smax,t,h,J,mexp,M(0:3),U,R32,v,dR,al,sdum,pl,tpk,npk,scav
   integer :: ie,il,it
   logical :: conv
   call gas%initialize(gamma=[1.37242_WP,1.4_WP],cv=[1237.81_WP,718.0_WP],q=[2.04109e6_WP,0.0_WP],qp=[17025.5_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.12055_WP,pinf=5.1911e8_WP,b=7.43586e-4_WP,cv=3730.32_WP,q=-1.14106e6_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call rm%initialize(liq=liq,gas=gas,indV=1,indA=2); rm%cav_model=CAV_CNT; rm%cav_Vtau=8.65e-17_WP
   rho=liq%get_rho_from_p_T(p=p0,T=T0,y=[1.0_WP])
   K=rho*liq%get_c_from_p_rho(p=p0,rho=rho,y=[1.0_WP])**2
   call rm%get_psat(T0,psat,conv)
   write(*,'(a,3es14.6)') '# rho, K, psat: ',rho,K,psat
   do il=1,2
      lam=0.95_WP; if (il.eq.2) lam=1.0_WP
      rm%cav_lambda=lam; if (allocated(rm%nag_tab)) deallocate(rm%nag_tab)
      scav=psat-rm%get_p_cav(T0)
      do ie=0,24
         ed=10.0_WP**(3.0_WP+0.25_WP*real(ie,WP))
         s=psat-p0; t=0.0_WP; M=0.0_WP; U=0.0_WP; al=0.0_WP; smax=s; tpk=0.0_WP; npk=0.0_WP
         do it=1,20000000
            pl=psat-s
            call rm%nag_rate(T0,pl,M(0),sdum,J,mexp)
            v=sqrt(2.0_WP*max(s,0.0_WP)/(3.0_WP*rho))
            R32=0.0_WP; if (M(2).gt.0.0_WP) R32=M(3)/M(2)
            ! step: tension change <=0.1 %, radius change <=2 %, births resolved
            h=1.0e-3_WP*max(s,1.0e5_WP)/(K*ed)
            if (M(2).gt.0.0_WP) h=min(h,1.0e-3_WP*max(s,1.0e5_WP)/(K*4.0_WP*Pi*M(2)*max(U,v)))
            if (R32.gt.0.0_WP.and.4.0_WP*Pi*M(2)*max(U,v).gt.1.0e-2_WP*ed) h=min(h,0.02_WP*R32/max(U,v))
            call wall(U,s,R32,h,dR)
            call grow(M,J,dR/h,h)
            s=s+K*ed*h-K*(4.0_WP*Pi/3.0_WP*M(3)-al); al=4.0_WP*Pi/3.0_WP*M(3)
            t=t+h
            if (s.gt.smax) then
               smax=s; tpk=t; npk=M(0)
            end if
            if (s.lt.0.5_WP*smax.and.smax.gt.1.0e6_WP) exit
         end do
         write(*,'(a,f6.3,es12.4,3es13.5,es12.4)') 'RAMP ',lam,ed,smax,scav,npk,tpk
      end do
   end do
contains
   !> Common wall velocity over h at frozen R and s: R*dU/dt+1.5*U^2=s/rho (exact); no volume yet: quasi-steady Rayleigh velocity
   subroutine wall(U,s,R,h,dR)
      real(WP), intent(inout) :: U
      real(WP), intent(in) :: s,R,h
      real(WP), intent(out) :: dR
      real(WP) :: k,vv,a,x
      vv=sqrt(2.0_WP*max(s,0.0_WP)/(3.0_WP*rho))
      if (R.le.1.0e-12_WP.or.s.le.0.0_WP) then
         U=vv; dR=U*h; return
      end if
      k=1.5_WP/R
      if (U.lt.vv*(1.0_WP-1.0e-12_WP)) then
         a=atanh(U/vv); x=k*vv*h+a
         dR=(lncosh(x)-lncosh(a))/k; U=vv*tanh(x)
      else
         dR=vv*h; U=vv
      end if
   end subroutine wall
   real(WP) function lncosh(y)
      real(WP), intent(in) :: y
      lncosh=abs(y)+log(1.0_WP+exp(-2.0_WP*abs(y)))-log(2.0_WP)
   end function lncosh
   !> Moments after h of bubbles growing at v plus nuclei born at rate J from R=0
   subroutine grow(A,J,v,h)
      real(WP), dimension(0:3), intent(inout) :: A
      real(WP), intent(in) :: J,v,h
      real(WP), dimension(0:3) :: A0
      A0=A
      A(0)=A0(0)+J*h
      A(1)=A0(1)+v*h*A0(0)+v*J*h**2/2.0_WP
      A(2)=A0(2)+2.0_WP*v*h*A0(1)+(v*h)**2*A0(0)+v**2*J*h**3/3.0_WP
      A(3)=A0(3)+3.0_WP*v*h*A0(2)+3.0_WP*(v*h)**2*A0(1)+(v*h)**3*A0(0)+v**3*J*h**4/4.0_WP
   end subroutine grow
end program ramp0d
