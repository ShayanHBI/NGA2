!> Chapman-Jouguet evaporation front from a superheated liquid into equilibrium products (cj_evaporation_front.md
!> Sec. 3-5): mixture Crussard curve (eq. 6), Rayleigh line (eq. 4), m_CJ = max m(p) over p<p0 (eq. 7).
module cj_front
   use precision,         only: WP
   use hem_mixture_class, only: hem_mixture
   implicit none
   private

   public :: get_cj,get_cj_downstream

   real(WP), dimension(1), parameter :: y1=[1.0_WP]

contains

   !> CJ front behind which the products are at pressure p2: liquid pressure p0 at temperature T0 with P_CJ(p0,T0)=p2
   !> (ln p0 bisection on (p2,p_s(T0)), P_CJ increasing in p0); m=0 if no superheated liquid state reaches p2
   subroutine get_cj_downstream(hem,T0,p2,p0,m,pcj,Ycj)
      class(hem_mixture), intent(in) :: hem
      real(WP), intent(in) :: T0,p2
      real(WP), intent(out) :: p0,m,pcj,Ycj
      real(WP) :: a,b,c,ps
      integer :: it
      m=0.0_WP; pcj=p2; Ycj=0.0_WP; p0=p2
      if (T0.ge.hem%Tmax.or.T0.le.hem%Tmin.or.p2.le.0.0_WP) return
      ps=hem%psat(T0)
      if (p2.ge.ps) return
      a=log(p2); b=log((1.0_WP-1.0e-9_WP)*ps)
      if (pcj_of(exp(b)).le.p2) return
      do it=1,100
         c=0.5_WP*(a+b)
         if (pcj_of(exp(c)).gt.p2) then; b=c; else; a=c; end if
         if (b-a.lt.1.0e-12_WP) exit
      end do
      p0=exp(b)
      call get_cj(hem,hem%liq%get_rho_from_p_T(p0,T0,y1),hem%liq%get_e_from_p_T(p0,T0,y1),p0,T0,m,pcj,Ycj)
   contains
      real(WP) function pcj_of(pp)
         real(WP), intent(in) :: pp
         real(WP) :: mm,yy
         call get_cj(hem,hem%liq%get_rho_from_p_T(pp,T0,y1),hem%liq%get_e_from_p_T(pp,T0,y1),pp,T0,mm,pcj_of,yy)
         if (mm.le.0.0_WP) pcj_of=pp
      end function pcj_of
   end subroutine get_cj_downstream

   !> CJ mass flux m (kg/m2/s), products pressure pcj and vapor mass fraction Ycj for liquid state 0 (rho0,e0,p0,T0);
   !> m=0 if the liquid is not superheated (p0>=p_s(T0)) or no products exist
   subroutine get_cj(hem,rho0,e0,p0,T0,m,pcj,Ycj)
      class(hem_mixture), intent(in) :: hem
      real(WP), intent(in) :: rho0,e0,p0,T0
      real(WP), intent(out) :: m,pcj,Ycj
      real(WP), parameter :: gr=0.5_WP*(sqrt(5.0_WP)-1.0_WP)
      real(WP) :: v0,a,b,c,d,fc,fd,Yc,Yd
      integer :: it
      m=0.0_WP; pcj=p0; Ycj=0.0_WP
      v0=1.0_WP/rho0
      ! Superheat (Sec. 5, existence)
      if (T0.ge.hem%Tmax.or.T0.le.hem%Tmin.or.p0.ge.hem%psat(T0)) return
      ! Golden-section search of the maximum of m(p) in ln p over (p_s(Tmin),p0) (eq. 7)
      a=log(1.0001_WP*hem%psat(hem%Tmin)); b=log(p0)
      if (a.ge.b) return
      c=b-gr*(b-a); d=a+gr*(b-a)
      fc=mflux(exp(c),Yc); fd=mflux(exp(d),Yd)
      do it=1,200
         if (fc.gt.fd) then
            b=d; d=c; fd=fc; Yd=Yc; c=b-gr*(b-a); fc=mflux(exp(c),Yc)
         else
            a=c; c=d; fc=fd; Yc=Yd; d=a+gr*(b-a); fd=mflux(exp(d),Yd)
         end if
         if (b-a.lt.1.0e-10_WP) exit
      end do
      if (fc.gt.fd) then
         m=fc; pcj=exp(c); Ycj=Yc
      else
         m=fd; pcj=exp(d); Ycj=Yd
      end if
   contains
      !> m(p) on the Crussard curve of state 0 (zero where no products exist or v<=v0)
      real(WP) function mflux(p,Y)
         real(WP), intent(in) :: p
         real(WP), intent(out) :: Y
         real(WP) :: Ts,vl,vv,el,ev,Hl,Hv,v
         mflux=0.0_WP; Y=0.0_WP
         Ts=hem%Tsat(p)
         vl=1.0_WP/hem%liq%get_rho_from_p_T(p,Ts,y1); vv=1.0_WP/hem%vap%get_rho_from_p_T(p,Ts,y1)
         el=hem%liq%get_e_from_p_T(p,Ts,y1);           ev=hem%vap%get_e_from_p_T(p,Ts,y1)
         Hl=el-e0+0.5_WP*(p+p0)*(vl-v0); Hv=ev-e0+0.5_WP*(p+p0)*(vv-v0)
         if (Hv.eq.Hl) return
         Y=-Hl/(Hv-Hl)
         if (Y.lt.0.0_WP) then
            Y=0.0_WP; return
         else if (Y.le.1.0_WP) then
            v=vl+Y*(vv-vl)
         else
            ! Superheated vapor products: Hugoniot (eq. 5) with the vapor EOS, solved in ln v above v_v(p,Ts)
            Y=1.0_WP; v=vapor_hugoniot(p,vv)
            if (v.le.0.0_WP) return
         end if
         if (v.gt.v0.and.p.lt.p0) mflux=sqrt((p0-p)/(v-v0))
      end function mflux
      real(WP) function vapor_hugoniot(p,vlo)
         real(WP), intent(in) :: p,vlo
         real(WP) :: la,lb,lm,ha,hm
         integer :: k
         vapor_hugoniot=-1.0_WP
         la=log(vlo); lb=log(vlo)+20.0_WP
         ha=h(la,p); if (ha*h(lb,p).gt.0.0_WP) return
         do k=1,200
            lm=0.5_WP*(la+lb); hm=h(lm,p)
            if (hm*ha.gt.0.0_WP) then; la=lm; ha=hm; else; lb=lm; end if
         end do
         vapor_hugoniot=exp(0.5_WP*(la+lb))
      end function vapor_hugoniot
      real(WP) function h(lv,p)
         real(WP), intent(in) :: lv,p
         h=hem%vap%get_e_from_p_rho(p,exp(-lv),y1)-e0+0.5_WP*(p+p0)*(exp(lv)-v0)
      end function h
   end subroutine get_cj

end module cj_front
