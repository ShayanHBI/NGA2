!> Secant nu with the Stefan flux vs the Fickian flux: dilute limit, sign, and continuity to the pure-vapor (heat-limited) branch
program stefan_nu
   use precision, only: WP
   use nasg_class, only: nasg
   use igmix_class, only: igmix
   use local_rate_mod, only: lr_init,psat,interface_solve,FICK,STEFAN
   implicit none
   type(nasg), target :: liq
   type(igmix), target :: gas
   real(WP), parameter :: aI=1.0e3_WP,hg=1.0e3_WP,T=300.0_WP
   real(WP) :: Rv,Ra,ps,pg,x,Y,hl,nuF,nuS,FC,TIF,TIS,jF,jS
   real(WP) :: xl(10)=[1.0e-3_WP,1.0e-2_WP,0.1_WP,0.5_WP,0.9_WP,0.99_WP,0.999_WP,0.9999_WP,0.999999_WP,1.0_WP]
   real(WP) :: Sl(5)=[0.2_WP,0.9_WP,0.99_WP,1.1_WP,2.0_WP],grat(2)=[0.5_WP,2.0_WP],hrat(2)=[0.1_WP,10.0_WP]
   real(WP) :: worst,numin
   integer :: i,m,g
   call liq%initialize(gamma=1.187_WP,pinf=7028.0e5_WP,b=6.61e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='water')
   liq%brhomax=1.0_WP
   call gas%initialize(gamma=[1.467_WP,1.4_WP],cv=[955.0_WP,0.467_WP*955.0_WP*0.0180153_WP/(0.02897_WP*0.4_WP)],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP], &
   &                   species_names=['vapor','air  '],name='gas')
   call lr_init(liq,gas)
   Rv=gas%R(1); Ra=gas%R(2); numin=huge(1.0_WP)
   ! Test 1: dilute limit at p_g=1e5 Pa
   print '(a)','Test 1: dilute vapor in air, p_g=1e5 Pa, T=300 K: nu_Stefan/nu_Fick'
   do m=1,2
      hl=hrat(m)*hg
      worst=0.0_WP
      do i=1,5
         pg=1.0e5_WP; ps=psat(pg,T); x=Sl(i)*ps/pg
         call rates(pg,x,hl,FC,nuF,nuS,TIF,TIS)
         print '(a,f5.1,a,f5.2,a,f8.5,a,es11.4,a,es11.4,a,f8.5)','  hl/hg=',hrat(m),' pv/ps=',Sl(i),' x_v=',x,' nuF=',nuF,' nuS=',nuS,' S/F=',nuS/nuF
      end do
   end do
   ! Test 2: fixed gas pressure, composition swept to pure vapor
   print '(a)','Test 2: p_g fixed, x_v -> 1 (last row: pure-vapor branch); T=300 K'
   do g=1,2
      do m=1,2
         hl=hrat(m)*hg
         pg=grat(g)*psat(1.0e5_WP,T)
         print '(a,f4.1,a,es10.3,a,f5.1)','  p_g/p_s=',grat(g),' (p_g=',pg,' Pa)  hl/hg=',hrat(m)
         print '(a)','        x_v      F_C/RvT        nu_Fick        nu_Stefan      S/F       T_I(F)     T_I(S)'
         do i=1,10
            x=xl(i)
            call rates(pg,x,hl,FC,nuF,nuS,TIF,TIS)
            print '(2x,f12.7,es13.4,2es15.6,f10.4,2f11.5)',x,FC/(Rv*T),nuF,nuS,nuS/nuF,TIF,TIS
         end do
         print '(a,es15.6)','     heat-limited nu=a_I*h_S*(T-T_sat(p_g))/(L*F_C) check: ',aI*(hl+hg)*(T-TIS)/(lat(pg,TIS)*FC)
      end do
   end do
   print '(a,es12.4)','min nu over all cases (must be >=0): ',numin
contains
   real(WP) function lat(pl,TI)
      real(WP), intent(in) :: pl,TI
      lat=gas%get_h_from_p_T(1.0e5_WP,TI,[1.0_WP,0.0_WP])-liq%get_h_from_p_T(pl,TI,[1.0_WP])
   end function lat
   subroutine rates(pg_,x_,hl_,FC_,nuF_,nuS_,TIF_,TIS_)
      real(WP), intent(in) :: pg_,x_,hl_
      real(WP), intent(out) :: FC_,nuF_,nuS_,TIF_,TIS_
      real(WP) :: Y_,rho,cg,km,j_
      Y_=x_*Ra/(x_*Ra+(1.0_WP-x_)*Rv)
      rho=gas%get_rho_from_p_T(pg_,T,[Y_,1.0_WP-Y_])
      cg=Y_*gas%cv(1)+(1.0_WP-Y_)*gas%cv(2)
      km=hg/(rho*cg)
      FC_=Rv*T*log(psat(pg_,T)/(x_*pg_))
      call interface_solve(pg_,pg_,T,Y_,rho,hl_+hg,km,FICK,TIF_,j_); nuF_=aI*j_/FC_
      call interface_solve(pg_,pg_,T,Y_,rho,hl_+hg,km,STEFAN,TIS_,j_); nuS_=aI*j_/FC_
      numin=min(numin,nuF_,nuS_)
   end subroutine rates
end program stefan_nu
