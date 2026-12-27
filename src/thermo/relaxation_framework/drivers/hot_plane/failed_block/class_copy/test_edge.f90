!> Edge states of get_plane at 350 K, 1 bar, and face_rec_cap_C with FCplane
program test_edge
   use precision, only: WP
   use eos_mod
   implicit none
   real(WP), parameter :: d=2.5e-5_WP,p=1.0e5_WP
   real(WP) :: Ul,Ug,kap,Tl,v,e,hl,sl,pv,x,Yeq
   call eos_init()
   Ul=0.65_WP/d; Ug=0.03_WP/d; kap=3.0e-5_WP/d
   Tl=350.0_WP
   v=(Gl-1.0_WP)*CvL*Tl/(p+Pinf)+Bl; e=(p+Gl*Pinf)/(Gl-1.0_WP)*(v-Bl)+qliq
   hl=e+p*v; sl=liq%get_s_from_p_T(p=p,T=Tl,y=[1.0_WP])
   pv=exp((gas%cp(1)*log(Tl)+gas%qp(1)-sl-(gas%cp(1)*Tl+gas%q(1)-hl)/Tl)/gas%R(1))
   x=pv/p
   Yeq=x*gas%R(2)/(x*gas%R(2)+(1.0_WP-x)*gas%R(1))
   call run('pure vapor Tg=900',350.0_WP,900.0_WP,1.0_WP,Ul,Ug,kap)
   call run('pure vapor kap=0',350.0_WP,900.0_WP,1.0_WP,Ul,Ug,0.0_WP)
   call run('air kap=0',350.0_WP,900.0_WP,0.01_WP,Ul,Ug,0.0_WP)
   call run('Ul=Ug=0',350.0_WP,900.0_WP,0.01_WP,0.0_WP,0.0_WP,kap)
   call run('Ul=0',350.0_WP,900.0_WP,0.01_WP,0.0_WP,Ug,kap)
   call run('Ug=0',350.0_WP,900.0_WP,0.01_WP,Ul,0.0_WP,kap)
   call run('dry Y=0',350.0_WP,900.0_WP,0.0_WP,Ul,Ug,kap)
   call run('equilibrium',Tl,Tl,Yeq,Ul,Ug,kap)
   call run('equil. Tg+1e-9',Tl,Tl+1.0e-9_WP,Yeq,Ul,Ug,kap)
   call run('equil. Tg+1e-5',Tl,Tl+1.0e-5_WP,Yeq,Ul,Ug,kap)
   call run('equil. Y(1+1e-8)',Tl,Tl,Yeq*(1.0_WP+1.0e-8_WP),Ul,Ug,kap)
contains
   subroutine run(name,T1,T2,Y,a,b,k)
      character(len=*), intent(in) :: name
      real(WP), intent(in) :: T1,T2,Y,a,b,k
      real(WP) :: Q(8),m,TI,Ql,Ah,f,invrC,A0,H0,H1,H2
      integer :: ierr,i2
      call make_state(T1,T2,Y,p,0.5_WP,Q)
      call r%get_plane(0.5_WP,Q,0.0_WP,a,b,k,ierr,m,TI,Ql,Ah,f,invrC,AI0=A0)
      call r%face_rec_cap_C(0.5_WP,Q,0.0_WP,a,b,0.0_WP,1.0e-6_WP,1.0_WP,H1,i2)
      call r%face_rec_cap_C(0.5_WP,Q,0.0_WP,a,b,0.0_WP,1.0e-6_WP,1.0_WP,H2,i2,FCplane=A0)
      write(*,'(a18,i2,7es11.3,a,2es10.3)') name,ierr,m,TI,Ql,Ah,f,invrC,A0,' | Hrec old,new',H1,H2
   end subroutine run
end program test_edge
