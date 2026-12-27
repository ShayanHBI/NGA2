!> Closed cell (rB=0): one coupled_face_step_C of dt and 64 of dt/64, present block (model 0) and get_plane block (model 1)
program test_c
   use precision, only: WP
   use relax_igmix_max_ent_finite_class, only: face_C_input,face_C_output,FACE_C_BOTH
   use eos_mod
   implicit none
   real(WP), parameter :: dxs(2)=[1.0e-5_WP,1.0e-4_WP],ps(2)=[1.0e5_WP,2.0e6_WP],Tls(4)=[300.0_WP,350.0_WP,350.0_WP,350.0_WP]
   real(WP), parameter :: Tgs(4)=[340.0_WP,600.0_WP,900.0_WP,1800.0_WP],Ys(3)=[1.0e-6_WP,1.0e-2_WP,0.5_WP]
   real(WP), parameter :: dts(9)=[1.0e-16_WP,1.0e-14_WP,1.0e-12_WP,1.0e-11_WP,1.0e-9_WP,1.0e-8_WP,1.0e-7_WP,1.0e-6_WP,1.0e-5_WP]
   integer :: ix,ip,it,iy,id,model,k,ierr,ie1,oc,nsub,n64fail,n64one,ie64,oc64,ierr64_v,idum1,idum2
   real(WP) :: dx,d,Ul,Ug,kap,Q0(8),Q(8),VF,VF0,m,dt,dm,dm64,T0(2),T1(2),T64(2),S0,S1,E0,em,ev,ea,eE,TI
   call eos_init()
   do ix=1,2; do ip=1,2; do it=1,4; do iy=1,3; do model=0,1
      dx=dxs(ix); d=0.25_WP*dx
      Ul=0.65_WP/d; Ug=0.03_WP*(Tgs(it)/300.0_WP)**0.7_WP/d; kap=3.0e-5_WP*(Tgs(it)/300.0_WP)**0.7_WP/d
      call make_state(Tls(it),Tgs(it),Ys(iy),ps(ip),0.5_WP,Q0)
      VF0=0.5_WP
      call temps(VF0,Q0,T0)
      S0=entropy(VF0,Q0)
      do id=1,size(dts)
         dt=dts(id)
         VF=VF0; Q=Q0
         call step(VF,Q,dt,ie1,ierr,oc,nsub,dm,m,TI)
         T1=-1.0_WP; S1=S0
         call temps(VF,Q,T1)
         S1=entropy(VF,Q)
         em=abs(Q(1)+Q(2)-Q0(1)-Q0(2))/(Q0(1)+Q0(2))
         ev=abs(Q(1)+Q(8)-Q0(1)-Q0(8))/(Q0(1)+Q0(8))
         ea=abs((Q(2)-Q(8))-(Q0(2)-Q0(8)))/(Q0(2)-Q0(8))
         eE=abs(Q(3)+Q(4)-Q0(3)-Q0(4))/max(abs(Q0(3)),abs(Q0(4)))
         ! 64 steps with the rates of each new state
         VF=VF0; Q=Q0; dm64=0.0_WP; n64fail=0; n64one=0
         do k=1,64
            block
               real(WP) :: dmk,mk,TIk
               call step(VF,Q,dt/64.0_WP,ie64,idum1,oc64,idum2,dmk,mk,TIk)
               if (ie64.ne.0.or.ierr64_v.ne.0) then
                  n64fail=1; exit
               end if
               dm64=dm64+dmk
               if (oc64.ne.FACE_C_BOTH) then
                  n64one=k; exit
               end if
            end block
         end do
         T64=-1.0_WP
         call temps(VF,Q,T64)
         write(*,'(5i3,i4,5i4,i3,i4,20es25.16)') ix,ip,it,iy,id,model,ie1,ierr,oc,nsub,n64fail,n64one,0,&
         &   dt,m,dm,m/dx*dt,em,ev,ea,eE,S0,S1,T0,T1,T64,dm64,TI
      end do
   end do; end do; end do; end do; end do
contains
   !> Rates at the state (VF,Q) and one step: ie1 of the rates, ier of the step
   subroutine step(VF,Q,dt,ie1,ier,oc,ns,dm,m,TI)
      real(WP), intent(inout) :: VF,Q(8)
      real(WP), intent(in)    :: dt
      integer,  intent(out)   :: ie1,ier,oc,ns
      real(WP), intent(out)   :: dm,m,TI
      type(face_C_input)  :: in
      type(face_C_output) :: o
      real(WP) :: UC,Ql,Ah,f,invrC
      ier=0; oc=-9; ns=0; dm=0.0_WP
      if (model.eq.0) then
         call r%get_UpsilonC(VF,Q,0.0_WP,Ul,Ug,kap,UC,ie1,mdot=m,TI=TI)
         in%AUl=Ul/dx; in%AUg=Ug/dx; in%AUC=UC/dx
      else
         r%plane_nonlinear=.true.
         call r%get_plane(VF,Q,0.0_WP,Ul,Ug,kap,ie1,m,TI,Ql,Ah,f,invrC)
         in%block=.true.; in%Ah=Ah/dx; in%f=f; in%invrC=invrC*dx
         in%AUl=Ul/dx; in%AUg=Ug/dx
      end if
      if (ie1.ne.0) return
      call r%coupled_face_step_C(VF,Q,0.0_WP,in,dt,o,ier)
      ierr64_v=ier
      oc=o%outcome; ns=o%nsub; dm=o%dm
   end subroutine step
   !> T_l and T_g of the phases present, -1 otherwise
   subroutine temps(VF,Q,T)
      real(WP), intent(in)  :: VF,Q(8)
      real(WP), intent(out) :: T(2)
      T=-1.0_WP
      if (VF.gt.0.0_WP.and.Q(1).gt.0.0_WP) T(1)=liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
      if (VF.lt.1.0_WP.and.Q(2).gt.0.0_WP) T(2)=(Q(4)-Q(8)*gas%q(1)-(Q(2)-Q(8))*gas%q(2))/(Q(8)*gas%cv(1)+(Q(2)-Q(8))*gas%cv(2))
   end subroutine temps
   !> Entropy of the cell per unit volume
   real(WP) function entropy(VF,Q) result(S)
      real(WP), intent(in) :: VF,Q(8)
      real(WP) :: T(2),p,mk(2)
      integer :: j
      call temps(VF,Q,T)
      S=0.0_WP
      if (T(1).gt.0.0_WP) then
         p=liq%get_p_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
         S=Q(1)*liq%get_s_from_p_T(p=p,T=T(1),y=[1.0_WP])
      end if
      if (T(2).gt.0.0_WP) then
         mk=[Q(8),Q(2)-Q(8)]
         do j=1,2
            if (mk(j).gt.0.0_WP) S=S+mk(j)*(gas%cp(j)*log(T(2))-gas%R(j)*log(mk(j)/(1.0_WP-VF)*gas%R(j)*T(2))+gas%qp(j))
         end do
      end if
   end function entropy
end program test_c
