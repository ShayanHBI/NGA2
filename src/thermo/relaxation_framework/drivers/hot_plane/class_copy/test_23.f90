!> Items 2 (dt->0 against get_plane) and 3 (near equilibrium) of SPEC_endstate.md
program test_23
   use precision, only: WP
   use relax_igmix_max_ent_finite_class, only: face_C_input,face_C_output
   use eos_mod
   implicit none
   real(WP), parameter :: p=1.0e5_WP
   type(face_C_input)  :: in
   type(face_C_output) :: o
   real(WP) :: Tls(5),Tgs(5),Q(8),VF,d,Ul,Ug,kap,A,mdot,TI,Ql,UC,dt,dm(2),v,e,hl,sl,pv,x,Yeq,Y,Tl,dTv,dx,e1,e2
   real(WP), parameter :: dTin(5)=[1.0e-1_WP,1.0e-2_WP,1.0e-3_WP,-1.0e-2_WP,-1.0e-3_WP],dts(3)=[1.0e-9_WP,1.0e-7_WP,1.0e-5_WP]
   integer :: i,k,ierr,j,l,m
   call eos_init()
   Tls=[300.0_WP,330.0_WP,350.0_WP,350.0_WP,350.0_WP]; Tgs=[340.0_WP,400.0_WP,600.0_WP,900.0_WP,1800.0_WP]
   d=1.0e-4_WP; dx=4.0_WP*d; A=1.0_WP/dx
   Ul=0.65_WP/d; Ug=0.03_WP/d; kap=3.0e-5_WP/d
   write(*,'(a)') 'item2: state | dt | rel.err dm/dt, Q_l against A*mdot, A*Ql of get_plane'
   do i=1,5
      call make_state(Tls(i),Tgs(i),0.01_WP,p,0.5_WP,Q)
      call r%get_plane(0.5_WP,Q,0.0_WP,Ul,Ug,kap,ierr,mdot,TI,Ql)
      write(*,'(2f6.0,a,es12.5,a,es12.5)',advance='no') Tls(i),Tgs(i),' m=',mdot,' Ql=',Ql
      do k=9,13,1
         dt=10.0_WP**(-k)
         call step(.true.,Tls(i),Tgs(i),0.01_WP,dt,A,Ul,Ug,kap,ierr,o)
         e1=abs(o%dm/dt/(A*mdot)-1.0_WP); e2=abs(o%dUT/dt/(A*Ql)-1.0_WP)
         write(*,'(a,i0,a,2es8.1,a,i0)',advance='no') ' | 1e-',k,': ',e1,e2,merge('  ',' E',ierr.eq.0),ierr
      end do
      write(*,*)
   end do
   ! Equilibrium state: F_C=0 at T_g=T_l
   do l=1,2
      dx=merge(1.0e-5_WP,4.0e-4_WP,l.eq.1); d=0.25_WP*dx; A=1.0_WP/dx
      Ul=0.65_WP/d; Ug=0.03_WP/d; kap=3.0e-5_WP/d
      do j=1,3
         Tl=300.0_WP+35.0_WP*real(j-1,WP); if (j.eq.3) Tl=360.0_WP
         v=(Gl-1.0_WP)*CvL*Tl/(p+Pinf)+Bl; e=(p+Gl*Pinf)/(Gl-1.0_WP)*(v-Bl)+qliq
         hl=e+p*v; sl=liq%get_s_from_p_T(p=p,T=Tl,y=[1.0_WP])
         pv=exp((gas%cp(1)*log(Tl)+gas%qp(1)-sl-(gas%cp(1)*Tl+gas%q(1)-hl)/Tl)/gas%R(1))
         x=pv/p
         Yeq=x*gas%R(2)/(x*gas%R(2)+(1.0_WP-x)*gas%R(1))
         do m=1,3
            write(*,'(a,es7.0,a,f4.0,a,f6.4,a,es6.0,a)',advance='no') 'item3 dx=',dx,' Tl=',Tl,' Yeq=',Yeq,' dt=',dts(m),' | dT: |dm_plane-dm_present| (dm_present)'
            do i=1,5
               dTv=dTin(i)
               do k=1,2
                  call step(k.eq.2,Tl,Tl+dTv,Yeq,dts(m),A,Ul,Ug,kap,ierr,o)
                  dm(k)=o%dm
                  if (ierr.ne.0) write(*,'(a)',advance='no') ' FAIL'
               end do
               write(*,'(a,es8.0,a,es8.1,a,es8.1,a)',advance='no') ' | ',dTv,': ',abs(dm(2)-dm(1)),' (',dm(1),')'
            end do
            write(*,*)
         end do
      end do
   end do
contains
   subroutine step(plane,Tl,Tg,Y,dt,A,Ul,Ug,kap,ierr,o)
      logical,  intent(in)  :: plane
      real(WP), intent(in)  :: Tl,Tg,Y,dt,A,Ul,Ug,kap
      integer,  intent(out) :: ierr
      type(face_C_output), intent(out) :: o
      type(face_C_input) :: in
      real(WP) :: Q(8),VF,UC,mdot,TI
      call make_state(Tl,Tg,Y,p,0.5_WP,Q)
      VF=0.5_WP
      in%AUl=A*Ul; in%AUg=A*Ug
      if (plane) then
         in%plane=.true.; in%A=A; in%kap=kap
      else
         call r%get_UpsilonC(VF,Q,0.0_WP,Ul,Ug,kap,UC,ierr,mdot,TI)
         in%AUC=A*UC
      end if
      call r%coupled_face_step_C(VF,Q,0.0_WP,in,dt,o,ierr)
   end subroutine step
end program test_23
