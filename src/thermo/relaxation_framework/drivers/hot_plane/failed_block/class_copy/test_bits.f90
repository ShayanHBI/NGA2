!> Hex dump of the block=.false. routines at random states; same source built against both classes
program test_bits
   use precision, only: WP
   use relax_igmix_max_ent_finite_class, only: face_C_input,face_C_output
   use eos_mod
   implicit none
   integer, parameter :: N=20000
   integer :: i,k,ierr,ierr2,ierr3,nok,seed(64)
   real(WP) :: u(16),Tl,Tg,Y,p,L,kap,Ul,Ug,VF,Q(8),Q0(8),VF0,UC,mdot,TI,dt,Hrec
   type(face_C_input)  :: in
   type(face_C_output) :: o
   call eos_init()
   seed=12345
   call random_seed(put=seed(1:64))
   nok=0
   do i=1,N
      call random_number(u)
      Tl=280.0_WP+170.0_WP*u(1); Tg=280.0_WP*(2000.0_WP/280.0_WP)**u(2); Y=min(10.0_WP**(-6.0_WP*u(3)),0.9999_WP)
      p=10.0_WP**(4.7_WP+2.0_WP*u(4)); L=10.0_WP**(-7.0_WP+4.0_WP*u(5))
      kap=3.0e-5_WP/L; Ul=0.65_WP/L; Ug=0.03_WP/L*(Tg/300.0_WP)**0.7_WP
      call make_state(Tl,Tg,Y,p,0.02_WP+0.96_WP*u(6),Q)
      VF=0.02_WP+0.96_WP*u(6)
      call make_state(Tl,Tg,Y,p,VF,Q)
      Q0=Q; VF0=VF
      call r%get_UpsilonC(VF,Q,0.0_WP,Ul,Ug,kap,UC,ierr,mdot,TI)
      in%AUl=Ul/L; in%AUg=Ug/L; in%AUC=UC/L
      in%rBl=merge(1.0e5_WP*Q(1),0.0_WP,u(7).gt.0.5_WP); in%rBg=merge(1.0e5_WP*Q(2),0.0_WP,u(8).gt.0.5_WP)
      in%rBv=merge(1.0e3_WP*Q(2),0.0_WP,u(9).gt.0.5_WP)
      in%TBl=Tl+10.0_WP*(u(10)-0.5_WP); in%TBg=Tg+10.0_WP*(u(11)-0.5_WP); in%YvB=Y*u(12)
      in%hB=gas%cv(1)*Tg+gas%q(1)-gas%cv(2)*Tg
      dt=10.0_WP**(-9.0_WP+5.0_WP*u(13))
      r%N_sub=1
      if (u(14).gt.0.8_WP) r%N_sub=4
      call r%face_rec_cap_C(VF,Q,0.0_WP,in%AUl,in%AUg,in%rBv,dt,1.0e3_WP*Q(2),Hrec,ierr2)
      if (u(15).gt.0.7_WP) in%Hrec=Hrec
      if (u(15).le.0.7_WP) in%Hrec=0.0_WP
      call r%coupled_face_step_C(VF,Q,0.0_WP,in,dt,o,ierr3)
      if (ierr3.eq.0) nok=nok+1
      write(*,'(i6,3i3,40(1x,z16.16))') i,ierr,ierr2,ierr3,UC,mdot,TI,Hrec,VF,(Q(k),k=1,8),o%w,o%T,o%Yv,o%dm,o%dmBv,o%dUT,o%dtp
   end do
   write(0,*) 'states',N,' successful face steps',nok
end program test_bits
