!> get_plane against the reference block of hotv.py
program test_a
   use precision, only: WP
   use eos_mod
   implicit none
   integer :: i,n,ierr,ios,u
   real(WP) :: x(14),Q(8),mdot,TI,Ql,Ah,f,invrC,A0
   call eos_init()
   open(newunit=u,file='states_a.txt',status='old',action='read')
   do i=1,100000
      read(u,*,iostat=ios) x
      if (ios.ne.0) exit
      call make_state(x(1),x(2),x(3),x(4),0.5_WP,Q)
      call r%get_plane(0.5_WP,Q,0.0_WP,x(6),x(7),x(5),ierr,mdot,TI,Ql,Ah,f,invrC,AI0=A0)
      write(*,'(2i6,7es25.16)') i,ierr,mdot,TI,Ql,Ah,f,invrC,A0
   end do
end program test_a
