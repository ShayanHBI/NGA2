program check_inversion
   use precision, only: WP
   use drop_inversion, only: blasius_eta
   implicit none
   real(WP), dimension(4), parameter :: velocity=[0.0_WP,0.32978003_WP,0.62976574_WP,0.95551823_WP]
   real(WP), dimension(4), parameter :: reference=[0.0_WP,1.0_WP,2.0_WP,4.0_WP]
   real(WP) :: error
   integer :: idx
   error=0.0_WP
   do idx=1,size(reference)
      error=max(error,abs(blasius_eta(velocity(idx))-reference(idx)))
   end do
   write(*,'(a,es12.4)') 'Maximum absolute error in Blasius eta: ',error
   if (error.gt.1.0e-5_WP) error stop 'Blasius inversion'
   if (blasius_eta(1.0_WP).ge.0.0_WP) error stop 'Boundary-layer edge has no finite inverse'
end program check_inversion
