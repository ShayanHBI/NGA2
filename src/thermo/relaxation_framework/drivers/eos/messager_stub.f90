!> Minimal stub for standalone (non-MPI) compilation.
!> Provides only the die/log subroutines used by the thermo classes.
module messager
   implicit none
   private
   public :: die,log
contains
   subroutine die(error_text)
      character(len=*), intent(in) :: error_text
      write(*,*) 'ERROR: '//trim(error_text)
      error stop
   end subroutine die
   subroutine log(text)
      character(len=*), intent(in) :: text
      write(*,*) trim(text)
   end subroutine log
end module messager
