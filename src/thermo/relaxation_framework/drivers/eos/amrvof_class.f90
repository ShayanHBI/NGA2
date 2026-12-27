!> Minimal stub for standalone (non-AMReX) compilation.
!> Provides only the VF bounds used by relax_igmix_sg_class%apply/pTg_relax.
module amrvof_class
   use precision, only: WP
   implicit none
   real(WP), parameter, public :: VFlo=1.0e-12_WP    !< Minimum VF value considered
   real(WP), parameter, public :: VFhi=1.0_WP-VFlo   !< Maximum VF value considered
end module amrvof_class
