!> Wrapper of the repository class relax_igmix_max_ent_finite for the verification drivers: one coupled step of the first nact transfers
!> (coupled_relax), restore of a leading instantaneous set (restore_set); phi1_step and expm are copied from the class by the build script
module relax_igmix_max_ent_coupled_class
   use precision,                        only: WP
   use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite
   use thermorelax_class,                only: RELAX_OK
   implicit none
   private
   public :: relax_igmix_max_ent_coupled,phi1_step,expm
   type, extends(relax_igmix_max_ent_finite) :: relax_igmix_max_ent_coupled
   contains
      procedure :: coupled_relax
      procedure :: restore_set
   end type relax_igmix_max_ent_coupled
contains
   subroutine coupled_relax(this,dt,VF,Q,Pjump,ierr,nact)
      class(relax_igmix_max_ent_coupled), intent(inout) :: this
      real(WP),                           intent(in)    :: dt
      real(WP),                           intent(inout) :: VF
      real(WP), dimension(:),             intent(inout) :: Q
      real(WP),                           intent(in)    :: Pjump
      integer,                            intent(out)   :: ierr
      integer, optional,                  intent(in)    :: nact
      integer :: n
      n=3; if (present(nact)) n=nact
      call this%finite_relax(n,dt,VF,Q,Pjump,ierr)
   end subroutine coupled_relax
   subroutine restore_set(this,inst,VF,Q,Pjump,ierr)
      class(relax_igmix_max_ent_coupled), intent(inout) :: this
      logical,  dimension(3),             intent(in)    :: inst
      real(WP),                           intent(inout) :: VF
      real(WP), dimension(:),             intent(inout) :: Q
      real(WP),                           intent(in)    :: Pjump
      integer,                            intent(out)   :: ierr
      if ((inst(2).and..not.inst(1)).or.(inst(3).and..not.inst(2))) stop 'restore_set: not a leading set'
      ierr=RELAX_OK
      if (any(inst)) call this%restore_inst(count(inst),VF,Q,Pjump,ierr)
   end subroutine restore_set
   function phi1_step(n,S,R,dt,F) result(dx)
      implicit none
      integer,                  intent(in) :: n
      real(WP), dimension(n,n), intent(in) :: S
      real(WP), dimension(n),   intent(in) :: R,F
      real(WP),                 intent(in) :: dt
      real(WP), dimension(n) :: dx,sf
      real(WP), dimension(n+1,n+1) :: A,E
      integer :: i,j
      sf=abs(F)
      where (sf.eq.0.0_WP) sf=1.0_WP
      A=0.0_WP
      do j=1,n
         do i=1,n
            A(i,j)=-S(i,j)*R(j)*dt*sf(j)/sf(i)
         end do
      end do
      A(1:n,n+1)=F/sf
      call expm(n+1,A,E)
      dx=R*dt*E(1:n,n+1)*sf
   end function phi1_step
   subroutine expm(n,A,E)
      implicit none
      integer,                  intent(in)  :: n
      real(WP), dimension(n,n), intent(in)  :: A
      real(WP), dimension(n,n), intent(out) :: E
      real(WP), dimension(n,n) :: As,T
      real(WP) :: nrm
      integer :: s,k,i
      nrm=maxval(sum(abs(A),dim=2))
      s=0
      if (nrm.gt.0.5_WP) s=ceiling(log(nrm/0.5_WP)/log(2.0_WP))
      As=A/2.0_WP**s
      E=0.0_WP
      T=0.0_WP
      do i=1,n
         E(i,i)=1.0_WP
         T(i,i)=1.0_WP
      end do
      do k=1,16
         T=matmul(T,As)/real(k,WP)
         E=E+T
      end do
      do i=1,s
         E=matmul(E,E)
      end do
   end subroutine expm
end module relax_igmix_max_ent_coupled_class
