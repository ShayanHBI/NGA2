module drop_nusselt
   use precision, only: WP
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use thermorelax_class, only: RELAX_OK
   implicit none
   private
   public :: nusselt_relax,nusselt_begin,nusselt_end

   type, extends(relax_igmix_nasg_max_ent_finite) :: nusselt_relax
      logical :: observing=.false.
      real(WP) :: cell_heat,conductance,Tinf,area,active_area,heat,bulk
      real(WP) :: Nu_D,Nu_CB,coverage,heat_rate
   contains
      procedure :: apply
      procedure :: finite_step
   end type
contains
   subroutine nusselt_begin(fs,model,R_T,Tinf)
      use amrmpcompstag_class, only: amrmpcompstag,VFlo,VFhi
      use amrdata_class, only: amrdata
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      class(amrmpcompstag), intent(inout) :: fs
      type(nusselt_relax), intent(inout) :: model
      type(amrdata), intent(in) :: R_T
      real(WP), intent(in) :: Tinf
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), contiguous, pointer :: pVF(:,:,:,:),pSD(:,:,:,:),pRT(:,:,:,:)
      real(WP) :: area
      integer :: lvl,i,j,k
      model%observing=.true.
      model%heat=0.0_WP
      model%bulk=0.0_WP
      model%area=0.0_WP
      model%active_area=0.0_WP
      model%Tinf=Tinf
      lvl=fs%amr%maxlvl
      call fs%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         pSD=>fs%SD%dataptr(mfi)
         pRT=>R_T%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).lt.VFlo.or.pVF(i,j,k,1).gt.VFhi) cycle
            area=pSD(i,j,k,1)*fs%amr%cell_vol(lvl)
            model%area=model%area+area
            if (pRT(i,j,k,1).gt.0.0_WP) model%active_area=model%active_area+area
         end do; end do; end do
      end do
      call fs%amr%mfiter_destroy(mfi)
   end subroutine nusselt_begin

   subroutine apply(this,dt,VF,Q,Pjump,ierr)
      use relax_igmix_max_ent_inst_class, only: max_ent_apply
      class(nusselt_relax), intent(inout) :: this
      real(WP), intent(in) :: dt,Pjump
      real(WP), intent(inout) :: VF,Q(:)
      integer, optional, intent(out) :: ierr
      integer :: status
      this%cell_heat=0.0_WP
      this%conductance=0.0_WP
      call max_ent_apply(this,dt,VF,Q,Pjump,status)
      if (present(ierr)) ierr=status
      if (.not.this%observing.or.status.ne.RELAX_OK) return
      this%heat=this%heat+this%cell_heat*this%vol
      this%bulk=this%bulk+this%conductance*this%vol
   end subroutine apply

   subroutine finite_step(this,ns,nI,dt,VF,Q,Pjump,ierr)
      use relax_igmix_max_ent_inst_class, only: phasic_state
      use ieee_arithmetic, only: ieee_value,ieee_quiet_nan
      class(nusselt_relax), intent(inout) :: this
      integer, intent(in) :: ns,nI
      real(WP), intent(in) :: dt,Pjump
      real(WP), intent(inout) :: VF,Q(:)
      integer, intent(out) :: ierr
      type(phasic_state) :: state
      integer :: status
      real(WP) :: omega
      if (this%observing.and.ns.eq.2) call this%get_state(VF,Q,Pjump,state,status)
      call this%relax_igmix_nasg_max_ent_finite%finite_step(ns,nI,dt,VF,Q,Pjump,ierr)
      if (.not.this%observing.or.ns.ne.2.or.ierr.ne.RELAX_OK) return
      if (status.ne.RELAX_OK.or.this%KT.le.0.0_WP) return
      omega=1.0_WP-exp(-min(50.0_WP,this%R_T*this%KT*dt))
      this%cell_heat=-omega*state%F(2)/this%KT
      if (this%Tinf.ne.state%Tl) then
         this%conductance=this%cell_heat/(this%Tinf-state%Tl)
      else
         this%conductance=ieee_value(0.0_WP,ieee_quiet_nan)
      end if
   end subroutine finite_step

   subroutine nusselt_end(fs,model,dt,diameter,k_g,Re_D,Pr)
      use amrmpcompstag_class, only: amrmpcompstag
      use mpi_f08, only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel, only: MPI_REAL_WP
      use messager, only: die
      class(amrmpcompstag), intent(in) :: fs
      type(nusselt_relax), intent(inout) :: model
      real(WP), intent(in) :: dt,diameter,k_g,Re_D,Pr
      real(WP), dimension(4) :: totals
      integer :: ierr
      totals=[model%area,model%active_area,model%heat,model%bulk]
      call MPI_ALLREDUCE(MPI_IN_PLACE,totals,4,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
      if (totals(1).le.0.0_WP) call die('Empty drop perimeter')
      model%coverage=totals(2)/totals(1)
      model%heat_rate=totals(3)/dt
      model%Nu_D=diameter*totals(4)/(dt*k_g*totals(1))
      model%Nu_CB=0.3_WP+0.62_WP*sqrt(Re_D)*Pr**(1.0_WP/3.0_WP)/(1.0_WP+(0.4_WP/Pr)**(2.0_WP/3.0_WP))**0.25_WP &
         *(1.0_WP+(Re_D/282000.0_WP)**0.625_WP)**0.8_WP
      model%observing=.false.
   end subroutine nusselt_end
end module drop_nusselt
