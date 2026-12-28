module drop_inversion
   use precision, only: WP
   implicit none
   private
   public :: set_drop_rates,blasius_eta

   integer, parameter :: n_eta=1200
   real(WP), parameter :: d_eta=0.01_WP
   real(WP), dimension(0:n_eta), save :: velocity
   logical, save :: tabulated=.false.

contains

   pure function blasius_rhs(state) result(rhs)
      real(WP), dimension(3), intent(in) :: state
      real(WP), dimension(3) :: rhs
      rhs=[state(2),state(3),-0.5_WP*state(1)*state(3)]
   end function blasius_rhs

   real(WP) function blasius_eta(ratio) result(eta)
      real(WP), intent(in) :: ratio
      real(WP), dimension(3) :: state,rhs1,rhs2,rhs3,rhs4
      integer :: idx,lo,hi,mid
      if (.not.tabulated) then
         state=[0.0_WP,0.0_WP,0.3320573362151963_WP]
         velocity(0)=0.0_WP
         do idx=1,n_eta
            rhs1=blasius_rhs(state)
            rhs2=blasius_rhs(state+0.5_WP*d_eta*rhs1)
            rhs3=blasius_rhs(state+0.5_WP*d_eta*rhs2)
            rhs4=blasius_rhs(state+d_eta*rhs3)
            state=state+d_eta*(rhs1+2.0_WP*rhs2+2.0_WP*rhs3+rhs4)/6.0_WP
            velocity(idx)=state(2)
         end do
         tabulated=.true.
      end if
      eta=-1.0_WP
      if (ratio.lt.0.0_WP.or.ratio.ge.min(1.0_WP,velocity(n_eta))) return
      lo=0
      hi=n_eta
      do while (hi-lo.gt.1)
         mid=(lo+hi)/2
         if (velocity(mid).gt.ratio) then
            hi=mid
         else
            lo=mid
         end if
      end do
      eta=d_eta*(real(lo,WP)+(ratio-velocity(lo))/(velocity(hi)-velocity(lo)))
   end function blasius_eta

   subroutine set_drop_rates(fs,R_T,Uinf,diameter,mu_g,k_g,Pr,time,Urel)
      use amrmpcompstag_class, only: amrmpcompstag,VFlo,VFhi
      use amrdata_class, only: amrdata
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08, only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel, only: MPI_REAL_WP
      class(amrmpcompstag), intent(inout) :: fs
      type(amrdata), intent(inout) :: R_T
      real(WP), intent(in) :: Uinf,diameter,mu_g,k_g,Pr,time
      real(WP), intent(out) :: Urel
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pRT,pVF,pSD,pPLIC,pUVW,pQ
      real(WP), dimension(3) :: centre,normal,relative,spacing,origin
      real(WP), dimension(4) :: liquid
      real(WP) :: edge,ut,distance,eta,nu,x,Re_x,Nu_x,h_g
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      integer :: lvl,i,j,k,ierr

      call fs%get_face_velocity(fs%Q,fs%rhoU,fs%rhoV,fs%rhoW,time)
      call fs%get_cell_velocity()
      liquid=0.0_WP
      do lvl=0,fs%amr%clvl()
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pQ=>fs%Q%mf(lvl)%dataptr(mfi)
            pUVW=>fs%UVW%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pUVW(i,j,k,1:3)=pQ(i,j,k,1)*pUVW(i,j,k,1:3)
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end do
      call fs%UVW%average_down()
      call fs%amr%mfiter_build(0,mfi)
      do while (mfi%next())
         pQ=>fs%Q%mf(0)%dataptr(mfi)
         pUVW=>fs%UVW%mf(0)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            liquid=liquid+[pQ(i,j,k,1),pUVW(i,j,k,1:3)]
         end do; end do; end do
      end do
      call fs%amr%mfiter_destroy(mfi)
      call fs%get_cell_velocity()
      call MPI_ALLREDUCE(MPI_IN_PLACE,liquid,4,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
      if (liquid(1).gt.0.0_WP) liquid(2:4)=liquid(2:4)/liquid(1)
      edge=norm2([Uinf,0.0_WP,0.0_WP]-liquid(2:4))
      Urel=edge
      lvl=fs%amr%maxlvl
      if (fs%amr%clvl().ne.lvl) return
      spacing=[fs%amr%dx(lvl),fs%amr%dy(lvl),fs%amr%dz(lvl)]
      origin=[fs%amr%xlo,fs%amr%ylo,fs%amr%zlo]
      call fs%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pQ=>fs%Q%mf(lvl)%dataptr(mfi)
         pRT=>R_T%mf(lvl)%dataptr(mfi)
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         pSD=>fs%SD%dataptr(mfi)
         pPLIC=>fs%PLIC%dataptr(mfi)
         pUVW=>fs%UVW%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            pRT(i,j,k,1)=0.0_WP
            if (pVF(i,j,k,1).lt.VFlo.or.pVF(i,j,k,1).gt.VFhi) cycle
            if (pQ(i,j,k,2).le.0.0_WP.or.pSD(i,j,k,1).le.0.0_WP.or.edge.le.0.0_WP) cycle
            centre=origin+(real([i,j,k],WP)+0.5_WP)*spacing
            normal=pPLIC(i,j,k,1:3)
            distance=abs(dot_product(normal,centre)-pPLIC(i,j,k,4))
            if (distance.le.epsilon(distance)*max(diameter,norm2(centre))) cycle
            relative=pUVW(i,j,k,1:3)-liquid(2:4)
            ut=norm2(relative-normal*dot_product(relative,normal))
            eta=blasius_eta(ut/edge)
            if (eta.le.0.0_WP) cycle
            nu=mu_g*(1.0_WP-pVF(i,j,k,1))/pQ(i,j,k,2)
            x=(distance/eta)**2*edge/nu
            Re_x=edge*x/nu
            Nu_x=0.332_WP*sqrt(Re_x)*Pr**(1.0_WP/3.0_WP)
            h_g=k_g*Nu_x/x
            pRT(i,j,k,1)=pSD(i,j,k,1)*h_g
         end do; end do; end do
      end do
      call fs%amr%mfiter_destroy(mfi)
   end subroutine set_drop_rates
end module drop_inversion
