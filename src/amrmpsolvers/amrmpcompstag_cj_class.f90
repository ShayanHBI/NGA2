!> Staggered two-fluid solver with a Chapman-Jouguet evaporation front (src/thermo/cj_evaporation_front.md).
!> Fluid 1 is the metastable liquid, fluid 2 (gas) a hem_mixture of the products. apply_cj replaces the relaxation
!> step: CJ conversion of liquid at the interface (eqs. 8-9), then pressure relaxation of mixed cells.
module amrmpcompstag_cj_class
   use iso_c_binding,       only: c_ptr,c_loc,c_f_pointer
   use precision,           only: WP
   use amrex_amr_module,    only: amrex_boxarray,amrex_distromap
   use amrmpcompstag_class, only: amrmpcompstag,VFlo,VFhi
   use hem_mixture_class,   only: hem_mixture
   implicit none
   private

   public :: amrmpcompstag_cj

   type, extends(amrmpcompstag) :: amrmpcompstag_cj
      real(WP) :: mcj=0.0_WP     !< Liquid mass converted by the front in the last apply_cj (this rank)
      real(WP) :: ncj=0.0_WP     !< Cells where the front converted liquid in the last apply_cj (this rank)
      real(WP) :: nrfail=0.0_WP  !< Mixed cells whose pressure relaxation failed in the last apply_cj (this rank)
   contains
      procedure :: initialize
      procedure :: apply_cj
   end type amrmpcompstag_cj

contains

   !> Initialize as amrmpcompstag, whose exact-type registration skips extensions, then register this type's dispatchers
   subroutine initialize(this,amr,name)
      use amrgrid_class, only: amrgrid
      class(amrmpcompstag_cj), target, intent(inout) :: this
      class(amrgrid), target, intent(in) :: amr
      character(len=*), intent(in), optional :: name
      call this%amrmpcompstag%initialize(amr,name)
      select type (this)
      type is (amrmpcompstag_cj)
         call this%amr%add_on_init   (cj_on_init,   c_loc(this))
         call this%amr%add_on_coarse (cj_on_coarse, c_loc(this))
         call this%amr%add_on_remake (cj_on_remake, c_loc(this))
         call this%amr%add_on_clear  (cj_on_clear,  c_loc(this))
         call this%amr%add_tagging   (cj_tagging,   c_loc(this))
         call this%amr%add_postregrid(cj_postregrid,c_loc(this))
         call this%amr%set_get_cost  (cj_get_cost,  c_loc(this))
      end select
   end subroutine initialize

   !> Dispatchers recovering the concrete type (same calls as amrmpcompstag's)
   subroutine cj_on_init(ctx,lvl,time,ba,dm)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%on_init(lvl,time,ba,dm)
      if (associated(this%user_init)) call this%user_init(lvl,time,ba,dm)
   end subroutine cj_on_init

   subroutine cj_on_coarse(ctx,lvl,time,ba,dm)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%on_coarse(lvl,time,ba,dm)
   end subroutine cj_on_coarse

   subroutine cj_on_remake(ctx,lvl,time,ba,dm)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%on_remake(lvl,time,ba,dm)
   end subroutine cj_on_remake

   subroutine cj_on_clear(ctx,lvl)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%on_clear(lvl)
   end subroutine cj_on_clear

   subroutine cj_postregrid(ctx,lbase,time)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lbase
      real(WP), intent(in) :: time
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%post_regrid(lbase,time)
   end subroutine cj_postregrid

   subroutine cj_tagging(ctx,lvl,time,tags)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%tagging(lvl,time,tags)
      if (associated(this%user_tagging)) call this%user_tagging(lvl,time,tags)
   end subroutine cj_tagging

   subroutine cj_get_cost(ctx,lvl,nboxes,costs,ba)
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl,nboxes
      real(WP), intent(inout) :: costs(nboxes)
      type(amrex_boxarray), intent(in) :: ba
      type(amrmpcompstag_cj), pointer :: this
      call c_f_pointer(ctx,this)
      call this%get_cost(lvl,nboxes,costs,ba)
   end subroutine cj_get_cost

   !> CJ front conversion and pressure relaxation on the finest level. Pre-pass (valid cells and one ghost layer, start
   !> data): front demand m_CJ*Sigma*dt, available liquid, recoil and liquid-side neighbour of each front cell. Update
   !> pass: each cell converts its own demand plus the demand its mixed neighbours could not meet (eq. 12).
   subroutine apply_cj(this,dt,time)
      use amrex_amr_module,  only: amrex_mfiter,amrex_box
      use amrvof_geometry,   only: get_plane_dist,cut_hex_vol,cut_hex_polygon,poly_area
      use mathtools,         only: normalize
      use random,            only: random_uniform
      use messager,          only: die
      use thermorelax_class, only: RELAX_OK
      use cj_front,          only: get_cj_downstream
      use mpi_f08,           only: MPI_Wtime
      class(amrmpcompstag_cj), intent(inout) :: this
      real(WP), intent(in) :: dt
      real(WP), intent(in) :: time
      type(hem_mixture), pointer :: hem
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pQ,pCL,pCG,pPLIC,pCurv,pU,pV,pW
      real(WP), dimension(:,:,:), allocatable :: req,avail,rec
      real(WP), dimension(:,:,:,:), allocatable :: fnrm
      integer, dimension(:,:,:,:), allocatable :: tgt
      real(WP), dimension(this%nQ+3) :: qc
      real(WP), dimension(3) :: lo,hi,bary_liq,bary_gas,nrm
      real(WP), dimension(3,6) :: poly
      real(WP), dimension(3,8) :: hex
      real(WP), dimension(4) :: plane
      real(WP), dimension(2) :: mk
      real(WP) :: dx,dy,dz,cell_vol,vol_liq,vol_gas,VF0,VFn,Sigma,Kc,rhol,el,Tl,m,pcj,Ycj,dm,tw0,Pjump,p0,p2,np2,dmreq,recoil
      logical :: oldmix
      integer :: lvl,i,j,k,ierr,nv,a,n
      integer, dimension(3,6), parameter :: off=reshape([-1,0,0, 1,0,0, 0,-1,0, 0,1,0, 0,0,-1, 0,0,1],[3,6])
      if (.not.associated(this%relax)) call die('[amrmpcompstag_cj apply_cj] a pressure relaxation model is required')
      if (this%amr%clvl().lt.this%amr%maxlvl) return
      select type (g=>this%gas)
      type is (hem_mixture)
         hem=>g
      class default
         call die('[amrmpcompstag_cj apply_cj] the gas must be a hem_mixture')
      end select
      tw0=MPI_Wtime()
      ! Face velocities of the new iterate (cell kinetic energy) and VF/PLIC ghosts
      call this%get_face_velocity(this%Q,this%rhoU,this%rhoV,this%rhoW,time)
      lvl=this%amr%maxlvl
      call this%fill(lvl=lvl,time=time)
      dx=this%amr%dx(lvl); dy=this%amr%dy(lvl); dz=this%amr%dz(lvl); cell_vol=this%amr%cell_vol(lvl)
      this%mcj=0.0_WP; this%ncj=0.0_WP; this%nrfail=0.0_WP
      call this%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF  =>this%VF%mf(lvl)%dataptr(mfi)
         pQ   =>this%Q%mf(lvl)%dataptr(mfi)
         pCL  =>this%CL%dataptr(mfi)
         pCG  =>this%CG%dataptr(mfi)
         pPLIC=>this%PLIC%dataptr(mfi)
         pCurv=>this%curv%dataptr(mfi)
         pU=>this%U%mf(lvl)%dataptr(mfi); pV=>this%V%mf(lvl)%dataptr(mfi); pW=>this%W%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         ! ---------------- Pre-pass: front quantities from the start data ----------------
         allocate(req  (bx%lo(1)-1:bx%hi(1)+1,bx%lo(2)-1:bx%hi(2)+1,bx%lo(3)-1:bx%hi(3)+1)); req=0.0_WP
         allocate(avail(bx%lo(1)-1:bx%hi(1)+1,bx%lo(2)-1:bx%hi(2)+1,bx%lo(3)-1:bx%hi(3)+1)); avail=0.0_WP
         allocate(rec  (bx%lo(1)-1:bx%hi(1)+1,bx%lo(2)-1:bx%hi(2)+1,bx%lo(3)-1:bx%hi(3)+1)); rec=0.0_WP
         allocate(tgt(1,bx%lo(1)-1:bx%hi(1)+1,bx%lo(2)-1:bx%hi(2)+1,bx%lo(3)-1:bx%hi(3)+1)); tgt=0
         allocate(fnrm(3,bx%lo(1)-1:bx%hi(1)+1,bx%lo(2)-1:bx%hi(2)+1,bx%lo(3)-1:bx%hi(3)+1)); fnrm=0.0_WP
         do k=bx%lo(3)-1,bx%hi(3)+1; do j=bx%lo(2)-1,bx%hi(2)+1; do i=bx%lo(1)-1,bx%hi(1)+1
            VF0=pVF(i,j,k,1)
            if (VF0.lt.VFlo.or.pQ(i,j,k,1).le.0.0_WP) cycle
            oldmix=(VF0.le.VFhi)
            call cell_hex(i,j,k)
            ! Front area per unit volume: PLIC polygon of a mixed cell, or faces of a liquid cell shared with pure products
            Sigma=0.0_WP; nrm=0.0_WP; p2=0.0_WP; np2=0.0_WP
            if (oldmix) then
               plane=pPLIC(i,j,k,:)
               call cut_hex_polygon(hex,plane,nv,poly)
               if (nv.ge.3) Sigma=poly_area(nv,poly(:,1:nv))/cell_vol
               ! Liquid-side neighbour: across the face the plane normal points away from, along its largest component
               a=maxloc(abs(pPLIC(i,j,k,1:3)),1)
               tgt(1,i,j,k)=2*a-merge(0,1,pPLIC(i,j,k,a).lt.0.0_WP)
            else
               do n=1,6
                  call face(i+off(1,n),j+off(2,n),k+off(3,n),merge(1.0_WP/dx,merge(1.0_WP/dy,1.0_WP/dz,n.le.4),n.le.2),n)
               end do
               fnrm(:,i,j,k)=nrm
            end if
            avail(i,j,k)=pQ(i,j,k,1)
            if (Sigma.le.0.0_WP) cycle
            ! State ahead of the front from the products pressure behind it (eq. 11)
            mk=max(pQ(i,j,k,1:2),0.0_WP)
            Kc=ke(i,j,k)
            rhol=pQ(i,j,k,1)/VF0; el=(pQ(i,j,k,3)-mk(1)/max(sum(mk),this%rho_floor)*Kc)/pQ(i,j,k,1)
            Tl=this%liq%get_T_from_rho_e(rhol,el,[1.0_WP])
            if (oldmix.and.pQ(i,j,k,2).gt.0.0_WP) then
               p2=hem%get_p_from_rho_e(pQ(i,j,k,2)/(1.0_WP-VF0),(pQ(i,j,k,4)-mk(2)/max(sum(mk),this%rho_floor)*Kc)/pQ(i,j,k,2),[1.0_WP])
            else if (np2.gt.0.0_WP) then
               p2=p2/np2
            end if
            call get_cj_downstream(hem,Tl,p2,p0,m,pcj,Ycj)
            req(i,j,k)=m*Sigma*dt
            rec(i,j,k)=max(p0-pcj,0.0_WP)
         end do; end do; end do
         ! ---------------- Update pass ----------------
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            VF0=pVF(i,j,k,1)
            oldmix=(VF0.ge.VFlo.and.VF0.le.VFhi)
            ! Demand of this cell's front plus the unmet demand of mixed neighbours whose liquid side is this cell (eq. 12)
            dmreq=req(i,j,k); recoil=rec(i,j,k)
            do n=1,6
               if (tgt(1,i+off(1,n),j+off(2,n),k+off(3,n)).ne.opposite(n)) cycle
               if (req(i+off(1,n),j+off(2,n),k+off(3,n)).le.avail(i+off(1,n),j+off(2,n),k+off(3,n))) cycle
               dmreq=dmreq+req(i+off(1,n),j+off(2,n),k+off(3,n))-avail(i+off(1,n),j+off(2,n),k+off(3,n))
               recoil=max(recoil,rec(i+off(1,n),j+off(2,n),k+off(3,n)))
            end do
            if (.not.(oldmix.or.(dmreq.gt.0.0_WP.and.VF0.ge.VFlo.and.pQ(i,j,k,1).gt.0.0_WP))) cycle
            call cell_hex(i,j,k)
            ! Masses, internal energies and species of the cell in the collocated layout
            mk=max(pQ(i,j,k,1:2),0.0_WP)
            Kc=ke(i,j,k)
            qc=0.0_WP
            qc(1:2)=pQ(i,j,k,1:2)
            qc(3:4)=pQ(i,j,k,3:4)-mk/max(sum(mk),this%rho_floor)*Kc
            qc(8:)=pQ(i,j,k,5:this%nQ)
            VFn=VF0
            Pjump=this%sigma*pCurv(i,j,k,1)
            ! CJ conversion of liquid into products at fixed internal energy and volume (eqs. 8-9)
            dm=min(dmreq,max(qc(1),0.0_WP))
            if (dm.gt.0.0_WP) then
               rhol=qc(1)/VF0; el=qc(3)/qc(1)
               qc(1)=qc(1)-dm; qc(2)=qc(2)+dm
               qc(3)=qc(3)-dm*el; qc(4)=qc(4)+dm*el
               VFn=VF0-dm/rhol
               this%mcj=this%mcj+dm*cell_vol; this%ncj=this%ncj+1.0_WP
               ! Recoil: the liquid ahead of the front exceeds the products by p0-p_CJ=m^2(v_CJ-v0) (eq. 10)
               Pjump=Pjump+recoil
            end if
            ! Pure products, else pressure relaxation of the two fluids
            if (VFn.lt.VFlo.or.qc(1).le.0.0_WP) then
               qc(4)=qc(4)+qc(3); qc(2)=qc(2)+max(qc(1),0.0_WP); qc(1)=0.0_WP; qc(3)=0.0_WP; VFn=0.0_WP
            else if (VFn.le.VFhi.and.qc(2).gt.0.0_WP) then
               call this%relax%apply(dt=dt,VF=VFn,Q=qc,Pjump=Pjump,ierr=ierr)
               if (ierr.ne.RELAX_OK) this%nrfail=this%nrfail+1.0_WP
            end if
            ! Back to this solver's layout: kinetic energy shared by the new masses
            pQ(i,j,k,1:2)=qc(1:2)
            pQ(i,j,k,5:this%nQ)=qc(8:)
            mk=max(qc(1:2),0.0_WP)
            pQ(i,j,k,3:4)=qc(3:4)+mk/max(sum(mk),this%rho_floor)*Kc
            pVF(i,j,k,1)=VFn
            ! PLIC and barycenters
            if (VFn.lt.VFlo) then
               pCL(i,j,k,1:3)=0.5_WP*(lo+hi); pCG(i,j,k,1:3)=0.5_WP*(lo+hi)
               pPLIC(i,j,k,:)=[0.0_WP,0.0_WP,0.0_WP,-1.0e10_WP]
               cycle
            end if
            if (VFn.gt.VFhi) cycle
            if (.not.oldmix) then
               ! A cell entered by the front: normal toward its pure-products neighbours, else away from the mixed one
               nrm=fnrm(:,i,j,k)
               if (sum(nrm**2).le.0.0_WP) then
                  do n=1,6
                     if (tgt(1,i+off(1,n),j+off(2,n),k+off(3,n)).eq.opposite(n)) nrm=nrm+real(off(:,n),WP)
                  end do
               end if
               if (sum(nrm**2).gt.0.0_WP) then
                  nrm=normalize(nrm)
               else
                  nrm=normalize([random_uniform(-1.0_WP,1.0_WP),random_uniform(-1.0_WP,1.0_WP),random_uniform(-1.0_WP,1.0_WP)])
               end if
               pPLIC(i,j,k,1:3)=nrm
            end if
            pPLIC(i,j,k,4)=get_plane_dist(pPLIC(i,j,k,1:3),lo,hi,VFn)
            plane=pPLIC(i,j,k,:)
            call cut_hex_vol(hex,plane,vol_liq,vol_gas,bary_liq,bary_gas)
            pCL(i,j,k,1:3)=bary_liq
            pCG(i,j,k,1:3)=bary_gas
         end do; end do; end do
         deallocate(req,avail,rec,tgt,fnrm)
      end do
      call this%amr%mfiter_destroy(mfi)
      ! Sync and apply BC
      call this%VF%average_down(); call this%fill(lvl=this%amr%maxlvl,time=time)
      call this%restrict_Q(time)
      this%wt_relax=this%wt_relax+(MPI_Wtime()-tw0)
   contains
      !> Corners and vertices of cell (ii,jj,kk)
      subroutine cell_hex(ii,jj,kk)
         integer, intent(in) :: ii,jj,kk
         lo=[this%amr%xlo+real(ii  ,WP)*dx,this%amr%ylo+real(jj  ,WP)*dy,this%amr%zlo+real(kk  ,WP)*dz]
         hi=[this%amr%xlo+real(ii+1,WP)*dx,this%amr%ylo+real(jj+1,WP)*dy,this%amr%zlo+real(kk+1,WP)*dz]
         hex(:,1)=[lo(1),lo(2),lo(3)]; hex(:,2)=[hi(1),lo(2),lo(3)]
         hex(:,3)=[hi(1),hi(2),lo(3)]; hex(:,4)=[lo(1),hi(2),lo(3)]
         hex(:,5)=[lo(1),lo(2),hi(3)]; hex(:,6)=[hi(1),lo(2),hi(3)]
         hex(:,7)=[hi(1),hi(2),hi(3)]; hex(:,8)=[lo(1),hi(2),hi(3)]
      end subroutine cell_hex
      !> Direction index (1..6 as off) pointing back from the neighbour at off(:,n)
      integer function opposite(n)
         integer, intent(in) :: n
         opposite=merge(n+1,n-1,mod(n,2).eq.1)
      end function opposite
      !> Liquid-cell face shared with a pure-products cell (ii,jj,kk): area per volume, normal, products pressure
      subroutine face(ii,jj,kk,apv,n)
         integer, intent(in) :: ii,jj,kk,n
         real(WP), intent(in) :: apv
         if (pVF(ii,jj,kk,1).ge.VFlo.or.pQ(ii,jj,kk,2).le.0.0_WP) return
         Sigma=Sigma+apv; nrm=nrm+real(off(:,n),WP)
         p2=p2+hem%get_p_from_rho_e(pQ(ii,jj,kk,2),(pQ(ii,jj,kk,4)-ke(ii,jj,kk))/pQ(ii,jj,kk,2),[1.0_WP]); np2=np2+1.0_WP
      end subroutine face
      !> Kinetic energy per unit volume of cell (i,j,k) from the staggered momentum (as amrmpcompstag's cell_ke)
      real(WP) function ke(ii,jj,kk)
         integer, intent(in) :: ii,jj,kk
         real(WP) :: rf
         rf=this%rho_floor
         ke=0.25_WP*(max(0.5_WP*sum(pQ(ii-1:ii,jj,kk,1:2)),rf)*pU(ii,jj,kk,1)**2+max(0.5_WP*sum(pQ(ii:ii+1,jj,kk,1:2)),rf)*pU(ii+1,jj,kk,1)**2 &
         &          +max(0.5_WP*sum(pQ(ii,jj-1:jj,kk,1:2)),rf)*pV(ii,jj,kk,1)**2+max(0.5_WP*sum(pQ(ii,jj:jj+1,kk,1:2)),rf)*pV(ii,jj+1,kk,1)**2 &
         &          +max(0.5_WP*sum(pQ(ii,jj,kk-1:kk,1:2)),rf)*pW(ii,jj,kk,1)**2+max(0.5_WP*sum(pQ(ii,jj,kk:kk+1,1:2)),rf)*pW(ii,jj,kk+1,1)**2)
      end function ke
   end subroutine apply_cj

end module amrmpcompstag_cj_class
