!> Gas supply of the interfacial cells: modeled volume-flux correction and convected face values (PROTOTYPE_SPEC)
module gas_supply
   use precision,        only: WP
   use amrex_amr_module, only: amrex_multifab,amrex_mfiter,amrex_box,amrex_multifab_destroy
   use amrmpcomp_class,  only: amrmpcomp,VFlo,VFhi,BC_REFLECT
   use gas_supply_tools
   implicit none
   private

   public :: apply_gas_supply,gs_nstat,gs_gface

   !> Number of entries of the statistics of one step
   integer, parameter :: gs_nstat=54

   !> Profile conductances of the gas faces for the heat step, (1) heat (2) vapor, per k_f*w_f*A, -1 for two-point
   type(amrex_multifab), dimension(:), allocatable :: gs_gface

   integer, parameter :: nghost=5
   ! A solver mass flux below this fraction of the corrected one carries no face value (decision 6)
   real(WP), parameter :: tiny_flux=1.0e-10_WP
   ! Heights between which the gas outside the layer is sampled
   real(WP), parameter :: eta_s1=2.5_WP,eta_s2=3.5_WP
   ! Components of the cell copies, the planes, the interfacial-cell data, the plane data and the face data
   integer, parameter :: CG_VF=1,CG_RHO=2,CG_TG=3,CG_YV=4,CG_PG=5,CG_Q2=6,CG_XG=7,CG_NC=9
   integer, parameter :: PL_FLG=1,PL_N=2,PL_X=5,PL_NC=7
   integer, parameter :: CD_FLG=1,CD_N=2,CD_X=5,CD_KAP=8,CD_SIG=9,CD_UL=10,CD_US=13,CD_LG=16,CD_QU=22,CD_IT=23,CD_IV=24,CD_TI=25,CD_YI=26,CD_DG=27,CD_NC=27
   integer, parameter :: PD_FLG=1,PD_N=2,PD_X=5,PD_HU=8,PD_IN=9,PD_IT=10,PD_IV=11,PD_QU=12,PD_TI=13,PD_YI=14,PD_UM=15,PD_UL=18,PD_NU=21,PD_CLS=24,PD_HK=25,PD_QY=26,PD_WY=27,PD_QT=28,PD_WT=29,PD_NC=29
   integer, parameter :: FD_MC=1,FD_DM=2,FD_MOD=3,FD_R=4,FD_RT=5,FD_YI=6,FD_TI=7,FD_PV=8,FD_YF=9,FD_HF=10,FD_MSY=11,FD_MSE=12,FD_AF=13,FD_RHO=14,FD_CY=15,FD_CE=16,FD_HY=17,FD_HT=18,FD_NC=18

contains

   !> Correct the vapor and gas energy of the finest level for the modeled gas supply (L eqs. N, amp, Yb, up, Tb)
   subroutine apply_gas_supply(fs,dt,time,mu_g,rates,profile,cell_layer,stats,mu_field)
      use amrdata_class,   only: amrdata
      use igmix_class,     only: igmix
      use relax_igmix_max_ent_finite_class, only: relax_igmix_max_ent_finite
      use thermorelax_class, only: RELAX_OK
      use heat_rate_tools, only: lr_inv_ell,lr_L,lr_face_frac
      use gas_supply_tools, only: gs_cond
      use mpi_f08,         only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM,MPI_MAX,MPI_MIN
      use parallel,        only: MPI_REAL_WP
      use messager,        only: die
      use trace_mod, only: tstep,tit,tu
      implicit none
      class(amrmpcomp), intent(inout) :: fs
      real(WP), intent(in) :: dt,time,mu_g
      type(amrdata), intent(in) :: rates                       !< Conductances of the plane, as the heat step uses them
      logical, intent(in) :: profile                           !< Conductances of the modeled faces from the layer profile
      logical, intent(in) :: cell_layer                        !< Layer thickness of the face values from the cell and the outer gas, else from the fit
      real(WP), dimension(gs_nstat), intent(out) :: stats
      type(amrdata), intent(in), optional :: mu_field          !< Gas viscosity per cell, used in place of mu_g
      type(amrex_multifab) :: Cg,PL,CD,PD,YT,DN
      type(amrex_multifab), dimension(3) :: Ug,Vf,Mf,FD,dMg
      class(relax_igmix_max_ent_finite), pointer :: rlx
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP) :: dx,dxi,xcen
      real(WP), dimension(3) :: plo
      real(WP), dimension(2) :: gcv,gcp,gq,gR
      integer, dimension(3) :: dlo,dhi
      logical, dimension(3) :: rlo,rhi,per
      integer :: lvl,ierr,d
      ! Sums, maxima and minima over the ranks
      real(WP), dimension(34) :: ssum
      real(WP), dimension(17) :: smax
      real(WP), dimension(6) :: smin

      stats=0.0_WP
      ssum=0.0_WP
      smax=0.0_WP
      smin=huge(1.0_WP)
      if (allocated(gs_gface)) then
         do d=1,3
            call amrex_multifab_destroy(gs_gface(d))
         end do
         deallocate(gs_gface)
      end if
      if (fs%amr%clvl().lt.fs%amr%maxlvl) return
      lvl=fs%amr%maxlvl
      dx=fs%amr%dx(lvl); dxi=1.0_WP/dx
      if (abs(fs%amr%dy(lvl)-dx).gt.1.0e-10_WP*dx.or.abs(fs%amr%dz(lvl)-dx).gt.1.0e-10_WP*dx) call die('[gas_supply] cubic cells required')
      if (.not.fs%keep_gas_conv) call die('[gas_supply] keep_gas_conv must be set before the solver is initialized')
      plo=[fs%amr%xlo,fs%amr%ylo,fs%amr%zlo]
      dlo=fs%amr%geom(lvl)%domain%lo; dhi=fs%amr%geom(lvl)%domain%hi
      per=[fs%amr%xper,fs%amr%yper,fs%amr%zper]
      if (any(per.and.dhi-dlo+1.lt.2*nghost)) call die('[gas_supply] a periodic direction needs at least 2*nghost cells')
      rlo=fs%lo_bc.eq.BC_REFLECT.and..not.per; rhi=fs%hi_bc.eq.BC_REFLECT.and..not.per
      select type (g=>fs%gas)
      class is (igmix)
         gcv=g%cv(1:2); gcp=g%cp(1:2); gq=g%q(1:2); gR=g%R(1:2)
      class default
         call die('[gas_supply] the gas must be an igmix of vapor and air')
      end select
      select type (r=>fs%relax)
      class is (relax_igmix_max_ent_finite)
         rlx=>r
      class default
         call die('[gas_supply] the max-ent finite relaxation is required')
      end select

      ! Ghosted copies of the finest level; ghosts nobody fills read as liquid with zero flux
      call fs%amr%mfab_build(lvl=lvl,mfab=Cg,ncomp=CG_NC,nover=nghost)
      call fs%amr%mfab_build(lvl=lvl,mfab=PL,ncomp=PL_NC,nover=nghost)
      call fs%amr%mfab_build(lvl=lvl,mfab=CD,ncomp=CD_NC,nover=nghost)
      call fs%amr%mfab_build(lvl=lvl,mfab=PD,ncomp=PD_NC,nover=nghost)
      call fs%amr%mfab_build(lvl=lvl,mfab=YT,ncomp=7,nover=1)
      if (profile) then
         allocate(gs_gface(3))
         do d=1,3
            call fs%amr%mfab_build(lvl=lvl,mfab=gs_gface(d),ncomp=2,nover=0,atface=(eu(d).eq.1))
            call gs_gface(d)%setval(-1.0_WP)
         end do
      end if
      call fs%amr%mfab_build(lvl=lvl,mfab=DN,ncomp=7,nover=0)
      do d=1,3
         call fs%amr%mfab_build(lvl=lvl,mfab=Ug(d),ncomp=1,nover=nghost,atface=(eu(d).eq.1))
         call fs%amr%mfab_build(lvl=lvl,mfab=Vf(d),ncomp=1,nover=nghost,atface=(eu(d).eq.1))
         call fs%amr%mfab_build(lvl=lvl,mfab=Mf(d),ncomp=3,nover=0,atface=(eu(d).eq.1))
         call fs%amr%mfab_build(lvl=lvl,mfab=FD(d),ncomp=FD_NC,nover=0,atface=(eu(d).eq.1))
         call fs%amr%mfab_build(lvl=lvl,mfab=dMg(d),ncomp=1,nover=0,atface=(eu(d).eq.1))
         call Ug(d)%setval(0.0_WP); call Vf(d)%setval(0.0_WP)
      end do
      call Cg%setval(0.0_WP); call Cg%setval(1.0_WP,icomp=CG_VF,ncomp=1)
      call PL%setval(0.0_WP); call CD%setval(0.0_WP); call PD%setval(0.0_WP); call YT%setval(0.0_WP); call DN%setval(0.0_WP)

      call copy_fields()
      call interfacial_data()
      call edges_and_faces()
      call plane_data()
      if (profile) call profile_faces()
      call face_values()
      call donor_values()
      call update_cells()

      ! Restrict and fill, as the heat step
      call fs%restrict_Q(time)

      call MPI_ALLREDUCE(MPI_IN_PLACE,ssum,size(ssum),MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,smax,size(smax),MPI_REAL_WP,MPI_MAX,fs%amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,smin,size(smin),MPI_REAL_WP,MPI_MIN,fs%amr%comm,ierr)
      ! 1 interfacial, 2 without fit, 3 without T_I, 4 donor cells, 5 low-gas cells, 6 Y passes, 7 T passes, 8 unconverged
      stats(1:5)=ssum(1:5)
      stats(6)=smax(1); stats(7)=smax(2); stats(8)=ssum(6)
      ! 9 max |net corrected mass flux| of a cell, 10 max |dM|, 11 max |dM| on faces without gas
      stats(9)=smax(3); stats(10)=smax(4); stats(11)=smax(5)
      ! 12,13 change of total vapor and gas energy, 14,15 the sums of the absolute changes
      stats(12:15)=ssum(7:10)
      ! 16-19 new Tg and Yv range of the interfacial and first gas cells
      stats(16)=smin(1); stats(17)=smax(6); stats(18)=smin(2); stats(19)=smax(7)
      ! 20,21 share of |dM| in front of and behind the drop
      if (ssum(11)+ssum(12).gt.0.0_WP) then
         stats(20)=ssum(11)/(ssum(11)+ssum(12)); stats(21)=ssum(12)/(ssum(11)+ssum(12))
      end if
      ! 22 strips leaving the box, 23 largest reach
      stats(22)=ssum(13); stats(23)=smax(8)
      ! 24-27 donor values outside their range: count and largest excess of Y and T
      stats(24)=ssum(14); stats(25)=smax(9); stats(26)=ssum(15); stats(27)=smax(10)
      ! 28-35 tangential gas speed over the model speed in the bins 0-30,30-60,60-90,>90: before, then after
      do d=1,4
         if (ssum(23+d).gt.0.0_WP) then
            stats(27+d)=ssum(15+d)/ssum(23+d); stats(31+d)=ssum(19+d)/ssum(23+d)
         end if
      end do
      ! 36 continuity residual of the flow step, 37 |Vdot-Umid| on pure band faces, 38 candidate edges
      stats(36)=smax(11); stats(37)=smax(12); stats(38)=ssum(28)
      ! 39 other faces with dM, 40 of them taking the value of a cell without gas
      stats(39)=ssum(29); stats(40)=ssum(30)
      ! 41-44 new Tg and Yv range of the interfacial cells, 45-48 of the first gas cells
      stats(41:48)=[smin(3),smax(13),smin(4),smax(14),smin(5),smax(15),smin(6),smax(16)]
      ! 49,50 outflow faces with the end value, modeled and not; 51,52 profile and two-point faces; 53 largest factor
      stats(49:53)=[ssum(31),ssum(32),ssum(33),ssum(34),smax(17)]

      call amrex_multifab_destroy(Cg); call amrex_multifab_destroy(PL); call amrex_multifab_destroy(CD)
      call amrex_multifab_destroy(PD); call amrex_multifab_destroy(YT); call amrex_multifab_destroy(DN)
      do d=1,3
         call amrex_multifab_destroy(Ug(d)); call amrex_multifab_destroy(Vf(d)); call amrex_multifab_destroy(Mf(d))
         call amrex_multifab_destroy(FD(d)); call amrex_multifab_destroy(dMg(d))
      end do

   contains

      !> Unit index vector of direction d
      pure function eu(d) result(e)
         integer, intent(in) :: d
         integer, dimension(3) :: e
         e=0
         e(d)=1
      end function eu

      !> Mirror the ghosts of reflecting boundaries: sg(dd,c) sign of component c, pos(c)=dd if it is a position along dd
      subroutine mirror_ghosts(mf,cdir,sg,pos)
         type(amrex_multifab), intent(inout) :: mf
         integer, intent(in) :: cdir
         real(WP), dimension(:,:), intent(in) :: sg
         integer, dimension(:), intent(in) :: pos
         type(amrex_mfiter) :: mfi_m
         real(WP), dimension(:,:,:,:), contiguous, pointer :: p
         integer :: ii,jj,kk,dd,fh,off,c
         integer, dimension(3) :: ind,src
         real(WP) :: xb
         logical :: lo_side,hi_side
         call fs%amr%mfiter_build(lvl,mfi_m,tiling=.false.)
         do while (mfi_m%next())
            p=>mf%dataptr(mfi_m)
            ! Directions in turn, so that corner ghosts see the mirrored data of the previous direction
            do dd=1,3
               fh=dhi(dd); off=1
               if (dd.eq.cdir) then; fh=dhi(dd)+1; off=0; end if
               do kk=lbound(p,3),ubound(p,3); do jj=lbound(p,2),ubound(p,2); do ii=lbound(p,1),ubound(p,1)
                  ind=[ii,jj,kk]
                  lo_side=ind(dd).lt.dlo(dd).and.rlo(dd)
                  hi_side=ind(dd).gt.fh.and.rhi(dd)
                  if (.not.(lo_side.or.hi_side)) cycle
                  src=ind
                  if (lo_side) then
                     src(dd)=2*dlo(dd)-ind(dd)-off
                     xb=real(dlo(dd),WP)
                  else
                     src(dd)=2*fh+off-ind(dd)
                     xb=real(dhi(dd)+1,WP)
                  end if
                  do c=1,size(pos)
                     if (pos(c).eq.dd) then
                        p(ii,jj,kk,c)=2.0_WP*xb-p(src(1),src(2),src(3),c)
                     else
                        p(ii,jj,kk,c)=sg(dd,c)*p(src(1),src(2),src(3),c)
                     end if
                  end do
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi_m)
      end subroutine mirror_ghosts

      !> Shift the positions in the ghosts of periodic directions by the domain length: pos(c)=dd if component c is a position along dd
      subroutine shift_ghosts(mf,pos)
         type(amrex_multifab), intent(inout) :: mf
         integer, dimension(:), intent(in) :: pos
         type(amrex_mfiter) :: mfi_s
         real(WP), dimension(:,:,:,:), contiguous, pointer :: p
         integer, dimension(3) :: ind
         integer :: ii,jj,kk,c,len
         if (.not.any(per).or.all(pos.eq.0)) return
         call fs%amr%mfiter_build(lvl,mfi_s,tiling=.false.)
         do while (mfi_s%next())
            p=>mf%dataptr(mfi_s)
            do c=1,size(pos)
               if (pos(c).eq.0) cycle
               if (.not.per(pos(c))) cycle
               len=dhi(pos(c))-dlo(pos(c))+1
               do kk=lbound(p,3),ubound(p,3); do jj=lbound(p,2),ubound(p,2); do ii=lbound(p,1),ubound(p,1)
                  ind=[ii,jj,kk]
                  if (ind(pos(c)).lt.dlo(pos(c))) p(ii,jj,kk,c)=p(ii,jj,kk,c)-real(len,WP)
                  if (ind(pos(c)).gt.dhi(pos(c))) p(ii,jj,kk,c)=p(ii,jj,kk,c)+real(len,WP)
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi_s)
      end subroutine shift_ghosts

      !> Intra-level ghosts, then the mirrored ones
      subroutine fill_ghosts(mf,cdir,sg,pos)
         type(amrex_multifab), intent(inout) :: mf
         integer, intent(in) :: cdir
         real(WP), dimension(:,:), intent(in) :: sg
         integer, dimension(:), intent(in) :: pos
         call mf%fill_boundary(fs%amr%geom(lvl))
         call shift_ghosts(mf,pos)
         call mirror_ghosts(mf,cdir,sg,pos)
      end subroutine fill_ghosts

      !> Sign table: component c is a vector component along a(c) and b(c) (0: none)
      pure function signs(a,b) result(sg)
         integer, dimension(:), intent(in) :: a,b
         real(WP), dimension(3,size(a)) :: sg
         integer :: c,dd
         do c=1,size(a)
            do dd=1,3
               sg(dd,c)=1.0_WP
               if (a(c).eq.dd) sg(dd,c)=-sg(dd,c)
               if (b(c).eq.dd) sg(dd,c)=-sg(dd,c)
            end do
         end do
      end function signs

      !> Spec step 1: ghosted copies of the fields and of the convected fluxes, signs turned to +axis
      subroutine copy_fields()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pQ,pRHOG,pTG,pPG,pCG,pPLIC,pCgh,pPLh
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pUm,pUg,pVfg,pMf,pFl,pGc,pSLV,pBand
         real(WP), dimension(3) :: nraw,xc,p0
         real(WP) :: nn2,off
         integer :: i,j,k,a
         integer, dimension(3) :: fc,m
         type(amrex_box) :: fbx
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi); pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi)
            pTG=>fs%TG%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pPLIC=>fs%PLIC%dataptr(mfi); pCgh=>Cg%dataptr(mfi); pPLh=>PL%dataptr(mfi); pBand=>fs%band%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pCgh(i,j,k,CG_VF)=pVF(i,j,k,1)
               pCgh(i,j,k,CG_RHO)=pRHOG(i,j,k,1)
               pCgh(i,j,k,CG_TG)=pTG(i,j,k,1)
               ! Vapor fraction of the content, not clipped, so that values and balances agree
               if (pQ(i,j,k,2).gt.0.0_WP) pCgh(i,j,k,CG_YV)=pQ(i,j,k,fs%Yg_lo)/pQ(i,j,k,2)
               pCgh(i,j,k,CG_PG)=pPG(i,j,k,1)
               pCgh(i,j,k,CG_Q2)=pQ(i,j,k,2)
               pCgh(i,j,k,CG_XG:CG_XG+2)=(pCG(i,j,k,1:3)-plo)*dxi
               ! PLIC plane as a normal and a point, liquid on n.(x-p0)<0
               if (abs(pPLIC(i,j,k,4)).lt.1.0e9_WP) then
                  nraw=pPLIC(i,j,k,1:3); nn2=dot_product(nraw,nraw)
                  if (nn2.gt.0.0_WP) then
                     xc=plo+(real([i,j,k],WP)+0.5_WP)*dx
                     p0=xc-(dot_product(nraw,xc)-pPLIC(i,j,k,4))/nn2*nraw
                     pPLh(i,j,k,PL_FLG)=1.0_WP
                     pPLh(i,j,k,PL_N:PL_N+2)=nraw
                     pPLh(i,j,k,PL_X:PL_X+2)=(p0-plo)*dxi
                  end if
               end if
            end do; end do; end do
            do a=1,3
               m=eu(a)
               select case (a)
               case (1); pU=>fs%U%mf(lvl)%dataptr(mfi); pUm=>fs%Umid%mf(lvl)%dataptr(mfi); pFl=>fs%Fx(lvl)%dataptr(mfi)
               case (2); pU=>fs%V%mf(lvl)%dataptr(mfi); pUm=>fs%Vmid%mf(lvl)%dataptr(mfi); pFl=>fs%Fy(lvl)%dataptr(mfi)
               case (3); pU=>fs%W%mf(lvl)%dataptr(mfi); pUm=>fs%Wmid%mf(lvl)%dataptr(mfi); pFl=>fs%Fz(lvl)%dataptr(mfi)
               end select
               pUg=>Ug(a)%dataptr(mfi); pVfg=>Vf(a)%dataptr(mfi); pMf=>Mf(a)%dataptr(mfi)
               pGc=>fs%Gconv(a)%dataptr(mfi); pSLV=>fs%SLV(a)%dataptr(mfi)
               fbx=mfi%nodaltilebox(a)
               do k=fbx%lo(3),fbx%hi(3); do j=fbx%lo(2),fbx%hi(2); do i=fbx%lo(1),fbx%hi(1)
                  fc=[i,j,k]
                  pUg(i,j,k,1)=pU(i,j,k,1)
                  ! Gas volume flux per dx^2: swept volume on band faces; SLV is not set elsewhere (face velocity times area)
                  if (maxval(pBand(i-m(1):i,j-m(2):j,k-m(3):k,1)).gt.0.0_WP) then
                     pVfg(i,j,k,1)=pSLV(i,j,k,2)/(dt*dx*dx)
                     if (pVF(i,j,k,1).lt.VFlo.and.pVF(i-m(1),j-m(2),k-m(3),1).lt.VFlo) then
                        off=abs(pVfg(i,j,k,1)-pUm(i,j,k,1))
                        smax(12)=max(smax(12),off)
                     end if
                  else if (pVF(i,j,k,1).le.0.5_WP) then
                     pVfg(i,j,k,1)=pUm(i,j,k,1)
                  end if
                  pMf(i,j,k,1)=-pFl(i,j,k,2)
                  pMf(i,j,k,2)=-pGc(i,j,k,2)
                  pMf(i,j,k,3)=-pGc(i,j,k,1)
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call fill_ghosts(Cg,0,signs([0,0,0,0,0,0,1,2,3],[0,0,0,0,0,0,0,0,0]),[0,0,0,0,0,0,1,2,3])
         call fill_ghosts(PL,0,signs([0,1,2,3,1,2,3],[0,0,0,0,0,0,0]),[0,0,0,0,1,2,3])
         do a=1,3
            call Ug(a)%override_sync(fs%amr%geom(lvl)); call Vf(a)%override_sync(fs%amr%geom(lvl))
            call fill_ghosts(Ug(a),a,signs([a],[0]),[0])
            call fill_ghosts(Vf(a),a,signs([a],[0]),[0])
         end do
      end subroutine copy_fields

      !> Spec step 2: liquid velocity, laminar outer-flow fit and plane values of each interfacial cell
      subroutine interfacial_data()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPLIC,pCL,pCG,pCurv,pSD,pDiffG,pRHOG,pPG,pTG,pQ,pRhoD,pRA,pMU
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pV,pW,pCgh,pCD,pUm1,pUm2,pUm3
         real(WP), dimension(3,gs_nsmax) :: xf
         integer, dimension(gs_nsmax) :: ef
         real(WP), dimension(gs_nsmax) :: uf
         real(WP), dimension(3) :: n,nraw,xc,xI,xIi,ul,Us,t1,t2
         real(WP), dimension(3,3) :: Lg
         real(WP), dimension(2,2) :: La
         real(WP), dimension(2) :: y,mk
         real(WP), dimension(fs%nQ+3) :: qc
         integer, dimension(3) :: ic,lb
         real(WP) :: nn2,kappa,Sigma,dg,kg,trL,qu,nu,mu_c,rhoD,T0,eps,cp,Pr,L,ie,iev,Kc,Pj,UC,mdot,TI,Ql,YI,Yv
         integer :: i,j,k,ns,nfit,ierr_c
         logical :: ok
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pCurv=>fs%curv%dataptr(mfi); pSD=>fs%SD%dataptr(mfi); pDiffG=>fs%diffG%mf(lvl)%dataptr(mfi)
            pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi)
            pQ=>fs%Q%mf(lvl)%dataptr(mfi); pRhoD=>fs%rhoDG%mf(lvl)%dataptr(mfi); pRA=>rates%mf(lvl)%dataptr(mfi)
            pUm1=>fs%U%mf(lvl)%dataptr(mfi); pUm2=>fs%V%mf(lvl)%dataptr(mfi); pUm3=>fs%W%mf(lvl)%dataptr(mfi)
            if (present(mu_field)) pMU=>mu_field%mf(lvl)%dataptr(mfi)
            pCgh=>Cg%dataptr(mfi); pCD=>CD%dataptr(mfi)
            pU=>Ug(1)%dataptr(mfi); pV=>Ug(2)%dataptr(mfi); pW=>Ug(3)%dataptr(mfi)
            lb=[lbound(pCgh,1),lbound(pCgh,2),lbound(pCgh,3)]
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               ! Interfacial cells as get_heat_rate defines them
               if (abs(pPLIC(i,j,k,4)).ge.1.0e9_WP.or.pSD(i,j,k,1).le.0.0_WP.or.pDiffG(i,j,k,1).le.0.0_WP) cycle
               ic=[i,j,k]
               xc=plo+(real(ic,WP)+0.5_WP)*dx
               nraw=pPLIC(i,j,k,1:3); nn2=dot_product(nraw,nraw)
               n=nraw/sqrt(nn2)
               n=sign(1.0_WP,dot_product(n,pCG(i,j,k,1:3)-pCL(i,j,k,1:3)))*n
               xI=xc-(dot_product(nraw,xc)-pPLIC(i,j,k,4))/nn2*nraw
               xIi=(xI-plo)*dxi
               Sigma=pSD(i,j,k,1)
               dg=abs(dot_product(n,pCG(i,j,k,1:3)-xI))*dxi
               kg=pDiffG(i,j,k,1)
               kappa=pCurv(i,j,k,1)*dx
               ssum(1)=ssum(1)+1.0_WP
               pCD(i,j,k,CD_FLG)=1.0_WP
               pCD(i,j,k,CD_N:CD_N+2)=n
               pCD(i,j,k,CD_X:CD_X+2)=xIi
               pCD(i,j,k,CD_KAP)=kappa
               pCD(i,j,k,CD_SIG)=Sigma
               pCD(i,j,k,CD_DG)=dg
               call gs_ul(ic,lb,pCgh(:,:,:,CG_VF),pU(:,:,:,1),pV(:,:,:,1),pW(:,:,:,1),VFhi,xIi,ul)
               pCD(i,j,k,CD_UL:CD_UL+2)=ul
               ! Gas composition, heat capacity, Prandtl and Schmidt numbers as get_heat_rate
               y=0.0_WP
               if (pQ(i,j,k,2).gt.0.0_WP) y(1)=max(0.0_WP,min(pQ(i,j,k,fs%Yg_lo)/pQ(i,j,k,2),1.0_WP))
               y(2)=max(0.0_WP,1.0_WP-y(1))
               Yv=y(1)
               ok=.false.; ie=0.0_WP; iev=0.0_WP
               if (kg.gt.0.0_WP.and.pRHOG(i,j,k,1).gt.0.0_WP.and.pTG(i,j,k,1).gt.0.0_WP) then
                  mu_c=mu_g; if (present(mu_field)) mu_c=pMU(i,j,k,1)
                  nu=mu_c/pRHOG(i,j,k,1)*dxi
                  call gs_candidates(ic,lb,pCgh(:,:,:,CG_VF),pU(:,:,:,1),pV(:,:,:,1),pW(:,:,:,1),VFlo,ns,xf,ef,uf)
                  call gs_fit(ns,xf(:,1:ns),ef(1:ns),uf(1:ns),ul,n,xIi,kappa,nu,Us,La,trL,qu,nfit,ok)
                  if (ok) then
                     T0=pTG(i,j,k,1); eps=1.0e-6_WP
                     cp=(fs%gas%get_h_from_p_T(p=pPG(i,j,k,1),T=T0*(1.0_WP+eps),y=y)-fs%gas%get_h_from_p_T(p=pPG(i,j,k,1),T=T0*(1.0_WP-eps),y=y))/(2.0_WP*eps*T0)
                     Pr=mu_c*cp/kg
                     L=lr_L(kappa,1.0_WP,3)
                     ie=lr_inv_ell(max(trL,0.0_WP),sqrt(sum(Us**2)),nu,Pr,L,3)
                     rhoD=pRhoD(i,j,k,1)
                     if (rhoD.gt.0.0_WP) iev=lr_inv_ell(max(trL,0.0_WP),sqrt(sum(Us**2)),nu,mu_c/rhoD,L,3)
                  end if
               end if
               if (ok) then
                  pCD(i,j,k,CD_FLG)=2.0_WP
                  call gs_tangents(n,t1,t2)
                  do ns=1,3
                     Lg(:,ns)=La(1,1)*t1*t1(ns)+La(1,2)*(t1*t2(ns)+t2*t1(ns))+La(2,2)*t2*t2(ns)
                  end do
                  pCD(i,j,k,CD_US:CD_US+2)=Us
                  pCD(i,j,k,CD_LG:CD_LG+5)=[Lg(1,1),Lg(1,2),Lg(1,3),Lg(2,2),Lg(2,3),Lg(3,3)]
                  pCD(i,j,k,CD_QU)=qu
                  pCD(i,j,k,CD_IT)=ie
                  pCD(i,j,k,CD_IV)=iev
               else
                  ssum(2)=ssum(2)+1.0_WP
               end if
               ! Plane values T_I, mdot_I from the plane conductances, Y_I (decision 7); cell state as the heat step
               mk=max(pQ(i,j,k,1:2),0.0_WP)
               Kc=cell_kin(pQ,pUm1,pUm2,pUm3,i,j,k)
               qc=0.0_WP
               qc(1:2)=pQ(i,j,k,1:2)
               qc(3:4)=pQ(i,j,k,3:4)-mk/max(sum(mk),fs%rho_floor)*Kc
               qc(8:)=pQ(i,j,k,5:fs%nQ)
               Pj=fs%sigma*pCurv(i,j,k,1)
               ! T_I and mdot of the plane model of the heat step
               if (rlx%plane_nonlinear) then
                  call rlx%get_plane(VF=pVF(i,j,k,1),Q=qc,Pjump=Pj,Ul=pRA(i,j,k,1),Ug=pRA(i,j,k,2),kap=pRA(i,j,k,3),ierr=ierr_c,mdot=mdot,TI=TI,Ql=Ql)
               else
                  call rlx%get_UpsilonC(VF=pVF(i,j,k,1),Q=qc,Pjump=Pj,Ul=pRA(i,j,k,1),Ug=pRA(i,j,k,2),kap=pRA(i,j,k,3),UC=UC,ierr=ierr_c,mdot=mdot,TI=TI)
               end if
               if (ierr_c.ne.RELAX_OK) then
                  TI=0.0_WP; mdot=0.0_WP
               end if
               YI=Yv
               if (pRA(i,j,k,3).gt.0.0_WP) YI=1.0_WP-(1.0_WP-Yv)*exp(-mdot/pRA(i,j,k,3))
               if (TI.le.0.0_WP) ssum(3)=ssum(3)+1.0_WP
               pCD(i,j,k,CD_TI)=max(TI,0.0_WP)
               pCD(i,j,k,CD_YI)=YI
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call fill_ghosts(CD,0, &
         &    signs([0,1,2,3,1,2,3,0,0,1,2,3,1,2,3,1,1,1,2,2,3,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3,2,3,3,0,0,0,0,0,0]), &
         &         [0,0,0,0,1,2,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0])
      end subroutine interfacial_data

      !> Kinetic energy of a cell from its face velocities and the face densities, as the heat step
      real(WP) function cell_kin(pQ,pU,pV,pW,i,j,k) result(ke)
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pQ,pU,pV,pW
         integer, intent(in) :: i,j,k
         ke=0.25_WP*(max(0.5_WP*sum(pQ(i-1:i,j,k,1:2)),fs%rho_floor)*pU(i,j,k,1)**2+max(0.5_WP*sum(pQ(i:i+1,j,k,1:2)),fs%rho_floor)*pU(i+1,j,k,1)**2 &
         &          +max(0.5_WP*sum(pQ(i,j-1:j,k,1:2)),fs%rho_floor)*pV(i,j,k,1)**2+max(0.5_WP*sum(pQ(i,j:j+1,k,1:2)),fs%rho_floor)*pV(i,j+1,k,1)**2 &
         &          +max(0.5_WP*sum(pQ(i,j,k-1:k,1:2)),fs%rho_floor)*pW(i,j,k,1)**2+max(0.5_WP*sum(pQ(i,j,k:k+1,1:2)),fs%rho_floor)*pW(i,j,k+1,1)**2)
      end function cell_kin

      !> Surface gradient of a cell in the tangents of its normal, from its global form
      pure subroutine local_La(Lg6,n,La)
         real(WP), dimension(6), intent(in) :: Lg6
         real(WP), dimension(3), intent(in) :: n
         real(WP), dimension(2,2), intent(out) :: La
         real(WP), dimension(3) :: t1,t2,v1,v2
         real(WP), dimension(3,3) :: Lg
         Lg(:,1)=[Lg6(1),Lg6(2),Lg6(3)]
         Lg(:,2)=[Lg6(2),Lg6(4),Lg6(5)]
         Lg(:,3)=[Lg6(3),Lg6(5),Lg6(6)]
         call gs_tangents(n,t1,t2)
         v1=matmul(Lg,t1); v2=matmul(Lg,t2)
         La(1,1)=dot_product(t1,v1); La(1,2)=dot_product(t1,v2)
         La(2,1)=La(1,2);            La(2,2)=dot_product(t2,v2)
      end subroutine local_La

      !> Gas fraction of the face of normal a at index fc given by the plane (or volume fraction) of cell c
      real(WP) function face_gas(pPL,pVF,c,a,fc) result(g)
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pPL,pVF
         integer, dimension(3), intent(in) :: c,fc
         integer, intent(in) :: a
         real(WP), dimension(3) :: nr
         integer :: a1,a2
         if (pPL(c(1),c(2),c(3),PL_FLG).gt.0.0_WP) then
            nr=pPL(c(1),c(2),c(3),PL_N:PL_N+2)
            a1=mod(a,3)+1; a2=mod(a+1,3)+1
            g=1.0_WP-lr_face_frac(dot_product(nr,real(fc,WP)-pPL(c(1),c(2),c(3),PL_X:PL_X+2)),nr(a1),nr(a2))
         else
            g=merge(1.0_WP,0.0_WP,pVF(c(1),c(2),c(3),CG_VF).lt.0.5_WP)
         end if
      end function face_gas

      !> Spec steps 3 to 5: node normals and heights, edge corrections and their circulation
      subroutine edges_and_faces()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pCgh,pPL,pCD,pVx,pVy,pVz,pdM
         real(WP), dimension(:,:,:), allocatable :: Wn,En,af1,af2,af3,zx,zy,zz
         real(WP), dimension(:,:,:,:), allocatable :: Nn,Am,Wm,dA,AsT,EeT
         real(WP), dimension(:,:,:,:,:), allocatable :: Ue
         logical, dimension(:,:,:,:), allocatable :: cand
         integer, dimension(3) :: lo,hi,glo,ghi,c,e,nd,ea,eb,fc,reach,lo_e,hi_e
         real(WP), dimension(3) :: n,xI,x,xa,xb,na,nb,t1,t2,tf1,tf2,nf,Us,ulm
         real(WP), dimension(2,2) :: La
         real(WP) :: eta,s1,s2,rho_R,arc,hk,w,e1,e2,em,Asol,Apart,rhoe,mrho,T
         integer :: i,j,k,a,b,b1,b2,m1,m2,ii,jj,kk,nrho
         logical :: inside,dry
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pCgh=>Cg%dataptr(mfi); pPL=>PL%dataptr(mfi); pCD=>CD%dataptr(mfi)
            pVx=>Vf(1)%dataptr(mfi); pVy=>Vf(2)%dataptr(mfi); pVz=>Vf(3)%dataptr(mfi)
            bx=mfi%tilebox()
            lo=bx%lo; hi=bx%hi
            glo=lo-nghost; ghi=hi+nghost
            ! A box with no interfacial cell in reach has neither modeled faces nor corrections
            if (.not.any(pCD(:,:,:,CD_FLG).ge.1.0_WP)) then
               do a=1,3
                  pdM=>dMg(a)%dataptr(mfi); pdM=0.0_WP
                  pdM=>FD(a)%dataptr(mfi); pdM=0.0_WP
               end do
               cycle
            end if
            ! Gas fraction of every face of the ghost box (a_f, zero if either cell gives zero)
            allocate(af1(glo(1):ghi(1)+1,glo(2):ghi(2),glo(3):ghi(3)),af2(glo(1):ghi(1),glo(2):ghi(2)+1,glo(3):ghi(3)),af3(glo(1):ghi(1),glo(2):ghi(2),glo(3):ghi(3)+1))
            allocate(zx(glo(1):ghi(1)+1,glo(2):ghi(2),glo(3):ghi(3)),zy(glo(1):ghi(1),glo(2):ghi(2)+1,glo(3):ghi(3)),zz(glo(1):ghi(1),glo(2):ghi(2),glo(3):ghi(3)+1))
            af1=0.0_WP; af2=0.0_WP; af3=0.0_WP; zx=0.0_WP; zy=0.0_WP; zz=0.0_WP
            do k=glo(3),ghi(3); do j=glo(2),ghi(2); do i=glo(1)+1,ghi(1)
               e1=face_gas(pPL,pCgh,[i-1,j,k],1,[i,j,k]); e2=face_gas(pPL,pCgh,[i,j,k],1,[i,j,k])
               if (e1.gt.0.0_WP.and.e2.gt.0.0_WP) af1(i,j,k)=0.5_WP*(e1+e2)
            end do; end do; end do
            do k=glo(3),ghi(3); do j=glo(2)+1,ghi(2); do i=glo(1),ghi(1)
               e1=face_gas(pPL,pCgh,[i,j-1,k],2,[i,j,k]); e2=face_gas(pPL,pCgh,[i,j,k],2,[i,j,k])
               if (e1.gt.0.0_WP.and.e2.gt.0.0_WP) af2(i,j,k)=0.5_WP*(e1+e2)
            end do; end do; end do
            do k=glo(3)+1,ghi(3); do j=glo(2),ghi(2); do i=glo(1),ghi(1)
               e1=face_gas(pPL,pCgh,[i,j,k-1],3,[i,j,k]); e2=face_gas(pPL,pCgh,[i,j,k],3,[i,j,k])
               if (e1.gt.0.0_WP.and.e2.gt.0.0_WP) af3(i,j,k)=0.5_WP*(e1+e2)
            end do; end do; end do
            ! Node normals and heights from the interfacial cells within an arc of 2.5 (cells in index order)
            allocate(Wn(lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1),En(lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1))
            allocate(Nn(3,lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1))
            Wn=0.0_WP; En=0.0_WP; Nn=0.0_WP
            do kk=glo(3),ghi(3); do jj=glo(2),ghi(2); do ii=glo(1),ghi(1)
               if (pCD(ii,jj,kk,CD_FLG).lt.1.0_WP) cycle
               c=[ii,jj,kk]
               n=pCD(ii,jj,kk,CD_N:CD_N+2); xI=pCD(ii,jj,kk,CD_X:CD_X+2); hk=0.5_WP*pCD(ii,jj,kk,CD_KAP)
               call gs_tangents(n,t1,t2)
               do k=max(c(3)-4,lo(3)),min(c(3)+5,hi(3)+1); do j=max(c(2)-4,lo(2)),min(c(2)+5,hi(2)+1); do i=max(c(1)-4,lo(1)),min(c(1)+5,hi(1)+1)
                  x=real([i,j,k],WP)
                  call gs_surf(x,n,xI,hk,t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
                  if (arc.ge.2.5_WP.or.rho_R.lt.gs_wmin) cycle
                  w=(1.0_WP-arc/2.5_WP)*pCD(ii,jj,kk,CD_SIG)
                  Wn(i,j,k)=Wn(i,j,k)+w
                  En(i,j,k)=En(i,j,k)+w*eta
                  Nn(:,i,j,k)=Nn(:,i,j,k)+w*nf
               end do; end do; end do
            end do; end do; end do
            ! Candidate edges: eta(midpoint)<4 and not dry (decision 4)
            allocate(cand(3,lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1),Am(3,lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1))
            allocate(Wm(3,lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1),Ue(3,3,lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1))
            allocate(dA(3,lo(1):hi(1)+1,lo(2):hi(2)+1,lo(3):hi(3)+1))
            cand=.false.; Am=0.0_WP; Wm=0.0_WP; Ue=0.0_WP; dA=0.0_WP
            allocate(AsT,mold=dA); allocate(EeT,mold=dA); AsT=0.0_WP; EeT=0.0_WP
            do a=1,3
               lo_e=lo; hi_e=hi+1; hi_e(a)=hi(a)
               do k=lo_e(3),hi_e(3); do j=lo_e(2),hi_e(2); do i=lo_e(1),hi_e(1)
                  e=[i,j,k]; nd=e+eu(a)
                  if (Wn(e(1),e(2),e(3)).le.0.0_WP.or.Wn(nd(1),nd(2),nd(3)).le.0.0_WP) cycle
                  em=0.5_WP*(En(e(1),e(2),e(3))/Wn(e(1),e(2),e(3))+En(nd(1),nd(2),nd(3))/Wn(nd(1),nd(2),nd(3)))
                  if (em.ge.4.0_WP) cycle
                  b1=mod(a,3)+1; b2=mod(a+1,3)+1
                  dry=.false.
                  do m1=1,2
                     b=merge(b1,b2,m1.eq.1)
                     do m2=0,1
                        fc=e-m2*eu(merge(b2,b1,m1.eq.1))
                        select case (b)
                        case (1); dry=dry.or.af1(fc(1),fc(2),fc(3)).le.0.0_WP
                        case (2); dry=dry.or.af2(fc(1),fc(2),fc(3)).le.0.0_WP
                        case (3); dry=dry.or.af3(fc(1),fc(2),fc(3)).le.0.0_WP
                        end select
                     end do
                  end do
                  cand(a,i,j,k)=.not.dry
               end do; end do; end do
            end do
            ! Model edge values and liquid velocity over the fitted cells within an arc of 2.5 (cells in index order)
            do kk=glo(3),ghi(3); do jj=glo(2),ghi(2); do ii=glo(1),ghi(1)
               if (pCD(ii,jj,kk,CD_FLG).lt.2.0_WP) cycle
               c=[ii,jj,kk]
               n=pCD(ii,jj,kk,CD_N:CD_N+2); xI=pCD(ii,jj,kk,CD_X:CD_X+2); hk=0.5_WP*pCD(ii,jj,kk,CD_KAP)
               Us=pCD(ii,jj,kk,CD_US:CD_US+2)
               call local_La(pCD(ii,jj,kk,CD_LG:CD_LG+5),n,La)
               call gs_tangents(n,t1,t2)
               do a=1,3
                  lo_e=max(c-4,lo); hi_e=min(c+5,hi+1); hi_e(a)=min(c(a)+5,hi(a))
                  do k=lo_e(3),hi_e(3); do j=lo_e(2),hi_e(2); do i=lo_e(1),hi_e(1)
                     if (.not.cand(a,i,j,k)) cycle
                     xa=real([i,j,k],WP); xb=xa+real(eu(a),WP)
                     x=0.5_WP*(xa+xb)
                     call gs_surf(x,n,xI,hk,t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
                     if (arc.ge.2.5_WP.or.rho_R.lt.gs_wmin) cycle
                     w=(1.0_WP-arc/2.5_WP)*pCD(ii,jj,kk,CD_SIG)
                     Am(a,i,j,k)=Am(a,i,j,k)+w*gs_edge_model(xa,xb,n,xI,pCD(ii,jj,kk,CD_KAP),Us,La,pCD(ii,jj,kk,CD_QU))
                     Ue(:,a,i,j,k)=Ue(:,a,i,j,k)+w*pCD(ii,jj,kk,CD_UL:CD_UL+2)
                     Wm(a,i,j,k)=Wm(a,i,j,k)+w
                  end do; end do; end do
               end do
            end do; end do; end do
            ! Edge values of the correction: rho_e*ramp*(A_mod-A_sol), zero without a fitted cell (decisions 5, 11)
            do a=1,3
               lo_e=lo; hi_e=hi+1; hi_e(a)=hi(a)
               do k=lo_e(3),hi_e(3); do j=lo_e(2),hi_e(2); do i=lo_e(1),hi_e(1)
                  if (.not.cand(a,i,j,k).or.Wm(a,i,j,k).le.0.0_WP) cycle
                  e=[i,j,k]; nd=e+eu(a)
                  ssum(28)=ssum(28)+1.0_WP
                  e1=En(e(1),e(2),e(3))/Wn(e(1),e(2),e(3)); e2=En(nd(1),nd(2),nd(3))/Wn(nd(1),nd(2),nd(3))
                  na=Nn(:,e(1),e(2),e(3)); na=na/sqrt(sum(na**2))
                  nb=Nn(:,nd(1),nd(2),nd(3)); nb=nb/sqrt(sum(nb**2))
                  xa=real(e,WP); xb=real(nd,WP)
                  T=max(0.0_WP,max(e1,e2)+gs_depth)
                  ulm=Ue(:,a,i,j,k)/Wm(a,i,j,k)
                  reach=0
                  call gs_strip(xa,xb,na,nb,T,glo,ghi,pVx(:,:,:,1),pVy(:,:,:,1),pVz(:,:,:,1),Asol,inside,reach=reach)
                  if (.not.inside) ssum(13)=ssum(13)+1.0_WP
                  smax(8)=max(smax(8),real(maxval(reach),WP))
                  call gs_strip(xa,xb,na,nb,T,glo,ghi,af1,zy,zz,Apart,inside)
                  Asol=Asol-ulm(1)*Apart
                  call gs_strip(xa,xb,na,nb,T,glo,ghi,zx,af2,zz,Apart,inside)
                  Asol=Asol-ulm(2)*Apart
                  call gs_strip(xa,xb,na,nb,T,glo,ghi,zx,zy,af3,Apart,inside)
                  Asol=Asol-ulm(3)*Apart
                  ! rho_e: mean gas density of the adjacent cells that hold gas
                  b1=mod(a,3)+1; b2=mod(a+1,3)+1
                  mrho=0.0_WP; nrho=0
                  do m1=0,1; do m2=0,1
                     c=e-m1*eu(b1)-m2*eu(b2)
                     if (pCgh(c(1),c(2),c(3),CG_VF).le.VFhi.and.pCgh(c(1),c(2),c(3),CG_Q2).gt.0.0_WP) then
                        mrho=mrho+pCgh(c(1),c(2),c(3),CG_RHO)
                        nrho=nrho+1
                     end if
                  end do; end do
                  AsT(a,i,j,k)=Asol; EeT(a,i,j,k)=0.5_WP*(e1+e2)
                  if (nrho.eq.0) cycle
                  rhoe=mrho/real(nrho,WP)
                  dA(a,i,j,k)=rhoe*gs_ramp(0.5_WP*(e1+e2))*(Am(a,i,j,k)/Wm(a,i,j,k)-Asol)
               end do; end do; end do
            end do
            ! TRACE edges of cells with little gas
            do k=lo(3),hi(3); do j=lo(2),hi(2); do i=lo(1),hi(1)
               if (.not.trsmall(1.0_WP-pCgh(i,j,k,CG_VF),i,j,k)) cycle
               write(tu,'(a,2i6,3i5,a,es14.6,a,6es12.4)') 'EDGES ',tstep,tit,i,j,k,' vg ',1.0_WP-pCgh(i,j,k,CG_VF),' af xl,xh,yl,yh,zl,zh ',af1(i,j,k),af1(i+1,j,k),af2(i,j,k),af2(i,j+1,k),af3(i,j,k),af3(i,j,k+1)
               do a=1,3
                  b1=mod(a,3)+1; b2=mod(a+1,3)+1
                  do m2=0,1; do m1=0,1
                     e=[i,j,k]+m1*eu(b1)+m2*eu(b2)
                     write(tu,'(a,i2,3i5,a,l2,a,4es13.5)') '   edge dir',a,e,' cand',cand(a,e(1),e(2),e(3)),' eta,Amod,Asol,dA ',EeT(a,e(1),e(2),e(3)),Am(a,e(1),e(2),e(3))/max(Wm(a,e(1),e(2),e(3)),tiny(1.0_WP)),AsT(a,e(1),e(2),e(3)),dA(a,e(1),e(2),e(3))
                  end do; end do
               end do
            end do; end do; end do
            ! Face corrections as the circulation of the edge values, and the face gas fractions
            do a=1,3
               b1=mod(a,3)+1; b2=mod(a+1,3)+1
               ea=eu(b1); eb=eu(b2)
               pdM=>dMg(a)%dataptr(mfi)
               hi_e=hi; hi_e(a)=hi(a)+1
               do k=lo(3),hi_e(3); do j=lo(2),hi_e(2); do i=lo(1),hi_e(1)
                  pdM(i,j,k,1)=dA(b2,i+ea(1),j+ea(2),k+ea(3))-dA(b2,i,j,k)-dA(b1,i+eb(1),j+eb(2),k+eb(3))+dA(b1,i,j,k)
               end do; end do; end do
            end do
            block
               real(WP), dimension(:,:,:,:), contiguous, pointer :: pFD
               do a=1,3
                  pFD=>FD(a)%dataptr(mfi)
                  hi_e=hi; hi_e(a)=hi(a)+1
                  do k=lo(3),hi_e(3); do j=lo(2),hi_e(2); do i=lo(1),hi_e(1)
                     pFD(i,j,k,:)=0.0_WP
                     select case (a)
                     case (1); pFD(i,j,k,FD_AF)=af1(i,j,k)
                     case (2); pFD(i,j,k,FD_AF)=af2(i,j,k)
                     case (3); pFD(i,j,k,FD_AF)=af3(i,j,k)
                     end select
                  end do; end do; end do
               end do
            end block
            deallocate(af1,af2,af3,zx,zy,zz,Wn,En,Nn,cand,Am,Wm,Ue,dA,AsT,EeT)
         end do
         call fs%amr%mfiter_destroy(mfi)
      end subroutine edges_and_faces

      !> Plane data of each gas cell (own if interfacial, else the weighted mean within 2.5), cell class and model velocity
      subroutine plane_data()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pCgh,pCD,pPD
         real(WP), dimension(3) :: n,xI,x,xc,xg,t1,t2,tf1,tf2,nf,Us,nm,um,ulm
         real(WP), dimension(2,2) :: La
         real(WP), dimension(2) :: U
         real(WP), dimension(6) :: s
         integer, dimension(3) :: c,q
         real(WP) :: eta,s1,s2,rho_R,arc,hk,w,Wt,Wf,et,Wu,xlq,vlq,hkm
         logical, dimension(:,:,:), allocatable :: near
         integer :: i,j,k,ii,jj,kk,cls,a
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
         real(WP), dimension(2) :: cen
         ! Streamwise position of the drop, the liquid centroid
         cen=0.0_WP
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               xlq=real(i,WP)+0.5_WP; vlq=pVF(i,j,k,1)
               cen=cen+[vlq*xlq,vlq]
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call MPI_ALLREDUCE(MPI_IN_PLACE,cen,2,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
         xcen=0.0_WP; if (cen(2).gt.0.0_WP) xcen=cen(1)/cen(2)
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pCgh=>Cg%dataptr(mfi); pCD=>CD%dataptr(mfi); pPD=>PD%dataptr(mfi)
            bx=mfi%tilebox()
            ! Plane data are needed within two cells of an interfacial cell (upwind cells of the modeled faces)
            allocate(near(bx%lo(1):bx%hi(1),bx%lo(2):bx%hi(2),bx%lo(3):bx%hi(3)))
            near=.false.
            do kk=bx%lo(3)-2,bx%hi(3)+2; do jj=bx%lo(2)-2,bx%hi(2)+2; do ii=bx%lo(1)-2,bx%hi(1)+2
               if (pCD(ii,jj,kk,CD_FLG).lt.1.0_WP) cycle
               near(max(ii-2,bx%lo(1)):min(ii+2,bx%hi(1)),max(jj-2,bx%lo(2)):min(jj+2,bx%hi(2)),max(kk-2,bx%lo(3)):min(kk+2,bx%hi(3)))=.true.
            end do; end do; end do
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               ! Class: 2 interfacial, 1 first pure gas cell, 0 otherwise
               cls=0
               if (pCD(i,j,k,CD_FLG).ge.1.0_WP) then
                  cls=2
               else if (pCgh(i,j,k,CG_VF).lt.VFlo.and.pCgh(i,j,k,CG_Q2).gt.0.0_WP) then
                  do a=1,3
                     q=eu(a)
                     if (pCD(i-q(1),j-q(2),k-q(3),CD_FLG).ge.1.0_WP.or.pCD(i+q(1),j+q(2),k+q(3),CD_FLG).ge.1.0_WP) cls=1
                  end do
               end if
               pPD(i,j,k,PD_CLS)=real(cls,WP)
               ! Interfacial cells keep their plane data even without gas, so that gas passing through takes the donor value
               if (.not.near(i,j,k)) cycle
               if (cls.ne.2.and.(pCgh(i,j,k,CG_VF).gt.VFhi.or.pCgh(i,j,k,CG_Q2).le.0.0_WP)) cycle
               xc=real([i,j,k],WP)+0.5_WP
               xg=pCgh(i,j,k,CG_XG:CG_XG+2)
               Wt=0.0_WP; Wf=0.0_WP; Wu=0.0_WP
               nm=0.0_WP; et=0.0_WP; s=0.0_WP; hkm=0.0_WP; um=0.0_WP; ulm=0.0_WP
               do kk=k-5,k+5; do jj=j-5,j+5; do ii=i-5,i+5
                  if (pCD(ii,jj,kk,CD_FLG).lt.2.0_WP) cycle
                  c=[ii,jj,kk]
                  n=pCD(ii,jj,kk,CD_N:CD_N+2); xI=pCD(ii,jj,kk,CD_X:CD_X+2); hk=0.5_WP*pCD(ii,jj,kk,CD_KAP)
                  call gs_tangents(n,t1,t2)
                  call gs_surf(xc,n,xI,hk,t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
                  if (arc.lt.2.5_WP.and.rho_R.ge.gs_wmin.and.pCD(ii,jj,kk,CD_TI).gt.0.0_WP) then
                     w=(1.0_WP-arc/2.5_WP)*pCD(ii,jj,kk,CD_SIG)
                     Wt=Wt+w
                     nm=nm+w*nf
                     et=et+w*eta
                     hkm=hkm+w*hk
                     s=s+w*[pCD(ii,jj,kk,CD_IT),pCD(ii,jj,kk,CD_IV),pCD(ii,jj,kk,CD_QU),pCD(ii,jj,kk,CD_TI),pCD(ii,jj,kk,CD_YI),0.0_WP]
                  end if
                  ! Model velocity at the gas barycentre, for the statistics
                  call gs_surf(xg,n,xI,hk,t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
                  if (arc.lt.2.5_WP.and.rho_R.ge.gs_wmin.and.eta.gt.0.0_WP) then
                     w=(1.0_WP-arc/2.5_WP)*pCD(ii,jj,kk,CD_SIG)
                     Us=pCD(ii,jj,kk,CD_US:CD_US+2)
                     call local_La(pCD(ii,jj,kk,CD_LG:CD_LG+5),n,La)
                     ! Tangential model velocity (1/r)d(rU)/dr of the flux function U, r=1+kappa*eta/2
                     U=(gs_Umod(eta+1.0e-4_WP,s1,s2,pCD(ii,jj,kk,CD_KAP),[dot_product(Us,t1),dot_product(Us,t2)],La,pCD(ii,jj,kk,CD_QU)) &
                     & -gs_Umod(max(eta-1.0e-4_WP,0.0_WP),s1,s2,pCD(ii,jj,kk,CD_KAP),[dot_product(Us,t1),dot_product(Us,t2)],La,pCD(ii,jj,kk,CD_QU)))/(eta+1.0e-4_WP-max(eta-1.0e-4_WP,0.0_WP))
                     if (1.0_WP+hk*eta.gt.gs_wmin) U=U+hk/(1.0_WP+hk*eta)*gs_Umod(eta,s1,s2,pCD(ii,jj,kk,CD_KAP),[dot_product(Us,t1),dot_product(Us,t2)],La,pCD(ii,jj,kk,CD_QU))
                     um=um+w*(U(1)*tf1+U(2)*tf2)
                     ulm=ulm+w*pCD(ii,jj,kk,CD_UL:CD_UL+2)
                     Wu=Wu+w
                  end if
               end do; end do; end do
               if (Wu.gt.0.0_WP) then
                  pPD(i,j,k,PD_UM:PD_UM+2)=um/Wu
                  pPD(i,j,k,PD_UL:PD_UL+2)=ulm/Wu
               end if
               if (cls.eq.2) then
                  ! Own plane data of a fitted interfacial cell with a plane temperature
                  pPD(i,j,k,PD_NU:PD_NU+2)=pCD(i,j,k,CD_N:CD_N+2)
                  if (pCD(i,j,k,CD_FLG).lt.2.0_WP.or.pCD(i,j,k,CD_TI).le.0.0_WP) cycle
                  pPD(i,j,k,PD_FLG)=1.0_WP
                  pPD(i,j,k,PD_N:PD_N+2)=pCD(i,j,k,CD_N:CD_N+2)
                  pPD(i,j,k,PD_X:PD_X+2)=pCD(i,j,k,CD_X:CD_X+2)
                  pPD(i,j,k,PD_HU)=pCD(i,j,k,CD_DG)
                  pPD(i,j,k,PD_IN)=1.0_WP
                  pPD(i,j,k,PD_HK)=0.5_WP*pCD(i,j,k,CD_KAP)
                  pPD(i,j,k,PD_IT)=pCD(i,j,k,CD_IT); pPD(i,j,k,PD_IV)=pCD(i,j,k,CD_IV); pPD(i,j,k,PD_QU)=pCD(i,j,k,CD_QU)
                  pPD(i,j,k,PD_TI)=pCD(i,j,k,CD_TI); pPD(i,j,k,PD_YI)=pCD(i,j,k,CD_YI)
               else
                  if (Wt.le.0.0_WP.or.sum(nm**2).le.0.0_WP) cycle
                  nm=nm/sqrt(sum(nm**2))
                  et=et/Wt
                  s=s/Wt
                  pPD(i,j,k,PD_FLG)=1.0_WP
                  pPD(i,j,k,PD_N:PD_N+2)=nm
                  pPD(i,j,k,PD_NU:PD_NU+2)=nm
                  pPD(i,j,k,PD_X:PD_X+2)=xc-et*nm
                  pPD(i,j,k,PD_HU)=et
                  pPD(i,j,k,PD_IN)=0.0_WP
                  pPD(i,j,k,PD_HK)=hkm/Wt
                  pPD(i,j,k,PD_IT)=s(1); pPD(i,j,k,PD_IV)=s(2); pPD(i,j,k,PD_QU)=s(3)
                  pPD(i,j,k,PD_TI)=s(4); pPD(i,j,k,PD_YI)=s(5)
               end if
            end do; end do; end do
            deallocate(near)
         end do
         call fs%amr%mfiter_destroy(mfi)
         if (cell_layer) call cell_thickness()
         call fill_ghosts(PD,0, &
         &    signs([0,1,2,3,1,2,3,0,0,0,0,0,0,0,1,2,3,1,2,3,1,2,3,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]), &
         &         [0,0,0,0,1,2,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0])
      end subroutine plane_data

      !> Start values of a cell with gas
      subroutine start_values(pQold,pPGold,pRHOGold,c,Y0,T0,ok)
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pQold,pPGold,pRHOGold
         integer, dimension(3), intent(in) :: c
         real(WP), intent(out) :: Y0,T0
         logical, intent(out) :: ok
         real(WP), dimension(2) :: yo
         Y0=0.0_WP; T0=0.0_WP
         ok=pQold(c(1),c(2),c(3),2).gt.0.0_WP.and.pRHOGold(c(1),c(2),c(3),1).gt.0.0_WP
         if (.not.ok) return
         Y0=pQold(c(1),c(2),c(3),fs%Yg_lo)/pQold(c(1),c(2),c(3),2)
         yo(1)=max(0.0_WP,min(Y0,1.0_WP)); yo(2)=1.0_WP-yo(1)
         T0=fs%gas%get_T_from_p_rho(p=pPGold(c(1),c(2),c(3),1),rho=pRHOGold(c(1),c(2),c(3),1),y=yo)
      end subroutine start_values

      !> Layer thickness of each cell from its start value and the gas outside the layer (B eqs. (ell), (val)); W=y_U/y_s, 2 if the cell gives its own value
      subroutine cell_thickness()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pCgh,pPD,pQold,pPGold,pRHOGold
         real(WP), dimension(3) :: n,xI,t1,t2,tf1,tf2,nf
         real(WP) :: eta,s1,s2,rho_R,arc,w,Ws,Ys,Ts,es,Y0,T0,hU
         integer :: i,j,k,ii,jj,kk
         logical :: ok,ina
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pCgh=>Cg%dataptr(mfi); pPD=>PD%dataptr(mfi)
            pQold=>fs%Qold%mf(lvl)%dataptr(mfi); pPGold=>fs%PGold%mf(lvl)%dataptr(mfi); pRHOGold=>fs%RHOGold%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pPD(i,j,k,PD_WY)=2.0_WP; pPD(i,j,k,PD_WT)=2.0_WP
               if (pPD(i,j,k,PD_FLG).le.0.0_WP) cycle
               call start_values(pQold,pPGold,pRHOGold,[i,j,k],Y0,T0,ok)
               if (.not.ok) cycle
               n=pPD(i,j,k,PD_N:PD_N+2); xI=pPD(i,j,k,PD_X:PD_X+2)
               ina=pPD(i,j,k,PD_IN).gt.0.0_WP; hU=pPD(i,j,k,PD_HU)
               if (.not.ina.and.hU.ge.eta_s1) cycle
               call gs_tangents(n,t1,t2)
               Ws=0.0_WP; Ys=0.0_WP; Ts=0.0_WP; es=0.0_WP
               do kk=k-5,k+5; do jj=j-5,j+5; do ii=i-5,i+5
                  if (pCgh(ii,jj,kk,CG_VF).ge.VFlo.or.pCgh(ii,jj,kk,CG_Q2).le.0.0_WP) cycle
                  call gs_surf(real([ii,jj,kk],WP)+0.5_WP,n,xI,pPD(i,j,k,PD_HK),t1,t2,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
                  if (eta.lt.eta_s1.or.eta.gt.eta_s2.or.arc.ge.2.5_WP.or.rho_R.lt.gs_wmin) cycle
                  w=1.0_WP-arc/2.5_WP
                  Ws=Ws+w; Ys=Ys+w*pCgh(ii,jj,kk,CG_YV); Ts=Ts+w*pCgh(ii,jj,kk,CG_TG); es=es+w*eta
               end do; end do; end do
               ! Without outer gas the cell gives its own value
               if (Ws.le.0.0_WP) cycle
               Ys=Ys/Ws; Ts=Ts/Ws; es=es/Ws
               call gs_two_values(n,hU,ina,es,Y0-pPD(i,j,k,PD_YI),Ys-pPD(i,j,k,PD_YI),pPD(i,j,k,PD_WY),pPD(i,j,k,PD_QY),pPD(i,j,k,PD_HK))
               call gs_two_values(n,hU,ina,es,T0-pPD(i,j,k,PD_TI),Ts-pPD(i,j,k,PD_TI),pPD(i,j,k,PD_WT),pPD(i,j,k,PD_QT),pPD(i,j,k,PD_HK))
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end subroutine cell_thickness

      !> Profile conductances of the gas faces of interfacial and first gas cells, two planes averaged if both cells alike
      subroutine profile_faces()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pCgh,pPD,pG,pFD
         real(WP), dimension(3) :: xf,xa,xb
         integer, dimension(3) :: fc,cl,cr,m,hi_e,c
         real(WP) :: q,num,dT,Kc,Ks,dd
         integer :: i,j,k,a,kk,iq,side,np
         logical :: ina,inb,ok,good,valid
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pCgh=>Cg%dataptr(mfi); pPD=>PD%dataptr(mfi)
            bx=mfi%tilebox()
            do a=1,3
               m=eu(a)
               pG=>gs_gface(a)%dataptr(mfi); pFD=>FD(a)%dataptr(mfi)
               hi_e=bx%hi; hi_e(a)=hi_e(a)+1
               do k=bx%lo(3),hi_e(3); do j=bx%lo(2),hi_e(2); do i=bx%lo(1),hi_e(1)
                  fc=[i,j,k]; cr=fc; cl=fc-m
                  if (max(pPD(cl(1),cl(2),cl(3),PD_CLS),pPD(cr(1),cr(2),cr(3),PD_CLS)).le.0.0_WP) cycle
                  if (max(pCgh(cl(1),cl(2),cl(3),CG_VF),pCgh(cr(1),cr(2),cr(3),CG_VF)).gt.VFhi) cycle
                  if (min(pCgh(cl(1),cl(2),cl(3),CG_Q2),pCgh(cr(1),cr(2),cr(3),CG_Q2)).le.0.0_WP) cycle
                  good=pPD(cl(1),cl(2),cl(3),PD_FLG).gt.0.0_WP.and.pPD(cr(1),cr(2),cr(3),PD_FLG).gt.0.0_WP
                  ina=pPD(cl(1),cl(2),cl(3),PD_IN).gt.0.0_WP; inb=pPD(cr(1),cr(2),cr(3),PD_IN).gt.0.0_WP
                  xa=real(cl,WP)+0.5_WP; xb=real(cr,WP)+0.5_WP; xf=real(fc,WP)+0.5_WP*real(1-m,WP)
                  ! Barycentre distance of the two-point form in the heat step, the cell size between pure cells
                  dd=1.0_WP
                  if (max(pCgh(cl(1),cl(2),cl(3),CG_VF),pCgh(cr(1),cr(2),cr(3),CG_VF)).ge.VFlo) dd=abs(pCgh(cr(1),cr(2),cr(3),CG_XG+a-1)-pCgh(cl(1),cl(2),cl(3),CG_XG+a-1))
                  do kk=1,2
                     valid=good; Ks=0.0_WP; np=0
                     if (good) then
                        iq=merge(PD_IT,PD_IV,kk.eq.1)
                        ! ell of the face is the mean of the two cells
                        q=2.0_WP/(1.0_WP/max(pPD(cl(1),cl(2),cl(3),iq),1.0e-8_WP)+1.0_WP/max(pPD(cr(1),cr(2),cr(3),iq),1.0e-8_WP))
                        do side=1,2
                           if (side.eq.1.and.inb.and..not.ina) cycle
                           if (side.eq.2.and.ina.and..not.inb) cycle
                           c=merge(cl,cr,side.eq.1)
                           call gs_cond(a,xf,pPD(c(1),c(2),c(3),PD_N:PD_N+2),pPD(c(1),c(2),c(3),PD_X:PD_X+2),q,xa,xb, &
                           &            ina,pPD(cl(1),cl(2),cl(3),PD_HU),inb,pPD(cr(1),cr(2),cr(3),PD_HU),num,dT,ok,pPD(c(1),c(2),c(3),PD_HK))
                           if (.not.ok.or.abs(dT).lt.1.0e-6_WP) then
                              valid=.false.
                           else
                              Ks=Ks+num/dT
                              np=np+1
                           end if
                        end do
                     end if
                     Kc=-1.0_WP
                     if (valid.and.np.gt.0) Kc=Ks/real(np,WP)
                     if (Kc.ge.0.0_WP) pG(i,j,k,kk)=Kc*dxi
                     if (pFD(i,j,k,FD_AF).gt.0.0_WP.and.fc(a).le.bx%hi(a)) then
                        if (kk.eq.1) then
                           if (Kc.ge.0.0_WP) then
                              ssum(33)=ssum(33)+1.0_WP
                           else
                              ssum(34)=ssum(34)+1.0_WP
                           end if
                        end if
                        smax(17)=max(smax(17),Kc*dd)
                     end if
                  end do
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end subroutine profile_faces

      !> Spec step 6: corrected mass flux, modeled faces with their ratios
      subroutine face_values()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pCgh,pPD,pdM,pVfg,pMf,pFD,pG,pDiffG,pRhoD
         real(WP), dimension(3) :: n,xI,xf
         integer, dimension(3) :: fc,cl,cr,cu,m,hi_e
         real(WP) :: Ms,MsY,MsE,dM,Mc,Vd,p,af,np,rhof,Tf,CY,CE
         integer :: i,j,k,a
         logical :: gl,gr
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pCgh=>Cg%dataptr(mfi); pPD=>PD%dataptr(mfi); pDiffG=>fs%diffG%mf(lvl)%dataptr(mfi); pRhoD=>fs%rhoDG%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do a=1,3
               m=eu(a)
               pdM=>dMg(a)%dataptr(mfi); pVfg=>Vf(a)%dataptr(mfi); pMf=>Mf(a)%dataptr(mfi); pFD=>FD(a)%dataptr(mfi)
               if (profile) pG=>gs_gface(a)%dataptr(mfi)
               hi_e=bx%hi; hi_e(a)=hi_e(a)+1
               do k=bx%lo(3),hi_e(3); do j=bx%lo(2),hi_e(2); do i=bx%lo(1),hi_e(1)
                  fc=[i,j,k]; cr=fc; cl=fc-m
                  Ms=pMf(i,j,k,1); MsY=pMf(i,j,k,2); MsE=pMf(i,j,k,3)
                  dM=pdM(i,j,k,1); Mc=Ms+dM
                  Vd=pVfg(i,j,k,1)
                  af=pFD(i,j,k,FD_AF)
                  ! Pressure and density of the face: mean over the two cells that hold gas
                  gl=pCgh(cl(1),cl(2),cl(3),CG_VF).le.VFhi.and.pCgh(cl(1),cl(2),cl(3),CG_Q2).gt.0.0_WP
                  gr=pCgh(cr(1),cr(2),cr(3),CG_VF).le.VFhi.and.pCgh(cr(1),cr(2),cr(3),CG_Q2).gt.0.0_WP
                  np=0.0_WP; p=0.0_WP; rhof=0.0_WP
                  if (gl) then; p=p+pCgh(cl(1),cl(2),cl(3),CG_PG); rhof=rhof+pCgh(cl(1),cl(2),cl(3),CG_RHO); np=np+1.0_WP; end if
                  if (gr) then; p=p+pCgh(cr(1),cr(2),cr(3),CG_PG); rhof=rhof+pCgh(cr(1),cr(2),cr(3),CG_RHO); np=np+1.0_WP; end if
                  if (np.gt.0.0_WP) then; p=p/np; rhof=rhof/np; end if
                  pFD(i,j,k,FD_MC)=Mc
                  pFD(i,j,k,FD_DM)=dM
                  pFD(i,j,k,FD_PV)=p*Vd
                  pFD(i,j,k,FD_MSY)=MsY
                  pFD(i,j,k,FD_MSE)=MsE
                  pFD(i,j,k,FD_RHO)=rhof
                  ! Checks: |dM| on faces without gas and on reflecting boundaries
                  smax(4)=max(smax(4),abs(dM))
                  if (af.le.0.0_WP) smax(5)=max(smax(5),abs(dM))
                  if (fc(a).le.bx%hi(a)) then
                     if (real(fc(1),WP)+merge(0.0_WP,0.5_WP,a.eq.1).lt.xcen) then
                        ssum(11)=ssum(11)+abs(dM)
                     else
                        ssum(12)=ssum(12)+abs(dM)
                     end if
                  end if
                  ! Upwind cell of the corrected flux
                  cu=merge(cl,cr,Mc.gt.0.0_WP)
                  if (af.gt.0.0_WP.and.max(pPD(cl(1),cl(2),cl(3),PD_CLS),pPD(cr(1),cr(2),cr(3),PD_CLS)).gt.0.0_WP.and.pPD(cu(1),cu(2),cu(3),PD_FLG).gt.0.0_WP) then
                     n=pPD(cu(1),cu(2),cu(3),PD_N:PD_N+2); xI=pPD(cu(1),cu(2),cu(3),PD_X:PD_X+2)
                     xf=real(fc,WP)+0.5_WP*real(1-m,WP)
                     pFD(i,j,k,FD_MOD)=1.0_WP
                     pFD(i,j,k,FD_HY)=1.0_WP; pFD(i,j,k,FD_HT)=1.0_WP
                     if (cell_layer) then
                        call gs_ratio2(a,xf,n,xI,pPD(cu(1),cu(2),cu(3),PD_IN).gt.0.0_WP,pPD(cu(1),cu(2),cu(3),PD_HU),pPD(cu(1),cu(2),cu(3),PD_WY),pPD(cu(1),cu(2),cu(3),PD_QY),pPD(cu(1),cu(2),cu(3),PD_QU),pFD(i,j,k,FD_R),pFD(i,j,k,FD_HY),pPD(cu(1),cu(2),cu(3),PD_HK))
                        call gs_ratio2(a,xf,n,xI,pPD(cu(1),cu(2),cu(3),PD_IN).gt.0.0_WP,pPD(cu(1),cu(2),cu(3),PD_HU),pPD(cu(1),cu(2),cu(3),PD_WT),pPD(cu(1),cu(2),cu(3),PD_QT),pPD(cu(1),cu(2),cu(3),PD_QU),pFD(i,j,k,FD_RT),pFD(i,j,k,FD_HT),pPD(cu(1),cu(2),cu(3),PD_HK))
                     else
                        pFD(i,j,k,FD_R)=gs_ratio(a,xf,n,xI,pPD(cu(1),cu(2),cu(3),PD_IN).gt.0.0_WP,pPD(cu(1),cu(2),cu(3),PD_HU),pPD(cu(1),cu(2),cu(3),PD_IV),pPD(cu(1),cu(2),cu(3),PD_QU))
                        pFD(i,j,k,FD_RT)=gs_ratio(a,xf,n,xI,pPD(cu(1),cu(2),cu(3),PD_IN).gt.0.0_WP,pPD(cu(1),cu(2),cu(3),PD_HU),pPD(cu(1),cu(2),cu(3),PD_IT),pPD(cu(1),cu(2),cu(3),PD_QU))
                     end if
                     pFD(i,j,k,FD_YI)=pPD(cu(1),cu(2),cu(3),PD_YI)
                     pFD(i,j,k,FD_TI)=pPD(cu(1),cu(2),cu(3),PD_TI)
                  else if (dM.ne.0.0_WP) then
                     if (fc(a).le.bx%hi(a)) ssum(29)=ssum(29)+1.0_WP
                  end if
                  ! Pure-pure faces: profile flux less the two-point flux of the flow step, along +axis
                  if (profile) then
                     if (max(pCgh(cl(1),cl(2),cl(3),CG_VF),pCgh(cr(1),cr(2),cr(3),CG_VF)).lt.VFlo.and.min(pCgh(cl(1),cl(2),cl(3),CG_TG),pCgh(cr(1),cr(2),cr(3),CG_TG)).gt.0.0_WP) then
                        CY=0.0_WP; CE=0.0_WP
                        if (pG(i,j,k,2).ge.0.0_WP) CY=-0.5_WP*(pRhoD(cl(1),cl(2),cl(3),1)+pRhoD(cr(1),cr(2),cr(3),1))*(pG(i,j,k,2)-dxi) &
                        &                            *(pCgh(cr(1),cr(2),cr(3),CG_YV)-pCgh(cl(1),cl(2),cl(3),CG_YV))
                        if (pG(i,j,k,1).ge.0.0_WP) CE=-0.5_WP*(pDiffG(cl(1),cl(2),cl(3),1)+pDiffG(cr(1),cr(2),cr(3),1))*(pG(i,j,k,1)-dxi) &
                        &                            *(pCgh(cr(1),cr(2),cr(3),CG_TG)-pCgh(cl(1),cl(2),cl(3),CG_TG))
                        ! Interdiffusion enthalpy of the vapor flux, as gas_diffusion
                        Tf=0.5_WP*(pCgh(cl(1),cl(2),cl(3),CG_TG)+pCgh(cr(1),cr(2),cr(3),CG_TG))
                        pFD(i,j,k,FD_CY)=CY
                        pFD(i,j,k,FD_CE)=CE+CY*(enthalpy(Tf,1.0_WP)-enthalpy(Tf,0.0_WP))
                     end if
                  end if
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end subroutine face_values

      !> Gas enthalpy at temperature T and vapor fraction Y
      pure real(WP) function enthalpy(T,Y) result(h)
         real(WP), intent(in) :: T,Y
         h=Y*(gq(1)+gcp(1)*T)+(1.0_WP-Y)*(gq(2)+gcp(2)*T)
      end function enthalpy

      !> Spec step 7: donor test over all corrected outflow faces, face values, balances N^Y, N^E and donor values
      subroutine donor_values()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pQold,pPGold,pRHOGold,pU,pV,pW,pYT,pDN,pFx,pFy,pFz,pCgh,p
         real(WP), dimension(6) :: Mc,r,rT,YI,TI,Yc,Tc,hY,hT
         real(WP), dimension(2) :: mk,yo
         real(WP) :: Yk,m0,m1,NY,NE,Eint,Y0,T0,Yb,Tb,s,Ymin,Ymax,Tmin,Tmax,tolY,tolT,change,Yl,Tl,lim(4),Ms,dM,Mcf,Yf,hf,Y,T
         integer :: i,j,k,nf,f,a,pass,npass,nf0
         integer, dimension(3) :: c,fc,cu,m,hi_e
         logical :: ok,st,stT,swept
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pBand
         ! Donor cells (any corrected outflow face, r=1 on faces that are not modeled) and their test
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pQ=>fs%Q%mf(lvl)%dataptr(mfi); pQold=>fs%Qold%mf(lvl)%dataptr(mfi)
            pPGold=>fs%PGold%mf(lvl)%dataptr(mfi); pRHOGold=>fs%RHOGold%mf(lvl)%dataptr(mfi)
            pYT=>YT%dataptr(mfi); pCgh=>Cg%dataptr(mfi)
            pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               Yb=pCgh(i,j,k,CG_YV); Tb=pCgh(i,j,k,CG_TG)
               pYT(i,j,k,1)=Yb; pYT(i,j,k,2)=Tb
               pYT(i,j,k,6)=Yb; pYT(i,j,k,7)=Tb
               nf=0
               do f=1,6
                  call face_of([i,j,k],f,a,s,fc,cu)
                  p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
                  if (p(fc(1),fc(2),fc(3),FD_MOD).le.0.0_WP.and.p(fc(1),fc(2),fc(3),FD_DM).eq.0.0_WP) cycle
                  if (s*p(fc(1),fc(2),fc(3),FD_MC).le.0.0_WP) cycle
                  nf=nf+1
                  Mc(nf)=s*p(fc(1),fc(2),fc(3),FD_MC)*dxi
                  hY(nf)=1.0_WP; hT(nf)=1.0_WP
                  if (p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP) then
                     hY(nf)=max(p(fc(1),fc(2),fc(3),FD_R),p(fc(1),fc(2),fc(3),FD_HY)); hT(nf)=max(p(fc(1),fc(2),fc(3),FD_RT),p(fc(1),fc(2),fc(3),FD_HT))
                  end if
               end do
               if (nf.eq.0) cycle
               ssum(4)=ssum(4)+1.0_WP
               m0=pQold(i,j,k,2); m1=pQ(i,j,k,2)
               st=gs_donor_test(nf,dt,m0,m1,Mc(1:nf),hY(1:nf))
               ! The flux carries the enthalpy, the cell holds the internal energy
               stT=gs_donor_test(nf,dt,m0,m1,Mc(1:nf),maxval(gcp/gcv)*max(1.0_WP,hT(1:nf)))
               ! A cell without gas at the start takes the end value
               st=st.and.stT.and.m0.gt.0.0_WP
               if (m0.gt.0.0_WP.and.pRHOGold(i,j,k,1).gt.0.0_WP) then
                  Y0=pQold(i,j,k,fs%Yg_lo)/m0
                  yo(1)=max(0.0_WP,min(Y0,1.0_WP)); yo(2)=1.0_WP-yo(1)
                  T0=fs%gas%get_T_from_p_rho(p=pPGold(i,j,k,1),rho=pRHOGold(i,j,k,1),y=yo)
                  pYT(i,j,k,6)=Y0; pYT(i,j,k,7)=T0
               end if
               pYT(i,j,k,5)=merge(1.0_WP,2.0_WP,st)
               if (st) then
                  pYT(i,j,k,1)=pYT(i,j,k,6); pYT(i,j,k,2)=pYT(i,j,k,7)
               else
                  ssum(5)=ssum(5)+1.0_WP
               end if
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call fill_ghosts(YT,0,signs([0,0,0,0,0,0,0],[0,0,0,0,0,0,0]),[0,0,0,0,0,0,0])
         call mark_end_cells()
         ! Faces that are not modeled: end value with r=1, else the solver's face value or the start value upwind
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pYT=>YT%dataptr(mfi); pCgh=>Cg%dataptr(mfi); pBand=>fs%band%dataptr(mfi)
            bx=mfi%tilebox()
            do a=1,3
               m=eu(a)
               p=>FD(a)%dataptr(mfi)
               hi_e=bx%hi; hi_e(a)=hi_e(a)+1
               do k=bx%lo(3),hi_e(3); do j=bx%lo(2),hi_e(2); do i=bx%lo(1),hi_e(1)
                  Mcf=p(i,j,k,FD_MC); dM=p(i,j,k,FD_DM)
                  cu=merge([i,j,k]-m,[i,j,k],Mcf.gt.0.0_WP)
                  if (p(i,j,k,FD_MOD).gt.0.0_WP) then
                     if (Mcf.ne.0.0_WP.and.nint(pYT(cu(1),cu(2),cu(3),5)).ge.2) then
                        ! A cell with the end value gives it to all its outflow faces (L eq. (r1))
                        p(i,j,k,FD_R)=1.0_WP; p(i,j,k,FD_RT)=1.0_WP
                        if (merge(i,merge(j,k,a.eq.2),a.eq.1).le.bx%hi(a)) ssum(31)=ssum(31)+1.0_WP
                     end if
                     cycle
                  end if
                  ! Without a correction of its own a face changes only if its donor cell gives the end value to all outflow faces
                  if (dM.eq.0.0_WP.and.nint(pYT(cu(1),cu(2),cu(3),5)).ne.3) cycle
                  ! The solver's face value MsY/Ms holds only without a swept volume (gas of both sides) and without a change of direction
                  Ms=Mcf-dM
                  swept=maxval(pBand(i-m(1):i,j-m(2):j,k-m(3):k,1)).gt.0.0_WP
                  if (Mcf.ne.0.0_WP.and.(nint(pYT(cu(1),cu(2),cu(3),5)).ge.2.or.swept.or.Ms*Mcf.le.0.0_WP)) then
                     ! The whole flux Mc carries the value of the cell it comes from
                     p(i,j,k,FD_MOD)=2.0_WP
                     p(i,j,k,FD_R)=1.0_WP; p(i,j,k,FD_RT)=1.0_WP
                     p(i,j,k,FD_YI)=-1.0_WP; p(i,j,k,FD_TI)=0.0_WP
                     if (merge(i,merge(j,k,a.eq.2),a.eq.1).le.bx%hi(a)) ssum(32)=ssum(32)+1.0_WP
                  else
                     if (abs(Ms).gt.tiny_flux*abs(dM).and.Ms*Mcf.ge.0.0_WP) then
                        Yf=p(i,j,k,FD_MSY)/Ms
                        hf=(p(i,j,k,FD_MSE)+p(i,j,k,FD_PV))/Ms
                     else
                        if (nint(pYT(cu(1),cu(2),cu(3),5)).eq.1) then
                           Y=pYT(cu(1),cu(2),cu(3),6); T=pYT(cu(1),cu(2),cu(3),7)
                        else
                           Y=pCgh(cu(1),cu(2),cu(3),CG_YV); T=pCgh(cu(1),cu(2),cu(3),CG_TG)
                        end if
                        Yf=Y
                        hf=enthalpy(T,Y)
                        ! Count faces that take the value of a cell without gas
                        if (T.le.0.0_WP.and.merge(i,merge(j,k,a.eq.2),a.eq.1).le.bx%hi(a)) ssum(30)=ssum(30)+1.0_WP
                     end if
                     p(i,j,k,FD_YF)=Yf
                     p(i,j,k,FD_HF)=hf
                  end if
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         ! Cell balances of the donor cells
         lim=[huge(1.0_WP),-huge(1.0_WP),huge(1.0_WP),-huge(1.0_WP)]
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pQ=>fs%Q%mf(lvl)%dataptr(mfi)
            pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            pYT=>YT%dataptr(mfi); pDN=>DN%dataptr(mfi); pCgh=>Cg%dataptr(mfi)
            pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (pYT(i,j,k,5).le.0.0_WP) cycle
               Yb=pCgh(i,j,k,CG_YV); Tb=pCgh(i,j,k,CG_TG)
               Y0=pYT(i,j,k,6); T0=pYT(i,j,k,7)
               mk=max(pQ(i,j,k,1:2),0.0_WP)
               Eint=pQ(i,j,k,4)-mk(2)/max(sum(mk),fs%rho_floor)*cell_kin(pQ,pU,pV,pW,i,j,k)
               NY=pQ(i,j,k,fs%Yg_lo)
               NE=Eint
               do f=1,6
                  call face_of([i,j,k],f,a,s,fc,cu)
                  call face_read(pFx,pFy,pFz,a,fc,f,Mc,r,rT,YI,TI,NY,NE,s)
               end do
               pDN(i,j,k,1)=1.0_WP
               pDN(i,j,k,2)=merge(1.0_WP,0.0_WP,nint(pYT(i,j,k,5)).eq.1)
               pDN(i,j,k,3)=NY
               pDN(i,j,k,4)=NE
               pDN(i,j,k,5)=pQ(i,j,k,2)
               pDN(i,j,k,6)=Y0
               pDN(i,j,k,7)=T0
               lim(1)=min(lim(1),Y0,Yb); lim(2)=max(lim(2),Y0,Yb)
               lim(3)=min(lim(3),T0,Tb); lim(4)=max(lim(4),T0,Tb)
               do f=1,6
                  if (Mc(f).eq.0.0_WP) cycle
                  if (YI(f).ge.0.0_WP) then; lim(1)=min(lim(1),YI(f)); lim(2)=max(lim(2),YI(f)); end if
                  if (TI(f).gt.0.0_WP) then; lim(3)=min(lim(3),TI(f)); lim(4)=max(lim(4),TI(f)); end if
               end do
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call MPI_ALLREDUCE(MPI_IN_PLACE,lim(1),1,MPI_REAL_WP,MPI_MIN,fs%amr%comm,ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE,lim(2),1,MPI_REAL_WP,MPI_MAX,fs%amr%comm,ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE,lim(3),1,MPI_REAL_WP,MPI_MIN,fs%amr%comm,ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE,lim(4),1,MPI_REAL_WP,MPI_MAX,fs%amr%comm,ierr)
         tolY=1.0e-12_WP*max(lim(2)-lim(1),1.0e-6_WP)
         tolT=1.0e-12_WP*max(lim(4)-lim(3),1.0e-6_WP)
         ! Y first, then T with the converged face compositions (Jacobi passes, at most 20; decision 13)
         do npass=1,2
            do pass=1,20
               change=0.0_WP
               call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
               do while (mfi%next())
                  pYT=>YT%dataptr(mfi); pDN=>DN%dataptr(mfi)
                  pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
                  bx=mfi%tilebox()
                  do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                     pYT(i,j,k,3:4)=pYT(i,j,k,1:2)
                     if (pDN(i,j,k,1).le.0.0_WP.or.pDN(i,j,k,2).gt.0.0_WP) cycle
                     nf=0; Yc=0.0_WP; Tc=0.0_WP
                     do f=1,6
                        call face_of([i,j,k],f,a,s,fc,cu)
                        nf0=nf
                        call face_modeled(pFx,pFy,pFz,a,fc,s,nf,Mc,r,rT,YI,TI)
                        if (nf.eq.nf0) cycle
                        if (Mc(nf).lt.0.0_WP) then
                           Yc(nf)=r(nf)*pYT(cu(1),cu(2),cu(3),1)+(1.0_WP-r(nf))*YI(nf)
                           Tc(nf)=rT(nf)*pYT(cu(1),cu(2),cu(3),2)+(1.0_WP-rT(nf))*TI(nf)
                        end if
                     end do
                     if (npass.eq.1) then
                        Yb=pYT(i,j,k,1)
                        call gs_donor_Y(nf,dt,pDN(i,j,k,5),pDN(i,j,k,3),Mc(1:nf),r(1:nf),YI(1:nf),Yc(1:nf),Yb,ok)
                        pYT(i,j,k,3)=Yb
                        change=max(change,abs(Yb-pYT(i,j,k,1))/tolY)
                        if (abs(Yb-pYT(i,j,k,1)).gt.tolY.and.pass.eq.20) ssum(6)=ssum(6)+1.0_WP
                     else
                        Tb=pYT(i,j,k,2)
                        call gs_donor_T(nf,dt,pDN(i,j,k,5),pDN(i,j,k,4),pYT(i,j,k,1),Mc(1:nf),r(1:nf),YI(1:nf),rT(1:nf),TI(1:nf),Yc(1:nf),Tc(1:nf),gq,gcv,gq,gcp,Tb,ok)
                        pYT(i,j,k,4)=Tb
                        change=max(change,abs(Tb-pYT(i,j,k,2))/tolT)
                        if (abs(Tb-pYT(i,j,k,2)).gt.tolT.and.pass.eq.20) ssum(6)=ssum(6)+1.0_WP
                     end if
                  end do; end do; end do
                  do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                     pYT(i,j,k,1:2)=pYT(i,j,k,3:4)
                  end do; end do; end do
               end do
               call fs%amr%mfiter_destroy(mfi)
               call fill_ghosts(YT,0,signs([0,0,0,0,0,0,0],[0,0,0,0,0,0,0]),[0,0,0,0,0,0,0])
               call MPI_ALLREDUCE(MPI_IN_PLACE,change,1,MPI_REAL_WP,MPI_MAX,fs%amr%comm,ierr)
               smax(npass)=max(smax(npass),real(pass,WP))
               if (change.le.1.0_WP) exit
            end do
         end do
         ! Donor values outside the range of the start values of the cell and its face neighbours and of the plane values
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pYT=>YT%dataptr(mfi); pDN=>DN%dataptr(mfi); pCgh=>Cg%dataptr(mfi)
            pQold=>fs%Qold%mf(lvl)%dataptr(mfi); pPGold=>fs%PGold%mf(lvl)%dataptr(mfi); pRHOGold=>fs%RHOGold%mf(lvl)%dataptr(mfi)
            pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (pDN(i,j,k,1).le.0.0_WP.or.pDN(i,j,k,2).gt.0.0_WP) cycle
               Yl=pDN(i,j,k,6); Y0=Yl; Tl=pDN(i,j,k,7); T0=Tl
               do f=0,6
                  c=[i,j,k]
                  if (f.gt.0) then
                     call face_of([i,j,k],f,a,s,fc,cu)
                     c=cu
                     m=fc
                     nf=0
                     call face_modeled(pFx,pFy,pFz,a,m,s,nf,Mc,r,rT,YI,TI)
                     if (nf.eq.1) then
                        if (YI(1).ge.0.0_WP) then; Yl=min(Yl,YI(1)); Y0=max(Y0,YI(1)); end if
                        if (TI(1).gt.0.0_WP) then; Tl=min(Tl,TI(1)); T0=max(T0,TI(1)); end if
                     end if
                  end if
                  if (pQold(c(1),c(2),c(3),2).gt.0.0_WP.and.pRHOGold(c(1),c(2),c(3),1).gt.0.0_WP) then
                     yo(1)=max(0.0_WP,min(pQold(c(1),c(2),c(3),fs%Yg_lo)/pQold(c(1),c(2),c(3),2),1.0_WP))
                     yo(2)=1.0_WP-yo(1)
                     Tb=fs%gas%get_T_from_p_rho(p=pPGold(c(1),c(2),c(3),1),rho=pRHOGold(c(1),c(2),c(3),1),y=yo)
                     Yk=pQold(c(1),c(2),c(3),fs%Yg_lo)/pQold(c(1),c(2),c(3),2)
                     Yl=min(Yl,Yk); Y0=max(Y0,Yk); Tl=min(Tl,Tb); T0=max(T0,Tb)
                  end if
               end do
               Yb=pYT(i,j,k,1); Tb=pYT(i,j,k,2)
               if (max(Yl-Yb,Yb-Y0).gt.tolY) then
                  ssum(14)=ssum(14)+1.0_WP
                  smax(9)=max(smax(9),Yl-Yb,Yb-Y0)
               end if
               if (max(Tl-Tb,Tb-T0).gt.tolT) then
                  ssum(15)=ssum(15)+1.0_WP
                  smax(10)=max(smax(10),Tl-Tb,Tb-T0)
               end if
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end subroutine donor_values

      !> Cells that receive a corrected flux and fail the donor test over all outflow faces give the end value to all of them (flag 3)
      subroutine mark_end_cells()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pQold,pPGold,pRHOGold,pCgh,pYT,pFx,pFy,pFz,p
         real(WP), dimension(6) :: Mc,one
         real(WP) :: s,m0,m1,Y0,T0,Mf1,nnew
         integer :: i,j,k,f,a,nf,npass
         integer, dimension(3) :: fc,cu
         logical :: got,st,ok
         npass=0
         do
            nnew=0.0_WP; npass=npass+1
            call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
            do while (mfi%next())
               pQ=>fs%Q%mf(lvl)%dataptr(mfi); pQold=>fs%Qold%mf(lvl)%dataptr(mfi)
               pPGold=>fs%PGold%mf(lvl)%dataptr(mfi); pRHOGold=>fs%RHOGold%mf(lvl)%dataptr(mfi)
               pYT=>YT%dataptr(mfi); pCgh=>Cg%dataptr(mfi)
               pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
               bx=mfi%tilebox()
               do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                  if (nint(pYT(i,j,k,5)).eq.3) cycle
                  got=.false.; nf=0
                  do f=1,6
                     call face_of([i,j,k],f,a,s,fc,cu)
                     p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
                     Mf1=s*p(fc(1),fc(2),fc(3),FD_MC)
                     if (Mf1.lt.0.0_WP) then
                        got=got.or.p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP.or.p(fc(1),fc(2),fc(3),FD_DM).ne.0.0_WP.or.nint(pYT(cu(1),cu(2),cu(3),5)).eq.3
                     else if (Mf1.gt.0.0_WP) then
                        nf=nf+1
                        Mc(nf)=Mf1*dxi; one(nf)=1.0_WP
                     end if
                  end do
                  if (.not.got.or.nf.eq.0) cycle
                  ! Total outflow against the gas of the cell: dt*sum(M_out)<=min(m0,m1)
                  m0=pQold(i,j,k,2); m1=pQ(i,j,k,2)
                  st=gs_donor_test(nf,dt,m0,m1,Mc(1:nf),one(1:nf))
                  if (st) cycle
                  write(tu,'(a,2i6,i3,3i5,i3,4es13.5)') 'MARK ',tstep,tit,npass,i,j,k,nint(pYT(i,j,k,5)),1.0_WP-pCgh(i,j,k,CG_VF),m0,m1,dt*sum(Mc(1:nf))
                  if (nint(pYT(i,j,k,5)).eq.0) then
                     call start_values(pQold,pPGold,pRHOGold,[i,j,k],Y0,T0,ok)
                     if (ok) then; pYT(i,j,k,6)=Y0; pYT(i,j,k,7)=T0; end if
                  end if
                  pYT(i,j,k,1)=pCgh(i,j,k,CG_YV); pYT(i,j,k,2)=pCgh(i,j,k,CG_TG)
                  pYT(i,j,k,5)=3.0_WP
                  nnew=nnew+1.0_WP
               end do; end do; end do
            end do
            call fs%amr%mfiter_destroy(mfi)
            call MPI_ALLREDUCE(MPI_IN_PLACE,nnew,1,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
            if (nnew.eq.0.0_WP) exit
            call fill_ghosts(YT,0,signs([0,0,0,0,0,0,0],[0,0,0,0,0,0,0]),[0,0,0,0,0,0,0])
         end do
      end subroutine mark_end_cells

      pure logical function trsmall(vg,i,j,k)
         use amrmpcomp_class, only: VFlo
         real(WP), intent(in) :: vg
         integer, intent(in) :: i,j,k
         trsmall=vg.ge.VFlo.and.(vg.lt.1.0e-6_WP.or.(all([i,j,k].eq.[35,1,1]).and.vg.lt.0.5_WP)).and.(tstep.ge.1100.or.tstep.le.3)
      end function trsmall

      !> Trace only: gas of an interfacial cell below 280 K after the changes -dDY, -dDE
      logical function trcold(pQ,pU,pV,pW,i,j,k,dDY,dDE)
         use amrmpcomp_class, only: VFlo
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pQ,pU,pV,pW
         integer, intent(in) :: i,j,k
         real(WP), intent(in) :: dDY,dDE
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
         real(WP) :: mk(2),Eint,Ym
         trcold=.false.
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         if (pVF(i,j,k,1).lt.VFlo.or.pVF(i,j,k,1).gt.VFhi.or.pQ(i,j,k,2).le.0.0_WP) return
         mk=max(pQ(i,j,k,1:2),0.0_WP)
         Eint=pQ(i,j,k,4)-dDE-mk(2)/max(sum(mk),fs%rho_floor)*cell_kin(pQ,pU,pV,pW,i,j,k)
         Ym=(pQ(i,j,k,fs%Yg_lo)-dDY)/pQ(i,j,k,2)
         trcold=(Eint/pQ(i,j,k,2)-(Ym*gq(1)+(1.0_WP-Ym)*gq(2)))/(Ym*gcv(1)+(1.0_WP-Ym)*gcv(2)).lt.300.0_WP
      end function trcold

      !> Face f (1..6) of cell c: direction a, outward sign s, face index fc and the cell cu across it
      pure subroutine face_of(c,f,a,s,fc,cu)
         integer, dimension(3), intent(in) :: c
         integer, intent(in) :: f
         integer, intent(out) :: a
         real(WP), intent(out) :: s
         integer, dimension(3), intent(out) :: fc,cu
         a=(f+1)/2
         fc=c; cu=c
         if (mod(f,2).eq.0) then
            s=1.0_WP
            fc(a)=fc(a)+1
            cu(a)=cu(a)+1
         else
            s=-1.0_WP
            cu(a)=cu(a)-1
         end if
      end subroutine face_of

      !> All faces of a donor cell: outward mass flux per cell volume and ratios; adds the convected parts to N^Y, N^E (L eq. N)
      subroutine face_read(pFx,pFy,pFz,a,fc,f,Mc,r,rT,YI,TI,NY,NE,s)
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pFx,pFy,pFz
         integer, intent(in) :: a,f
         integer, dimension(3), intent(in) :: fc
         real(WP), dimension(6), intent(inout) :: Mc,r,rT,YI,TI
         real(WP), intent(inout) :: NY,NE
         real(WP), intent(in) :: s
         real(WP), dimension(:,:,:,:), contiguous, pointer :: p
         p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
         Mc(f)=s*p(fc(1),fc(2),fc(3),FD_MC)*dxi
         r(f)=1.0_WP; rT(f)=1.0_WP; YI(f)=-1.0_WP; TI(f)=0.0_WP
         if (p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP) then
            r(f)=p(fc(1),fc(2),fc(3),FD_R); rT(f)=p(fc(1),fc(2),fc(3),FD_RT)
            YI(f)=p(fc(1),fc(2),fc(3),FD_YI); TI(f)=p(fc(1),fc(2),fc(3),FD_TI)
            NY=NY+dt*dxi*s*p(fc(1),fc(2),fc(3),FD_MSY)
            NE=NE+dt*dxi*s*(p(fc(1),fc(2),fc(3),FD_MSE)+p(fc(1),fc(2),fc(3),FD_PV))
         else
            NY=NY-dt*dxi*s*p(fc(1),fc(2),fc(3),FD_DM)*p(fc(1),fc(2),fc(3),FD_YF)
            NE=NE-dt*dxi*s*p(fc(1),fc(2),fc(3),FD_DM)*p(fc(1),fc(2),fc(3),FD_HF)
         end if
         NY=NY-dt*dxi*s*p(fc(1),fc(2),fc(3),FD_CY)
         NE=NE-dt*dxi*s*p(fc(1),fc(2),fc(3),FD_CE)
      end subroutine face_read

      !> Append a modeled face of a cell to its face lists
      subroutine face_modeled(pFx,pFy,pFz,a,fc,s,nf,Mc,r,rT,YI,TI)
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pFx,pFy,pFz
         integer, intent(in) :: a
         integer, dimension(3), intent(in) :: fc
         real(WP), intent(in) :: s
         integer, intent(inout) :: nf
         real(WP), dimension(6), intent(inout) :: Mc,r,rT,YI,TI
         real(WP), dimension(:,:,:,:), contiguous, pointer :: p
         p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
         if (p(fc(1),fc(2),fc(3),FD_MOD).le.0.0_WP) return
         nf=nf+1
         Mc(nf)=s*p(fc(1),fc(2),fc(3),FD_MC)*dxi
         r(nf)=p(fc(1),fc(2),fc(3),FD_R); rT(nf)=p(fc(1),fc(2),fc(3),FD_RT)
         YI(nf)=p(fc(1),fc(2),fc(3),FD_YI); TI(nf)=p(fc(1),fc(2),fc(3),FD_TI)
      end subroutine face_modeled

      !> Spec steps 7 and 8: flux-form update of the vapor and gas energy, and the statistics of the cells
      subroutine update_cells()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pQold,pYT,pFx,pFy,pFz,p,pCgh,pPD,pU,pV,pW,pVx,pVy,pVz
         real(WP), dimension(3) :: V0,V1,a1s,um,ul,nv,x
         integer :: i,j,k,f,a,cls,b
         integer, dimension(3) :: fc,cu,cs
         real(WP) :: s,DY,DE,Yc,Tc,net,vol,res,Mnet,m,mk(2),Eint,Ym,Tn,cth,um_t,u0,u1
         logical :: touched
         vol=dx**3
         call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
         do while (mfi%next())
            pQ=>fs%Q%mf(lvl)%dataptr(mfi); pQold=>fs%Qold%mf(lvl)%dataptr(mfi)
            pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            pYT=>YT%dataptr(mfi); pCgh=>Cg%dataptr(mfi); pPD=>PD%dataptr(mfi)
            pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
            pVx=>Vf(1)%dataptr(mfi); pVy=>Vf(2)%dataptr(mfi); pVz=>Vf(3)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               DY=0.0_WP; DE=0.0_WP; net=0.0_WP; Mnet=0.0_WP
               touched=.false.
               do f=1,6
                  call face_of([i,j,k],f,a,s,fc,cu)
                  p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
                  net=net+s*p(fc(1),fc(2),fc(3),FD_DM)
                  Mnet=Mnet+s*(p(fc(1),fc(2),fc(3),FD_MC)-p(fc(1),fc(2),fc(3),FD_DM))
                  if (p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP) then
                     cs=merge([i,j,k],cu,s*p(fc(1),fc(2),fc(3),FD_MC).gt.0.0_WP)
                     Yc=p(fc(1),fc(2),fc(3),FD_R)*pYT(cs(1),cs(2),cs(3),1)+(1.0_WP-p(fc(1),fc(2),fc(3),FD_R))*p(fc(1),fc(2),fc(3),FD_YI)
                     Tc=p(fc(1),fc(2),fc(3),FD_RT)*pYT(cs(1),cs(2),cs(3),2)+(1.0_WP-p(fc(1),fc(2),fc(3),FD_RT))*p(fc(1),fc(2),fc(3),FD_TI)
                     DY=DY+s*(p(fc(1),fc(2),fc(3),FD_MC)*Yc-p(fc(1),fc(2),fc(3),FD_MSY))
                     DE=DE+s*(p(fc(1),fc(2),fc(3),FD_MC)*enthalpy(Tc,Yc)-p(fc(1),fc(2),fc(3),FD_MSE)-p(fc(1),fc(2),fc(3),FD_PV))
                     touched=.true.
                  else if (p(fc(1),fc(2),fc(3),FD_DM).ne.0.0_WP) then
                     DY=DY+s*p(fc(1),fc(2),fc(3),FD_DM)*p(fc(1),fc(2),fc(3),FD_YF)
                     DE=DE+s*p(fc(1),fc(2),fc(3),FD_DM)*p(fc(1),fc(2),fc(3),FD_HF)
                     touched=.true.
                  end if
                  if (p(fc(1),fc(2),fc(3),FD_CY).ne.0.0_WP.or.p(fc(1),fc(2),fc(3),FD_CE).ne.0.0_WP) then
                     DY=DY+s*p(fc(1),fc(2),fc(3),FD_CY)
                     DE=DE+s*p(fc(1),fc(2),fc(3),FD_CE)
                     touched=.true.
                  end if
               end do
               smax(3)=max(smax(3),abs(net))
               cls=nint(pPD(i,j,k,PD_CLS))
               ! Continuity of the flow step with the fluxes used (L eq. cont)
               if (cls.gt.0.and.pCgh(i,j,k,CG_RHO).gt.0.0_WP) then
                  res=abs(pQ(i,j,k,2)-pQold(i,j,k,2)+dt*dxi*Mnet)/pCgh(i,j,k,CG_RHO)
                  smax(11)=max(smax(11),res)
               end if
               ! Gas speed tangential to the plane, before and after, over the model speed by angle from upstream
               if (cls.gt.0.and.sum(pPD(i,j,k,PD_UM:PD_UM+2)**2).gt.0.0_WP.and.sum(pPD(i,j,k,PD_NU:PD_NU+2)**2).gt.0.0_WP) then
                  um=pPD(i,j,k,PD_UM:PD_UM+2); ul=pPD(i,j,k,PD_UL:PD_UL+2); nv=pPD(i,j,k,PD_NU:PD_NU+2)
                  V0=0.0_WP; V1=0.0_WP; a1s=0.0_WP
                  do f=1,6
                     call face_of([i,j,k],f,a,s,fc,cu)
                     p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
                     select case (a)
                     case (1); u0=pVx(fc(1),fc(2),fc(3),1)
                     case (2); u0=pVy(fc(1),fc(2),fc(3),1)
                     case (3); u0=pVz(fc(1),fc(2),fc(3),1)
                     end select
                     u1=u0; if (p(fc(1),fc(2),fc(3),FD_RHO).gt.0.0_WP) u1=u0+p(fc(1),fc(2),fc(3),FD_DM)/p(fc(1),fc(2),fc(3),FD_RHO)
                     V0(a)=V0(a)+u0; V1(a)=V1(a)+u1
                     a1s(a)=a1s(a)+p(fc(1),fc(2),fc(3),FD_AF)
                  end do
                  if (all(a1s.gt.0.0_WP)) then
                     V0=V0/a1s-ul; V1=V1/a1s-ul
                     V0=V0-dot_product(V0,nv)*nv; V1=V1-dot_product(V1,nv)*nv
                     um=um-dot_product(um,nv)*nv
                     x=pCgh(i,j,k,CG_XG:CG_XG+2)-[xcen,-plo(2)*dxi,-plo(3)*dxi]
                     cth=-x(1)/max(sqrt(sum(x**2)),tiny(1.0_WP))
                     b=1
                     if (cth.lt.sqrt(3.0_WP)/2.0_WP) b=2
                     if (cth.lt.0.5_WP) b=3
                     if (cth.lt.0.0_WP) b=4
                     um_t=sqrt(sum(um**2))
                     ssum(15+b)=ssum(15+b)+sqrt(sum(V0**2))
                     ssum(19+b)=ssum(19+b)+sqrt(sum(V1**2))
                     ssum(23+b)=ssum(23+b)+um_t
                  end if
               end if
               if (trsmall(1.0_WP-pCgh(i,j,k,CG_VF),i,j,k).or.trcold(pQ,pU,pV,pW,i,j,k,dt*dxi*DY,dt*dxi*DE)) then
                  write(tu,'(a,2i6,3i5,a,l2,i3,a,8es14.6)') 'SUPPLY ',tstep,tit,i,j,k,' touched,cls',touched,cls,' vg,Q2,Q4,Q5,Q2old,Q5old,ddQ4,ddQ5 ',1.0_WP-pCgh(i,j,k,CG_VF),pQ(i,j,k,2),pQ(i,j,k,4),pQ(i,j,k,fs%Yg_lo),pQold(i,j,k,2),pQold(i,j,k,fs%Yg_lo),-dt*dxi*DE,-dt*dxi*DY
                  write(tu,'(a,7es14.6,a,2es14.6)') '   YT(1:7) Y,T,-,-,flag,Y0,T0 ',pYT(i,j,k,1:7),' dt*dxi,FLG ',dt*dxi,pPD(i,j,k,PD_FLG)
                  write(tu,'(a)') '    f  out*dt/dx:   MC           DM           MSY          MSE          PV       |  MOD   R          RT         YI         TI       |  Ydonor     Tdonor     Yc         Tc       |  YF         HF         CY          CE         AF         RHO'
                  do f=1,6
                     call face_of([i,j,k],f,a,s,fc,cu)
                     p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
                     cs=merge([i,j,k],cu,s*p(fc(1),fc(2),fc(3),FD_MC).gt.0.0_WP)
                     Yc=p(fc(1),fc(2),fc(3),FD_R)*pYT(cs(1),cs(2),cs(3),1)+(1.0_WP-p(fc(1),fc(2),fc(3),FD_R))*p(fc(1),fc(2),fc(3),FD_YI)
                     Tc=p(fc(1),fc(2),fc(3),FD_RT)*pYT(cs(1),cs(2),cs(3),2)+(1.0_WP-p(fc(1),fc(2),fc(3),FD_RT))*p(fc(1),fc(2),fc(3),FD_TI)
                     write(tu,'(i5,5es13.5,a,f4.0,4es11.3,a,4es11.3,a,6es11.3)') f,s*dt*dxi*p(fc(1),fc(2),fc(3),FD_MC),s*dt*dxi*p(fc(1),fc(2),fc(3),FD_DM),s*dt*dxi*p(fc(1),fc(2),fc(3),FD_MSY),s*dt*dxi*p(fc(1),fc(2),fc(3),FD_MSE),s*dt*dxi*p(fc(1),fc(2),fc(3),FD_PV),' |',p(fc(1),fc(2),fc(3),FD_MOD),p(fc(1),fc(2),fc(3),FD_R),p(fc(1),fc(2),fc(3),FD_RT),p(fc(1),fc(2),fc(3),FD_YI),p(fc(1),fc(2),fc(3),FD_TI),' |',pYT(cs(1),cs(2),cs(3),1:2),Yc,Tc,' |',p(fc(1),fc(2),fc(3),FD_YF),p(fc(1),fc(2),fc(3),FD_HF),p(fc(1),fc(2),fc(3),FD_CY),p(fc(1),fc(2),fc(3),FD_CE),p(fc(1),fc(2),fc(3),FD_AF),p(fc(1),fc(2),fc(3),FD_RHO)
                  end do
               end if
               if (touched) then
                  pQ(i,j,k,4)=pQ(i,j,k,4)-dt*dxi*DE
                  pQ(i,j,k,fs%Yg_lo)=pQ(i,j,k,fs%Yg_lo)-dt*dxi*DY
                  ssum(7)=ssum(7)-dt*dxi*DY*vol
                  ssum(8)=ssum(8)-dt*dxi*DE*vol
                  ssum(9)=ssum(9)+abs(dt*dxi*DY)*vol
                  ssum(10)=ssum(10)+abs(dt*dxi*DE)*vol
               end if
               ! New temperature and vapor fraction of the interfacial and first gas cells
               if (cls.gt.0.and.pQ(i,j,k,2).gt.0.0_WP.and.pCgh(i,j,k,CG_VF).le.VFhi) then
                  mk=max(pQ(i,j,k,1:2),0.0_WP)
                  Eint=pQ(i,j,k,4)-mk(2)/max(sum(mk),fs%rho_floor)*cell_kin(pQ,pU,pV,pW,i,j,k)
                  Ym=pQ(i,j,k,fs%Yg_lo)/pQ(i,j,k,2)
                  Tn=(Eint/pQ(i,j,k,2)-(Ym*gq(1)+(1.0_WP-Ym)*gq(2)))/(Ym*gcv(1)+(1.0_WP-Ym)*gcv(2))
                  smin(1)=min(smin(1),Tn); smax(6)=max(smax(6),Tn)
                  smin(2)=min(smin(2),Ym); smax(7)=max(smax(7),Ym)
                  b=3; if (cls.eq.1) b=5
                  smin(b)=min(smin(b),Tn); smin(b+1)=min(smin(b+1),Ym)
                  b=13; if (cls.eq.1) b=15
                  smax(b)=max(smax(b),Tn); smax(b+1)=max(smax(b+1),Ym)
               end if
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end subroutine update_cells

   end subroutine apply_gas_supply

end module gas_supply
