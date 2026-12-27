!> AMR compressible impact test case with the staggered solver
module simulation
   use precision,              only: WP
   use string,                 only: str_medium
   use amrgrid_class,          only: amrgrid
   use amrmpcomp_class,        only: amrmpcomp
   use amrviz_class,           only: amrviz
   use amrdata_class,          only: amrdata
   use timetracker_class,      only: timetracker
   use event_class,            only: event
   use monitor_class,          only: monitor
   use amrio_class,            only: amrio
   use nasg_class,             only: nasg
   use igmix_class,            only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   implicit none
   private

   public :: simulation_init,simulation_run,simulation_final

   !> AMR grid
   type(amrgrid), target :: amr

   !> Timetracker and staggered compressible multiphase solver
   type(timetracker) :: time
   type(amrmpcomp), target :: fs
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt,Umag,Mach
   type(amrdata) :: R_C    !< Chemical relaxation rate per cell

   !> Coupled heat and mass step: flags, fields and sums
   logical  :: heat_coupled=.false.   !< Heat step coupled (default local: the split-remix relaxation)
   integer  :: heat_rate=0            !< HR_RESOLVED or HR_MODELED
   real(WP) :: Sc=1.0_WP              !< Schmidt number mu_g/(rho_g*D_v)
   type(amrdata) :: R_T,HQ,HR,RA,mu_gas
   real(WP), dimension(4) :: hs=0.0_WP   !< Heat step sums [interfacial cells, sum Q*V, residual, failed cells]
   real(WP), dimension(6) :: msum=0.0_WP   !< Mass step sums [evaporated mass, cells evaporated, condensed, held, mass and vapor residuals]
   real(WP), target :: hs_n=0.0_WP,hs_QV=0.0_WP,hs_res=0.0_WP,hs_rel=0.0_WP,hs_fail=0.0_WP,hs_fallback=0.0_WP,hs_layer=0.0_WP
   real(WP), target :: ms_mon(6)=0.0_WP,ms_acc=0.0_WP
   !> Relaxation failures and nucleated cells: end-of-step sub-iteration and totals over all sub-iterations
   real(WP), target :: rx_fail=0.0_WP,rx_nuc=0.0_WP,rx_fail_tot=0.0_WP,rx_nuc_tot=0.0_WP,hs_fail_tot=0.0_WP
   real(WP) :: rx_loc(2)=0.0_WP
   type(monitor) :: hsfile,msfile

   !> Modeled gas supply of the interfacial cells before the heat step
   logical :: supply_on=.false.       !< Gas supply step
   logical :: profile_on=.false.      !< Gas face conductances from the layer profile
   logical :: cell_layer_on=.false.   !< Layer thickness of the convected face values from the cell and the outer gas
   real(WP), dimension(54), target :: sp_mon=0.0_WP
   type(monitor) :: spfile

   !> Previous sub-iterate, for the convergence monitor
   type(amrdata) :: Qprev,rhoUprev

   !> Visualization
   type(event)  :: viz_evt
   type(amrviz) :: viz

   ! Regrid parameters
   type(event) :: regrid_evt

   ! Restart parameters
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical  :: restarted
   real(WP) :: restart_time
   integer  :: restart_step

   !> Simulation monitoring
   type(monitor) :: mfile,consfile,cflfile,gridfile,tfile,cvgfile

   !> Sub-iteration convergence: max over components of |X^{k+1}-X^k|/|X^{k+1}| (L-infinity)
   real(WP) :: cvgQ,cvgU

   !> Mixture total energy, the sum of the phasic total energies
   real(WP), target :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP

   !> Materials
   type(nasg),  target :: water
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name
   logical  :: tauC_is_dt=.false.                     !< Chemical relaxation time set to the flow time step
   logical  :: tauT_is_dt=.false.                     !< Thermal relaxation time set to the flow time step
   integer  :: nsteps_diag                            !< diag run: bounded number of steps (-1 = unlimited)
   real(WP) :: p_cav_cof

   !> Flow parameters
   real(WP) :: rhoG1,pG1,u1           !< Pre-shock gas state
   real(WP) :: rhoG2,pG2,u2           !< Post-shock gas state
   real(WP) :: rhoL1,pL1              !< Initial liquid state
   real(WP) :: M2,Xs                  !< Post-shock Mach and shock location
   real(WP) :: Ms                     !< Shock Mach number
   real(WP) :: density_ratio          !< rhoL1/rhoG1
   real(WP) :: ML                     !< Liquid Mach number
   real(WP) :: Reynolds,visc_ratio    !< Viscosity
   real(WP) :: Prandtl ,diff_ratio    !< Heat diffusivity
   real(WP) :: Weber                  !< Weber number
   real(WP) :: Tctol                  !< Condensation temperature tolerance
   real(WP) :: Yv0                    !< Initial vapor mass fraction seeded into interfacial cells' gas phase

   !> Drop disturbances
   real(WP) :: dist_amp=0.005_WP      !< Disturbance amplitude
   real(WP) :: dist_num=64.0_WP       !< Disturbance wavenumber

   !> Sutherland viscosity parameters: mu_g = (1+Suth_T)*T^Suth_n / (Re*(T+Suth_T))
   real(WP) :: Suth_n=1.5_WP          !< Sutherland exponent (1.0 for constant)
   real(WP) :: Suth_T=0.4042_WP       !< Sutherland temperature (0.0 for constant)

   !> Drop initial location
   real(WP) :: x_drop

   !> Wall BC type ('slip' or 'noslip')
   character(len=str_medium) :: wall_bc_type

   !> Sponge parameters
   real(WP) :: R_spg=3.0_WP
   real(WP) :: L_spg=1.0_WP
   real(WP) :: sig_spg=1.0_WP         !< Sponge relaxation rate [1/t] - set to 0 to disable
   real(WP) :: Ws                     !< Wall-frame shock speed - locates the sponge target state

   !> Tagging parameter
   real(WP) :: Re_tag=huge(1.0_WP)
   real(WP) :: Rho_tag=huge(1.0_WP)
   real(WP) :: P_tag=huge(1.0_WP)
   real(WP) :: Ducros_tag=huge(1.0_WP)

contains

   !> Smooth Heaviside function
   real(WP) function Hshock(x,delta)
      real(WP), intent(in) :: x,delta
      Hshock=1.0_WP/(1.0_WP+exp(-x/delta))
   end function Hshock

   !> Levelset function for drop (centered at x=x_drop)
   function sphere_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G,r,theta,r_perturbed
      ! Local angle in xy plane around drop center
      theta=atan2(xyz(2),xyz(1)-x_drop)
      ! Perturbed radius
      r_perturbed=0.5_WP*(1.0_WP+dist_amp*cos(real(dist_num,WP)*theta))
      ! Distance from drop center
      if (amr%nz.eq.1) then
         r=sqrt((xyz(1)-x_drop)**2+xyz(2)**2)
      else
         r=sqrt((xyz(1)-x_drop)**2+xyz(2)**2+xyz(3)**2)
      end if
      G=r_perturbed-r
   end function sphere_levelset

   !> Compute viscosity: Sutherland for gas, VF-weighted blend with liquid
   subroutine get_viscosities()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pTG,pVF,pVisc,pBeta,pDiffL,pDiffG,pRhoD,pMu
      real(WP) :: mu_g,mu_l
      real(WP), parameter :: Tmax_visc=10.0_WP
      real(WP), parameter :: myeps=1.0e-15_WP
      ! Get maximum allowable kinematic viscosity in the sponge at finest level
      !nu_spg=max_cfl*amr%min_meshsize(amr%clvl())**2/(4.0_WP*time%dt)
      ! Loop over levels
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            ! Get pointers to data
            pTG=>fs%TG%mf(lvl)%dataptr(mfi)
            pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            pVisc=>fs%visc%mf(lvl)%dataptr(mfi)
            pBeta=>fs%beta%mf(lvl)%dataptr(mfi)
            pDiffL=>fs%diffL%mf(lvl)%dataptr(mfi)
            pDiffG=>fs%diffG%mf(lvl)%dataptr(mfi)
            pRhoD=>fs%rhoDG%mf(lvl)%dataptr(mfi)
            if (heat_coupled) pMu=>mu_gas%mf(lvl)%dataptr(mfi)
            ! Get tilebox with the ghosts all these fields hold
            bx=mfi%growntilebox(min(fs%visc%ng,fs%beta%ng,fs%diffL%ng,fs%diffG%ng,fs%rhoDG%ng,fs%TG%ng))
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               ! Gas viscosity from Sutherland
               mu_g=(1.0_WP+Suth_T)*min(pTG(i,j,k,1),Tmax_visc)**Suth_n/(Reynolds*(min(pTG(i,j,k,1),Tmax_visc)+Suth_T))
               ! Liquid viscosity from ratio
               mu_l=visc_ratio*Reynolds**(-1.0_WP)
               ! Mixture viscosity
               pVisc(i,j,k,1)=1.0_WP/(pVF(i,j,k,1)/max(mu_l,myeps)+(1.0_WP-pVF(i,j,k,1))/max(mu_g,myeps)) ! Harmonic averaging
               ! Zero bulk viscosity
               pBeta(i,j,k,1)=0.0_WP
               ! Phasic heat diffusivities: gas k=cp*mu/Pr (air, carrier species 2), liquid from ratio
               pDiffG(i,j,k,1)=gas%cp(2)*mu_g/Prandtl
               pDiffL(i,j,k,1)=diff_ratio*gas%cp(2)/(Reynolds*Prandtl)
               ! Molecular gas viscosity of the heat rate, and vapor diffusivity rho_g*D_v from the Schmidt number
               pRhoD(i,j,k,1)=0.0_WP
               if (heat_coupled) then
                  pMu(i,j,k,1)=mu_g
                  pRhoD(i,j,k,1)=mu_g/Sc
               end if
               ! No sponge viscosity here - the sponge is a relaxation term, see apply_sponge
               ! Apply sponge layer viscosity
               !r_cyl=sqrt((amr%ylo+(real(j,WP)+0.5_WP)*amr%dy(lvl))**2+(amr%zlo+(real(k,WP)+0.5_WP)*amr%dz(lvl))**2)
               !if (amr%nz.eq.1) r_cyl=sqrt((amr%ylo+(real(j,WP)+0.5_WP)*amr%dy(lvl))**2) ! Enable quasi-2D runs
               !if (r_cyl.gt.R_spg) then
               !   blend=min((r_cyl-R_spg)/L_spg,1.0_WP)**2
               !   mu_spg=nu_spg/(pVF(i,j,k,1)/max(pRHOL(i,j,k,1),myeps)+(1.0_WP-pVF(i,j,k,1))/max(pRHOG(i,j,k,1),myeps))
               !   pVisc(i,j,k,1)=max(pVisc(i,j,k,1),blend*mu_spg)
               !   pDiffL(i,j,k,1)=max(pDiffL(i,j,k,1),Cdiff*blend*mu_spg)
               !   pDiffG(i,j,k,1)=max(pDiffG(i,j,k,1),Cdiff*blend*mu_spg)
               !end if
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_viscosities

   !> Undisturbed (drop-free) planar shock state at a given x and time, in the wall frame
   subroutine freestream_state(x_cc,t,dx,rho,p,u)
      real(WP), intent(in) :: x_cc,t,dx
      real(WP), intent(out) :: rho,p,u
      real(WP) :: H
      ! Shock travels at Ws in the wall frame - once it exits, this is uniformly post-shock
      H=Hshock(x=Xs+Ws*t-x_cc,delta=0.5_WP*dx)
      rho=rhoG1+(rhoG2-rhoG1)*H
      p  =pG1  +(pG2  -pG1  )*H
      u  =u1   +(u2   -u1   )*H
   end subroutine freestream_state

   !> Sponge zone: relax the gas state toward the undisturbed solution outside r=R_spg.
   subroutine apply_sponge(dt,t)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      real(WP), intent(in) :: dt,t
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pRHOU,pRHOV,pRHOW
      real(WP) :: dx,dy,dz,fac,rho,p,u
      real(WP), parameter :: VF_spg=1.0e-6_WP ! Below this VF a cell is treated as pure gas
      ! Nothing to do if the sponge is off
      if (sig_spg.le.0.0_WP) return
      ! Loop over levels
      do lvl=0,amr%clvl()
         dx=amr%dx(lvl); dy=amr%dy(lvl); dz=amr%dz(lvl)
         ! Loop over domain
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            ! Get pointers to data
            pQ=>fs%Q%mf(lvl)%dataptr(mfi)
            pRHOU=>fs%rhoU%mf(lvl)%dataptr(mfi)
            pRHOV=>fs%rhoV%mf(lvl)%dataptr(mfi)
            pRHOW=>fs%rhoW%mf(lvl)%dataptr(mfi)
            ! Cells: relax the gas conserved variables toward the undisturbed state
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(y=amr%ylo+(real(j,WP)+0.5_WP)*dy,z=amr%zlo+(real(k,WP)+0.5_WP)*dz)
               if (fac.le.0.0_WP) cycle
               ! Leave any cell carrying liquid alone
               if (pQ(i,j,k,1).gt.VF_spg*rhoL1) cycle
               ! Undisturbed state at the cell center
               call freestream_state(x_cc=amr%xlo+(real(i,WP)+0.5_WP)*dx,t=t,dx=dx,rho=rho,p=p,u=u)
               pQ(i,j,k,2)=pQ(i,j,k,2)+fac*(rho-pQ(i,j,k,2))
               ! Q(4) is the gas total energy: relax it toward the undisturbed internal plus kinetic energy
               pQ(i,j,k,4)=pQ(i,j,k,4)+fac*(rho*gas%get_e_from_p_rho(p=p,rho=rho,y=[0.0_WP,1.0_WP])+0.5_WP*rho*u**2-pQ(i,j,k,4))
               ! Undisturbed gas is pure air: relax the vapor partial density toward zero
               pQ(i,j,k,fs%Yg_lo)=pQ(i,j,k,fs%Yg_lo)-fac*pQ(i,j,k,fs%Yg_lo)
            end do; end do; end do
            ! Faces: relax the mixture momentum toward the undisturbed state
            bx=mfi%nodaltilebox(1)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(y=amr%ylo+(real(j,WP)+0.5_WP)*dy,z=amr%zlo+(real(k,WP)+0.5_WP)*dz)
               if (fac.le.0.0_WP) cycle
               if (max(pQ(i-1,j,k,1),pQ(i,j,k,1)).gt.VF_spg*rhoL1) cycle
               ! Undisturbed state at the x-face
               call freestream_state(x_cc=amr%xlo+real(i,WP)*dx,t=t,dx=dx,rho=rho,p=p,u=u)
               pRHOU(i,j,k,1)=pRHOU(i,j,k,1)+fac*(rho*u-pRHOU(i,j,k,1))
            end do; end do; end do
            bx=mfi%nodaltilebox(2)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(y=amr%ylo+real(j,WP)*dy,z=amr%zlo+(real(k,WP)+0.5_WP)*dz)
               if (fac.le.0.0_WP) cycle
               if (max(pQ(i,j-1,k,1),pQ(i,j,k,1)).gt.VF_spg*rhoL1) cycle
               pRHOV(i,j,k,1)=pRHOV(i,j,k,1)-fac*pRHOV(i,j,k,1)
            end do; end do; end do
            bx=mfi%nodaltilebox(3)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(y=amr%ylo+(real(j,WP)+0.5_WP)*dy,z=amr%zlo+real(k,WP)*dz)
               if (fac.le.0.0_WP) cycle
               if (max(pQ(i,j,k-1,1),pQ(i,j,k,1)).gt.VF_spg*rhoL1) cycle
               pRHOW(i,j,k,1)=pRHOW(i,j,k,1)-fac*pRHOW(i,j,k,1)
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   contains
      !> Relaxation factor over dt at (y,z): zero inside r=R_spg
      real(WP) function sponge_factor(y,z)
         real(WP), intent(in) :: y,z
         real(WP) :: r_cyl
         ! Distance from the drop axis
         r_cyl=sqrt(y**2+z**2)
         if (amr%nz.eq.1) r_cyl=abs(y) ! Enable quasi-2D runs
         ! Quadratic ramp - zero value and zero slope at the sponge entrance
         sponge_factor=1.0_WP-exp(-sig_spg*min(max(r_cyl-R_spg,0.0_WP)/L_spg,1.0_WP)**2*dt)
      end function sponge_factor
   end subroutine apply_sponge

   !> User init callback: Q internal contents and VF/barycenters for a drop moving into a static shock, x-face velocity from the shock profile
   subroutine shockdrop_init(solver,lvl,time,ba,dm)
      use amrex_amr_module,    only: amrex_boxarray,amrex_distromap,amrex_mfiter,amrex_box
      use amrex_amr_module,    only: amrex_mfiter_build,amrex_mfiter_destroy
      use mms_geom,            only: initialize_volume_moments
      use amrmpcomp_class, only: VFlo,VFhi
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU,pC
      real(WP), dimension(3) :: BL,BG
      real(WP) :: dx,dy,dz,myVF,IEL,x_cc,x_f,rhoG,pG,H,yG_init,cL,cG
      integer :: i,j,k
      integer, parameter :: nref=3
      ! Get mesh size
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      ! Get internal energy of liquid
      IEL=water%get_e_from_p_rho(p=pL1,rho=rhoL1,y=[1.0_WP])
      ! Use passed ba/dm since grid is being constructed
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         ! Get pointers to data
         pQ =>solver%Q%mf(lvl)%dataptr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         if (lvl.eq.solver%amr%maxlvl) then
            pCL=>solver%CL%dataptr(mfi)
            pCG=>solver%CG%dataptr(mfi)
         end if
         ! Loop over grown tilebox
         bx=mfi%growntilebox(solver%nover)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            ! Compute VF and barycenters from levelset
            call initialize_volume_moments(lo=[solver%amr%xlo+real(i  ,WP)*dx,solver%amr%ylo+real(j  ,WP)*dy,solver%amr%zlo+real(k  ,WP)*dz], &
            &                              hi=[solver%amr%xlo+real(i+1,WP)*dx,solver%amr%ylo+real(j+1,WP)*dy,solver%amr%zlo+real(k+1,WP)*dz], &
            &                              levelset=sphere_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            ! Store volume fraction
            pVF(i,j,k,1)=myVF
            ! Store barycenters
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            ! Compute local gas state from shock profile
            x_cc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx
            H=Hshock(x=Xs-x_cc,delta=0.5_WP*dx)
            rhoG=rhoG1+(rhoG2-rhoG1)*H
            pG  =pG1  +(pG2  -pG1  )*H
            ! Seed interfacial cells' gas phase with Yv0
            yG_init=merge(Yv0,0.0_WP,myVF.gt.VFlo.and.myVF.lt.VFhi)
            ! Phasic masses, internal contents (total energies are set after init) and vapor partial density; momentum is staggered
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=(       myVF)*rhoL1
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoG
            pQ(i,j,k,3)=pQ(i,j,k,1)*IEL
            pQ(i,j,k,4)=pQ(i,j,k,2)*gas%get_e_from_p_rho(p=pG,rho=rhoG,y=[yG_init,1.0_WP-yG_init])
            pQ(i,j,k,solver%Yg_lo)=yG_init*pQ(i,j,k,2)
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! x-face velocity from the same shock profile, ghosts included; V and W are zero (on_init), momentum is built in post_regrid
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            x_f=solver%amr%xlo+real(i,WP)*dx
            H=Hshock(x=Xs-x_f,delta=0.5_WP*dx)
            pU(i,j,k,1)=u1+(u2-u1)*H
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! Mixture sound speed: the tagger's Ducros sensor reads it before get_primitive first sets it
      cL=water%get_c_from_p_rho(p=pL1,rho=rhoL1,y=[1.0_WP])
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pQ=>solver%Q%mf(lvl)%dataptr(mfi)
         pC=>solver%C%mf(lvl)%dataptr(mfi)
         do k=lbound(pC,3),ubound(pC,3); do j=lbound(pC,2),ubound(pC,2); do i=lbound(pC,1),ubound(pC,1)
            x_cc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx
            H=Hshock(x=Xs-x_cc,delta=0.5_WP*dx)
            rhoG=rhoG1+(rhoG2-rhoG1)*H
            pG  =pG1  +(pG2  -pG1  )*H
            yG_init=0.0_WP; if (pQ(i,j,k,2).gt.0.0_WP) yG_init=pQ(i,j,k,solver%Yg_lo)/pQ(i,j,k,2)
            cG=gas%get_c_from_p_rho(p=pG,rho=rhoG,y=[yG_init,1.0_WP-yG_init])
            pC(i,j,k,1)=sqrt((pQ(i,j,k,1)*cL**2+pQ(i,j,k,2)*cG**2)/max(pQ(i,j,k,1)+pQ(i,j,k,2),solver%rho_floor))
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine shockdrop_init

   !> BC routine: x-HIGH is an inflow with pre-shock state in the wall frame; boundary momentum comes from apply_momentum_bc
   subroutine shock_dirichlet(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      integer :: i,j,k
      select case (face)
       case (2)  ! X-HIGH: Dirichlet inflow with pre-shock state (gas only, no liquid)
         select case (comp)
          case ('U')  ! Staggered U=u1 (pre-shock, shifted to wall frame)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               p(i,j,k,1)=u1
            end do; end do; end do
          case ('V','W')  ! Staggered V,W=0
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               p(i,j,k,1)=0.0_WP
            end do; end do; end do
          case ('Q')  ! Cell-centered Q in pre-shock gas: masses, total energies, species
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               p(i,j,k,:)=0.0_WP
               p(i,j,k,2)=rhoG1
               p(i,j,k,4)=rhoG1*gas%get_e_from_p_rho(p=pG1,rho=rhoG1,y=[0.0_WP,1.0_WP])+0.5_WP*rhoG1*u1**2
            end do; end do; end do
         end select
      end select
   end subroutine shock_dirichlet

   !> Tagger based on SGS Reynolds number, density/pressure errors, Ducros sensor (cell velocities from the face velocities)
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,    only: c_ptr,c_char
      use amrex_amr_module, only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,    only: SETtag
      use amrtag,           only: lap_error,grd_error
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pPL,pVF,pU,pV,pW,pC
      real(WP) :: dx,dy,dz,dxi,dyi,dzi,dxi2,dyi2,dzi2,delta,delta2
      real(WP) :: rho_cc,rho_xp,rho_xm,rho_yp,rho_ym,rho_zp,rho_zm
      real(WP) :: lapU,lapV,lapW,u_sgs,Re
      real(WP) :: divu,vortx,vorty,vortz,vort,Ducros,Deps
      real(WP) :: r_cyl
      logical  :: in_zone
      integer :: i,j,k
      real(WP), parameter :: Reps=1.0e-2_WP
      real(WP), parameter :: Peps=1.0e-2_WP
      real(WP), parameter :: Cduc=0.05_WP
      ! Get mesh size
      dx=solver%amr%dx(lvl); dxi=1.0_WP/dx; dxi2=1.0_WP/dx**2
      dy=solver%amr%dy(lvl); dyi=1.0_WP/dy; dyi2=1.0_WP/dy**2
      dz=solver%amr%dz(lvl); dzi=1.0_WP/dz; dzi2=1.0_WP/dz**2
      delta=solver%amr%min_meshsize(lvl); delta2=delta**2
      ! Recast tags
      tags=tags_ptr
      ! Compute tags
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         ! Get pointers to data
         tagarr=>tags%dataPtr(mfi)
         pQ =>solver%Q%mf(lvl)%dataptr(mfi)
         pPL=>solver%PL%mf(lvl)%dataptr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         pU =>solver%U%mf(lvl)%dataptr(mfi)
         pV =>solver%V%mf(lvl)%dataptr(mfi)
         pW =>solver%W%mf(lvl)%dataptr(mfi)
         pC =>solver%C%mf(lvl)%dataptr(mfi)
         ! Loop over tile
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            ! Refinement zone: away from sponge unless below maxlvl-1
            r_cyl=sqrt((solver%amr%ylo+(real(j,WP)+0.5_WP)*dy)**2+(solver%amr%zlo+(real(k,WP)+0.5_WP)*dz)**2)
            in_zone=(r_cyl.lt.R_spg+L_spg.or.lvl.lt.solver%amr%maxlvl-1)

            ! Mixture density laplacian error
            rho_cc=sum(pQ(i  ,j,  k,  1:2))
            rho_xp=sum(pQ(i+1,j,  k,  1:2)); rho_xm=sum(pQ(i-1,j,  k,  1:2))
            rho_yp=sum(pQ(i,  j+1,k,  1:2)); rho_ym=sum(pQ(i,  j-1,k,  1:2))
            rho_zp=sum(pQ(i,  j,  k+1,1:2)); rho_zm=sum(pQ(i,  j,  k-1,1:2))
            if (lap_error(rho_cc,rho_xm,rho_xp,rho_ym,rho_yp,rho_zm,rho_zp,Reps).gt.Rho_tag.and.in_zone) tagarr(i,j,k,1)=SETtag

            ! Liquid pressure gradient
            if (pVF(i,j,k,1).gt.0.0_WP) then
               if (grd_error(pPL(i,j,k,1),pPL(i-1,j,k,1),pPL(i+1,j,k,1),pPL(i,j-1,k,1),pPL(i,j+1,k,1),pPL(i,j,k-1,1),pPL(i,j,k+1,1),Peps).gt.P_tag.and.in_zone) tagarr(i,j,k,1)=SETtag
            end if

            ! SGS cell Reynolds number
            lapU=(uc(i+1,j,k)-2.0_WP*uc(i,j,k)+uc(i-1,j,k))*dxi2+(uc(i,j+1,k)-2.0_WP*uc(i,j,k)+uc(i,j-1,k))*dyi2+(uc(i,j,k+1)-2.0_WP*uc(i,j,k)+uc(i,j,k-1))*dzi2
            lapV=(vc(i+1,j,k)-2.0_WP*vc(i,j,k)+vc(i-1,j,k))*dxi2+(vc(i,j+1,k)-2.0_WP*vc(i,j,k)+vc(i,j-1,k))*dyi2+(vc(i,j,k+1)-2.0_WP*vc(i,j,k)+vc(i,j,k-1))*dzi2
            lapW=(wc(i+1,j,k)-2.0_WP*wc(i,j,k)+wc(i-1,j,k))*dxi2+(wc(i,j+1,k)-2.0_WP*wc(i,j,k)+wc(i,j-1,k))*dyi2+(wc(i,j,k+1)-2.0_WP*wc(i,j,k)+wc(i,j,k-1))*dzi2
            u_sgs=0.2_WP*sqrt(lapU**2+lapV**2+lapW**2)*delta2
            Re=Reynolds*u_sgs*delta
            if (Re.gt.Re_tag.and.in_zone) tagarr(i,j,k,1)=SETtag

            ! Ducros compression switch: face divergence, cell vorticity
            divu =dxi*(pU(i+1,j,k,1)-pU(i,j,k,1))+dyi*(pV(i,j+1,k,1)-pV(i,j,k,1))+dzi*(pW(i,j,k+1,1)-pW(i,j,k,1))
            vortx=0.5_WP*dyi*(wc(i,j+1,k)-wc(i,j-1,k))-0.5_WP*dzi*(vc(i,j,k+1)-vc(i,j,k-1))
            vorty=0.5_WP*dzi*(uc(i,j,k+1)-uc(i,j,k-1))-0.5_WP*dxi*(wc(i+1,j,k)-wc(i-1,j,k))
            vortz=0.5_WP*dxi*(vc(i+1,j,k)-vc(i-1,j,k))-0.5_WP*dyi*(uc(i,j+1,k)-uc(i,j-1,k))
            vort=sqrt(vortx**2+vorty**2+vortz**2)
            Deps=(Cduc*pC(i,j,k,1)/delta)**2
            Ducros=divu**2/max(divu**2+vort**2+Deps,tiny(1.0_WP))
            if (divu.lt.0.0_WP.and.Ducros.gt.Ducros_tag.and.in_zone) tagarr(i,j,k,1)=SETtag

            ! Liquid drop
            if (pVF(i,j,k,1).gt.0.0_WP) tagarr(i,j,k,1)=SETtag
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   contains
      !> Cell-centered velocity components from the face velocities
      real(WP) function uc(ii,jj,kk)
         integer, intent(in) :: ii,jj,kk
         uc=0.5_WP*(pU(ii,jj,kk,1)+pU(ii+1,jj,kk,1))
      end function uc
      real(WP) function vc(ii,jj,kk)
         integer, intent(in) :: ii,jj,kk
         vc=0.5_WP*(pV(ii,jj,kk,1)+pV(ii,jj+1,kk,1))
      end function vc
      real(WP) function wc(ii,jj,kk)
         integer, intent(in) :: ii,jj,kk
         wc=0.5_WP*(pW(ii,jj,kk,1)+pW(ii,jj,kk+1,1))
      end function wc
   end subroutine my_tagger

   !> Read a relaxation rate: a number or the word huge (instantaneous); absent key = huge
   !> label is the rate as written in the input, blank if instantaneous
   subroutine read_rate(tag,rate,label)
      use param, only: param_read
      implicit none
      character(len=*), intent(in) :: tag
      real(WP), intent(out) :: rate
      character(len=*), intent(out) :: label
      character(len=str_medium) :: val
      call param_read(tag,val,default='huge')
      if (trim(val).eq.'huge') then
         rate=huge(1.0_WP)
         label=''
      else
         read(val,*) rate
         label=trim(adjustl(val))
      end if
   end subroutine read_rate

   !> Initialization of problem solver
   subroutine simulation_init
      use param,    only: param_read
      use messager, only: die
      implicit none

      ! Read relaxation type
      call param_read('Relaxation type',relaxation_type)

      ! Max-ent finite-rate relaxation: rates lambda, vartheta, nu (absent or huge = instantaneous)
      ! A chemical relaxation time key overrides the chemical rate
      select_relax_model: block
         use param,    only: param_exists
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         character(len=str_medium) :: val,Mlabel,Tlabel,Clabel
         call read_rate('Mechanical relaxation rate',relax_model%R_M,Mlabel)
         call read_rate('Thermal relaxation rate',relax_model%R_T,Tlabel)
         call read_rate('Chemical relaxation rate',relax_model%R_C,Clabel)
         write(message,'("[Relaxation rates] R_M=",es12.5e3," R_T=",es12.5e3," R_C=",es12.5e3)') relax_model%R_M,relax_model%R_T,relax_model%R_C
         call log(message)
         if (param_exists('Chemical relaxation time')) then
            ! The word dt sets tauC to the flow time step every step
            call param_read('Chemical relaxation time',val)
            if (trim(val).eq.'dt') then
               tauC_is_dt=.true.
            else
               read(val,*) relax_model%tauC
            end if
            call log('[Chemical relaxation time] tauC='//trim(val)//' (overrides the chemical rate)')
            Clabel='tauC'//trim(adjustl(val))
         end if
         if (param_exists('Thermal relaxation time')) then
            ! The word dt sets tauT to the flow time step every step
            call param_read('Thermal relaxation time',val)
            if (trim(val).eq.'dt') then
               tauT_is_dt=.true.
            else
               read(val,*) relax_model%tau_T
            end if
            call log('[Thermal relaxation time] tauT='//trim(val)//' (overrides the thermal rate)')
            Tlabel='tauT'//trim(adjustl(val))
         end if
         ! Case name: impact_ followed by each active stage letter and its rate if finite, e.g. impact_MT1.34e-5
         select case (trim(relaxation_type))
         case ('p');   case_name='impact_M'//trim(Mlabel)
         case ('pT');  case_name='impact_M'//trim(Mlabel)//'T'//trim(Tlabel)
         case ('pTg'); case_name='impact_M'//trim(Mlabel)//'T'//trim(Tlabel)//'C'//trim(Clabel)
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
         ! Resolution label only (cells per drop diameter), the grid is set by Base n and Max level
         call param_read('Cells per diameter',val)
         case_name=trim(case_name)//'_cpd'//trim(adjustl(val))
         call log('[Case name] '//trim(case_name))
      end block select_relax_model

      ! Initialize AMR grid
      create_amrgrid: block
         ! Set name
         amr%name=trim(case_name)
         ! Read in base grid size
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         ! Set domain
         amr%xlo=  0.0_WP; call param_read('Domain length',amr%xhi)
         amr%ylo=-10.0_WP; amr%yhi=+10.0_WP
         amr%zlo=-10.0_WP; amr%zhi=+10.0_WP
         ! Set periodicity
         amr%xper=.false.; amr%yper=.true.; amr%zper=.true.
         ! Read in max level
         call param_read('Max level',amr%maxlvl)
         ! Enable quasi-2D
         if (amr%nz.eq.1) then
            amr%zlo=-0.5_WP*(amr%yhi-amr%ylo)/real(amr%ny*2**amr%maxlvl,WP)
            amr%zhi=+0.5_WP*(amr%yhi-amr%ylo)/real(amr%ny*2**amr%maxlvl,WP)
         end if
         ! Initialize
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS and flow parameters
      init_eos_and_flow: block
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         real(WP) :: A,B,C
         real(WP) :: GammaL,PinfL,bL,CvL,qpL
         real(WP) :: GammaA,CvA
         real(WP) :: GammaV,CvV,qV,qpV
         real(WP) :: T_G
         ! Air EoS parameters (ideal gas, carrier species)
         call param_read('GammaA',GammaA)
         ! Vapor EoS parameters
         call param_read('GammaV',GammaV)
         ! Liquid EoS: gamma only, PinfL is computed below
         call param_read('GammaL',GammaL)
         ! Shock parameters (pre/post-shock gas is pure air, uses GammaA)
         call param_read('Gas Mach number',M2)
         call param_read('Shock location',Xs)
         ! Post-shock normalization: rhoG2=1, Deltau=1, T2=1
         rhoG2=1.0_WP
         pG2=1.0_WP/(GammaA*M2**2)
         ! Quadratic for rhoG1: A*rhoG1^2 - B*rhoG1 + C = 0
         A=2.0_WP*GammaA*pG2+(GammaA-1.0_WP)
         B=4.0_WP*GammaA*pG2+(GammaA+1.0_WP)
         C=2.0_WP*GammaA*pG2
         rhoG1=(B-sqrt(B**2-4.0_WP*A*C))/(2.0_WP*A)  ! smaller root for compression
         ! Shock-fixed frame velocities and pressure
         u1=1.0_WP/(1.0_WP-rhoG1)
         u2=u1-1.0_WP
         pG1=pG2-rhoG1/(1.0_WP-rhoG1)
         if (pG1.le.0.0_WP) call die('[simulation_init] Cannot achieve requested Mach number - negative pre-shock pressure')
         ! Shock Mach number
         Ms=u1/sqrt(GammaA*pG1/rhoG1)
         ! Wall-frame shock speed: lab-frame speed u1 less the unit shift below, i.e. the shock-frame u2
         Ws=u2
         ! Shift to lab frame: pre-shock stationary
         u2=1.0_WP
         u1=0.0_WP
         ! Galilean shift to wall frame (wall fixed): subtract 1 from both velocities
         ! After shift: post-shock fluid at u2=0 (matches wall), pre-shock fluid at u1=-1 (toward wall)
         u2=u2-1.0_WP
         u1=u1-1.0_WP
         ! Drop initial location
         call param_read('Drop location',x_drop)
         ! CvA from T2=1 normalization
         CvA=pG2/(rhoG2*(GammaA-1.0_WP))
         call param_read('Vapor cv',CvV)
         call param_read('Vapor q',qV)
         call param_read('Vapor qp',qpV)
         call param_read('Initial vapor mass fraction',Yv0,default=0.0_WP)
         ! Surface tension
         call param_read('Weber number',Weber)
         ! Liquid EoS, fit to this case's reference parameters
         call param_read('Liquid pinf',PinfL)
         call param_read('Liquid covolume',bL)
         call param_read('Liquid cv',CvL)
         call param_read('Liquid qp',qpL)
         if (trim(relaxation_type).eq.'pTg') then
            call param_read('Cavitation pressure threshold coefficient',p_cav_cof)
            call param_read('Condensation temperature tolerance',Tctol)
            relax_model%p_cav=-p_cav_cof*PinfL
            relax_model%Tctol=Tctol
         end if
         ! Pre-shock gas temperature (ideal gas, T = p/((gamma-1)*Cv*rho))
         T_G=pG1/(rhoG1*(GammaA-1.0_WP)*CvA)
         ! Pressure equilibrium (Laplace jump): liquid pressure = gas + surface tension
         pL1=pG1+4.0_WP/Weber                   ! 3D Laplace pressure
         if (amr%nz.eq.1) pL1=pG1+2.0_WP/Weber  ! 2D Laplace pressure
         ! Liquid density from the NASG EOS at thermal+pressure equilibrium (T_L=T_G, p=pL1)
         rhoL1=(pL1+PinfL)/((GammaL-1.0_WP)*CvL*T_G+bL*(pL1+PinfL))
         density_ratio=rhoL1/rhoG1
         ML=1.0_WP/sqrt(GammaL*(pL1+PinfL)/(rhoL1*(1.0_WP-bL*rhoL1)))
         ! Build materials: gas = igmix (vapor + air); liquid = NASG water
         call gas%initialize(gamma=[GammaV,GammaA],cv=[CvV,CvA],q=[qV,0.0_WP],qp=[qpV,0.0_WP],species_names=['vapor','air  '],name='gas')
         call water%initialize(gamma=GammaL,pinf=PinfL,b=bL,cv=CvL,q=0.0_WP,qp=qpL,name='water')
         water%brhomax=1e10_WP
         ! Viscous parameters
         call param_read('Reynolds number',Reynolds)
         call param_read('Prandtl number',Prandtl)
         call param_read('Viscosity ratio',visc_ratio)
         call param_read('Diffusivity ratio',diff_ratio)
         call param_read('Sutherland exponent',Suth_n)
         call param_read('Sutherland temperature',Suth_T)
         ! Sponge parameters
         call param_read('Sponge radius',R_spg  ,default=3.0_WP)
         call param_read('Sponge length',L_spg  ,default=1.0_WP)
         call param_read('Sponge rate'  ,sig_spg,default=1.0_WP)
         write(message,'("[Sponge] R=",es12.5," L=",es12.5," sigma=",es12.5," Ws=",es12.5)') R_spg,L_spg,sig_spg,Ws; call log(message)
         ! Log
         write(message,'("[Post-shock Mach] M2=",es12.5)') M2; call log(message)
         write(message,'("[Shock Mach]      Ms=",es12.5)') Ms; call log(message)
         write(message,'("[Pre-shock]  rhoG1=",es12.5," pG1=",es12.5)') rhoG1,pG1; call log(message)
         write(message,'("[Post-shock] rhoG2=",es12.5," pG2=",es12.5)') rhoG2,pG2; call log(message)
         write(message,'("[Liquid] rhoL1=",es12.5," pL1=",es12.5," ML=",es12.5)') rhoL1,pL1,ML; call log(message)
         write(message,'("[Temp]   TL=",es12.5," TG=",es12.5)') water%get_T_from_p_rho(p=pL1,rho=rhoL1,y=[1.0_WP]),T_G; call log(message)
         call water%print(); call gas%print()
         write(message,'("[Visc]   Re=",es12.5," mu*=",es12.5," Suth_n=",es12.5," Suth_T=",es12.5)') Reynolds,visc_ratio,Suth_n,Suth_T; call log(message)
         write(message,'("[Surface tension] We=",es12.5)') Weber; call log(message)
      end block init_eos_and_flow

      ! Handle restart/saves here
      handle_restart: block
         ! Initialize IO object
         call io%initialize(amr=amr,nfiles=1)
         ! Check if restarting
         call param_read('Restart from',restart_dir,default='')
         restarted=(len_trim(restart_dir).gt.0)
         if (restarted) restart_dir='restart/'//trim(case_name)//'/'//trim(adjustl(restart_dir))
         ! If restarting, read header
         if (restarted) call io%read_header(dirname=trim(restart_dir),time=restart_time,step=restart_step)
      end block handle_restart

      ! Initialize time tracker
      initialize_timetracker: block
         time=timetracker(amRoot=amr%amRoot)
         call param_read('Max time',time%tmax)
         call param_read('Max dt',time%dtmax)
         call param_read('Max CFL',time%cflmax)
         time%dt=time%dtmax
         ! Iterative midpoint sub-iterations
         call param_read('Subiterations',time%itmax,default=3)
         if (time%itmax.lt.1) call die('Require at least one sub-iteration')
         if (restarted) then
            call io%get_scalar('dt',time%dt)
            time%t=restart_time
            time%n=restart_step
            call param_read('Max steps',nsteps_diag,default=-1)
            if (nsteps_diag.gt.0) time%nmax=restart_step+nsteps_diag   ! diag run: bounded step count
         end if
      end block initialize_timetracker

      ! Initialize staggered compressible multiphase solver
      create_solver: block
         use amrex_amr_module,     only: amrex_bc_ext_dir,amrex_bc_foextrap,amrex_bc_reflect_even,amrex_bc_reflect_odd
         use amrmpcomp_class,      only: BC_GAS,BC_REFLECT
         use relax_igmix_sg_class, only: Prelax,PTrelax,PTgrelax
         ! Assign materials
         fs%liq=>water; fs%gas=>gas
         ! Band momentum flux: CTU below the staggered phase fraction CTU alpha, MC elsewhere
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         ! Relaxation and build_plic keep the transported VF
         fs%reset_vf=.false.
         ! Create flow solver
         ! Gas supply step: off (default) or modeled; it needs the convected gas fluxes of the solver
         gas_supply_mode: block
            character(len=str_medium) :: opt
            call param_read('Gas supply',opt,default='off')
            select case (trim(opt))
            case ('off');     supply_on=.false.
            case ('modeled'); supply_on=.true.
            case default; call die('[simulation_init] Gas supply must be off or modeled')
            end select
            fs%keep_gas_conv=supply_on
            call param_read('Profile conduction',profile_on,default=.false.)
            call param_read('Face layer',opt,default='fit')
            select case (trim(opt))
            case ('fit');  cell_layer_on=.false.
            case ('cell'); cell_layer_on=.true.
            case default; call die('[simulation_init] Face layer must be fit or cell')
            end select
            if (profile_on.and..not.supply_on) call die('[simulation_init] Profile conduction requires Gas supply modeled')
         end block gas_supply_mode
         call fs%initialize(amr=amr,name=trim(case_name))
         ! Set surface tension coefficient
         fs%sigma=1.0_WP/Weber
         ! Initialize relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=water,gas=gas,indV=1,indA=2)
         select case (trim(relaxation_type))
         case ('p');        relax_model%model=Prelax
         case ('pT');       relax_model%model=PTrelax
         case ('pTg');      relax_model%model=PTgrelax
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
         ! Set relaxation model for the flow solver
         fs%relax=>relax_model
         ! Heat step: local (split-remix relaxation) or coupled (mechanical relaxation around the coupled heat and mass step)
         heat_step_setup: block
            use messager,            only: log
            use interface_heat_rate, only: HR_RESOLVED,HR_MODELED
            character(len=str_medium) :: hmode
            call param_read('Heat step',hmode,default='local')
            select case (trim(hmode))
            case ('local');   heat_coupled=.false.
            case ('coupled'); heat_coupled=.true.
            case default; call die('[simulation_init] Heat step must be local or coupled')
            end select
            if (supply_on.and..not.heat_coupled) call die('[simulation_init] Gas supply modeled requires Heat step coupled')
            if (.not.heat_coupled) exit heat_step_setup
            if (trim(relaxation_type).ne.'pTg') call die('[simulation_init] Heat step coupled requires Relaxation type pTg')
            if (.not.fs%calculate_curv) call die('[simulation_init] Heat step coupled requires the surface density (calculate_curv)')
            call param_read('Heat rate',hmode)
            select case (trim(hmode))
            case ('resolved'); heat_rate=HR_RESOLVED
            case ('modeled');  heat_rate=HR_MODELED
            case default; call die('[simulation_init] Heat rate must be resolved or modeled')
            end select
            if (supply_on.and.heat_rate.ne.HR_MODELED) call die('[simulation_init] Gas supply modeled requires Heat rate modeled')
            ! Layer profile of the effective gas distance, its shape, and the outer flow fit that gives 1/ell
            layer_options: block
               use interface_heat_rate, only: hr_profile,hr_outer_fit,HR_EXPONENTIAL,HR_LEVEQUE,HR_ERF,HR_LAMINAR
               use gas_supply_tools,    only: gs_curved
               call param_read('Layer profile',hmode,default='exponential')
               select case (trim(hmode))
               case ('exponential'); hr_profile=HR_EXPONENTIAL
               case ('leveque');     hr_profile=HR_LEVEQUE
               case default; call die('[simulation_init] Layer profile must be exponential or leveque')
               end select
               call param_read('Outer flow fit',hmode,default='erf')
               select case (trim(hmode))
               case ('erf');     hr_outer_fit=HR_ERF
               case ('laminar'); hr_outer_fit=HR_LAMINAR
               case default; call die('[simulation_init] Outer flow fit must be erf or laminar')
               end select
               call param_read('Layer shape',hmode,default='flat')
               select case (trim(hmode))
               case ('flat');   gs_curved=.false.
               case ('curved'); gs_curved=.true.
               case default; call die('[simulation_init] Layer shape must be flat or curved')
               end select
               if (gs_curved.and.(hr_profile.ne.HR_LEVEQUE.or.(supply_on.and..not.cell_layer_on))) call die('[simulation_init] Layer shape curved requires Layer profile leveque and Face layer cell')
            end block layer_options
            call param_read('Interface plane',hmode,default='linear')
            select case (trim(hmode))
            case ('linear');    relax_model%plane_nonlinear=.false.
            case ('nonlinear'); relax_model%plane_nonlinear=.true.
            case default; call die('[simulation_init] Interface plane must be linear or nonlinear')
            end select
            call param_read('Schmidt number',Sc)
            if (Sc.le.0.0_WP) call die('[simulation_init] Schmidt number must be positive')
            call param_read('Accommodation coefficient',relax_model%accom,default=1.0_WP)
            if (relax_model%accom.le.0.0_WP.or.relax_model%accom.gt.1.0_WP) call die('[simulation_init] Accommodation coefficient must be in (0,1]')
            call param_read('Coupled sub-steps',relax_model%N_sub,default=1)
            if (relax_model%N_sub.lt.1) call die('[simulation_init] Coupled sub-steps must be at least 1')
            ! The heat step owns only the faces of the interfacial cells: pure-pure faces in the band conduct as elsewhere
            fs%conduct_mixed=.false.; fs%conduct_band=.true.
            relax_model%R_T=0.0_WP; relax_model%R_C=0.0_WP; relax_model%tau_T=-1.0_WP; relax_model%tauC=-1.0_WP
            tauC_is_dt=.false.; tauT_is_dt=.false.
            fs%relax_whole_cell=.true.
            call log('[Heat step] coupled: mechanical relaxation only (R_T=R_C=0), relax_whole_cell')
         end block heat_step_setup
         ! Set initial conditions
         fs%user_init=>shockdrop_init

         ! Gas inflow from x+
         !fs%hi_bc(1)=BC_GAS
         !fs%Q%hi_bc(1,:)=amrex_bc_ext_dir
         !fs%U%hi_bc(1,:)=amrex_bc_ext_dir
         !fs%V%hi_bc(1,:)=amrex_bc_ext_dir
         !fs%W%hi_bc(1,:)=amrex_bc_ext_dir
         !fs%user_bc=>shock_dirichlet

         ! Neumann at x+
         fs%hi_bc(1)=BC_REFLECT
         fs%Q%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%hi_bc(1,:)=amrex_bc_foextrap

         ! Wall BC at x- (90 degree contact): Q mirrored, normal face velocity odd (apply_momentum_bc zeroes the wall momentum)
         fs%lo_bc(1)=BC_REFLECT
         fs%Q%lo_bc(1,:)=amrex_bc_reflect_even
         fs%U%lo_bc(1,:)=amrex_bc_reflect_odd
         ! Tangential face velocities V, W at wall: slip vs no-slip
         call param_read('Wall BC',wall_bc_type,default='noslip')
         select case (trim(wall_bc_type))
         case ('noslip')
            fs%V%lo_bc(1,:)=amrex_bc_reflect_odd
            fs%W%lo_bc(1,:)=amrex_bc_reflect_odd
         case ('slip')
            fs%V%lo_bc(1,:)=amrex_bc_reflect_even
            fs%W%lo_bc(1,:)=amrex_bc_reflect_even
         case default
            call die('[simulation_init] Unknown Wall BC type: must be slip or noslip')
         end select

      end block create_solver

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none,interp_const
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
         call Qprev%initialize   (amr,name='Qprev'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call Qprev%register()
         call rhoUprev%initialize(amr,name='rhoUprev',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call rhoUprev%register()
         call Umag%initialize(amr,name='Umag',ncomp=1,ng=0,interp=interp_none); call Umag%register()
         call Mach%initialize(amr,name='Mach',ncomp=1,ng=0,interp=interp_none); call Mach%register()
         call R_C%initialize(amr,name='R_C',ncomp=1  ,ng=0,interp=interp_const); call R_C%register()
         if (heat_coupled) then
            call R_T%initialize(amr,name='R_T',ncomp=1,ng=0,interp=interp_const); call R_T%register()
            call HQ%initialize(amr,name='HQ',ncomp=1,ng=0,interp=interp_none); call HQ%register(); call HQ%setval(val=0.0_WP)
            call HR%initialize(amr,name='HR',ncomp=10,ng=0,interp=interp_none); call HR%register(); call HR%setval(val=0.0_WP)
            call RA%initialize(amr,name='RA',ncomp=4,ng=0,interp=interp_none); call RA%register(); call RA%setval(val=0.0_WP)
            call mu_gas%initialize(amr,name='mu_gas',ncomp=1,ng=1,interp=interp_const); call mu_gas%register()
         end if
      end block create_workspace

      ! Initialize regridding
      init_regridding: block
         ! KnapSack load balancing
         amr%lb_strat=1
         ! Create regridding event
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         ! Set case-specific tagging
         fs%user_tagging=>my_tagger
         call param_read('Tag Reynolds value',Re_tag)
         call param_read('Tag density error' ,Rho_tag)
         call param_read('Tag pressure error',P_tag)
         call param_read('Tag Ducros value',Ducros_tag)
         ! Build the grid
         if (restarted) then
            ! Restore grid hierarchy and solver state from checkpoint
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            call fs%build_plic(time%t)
         else
            ! Fresh start: post_regrid builds momentum from the face velocity and the primitive variables
            call amr%init_from_scratch(time=time%t)
            ! Phasic total energies from the internal contents written by user_init and the initial kinetic energy
            call fs%get_total_energy(time=time%t)
            call fs%build_plic(time%t)
         end if
         ! Compute viscosities and add SGS models
         call get_viscosities()
         call fs%add_viscartif(dt=time%dt,Cvisc=1.0e-2_WP)
         call fs%add_vreman(dt=time%dt)
         ! Compute Umag and Mach number
         call fs%get_cell_velocity()
         call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
         call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
         ! Chemical rate per cell starts at the rate of the relaxation
         call R_C%setval(val=relax_model%R_C)
         if (heat_coupled) call R_T%setval(val=0.0_WP)
         if (tauC_is_dt) relax_model%tauC=time%dt
         if (tauT_is_dt) relax_model%tau_T=time%dt
      end block init_regridding

      ! Initialize checkpoint save event
      init_checkpoint: block
         ! Create checkpoint save event
         save_evt=event(time=time,name='Checkpoint')
         call param_read('Checkpoint period',save_evt%tper,default=-1.0_WP)
         ! Let solver self-register for checkpointing
         call fs%register_checkpoint(io)
         ! Add dt to checkpoint save
         call io%add_scalar(name='dt',value=time%dt)
         ! Add the initial total energy so the energy drift stays relative to t=0 across restarts
         call io%add_scalar(name='Etot0',value=Etot0)
      end block init_checkpoint

      ! Initialize visualization
      create_viz: block
         ! Create visualization object
         call viz%initialize(amr,trim(case_name),use_hdf5=.false.)
         call viz%add_scalar(fs%VF,1,'VF')
         call viz%add_scalar(fs%RHOL,1,'RHOL')
         call viz%add_scalar(fs%RHOG,1,'RHOG')
         call viz%add_scalar(fs%PL,1,'PL')
         call viz%add_scalar(fs%PG,1,'PG')
         call viz%add_scalar(fs%P,1,'P')
         call viz%add_scalar(fs%TL,1,'TL')
         call viz%add_scalar(fs%TG,1,'TG')
         call viz%add_scalar(fs%UVW,1,'U')
         call viz%add_scalar(fs%UVW,2,'V')
         call viz%add_scalar(fs%UVW,3,'W')
         call viz%add_scalar(Umag,1,'Umag')
         call viz%add_scalar(Mach,1,'Mach')
         call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_scalar(fs%beta,1,'beta')
         call viz%add_scalar(R_C,1,'R_C')
         call viz%add_surfmesh(fs%smesh,'plic')
         ! Create visualization output event
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         ! Write initial state
         if (viz_evt%occurs()) call viz%write(time=time%t)
      end block create_viz

      ! Create monitors
      create_monitors: block
         use messager, only: log
         logical :: app,found
         ! Get solver info and cfl
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4)
         ! Reference total energy: the initial one, restored from the checkpoint on restart
         Etot0=Etot
         if (restarted) then
            call io%get_scalar('Etot0',Etot0,found)
            if (.not.found) then
               Etot0=Etot
               call log('[Restart] Etot0 not in checkpoint: energy drift is relative to the restart state')
            end if
         end if
         dEtot=(Etot-Etot0)/Etot0
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         ! Create simulation monitor
         app=restart_monitor(trim(case_name)//'_simulation')
         mfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_simulation',restart=app)
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%Vmax,'Vmax')
         call mfile%add_column(fs%Wmax,'Wmax')
         call mfile%add_column(fs%RHOLmin,'rhoLmin')
         call mfile%add_column(fs%RHOLmax,'rhoLmax')
         call mfile%add_column(fs%PLmin,'PLmin')
         call mfile%add_column(fs%PLmax,'PLmax')
         call mfile%add_column(fs%TLmin,'TLmin')
         call mfile%add_column(fs%TLmax,'TLmax')
         call mfile%add_column(fs%RHOGmin,'rhoGmin')
         call mfile%add_column(fs%RHOGmax,'rhoGmax')
         call mfile%add_column(fs%PGmin,'PGmin')
         call mfile%add_column(fs%PGmax,'PGmax')
         call mfile%add_column(fs%TGmin,'TGmin')
         call mfile%add_column(fs%TGmax,'TGmax')
         call mfile%add_column(fs%dPmax,'dPmax')
         call mfile%add_column(fs%Ygmin(1),'Yvmin')
         call mfile%add_column(fs%Ygmax(1),'Yvmax')
         if (.not.app) call mfile%write()
         ! Create CFL monitor
         app=restart_monitor(trim(case_name)//'_cfl')
         cflfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_cfl',restart=app)
         call cflfile%add_column(time%n,'Timestep')
         call cflfile%add_column(time%t,'Time')
         call cflfile%add_column(time%dt,'dt')
         call cflfile%add_column(fs%CFLc_x,'CFLc_x')
         call cflfile%add_column(fs%CFLc_y,'CFLc_y')
         call cflfile%add_column(fs%CFLc_z,'CFLc_z')
         call cflfile%add_column(fs%CFLa_x,'CFLa_x')
         call cflfile%add_column(fs%CFLa_y,'CFLa_y')
         call cflfile%add_column(fs%CFLa_z,'CFLa_z')
         call cflfile%add_column(fs%CFLv_x,'CFLv_x')
         call cflfile%add_column(fs%CFLv_y,'CFLv_y')
         call cflfile%add_column(fs%CFLv_z,'CFLv_z')
         call cflfile%add_column(fs%CFLp  ,'CFLp'  )
         call cflfile%add_column(fs%CFLst ,'CFLst' )
         if (.not.app) call cflfile%write()
         ! Create conservation monitor
         app=restart_monitor(trim(case_name)//'_conservation')
         consfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_conservation',restart=app)
         call consfile%add_column(time%n,'Timestep number')
         call consfile%add_column(time%t,'Time')
         call consfile%add_column(fs%VFint,'VFint')
         call consfile%add_column(fs%Qint(1),'Liquid Mass')
         call consfile%add_column(fs%Qint(2),'Gas Mass')
         call consfile%add_column(fs%Qint(fs%Yg_lo),'Vapor Mass')
         call consfile%add_column(fs%Qint(3),'Liquid TotEnergy')
         call consfile%add_column(fs%Qint(4),'Gas TotEnergy')
         call consfile%add_column(Etot,'Total energy')
         call consfile%add_column(dEtot,'Energy drift')
         call consfile%add_column(fs%rhoUint,'U Momentum')
         call consfile%add_column(fs%rhoVint,'V Momentum')
         call consfile%add_column(fs%rhoWint,'W Momentum')
         call consfile%add_column(fs%rhoKint,'Kinetic energy')
         call consfile%add_column(fs%nvf_guard,'VF guard cells')
         call consfile%add_column(fs%nsliver,'Sliver cells')
         if (.not.app) call consfile%write()
         ! Create grid monitor
         app=restart_monitor(trim(case_name)//'_grid')
         gridfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_grid',restart=app)
         call gridfile%add_column(time%n,'Timestep')
         call gridfile%add_column(time%t,'Time')
         call gridfile%add_column(amr%nlevels,'Nlvl')
         call gridfile%add_column(amr%nboxes,'Nbox')
         call gridfile%add_column(amr%ncells,'Ncell')
         call gridfile%add_column(amr%compression,'Compression')
         call gridfile%add_column(amr%maxRSS,'Maximum RSS')
         call gridfile%add_column(amr%minRSS,'Minimum RSS')
         call gridfile%add_column(amr%avgRSS,'Average RSS')
         if (.not.app) call gridfile%write()
         ! Create timing monitor
         app=restart_monitor(trim(case_name)//'_timing')
         tfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_timing',restart=app)
         call tfile%add_column(time%n,'Timestep')
         call tfile%add_column(time%t,'Time')
         call tfile%add_column(fs%wtmax_dQdt,'dQdt_max')
         call tfile%add_column(fs%wtmax_slflux,'slflux_max')
         call tfile%add_column(fs%wtmax_prim,'prim_max')
         call tfile%add_column(fs%wtmax_relax,'relax_max')
         call tfile%add_column(fs%wtmax_visc,'visc_max')
         if (.not.app) call tfile%write()
         ! Create heat and mass step monitors: values of the end-of-step sub-iteration, totals over all sub-iterations
         if (heat_coupled) then
            app=restart_monitor(trim(case_name)//'_heatstep')
            hsfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_heatstep',restart=app)
            call hsfile%add_column(time%t,'Time')
            call hsfile%add_column(time%n,'Step')
            call hsfile%add_column(hs_n,'Interfacial cells')
            call hsfile%add_column(hs_QV,'Sum Q V')
            call hsfile%add_column(hs_res,'Residual')
            call hsfile%add_column(hs_rel,'Relative residual')
            call hsfile%add_column(hs_fail,'Failed cells')
            call hsfile%add_column(hs_fail_tot,'Failed total')
            call hsfile%add_column(rx_fail,'Relax failed')
            call hsfile%add_column(rx_fail_tot,'Relax fail total')
            call hsfile%add_column(rx_nuc,'Nucleated')
            call hsfile%add_column(rx_nuc_tot,'Nucleated total')
            call hsfile%add_column(hs_fallback,'Fallback fraction')
            call hsfile%add_column(hs_layer,'Mean 2dg/ell')
            if (.not.app) call hsfile%write()
            if (supply_on) then
               app=restart_monitor(trim(case_name)//'_supply')
               spfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_supply',restart=app)
               call spfile%add_column(time%t,'Time')
               call spfile%add_column(time%n,'Step')
               call spfile%add_column(sp_mon(1),'Interfacial')
               call spfile%add_column(sp_mon(2),'No fit')
               call spfile%add_column(sp_mon(3),'No T_I')
               call spfile%add_column(sp_mon(4),'Donor cells')
               call spfile%add_column(sp_mon(5),'Low-gas cells')
               call spfile%add_column(sp_mon(8),'Unconverged')
               call spfile%add_column(sp_mon(9),'Net dM max')
               call spfile%add_column(sp_mon(10),'dM max')
               call spfile%add_column(sp_mon(12),'dVapor')
               call spfile%add_column(sp_mon(13),'dEnergy')
               call spfile%add_column(sp_mon(14),'Sum|dVapor|')
               call spfile%add_column(sp_mon(15),'Sum|dEnergy|')
               call spfile%add_column(sp_mon(16),'Tg min')
               call spfile%add_column(sp_mon(17),'Tg max')
               call spfile%add_column(sp_mon(18),'Yv min')
               call spfile%add_column(sp_mon(19),'Yv max')
               call spfile%add_column(sp_mon(36),'Cont. residual')
               call spfile%add_column(sp_mon(51),'Profile faces')
               call spfile%add_column(sp_mon(52),'Two-point')
               call spfile%add_column(sp_mon(53),'Factor max')
               if (.not.app) call spfile%write()
            end if
            app=restart_monitor(trim(case_name)//'_massstep')
            msfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_massstep',restart=app)
            call msfile%add_column(time%t,'Time')
            call msfile%add_column(time%n,'Step')
            call msfile%add_column(ms_mon(1),'Evap mass')
            call msfile%add_column(ms_acc,'Evap total')
            call msfile%add_column(ms_mon(2),'Cells evap')
            call msfile%add_column(ms_mon(3),'Cells cond')
            call msfile%add_column(ms_mon(4),'Cells held')
            call msfile%add_column(ms_mon(5),'Mass residual')
            call msfile%add_column(ms_mon(6),'Vapor residual')
            if (.not.app) call msfile%write()
         end if
         ! Create sub-iteration convergence monitor
         cvgQ=0.0_WP; cvgU=0.0_WP
         app=restart_monitor(trim(case_name)//'_convergence')
         cvgfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_convergence',restart=app)
         call cvgfile%add_column(time%n,'Timestep number')
         call cvgfile%add_column(time%it,'Iteration')
         call cvgfile%add_column(time%t,'Time')
         call cvgfile%add_column(cvgQ,'dQ/Q')
         call cvgfile%add_column(cvgU,'drhoU/rhoU')
      end block create_monitors

   end subroutine simulation_init

   !> Perform an NGA2 simulation
   subroutine simulation_run
      implicit none

      ! Perform time integration
      do while (.not.time%done())

         ! Increment time
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         call time%increment()
         if (tauC_is_dt) relax_model%tauC=time%dt
         if (tauT_is_dt) relax_model%tau_T=time%dt

         ! Remember old state
         call fs%store_old()

         ! ======================= Iterative midpoint sub-iterations =======================
         do while (time%it.le.time%itmax)

            ! Midpoint state
            call fs%prepare_midpoint()

            ! Surface tension pressure jump on the finest-level faces
            if (fs%sigma.gt.0.0_WP) call fs%add_surface_tension_jump()

            ! RHS at the midpoint: semi-Lagrangian band transport from the old state and bulk fluxes
            call fs%get_dQdt(dQdt=dQdt,drhoUdt=drhoUdt,drhoVdt=drhoVdt,drhoWdt=drhoWdt,dt=time%dt,time=time%t)

            ! Update conserved variables from the old state
            call Qprev%copy(src=fs%Q); call rhoUprev%copy(src=fs%rhoU)
            call fs%Q%lincomb   (a=1.0_WP,src1=fs%Qold   ,b=time%dt,src2=dQdt)
            call fs%rhoU%lincomb(a=1.0_WP,src1=fs%rhoUold,b=time%dt,src2=drhoUdt)
            call fs%rhoV%lincomb(a=1.0_WP,src1=fs%rhoVold,b=time%dt,src2=drhoVdt)
            call fs%rhoW%lincomb(a=1.0_WP,src1=fs%rhoWold,b=time%dt,src2=drhoWdt)
            ! Absorb outgoing waves in the sponge
            call apply_sponge(dt=time%dt,t=time%t)
            call fs%Q%average_down(); call fs%Q%fill(time=time%t)

            ! Phasic total energies of the new iterate: transported internal energy, phasic work, and kinetic energy
            call fs%get_energy(dt=time%dt,time=time%t)

            ! Rebuild PLIC of the new iterate (the band sweep only uses the old PLIC)
            call fs%build_plic(time=time%t)

            ! Relaxation: the last sub-iteration's relaxation is the end-of-step one
            if (heat_coupled) then
               call coupled_relaxation()
            else
               call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C)
            end if

            ! Get primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do
         ! =================================================================================

         ! Heat and mass step monitors of the end-of-step sub-iteration
         if (heat_coupled) then
            hs_n=hs(1); hs_QV=hs(2); hs_res=hs(3); hs_rel=hs(3)/max(abs(hs(2)),tiny(1.0_WP)); hs_fail=hs(4)
            call layer_stats()
            ms_mon=msum; ms_acc=ms_acc+msum(1)
            call hsfile%write()
            call msfile%write()
            if (supply_on) call spfile%write()
         end if

         ! Stop on nonfinite or negative state
         call check_state()

         ! Regrid if event triggers
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            call gridfile%write()
         end if

         ! Transport coefficients of the new state, after regrid so the next CFL sees them on every level
         call get_viscosities()
         call fs%add_viscartif(dt=time%dt,Cvisc=1.0e-2_WP)
         call fs%add_vreman(dt=time%dt)

         ! Compute Umag and Mach number
         call fs%get_cell_velocity()
         call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
         call Mach%copy(src=Umag); call Mach%divide(src=fs%C)

         ! Visualization output
         if (viz_evt%occurs()) call viz%write(time=time%t)

         ! Checkpoint save
         if (save_evt%occurs()) then
            save_checkpoint: block
               use string, only: rtoa
               call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
            end block save_checkpoint
         end if

         ! Perform and output monitoring
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=(Etot-Etot0)/Etot0
         call mfile%write()
         call consfile%write()
         call cflfile%write()
         call tfile%write()

      end do

      ! Save the final checkpoint
      save_final_checkpoint: block
         use string, only: rtoa
         call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
      end block save_final_checkpoint

   end subroutine simulation_run

   !> Coupled step of a sub-iteration: mechanical relaxation (with nucleation), heat and mass step, mechanical relaxation again
   subroutine coupled_relaxation()
      use interface_heat_rate, only: get_heat_rate,apply_heat_step
      use gas_supply,          only: apply_gas_supply,gs_gface
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,            only: MPI_REAL_WP
      implicit none
      integer :: ierr
      call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
      call fs%get_cell_velocity()
      ! Only the first mechanical relaxation nucleates
      relax_model%n_nuc=0; relax_model%nucleate_inst=.true.
      call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C)
      relax_model%nucleate_inst=.false.
      rx_loc(1)=fs%cnt%nrelax_fail; rx_loc(2)=real(relax_model%n_nuc,WP)
      call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
      call HR%setval(val=0.0_WP)
      call get_heat_rate(fs=fs,R_T=R_T,model=heat_rate,mu_g=1.0_WP/Reynolds,diag=HR,rates=RA,mu_field=mu_gas)
      ! Gas supply correction of the vapor and gas energy, before the heat step
      if (supply_on) then
         call apply_gas_supply(fs=fs,dt=time%dt,time=time%t,mu_g=1.0_WP/Reynolds,rates=RA,profile=profile_on,cell_layer=cell_layer_on,stats=sp_mon,mu_field=mu_gas)
         call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
      end if
      ! gs_gface is unallocated without profile conduction, so the argument is then absent
      call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,heat=HQ,stats=hs,coupled=.true.,rates=RA,mstats=msum,gface=gs_gface)
      call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
      call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C)
      rx_loc(1)=rx_loc(1)+fs%cnt%nrelax_fail
      call MPI_ALLREDUCE(MPI_IN_PLACE,rx_loc,2,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      rx_fail=rx_loc(1); rx_nuc=rx_loc(2)
      rx_fail_tot=rx_fail_tot+rx_fail; rx_nuc_tot=rx_nuc_tot+rx_nuc; hs_fail_tot=hs_fail_tot+hs(4)
   end subroutine coupled_relaxation

   !> Fraction of interfacial cells whose flow fit failed, and Sigma-weighted mean 2*d_g/ell over the cells with a fit
   subroutine layer_stats()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,         only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pHR
      real(WP), dimension(4) :: s
      integer :: lvl,i,j,k,ierr
      hs_fallback=0.0_WP; hs_layer=0.0_WP
      lvl=amr%maxlvl
      if (amr%clvl().lt.lvl) return
      ! Sums: cells, cells without a fit, Sigma and Sigma*2*d_g/ell of the cells with a fit
      s=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pHR=>HR%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pHR(i,j,k,1).le.0.0_WP) cycle
            s(1)=s(1)+1.0_WP
            if (pHR(i,j,k,9).gt.0.5_WP) then
               s(2)=s(2)+1.0_WP
            else
               s(3)=s(3)+pHR(i,j,k,1)
               s(4)=s(4)+pHR(i,j,k,1)*2.0_WP*pHR(i,j,k,3)*pHR(i,j,k,4)
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,s,4,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      if (s(1).gt.0.0_WP) hs_fallback=s(2)/s(1)
      if (s(3).gt.0.0_WP) hs_layer=s(4)/s(3)
   end subroutine layer_stats

   !> Change between two sub-iterates (level 0, L-infinity), relative to the new iterate
   subroutine get_convergence()
      implicit none
      integer :: n
      real(WP) :: ref
      call Qprev%lincomb(a=1.0_WP,src1=fs%Q,b=-1.0_WP,src2=Qprev)
      call rhoUprev%lincomb(a=1.0_WP,src1=fs%rhoU,b=-1.0_WP,src2=rhoUprev)
      cvgQ=0.0_WP
      do n=1,fs%nQ
         ref=fs%Q%norm0(lvl=0,comp=n)
         if (ref.gt.0.0_WP) cvgQ=max(cvgQ,Qprev%norm0(lvl=0,comp=n)/ref)
      end do
      ref=fs%rhoU%norm0(lvl=0)
      cvgU=0.0_WP; if (ref.gt.0.0_WP) cvgU=rhoUprev%norm0(lvl=0)/ref
   end subroutine get_convergence

   !> Stop if any cell has a nonfinite state or negative phasic mass
   subroutine check_state()
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,  only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_INTEGER,MPI_MAX
      use messager, only: die
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), contiguous, pointer :: pQ(:,:,:,:),pP(:,:,:,:)
      integer :: bad,ierr,i,j,k,lvl
      bad=0
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while(mfi%next())
            bx=mfi%tilebox(); pQ=>fs%Q%mf(lvl)%dataptr(mfi); pP=>fs%P%mf(lvl)%dataptr(mfi)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (.not.all(ieee_is_finite(pQ(i,j,k,:))).or..not.ieee_is_finite(pP(i,j,k,1))) bad=1
               if (min(pQ(i,j,k,1),pQ(i,j,k,2)).lt.0.0_WP) bad=1
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,bad,1,MPI_INTEGER,MPI_MAX,amr%comm,ierr)
      if (bad.ne.0) call die('Nonfinite state or negative phasic mass: reduce dt/CFL')
   end subroutine check_state

   !> On restart, root drops the rows of monitor file name past the restart step; returns true if there is a file to append to
   function restart_monitor(name) result(append)
      use string, only: str_long
      implicit none
      character(len=*), intent(in) :: name
      logical :: append
      character(len=str_long) :: line
      integer :: ifile,iscr,ios,step
      append=.false.
      if (.not.restarted.or..not.amr%amRoot) return
      inquire(file='monitor/'//trim(name),exist=append)
      if (.not.append) return
      ! Copy header lines and rows up to the restart step to a scratch file
      open(newunit=ifile,file='monitor/'//trim(name),form='formatted',status='old',action='read')
      open(newunit=iscr,form='formatted',status='scratch',action='readwrite')
      do
         read(ifile,'(a)',iostat=ios) line
         if (ios.ne.0) exit
         read(line,*,iostat=ios) step
         if (ios.ne.0.or.step.le.restart_step) write(iscr,'(a)') trim(line)
      end do
      close(ifile)
      ! Write them back over the monitor file
      rewind(iscr)
      open(newunit=ifile,file='monitor/'//trim(name),form='formatted',status='replace',action='write')
      do
         read(iscr,'(a)',iostat=ios) line
         if (ios.ne.0) exit
         write(ifile,'(a)') trim(line)
      end do
      close(ifile)
      close(iscr)
   end function restart_monitor

   !> Finalize the NGA2 simulation
   subroutine simulation_final
      implicit none
      ! Finalize time
      call time%finalize()
      ! Finalize grid
      call amr%finalize()
      call regrid_evt%finalize()
      ! Finalize solver and workspaces
      call fs%finalize()
      call dQdt%finalize(); call drhoUdt%finalize(); call drhoVdt%finalize(); call drhoWdt%finalize()
      call Qprev%finalize(); call rhoUprev%finalize()
      call Umag%finalize()
      call Mach%finalize()
      call R_C%finalize()
      ! Finalize materials
      call water%finalize()
      call gas%finalize()
      ! Finalize visualization
      call viz%finalize()
      call viz_evt%finalize()
      ! Finalize checkpoint
      call save_evt%finalize()
      call io%finalize()
      if (heat_coupled) then
         call R_T%finalize(); call HQ%finalize(); call HR%finalize(); call RA%finalize(); call mu_gas%finalize()
         call hsfile%finalize(); call msfile%finalize()
      end if
      ! Finalize monitoring
      call mfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
      call tfile%finalize()
      call cvgfile%finalize()
   end subroutine simulation_final

end module simulation
