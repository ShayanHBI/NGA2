!> Two-dimensional gas crossflow over a circular liquid drop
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
   use amrex_amr_module,       only: amrex_multifab
   implicit none
   private

   public :: simulation_init,simulation_run,simulation_final

   !> AMR grid
   type(amrgrid), target :: amr

   !> Timetracker and staggered compressible multiphase solver
   type(timetracker) :: time
   type(amrmpcomp), target :: fs
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt,Umag,Mach,Tmix,Rmix
   type(amrdata) :: R_T    !< Thermal rate per cell [W m^-3 K^-1]
   type(amrdata) :: tau_T  !< Thermal relaxation time per cell [s]
   type(amrdata) :: R_C    !< Chemical relaxation rate per cell
   type(amrdata) :: FD     !< Film diagnostics per cell, filled only with the interfacial-cell dump
   type(amrdata) :: HR     !< Local heat rate diagnostics per cell [Sigma,d_l,d_g,1/ell,d_eff,U_s,a,nfit,fallback,h], only with a local heat rate
   type(amrdata) :: HQ     !< Heat given by the liquid per unit volume in the heat step, only with the implicit heat step
   logical :: heat_implicit=.false.  !< Heat step: conduction through the interfacial-cell faces and the thermal exchange implicit in the cell, with the relaxation mechanical only
   logical :: heat_coupled=.false.  !< Heat step coupled: the interfacial cells take the coupled step with the face conduction inside the cell (implies the implicit heat step setup)
   logical :: mass_step=.false.   !< Coupled heat step with the chemical transfer on and vapor diffusion through the gas faces of the interfacial cells
   logical :: supply_on=.false.   !< Modeled gas supply of the interfacial cells before the heat step
   logical :: cell_layer_on=.false.   !< Layer thickness of the convected face values from the cell and the outer gas
   logical :: profile_on=.false.  !< Gas face conductances from the layer profile, with the supply step
   real(WP), dimension(54), target :: sp_mon=0.0_WP
   type(monitor) :: spfile
   real(WP) :: Sc=1.0_WP          !< Schmidt number mu_g/(rho_g*D_v), only with the mass step
   type(amrdata) :: mu_gas        !< Gas viscosity per cell, for the layer model
   type(amrdata) :: RA            !< Conductances of the plane [Upsilon_l,Upsilon_g,rho_g*D_v/d_v] and Sigma, only with the mass step
   real(WP), dimension(6) :: ms=0.0_WP   !< Mass step sums [evaporated mass, cells evaporated, condensed, held, mass and vapor residuals]
   real(WP), dimension(6), target :: ms_mon=0.0_WP
   real(WP), target :: ms_acc=0.0_WP     !< Mass evaporated since the start of the run
   type(monitor) :: msfile
   real(WP), dimension(4) :: hs=0.0_WP   !< Heat step sums [interfacial cells, sum Q*V, sum (dE_l+dE_g)*V, failed cells]
   real(WP), target :: hs_n=0.0_WP,hs_QV=0.0_WP,hs_res=0.0_WP,hs_rel=0.0_WP,hs_fail=0.0_WP
   real(WP), target :: hs_fallback=0.0_WP,hs_layer=0.0_WP   !< Modeled layer: fraction of interfacial cells on the resolved distance, mean 2*d_g/ell of the others
   type(monitor) :: hsfile
   integer :: heat_rate=0  !< Heat rate: 0 fixed (R_T/tau_T from the inputs and the film model), HR_RESOLVED or HR_MODELED (local, from the interface geometry), HR_INST (R_T=huge)
   integer, parameter :: HR_INST=-1
   character(len=str_medium) :: heat_mode  !< Heat rate key as read: fixed, inst, resolved or modeled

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
   integer :: nsteps_diag
   real(WP) :: p_cav_cof
   real(WP) :: Tctol                  !< Condensation temperature tolerance [K]
   real(WP) :: Uinf,D,Pr,Re_D,Tinf,Tdrop,mu_g,mu_l,k_g,k_l,sigma,x_c,y_c,rhoG1,rhoL1,pG1,pL1
   real(WP) :: z_c=0.0_WP
   real(WP) :: Uref   !< Reference speed: Uinf in 2D, Mach number times the gas sound speed in 3D
   integer :: ndim=2   !< 2 (cylinder) or 3 (sphere in an octant or quarter domain)
   logical :: octant=.false.   !< 3D domain: octant (true) or quarter (false)
   logical :: iso=.false.      !< Isothermal companion: drop at the gas temperature
   real(WP) :: f_sym=1.0_WP    !< Symmetry multiplier of the integrated quantities: 1 (2D), 8 (octant), 4 (quarter)
   real(WP) :: depth=1.0_WP    !< Depth of the domain: zhi-zlo in 2D, 1 in 3D
   logical :: initial_potential,dump_cells
   real(WP) :: layer

   !> Viscosity: Reynolds number on D, Uinf and the free-stream gas, liquid-to-gas viscosity and conductivity ratios
   real(WP) :: Reynolds,visc_ratio,diff_ratio

   !> Sutherland viscosity parameters: mu_g = mu_g(Tinf)*(T/Tinf)^Suth_n*(Tinf+Suth_T)/(T+Suth_T)
   real(WP) :: Suth_n=1.5_WP          !< Sutherland exponent (1.0 for constant)
   real(WP) :: Suth_T=110.4_WP        !< Sutherland temperature [K] (0.0 for constant)

   !> Wall BC type at y-lo and y-hi ('slip' or 'noslip')
   character(len=str_medium) :: wall_bc_type

   !> Sponge parameters: lateral and upstream of the drop, distances in drop diameters from its centre
   real(WP) :: R_spg=3.0_WP
   real(WP) :: L_spg=1.0_WP
   real(WP) :: sig_spg=1.0_WP         !< Sponge relaxation rate in c_inf/D - set to 0 to disable
   real(WP) :: c_inf                  !< Free-stream gas sound speed
   logical :: out_interior=.false.    !< Outlet normal face velocity copied from the face one cell inside

   !> Tagging parameters: vorticity in Uinf/dx, gas temperature jump per cell in Tinf-Tdrop
   real(WP) :: Vort_tag,Temp_tag

   !> Heat-transfer diagnostics: step totals, bin sums weighted by dt (theta from the upstream stagnation point, 5 deg bins)
   integer, parameter :: nbin=36
   type(amrex_multifab) :: Cb
   type(monitor) :: nufile
   type(event) :: diag_evt
   integer :: theta_unit,nacc
   real(WP), target :: Hact,Area,Nu_act,Xd,Lxd,Lyd,Lzd,Eliq
   real(WP), target :: tstar,Qexch,TLmean,Nu_exch,dEliqdt,Budget_err
   real(WP), target :: Ts_int,Nu_s   !< Sigma-weighted interface temperature and the exchange Nusselt number referenced to it
   real(WP) :: Tacc
   real(WP), dimension(nbin) :: S_A,S_Hact,S_TL,S_TG,S_PG,S_n

contains

   !> Levelset of the circular drop, positive in the liquid
   function circle_levelset(xyz,t) result(G)
      real(WP), intent(in) :: xyz(3),t
      real(WP) :: G
      if (ndim.eq.3) then
         G=0.5_WP*D-sqrt((xyz(1)-x_c)**2+(xyz(2)-y_c)**2+(xyz(3)-z_c)**2)
      else
         G=0.5_WP*D-hypot(xyz(1)-x_c,xyz(2)-y_c)
      end if
   end function circle_levelset

   !> Potential-flow velocity (u,v) of the uniform stream past the cylinder at (xi,eta) from its centre, without the surface layer
   function potential_velocity(xi,eta) result(uv)
      real(WP), intent(in) :: xi,eta
      real(WP), dimension(2) :: uv
      real(WP) :: R2,r4
      R2=(0.5_WP*D)**2
      r4=(xi**2+eta**2)**2
      uv(1)=Uinf*(1.0_WP-R2*(xi**2-eta**2)/r4)
      uv(2)=-Uinf*2.0_WP*R2*xi*eta/r4
   end function potential_velocity

   !> Gas velocity component of the initial potential flow with the erf surface layer, zero inside the cylinder
   function layer_velocity(xi,eta,comp) result(u)
      real(WP), intent(in) :: xi,eta
      integer, intent(in) :: comp
      real(WP) :: u,r
      real(WP), dimension(2) :: uv
      r=hypot(xi,eta)
      u=0.0_WP
      if (r.le.0.5_WP*D) return
      uv=potential_velocity(xi,eta)
      u=uv(comp)*erf((r-0.5_WP*D)/layer)
   end function layer_velocity

   !> Gas pressure of the initial potential flow at a cell centre, with the velocity taken at max(r,R) on the same ray
   function potential_pressure(xi,eta) result(p)
      real(WP), intent(in) :: xi,eta
      real(WP) :: p,r,s
      real(WP), dimension(2) :: uv
      r=hypot(xi,eta)
      if (r.lt.0.5_WP*D) then
         if (r.gt.0.0_WP) then
            s=0.5_WP*D/r; uv=potential_velocity(s*xi,s*eta)
         else
            uv=potential_velocity(0.5_WP*D,0.0_WP)
         end if
      else
         uv=potential_velocity(xi,eta)
      end if
      p=pG1+0.5_WP*rhoG1*(Uinf**2-sum(uv**2))
   end function potential_pressure

   !> Potential-flow velocity (u,v,w) of the uniform stream past the sphere at (xi,eta,zeta) from its centre, without the surface layer
   function potential_velocity3(xi,eta,zeta) result(uvw)
      real(WP), intent(in) :: xi,eta,zeta
      real(WP), dimension(3) :: uvw
      real(WP) :: Rc,r2,r3,r5
      Rc=(0.5_WP*D)**3
      r2=xi**2+eta**2+zeta**2
      r3=r2*sqrt(r2); r5=r2*r3
      uvw(1)=Uinf*(1.0_WP+0.5_WP*Rc/r3-1.5_WP*Rc*xi**2/r5)
      uvw(2)=-Uinf*1.5_WP*Rc*xi*eta/r5
      uvw(3)=-Uinf*1.5_WP*Rc*xi*zeta/r5
   end function potential_velocity3

   !> Gas velocity component of the initial potential flow past the sphere with the erf surface layer, zero inside the sphere
   function layer_velocity3(xi,eta,zeta,comp) result(u)
      real(WP), intent(in) :: xi,eta,zeta
      integer, intent(in) :: comp
      real(WP) :: u,r
      real(WP), dimension(3) :: uvw
      r=sqrt(xi**2+eta**2+zeta**2)
      u=0.0_WP
      if (r.le.0.5_WP*D) return
      uvw=potential_velocity3(xi,eta,zeta)
      u=uvw(comp)*erf((r-0.5_WP*D)/layer)
   end function layer_velocity3

   !> True if one of the two cells of face dir, centred at xf from the sphere centre, holds liquid: that face starts at rest
   function face_has_liquid(xf,dir,h) result(wet)
      real(WP), dimension(3), intent(in) :: xf,h
      integer, intent(in) :: dir
      logical :: wet
      real(WP), dimension(3) :: hw
      hw=0.5_WP*h; hw(dir)=h(dir)
      wet=sum(max(abs(xf)-hw,0.0_WP)**2).lt.(0.5_WP*D)**2
   end function face_has_liquid

   !> Gas pressure of the initial potential flow past the sphere at a cell centre, with the velocity taken at max(r,R) on the same ray
   function potential_pressure3(xi,eta,zeta) result(p)
      real(WP), intent(in) :: xi,eta,zeta
      real(WP) :: p,r,s
      real(WP), dimension(3) :: uvw
      r=sqrt(xi**2+eta**2+zeta**2)
      if (r.lt.0.5_WP*D) then
         if (r.gt.0.0_WP) then
            s=0.5_WP*D/r; uvw=potential_velocity3(s*xi,s*eta,s*zeta)
         else
            uvw=potential_velocity3(0.5_WP*D,0.0_WP,0.0_WP)
         end if
      else
         uvw=potential_velocity3(xi,eta,zeta)
      end if
      p=pG1+0.5_WP*rhoG1*(Uinf**2-sum(uvw**2))
   end function potential_pressure3

   !> Compute viscosity: Sutherland for gas, VF-weighted blend with liquid
   subroutine get_viscosities()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pTG,pVF,pVisc,pBeta,pDiffL,pDiffG,pRhoD,pMu
      real(WP) :: mu_gc,Tc
      real(WP), parameter :: Tmax_visc=10.0_WP
      real(WP), parameter :: myeps=1.0e-15_WP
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
            pMu=>mu_gas%mf(lvl)%dataptr(mfi)
            ! Get tilebox with the ghosts all these fields hold
            bx=mfi%growntilebox(min(fs%visc%ng,fs%beta%ng,fs%diffL%ng,fs%diffG%ng,fs%rhoDG%ng,fs%TG%ng))
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (pTG(i,j,k,1).gt.0.0_WP) then
                  ! Gas viscosity from Sutherland, temperature capped at Tmax_visc*Tinf
                  Tc=min(pTG(i,j,k,1),Tmax_visc*Tinf)
                  mu_gc=mu_g*(Tc/Tinf)**Suth_n*(Tinf+Suth_T)/(Tc+Suth_T)
                  ! Mixture viscosity
                  pVisc(i,j,k,1)=1.0_WP/(pVF(i,j,k,1)/max(mu_l,myeps)+(1.0_WP-pVF(i,j,k,1))/max(mu_gc,myeps)) ! Harmonic averaging
                  ! Phasic heat diffusivities: gas k=cp*mu/Pr (air, carrier species 2), liquid from ratio
                  pDiffG(i,j,k,1)=gas%cp(2)*mu_gc/Pr
                  ! Vapor diffusivity rho_g*D_v from the Schmidt number
                  if (mass_step) pRhoD(i,j,k,1)=mu_gc/Sc
                  pMu(i,j,k,1)=mu_gc
               else
                  ! TG=0 marks cells without gas: no gas law, liquid viscosity
                  pVisc(i,j,k,1)=mu_l
                  pDiffG(i,j,k,1)=0.0_WP
                  if (mass_step) pRhoD(i,j,k,1)=0.0_WP
                  pMu(i,j,k,1)=0.0_WP
               end if
               ! Zero bulk viscosity
               pBeta(i,j,k,1)=0.0_WP
               pDiffL(i,j,k,1)=k_l
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_viscosities

   !> Sponge zone: relax the gas state toward the free stream where |y-y_c| or x_c-x exceeds R_spg*D (not downstream, where the wake is)
   subroutine apply_sponge(dt)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      real(WP), intent(in) :: dt
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pRHOU,pRHOV,pRHOW
      real(WP) :: dx,dy,dz,fac,rhoE
      real(WP), parameter :: VF_spg=1.0e-6_WP ! Below this VF a cell is treated as pure gas
      ! Nothing to do if the sponge is off
      if (sig_spg.le.0.0_WP) return
      ! Free-stream gas total energy
      rhoE=rhoG1*(gas%get_e_from_p_rho(p=pG1,rho=rhoG1,y=[0.0_WP,1.0_WP])+0.5_WP*Uinf**2)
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
            ! Cells: relax the gas conserved variables toward the free stream
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(x=amr%xlo+(real(i,WP)+0.5_WP)*dx,y=amr%ylo+(real(j,WP)+0.5_WP)*dy,z=amr%zlo+(real(k,WP)+0.5_WP)*dz)
               if (fac.le.0.0_WP) cycle
               ! Leave any cell carrying liquid alone
               if (pQ(i,j,k,1).gt.VF_spg*rhoL1) cycle
               pQ(i,j,k,2)=pQ(i,j,k,2)+fac*(rhoG1-pQ(i,j,k,2))
               pQ(i,j,k,4)=pQ(i,j,k,4)+fac*(rhoE-pQ(i,j,k,4))
               ! Free-stream gas is pure air: relax the vapor partial density toward zero
               pQ(i,j,k,fs%Yg_lo)=pQ(i,j,k,fs%Yg_lo)-fac*pQ(i,j,k,fs%Yg_lo)
            end do; end do; end do
            ! Faces: relax the mixture momentum toward the free stream
            bx=mfi%nodaltilebox(1)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(x=amr%xlo+real(i,WP)*dx,y=amr%ylo+(real(j,WP)+0.5_WP)*dy,z=amr%zlo+(real(k,WP)+0.5_WP)*dz)
               if (fac.le.0.0_WP) cycle
               if (max(pQ(i-1,j,k,1),pQ(i,j,k,1)).gt.VF_spg*rhoL1) cycle
               pRHOU(i,j,k,1)=pRHOU(i,j,k,1)+fac*(rhoG1*Uinf-pRHOU(i,j,k,1))
            end do; end do; end do
            bx=mfi%nodaltilebox(2)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(x=amr%xlo+(real(i,WP)+0.5_WP)*dx,y=amr%ylo+real(j,WP)*dy,z=amr%zlo+(real(k,WP)+0.5_WP)*dz)
               if (fac.le.0.0_WP) cycle
               if (max(pQ(i,j-1,k,1),pQ(i,j,k,1)).gt.VF_spg*rhoL1) cycle
               pRHOV(i,j,k,1)=pRHOV(i,j,k,1)-fac*pRHOV(i,j,k,1)
            end do; end do; end do
            bx=mfi%nodaltilebox(3)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               fac=sponge_factor(x=amr%xlo+(real(i,WP)+0.5_WP)*dx,y=amr%ylo+(real(j,WP)+0.5_WP)*dy,z=amr%zlo+real(k,WP)*dz)
               if (fac.le.0.0_WP) cycle
               if (max(pQ(i,j,k-1,1),pQ(i,j,k,1)).gt.VF_spg*rhoL1) cycle
               pRHOW(i,j,k,1)=pRHOW(i,j,k,1)-fac*pRHOW(i,j,k,1)
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   contains
      !> Relaxation factor over dt at (x,y): zero while both |y-y_c| and x_c-x are below R_spg*D
      real(WP) function sponge_factor(x,y,z)
         real(WP), intent(in) :: x,y,z
         ! Quadratic ramp - zero value and zero slope at the sponge entrance
         sponge_factor=1.0_WP-exp(-sig_spg*c_inf/D*min(max(sponge_dist(x,y,z)-R_spg*D,0.0_WP)/(L_spg*D),1.0_WP)**2*dt)
      end function sponge_factor
   end subroutine apply_sponge

   !> Distance from the drop centre that sets the sponge: lateral |y-y_c| or upstream x_c-x
   real(WP) function sponge_dist(x,y,z)
      real(WP), intent(in) :: x,y,z
      if (ndim.eq.3) then
         ! Octant: radial distance; quarter: lateral radius or upstream distance
         if (octant) then
            sponge_dist=sqrt((x-x_c)**2+(y-y_c)**2+(z-z_c)**2)
         else
            sponge_dist=max(sqrt((y-y_c)**2+(z-z_c)**2),x_c-x)
         end if
      else
         sponge_dist=max(abs(y-y_c),x_c-x)
      end if
   end function sponge_dist


   !> Initial drop and gas: VF and barycentres from the levelset, phasic contents, and face velocities
   subroutine drop_init(solver,lvl,time,ba,dm)
      use amrex_amr_module,    only: amrex_boxarray,amrex_distromap,amrex_mfiter,amrex_box
      use amrex_amr_module,    only: amrex_mfiter_build,amrex_mfiter_destroy
      use mms_geom,            only: initialize_volume_moments
      use amrmpcomp_class, only: VFlo
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU,pV,pW
      real(WP), dimension(3) :: BL,BG
      real(WP) :: dx,dy,dz,myVF,IEL,IEG,x_f,y_lo,chord,liq_length,pg,rhog
      integer :: i,j,k
      integer, parameter :: nref=3
      ! Get mesh size
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      ! Get internal energy of liquid
      IEL=water%get_e_from_p_rho(p=pL1,rho=rhoL1,y=[1.0_WP])
      IEG=gas%get_e_from_p_rho(p=pG1,rho=rhoG1,y=[0.0_WP,1.0_WP])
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
            &                              levelset=circle_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            ! Store volume fraction
            pVF(i,j,k,1)=myVF
            ! Store barycenters
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            ! Gas state of the cell: uniform, or the potential-flow pressure at the free-stream temperature
            if (initial_potential) then
               if (ndim.eq.3) then
                  pg=potential_pressure3(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz-z_c)
               else
                  pg=potential_pressure(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c)
               end if
               rhog=gas%get_rho_from_p_T(p=pg,T=Tinf,y=[0.0_WP,1.0_WP])
               IEG=gas%get_e_from_p_rho(p=pg,rho=rhog,y=[0.0_WP,1.0_WP])
            else
               rhog=rhoG1
            end if
            ! Phasic masses, internal contents (total energies are set after init) and vapor partial density; momentum is staggered
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=(       myVF)*rhoL1
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhog
            pQ(i,j,k,3)=pQ(i,j,k,1)*IEL
            pQ(i,j,k,4)=pQ(i,j,k,2)*IEG
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! Face velocities: area-averaged impulsive crossflow with quiescent liquid, or the potential flow with its surface layer
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            x_f=solver%amr%xlo+real(i,WP)*dx
            y_lo=solver%amr%ylo+real(j,WP)*dy
            if (initial_potential.and.ndim.eq.3) then
               pU(i,j,k,1)=layer_velocity3(x_f-x_c,y_lo+0.5_WP*dy-y_c,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz-z_c,1)
               if (face_has_liquid([x_f-x_c,y_lo+0.5_WP*dy-y_c,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz-z_c],1,[dx,dy,dz])) pU(i,j,k,1)=0.0_WP
            else if (initial_potential) then
               pU(i,j,k,1)=layer_velocity(x_f-x_c,y_lo+0.5_WP*dy-y_c,1)
            else
               chord=sqrt(max(0.0_WP,(0.5_WP*D)**2-(x_f-x_c)**2))
               liq_length=max(0.0_WP,min(y_lo+dy,chord)-max(y_lo,-chord))
               pU(i,j,k,1)=Uinf*(1.0_WP-min(liq_length/dy,1.0_WP))
            end if
         end do; end do; end do
         if (initial_potential) then
            pV=>solver%V%mf(lvl)%dataptr(mfi); pW=>solver%W%mf(lvl)%dataptr(mfi)
            do k=lbound(pV,3),ubound(pV,3); do j=lbound(pV,2),ubound(pV,2); do i=lbound(pV,1),ubound(pV,1)
               if (ndim.eq.3) then
                  pV(i,j,k,1)=layer_velocity3(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+real(j,WP)*dy-y_c,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz-z_c,2)
                  if (face_has_liquid([solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+real(j,WP)*dy-y_c,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz-z_c],2,[dx,dy,dz])) pV(i,j,k,1)=0.0_WP
               else
                  pV(i,j,k,1)=layer_velocity(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+real(j,WP)*dy-y_c,2)
               end if
            end do; end do; end do
            pW=0.0_WP
            if (ndim.eq.3) then
               do k=lbound(pW,3),ubound(pW,3); do j=lbound(pW,2),ubound(pW,2); do i=lbound(pW,1),ubound(pW,1)
                  pW(i,j,k,1)=layer_velocity3(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c,solver%amr%zlo+real(k,WP)*dz-z_c,3)
                  if (face_has_liquid([solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c,solver%amr%zlo+real(k,WP)*dz-z_c],3,[dx,dy,dz])) pW(i,j,k,1)=0.0_WP
               end do; end do; end do
            end if
         end if
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine drop_init

   !> Inflow boundary at x-lo: free-stream gas velocity, density and total energy
   subroutine inlet_state(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      integer :: i,j,k
      ! Outlet: the boundary face and the ghost faces take the normal velocity of the face one cell inside
      if (face.eq.2.and.comp.eq.'U'.and.out_interior) then
         if (bx%lo(1)-1.lt.lbound(p,1)) return
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            p(i,j,k,1)=p(bx%lo(1)-1,j,k,1)
         end do; end do; end do
         return
      end if
      if (face.ne.1.and..not.(ndim.eq.3.and.octant.and.comp.eq.'Q'.and.(face.eq.2.or.face.eq.4.or.face.eq.6))) return
      do k=bx%lo(3),bx%hi(3)
         do j=bx%lo(2),bx%hi(2)
            do i=bx%lo(1),bx%hi(1)
               select case (comp)
               case ('U')
                  p(i,j,k,1)=Uinf
               case ('V','W')
                  p(i,j,k,1)=0.0_WP
               case ('Q')
                  p(i,j,k,:)=0.0_WP
                  p(i,j,k,2)=rhoG1
                  p(i,j,k,4)=rhoG1*(gas%get_e_from_p_rho(p=pG1,rho=rhoG1,y=[0.0_WP,1.0_WP])+0.5_WP*Uinf**2)
               end select
            end do
         end do
      end do
   end subroutine inlet_state

   !> Tagger: liquid, gas thermal layer (temperature jump per cell) and shear layers (vorticity), outside the sponge
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,    only: c_ptr,c_char
      use amrex_amr_module, only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,    only: SETtag
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pTG,pU,pV,pW
      real(WP) :: dx,dy,dz,dxi,dyi,dzi,vortz,dTmax,omega,hmin
      logical  :: in_zone
      integer :: i,j,k,n,nnb
      integer, dimension(3,6), parameter :: nb=reshape([1,0,0,-1,0,0,0,1,0,0,-1,0,0,0,1,0,0,-1],[3,6])
      ! Get mesh size
      dx=solver%amr%dx(lvl); dxi=1.0_WP/dx
      dy=solver%amr%dy(lvl); dyi=1.0_WP/dy
      dz=solver%amr%dz(lvl); dzi=1.0_WP/dz
      nnb=4; if (ndim.eq.3) nnb=6
      ! Recast tags
      tags=tags_ptr
      ! Compute tags
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         ! Get pointers to data
         tagarr=>tags%dataPtr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         pTG=>solver%TG%mf(lvl)%dataptr(mfi)
         pU =>solver%U%mf(lvl)%dataptr(mfi)
         pV =>solver%V%mf(lvl)%dataptr(mfi)
         pW =>solver%W%mf(lvl)%dataptr(mfi)
         ! Loop over tile
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            ! Refinement zone: outside the sponge unless below maxlvl-1
            in_zone=(sponge_dist(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz).lt.(R_spg+L_spg)*D.or.lvl.lt.solver%amr%maxlvl-1)

            ! Liquid drop
            if (pVF(i,j,k,1).gt.0.0_WP) tagarr(i,j,k,1)=SETtag
            if (.not.in_zone) cycle

            ! Gas thermal layer: largest gas temperature jump to a face neighbour, TG=0 marks cells without gas
            dTmax=0.0_WP
            if (pTG(i,j,k,1).gt.0.0_WP) then
               do n=1,nnb
                  if (pTG(i+nb(1,n),j+nb(2,n),k+nb(3,n),1).gt.0.0_WP) dTmax=max(dTmax,abs(pTG(i+nb(1,n),j+nb(2,n),k+nb(3,n),1)-pTG(i,j,k,1)))
               end do
            end if
            if (Tinf.ne.Tdrop.and.dTmax.gt.Temp_tag*abs(Tinf-Tdrop)) tagarr(i,j,k,1)=SETtag

            ! Boundary and shear layers: corner vorticity averaged to the cell, times the cell size over Uinf
            vortz=0.25_WP*(vort(i,j)+vort(i+1,j)+vort(i,j+1)+vort(i+1,j+1))
            hmin=min(dx,dy)
            if (ndim.eq.3) hmin=min(hmin,dz)
            if (abs(vortz)*hmin.gt.Vort_tag*Uref) tagarr(i,j,k,1)=SETtag
            if (ndim.eq.3) then
               ! Edge vorticity omega_x (y-z edges) and omega_y (x-z edges) averaged to the cell
               omega=0.25_WP*(vortx(j,k)+vortx(j+1,k)+vortx(j,k+1)+vortx(j+1,k+1))
               if (abs(omega)*hmin.gt.Vort_tag*Uref) tagarr(i,j,k,1)=SETtag
               omega=0.25_WP*(vorty(i,k)+vorty(i+1,k)+vorty(i,k+1)+vorty(i+1,k+1))
               if (abs(omega)*hmin.gt.Vort_tag*Uref) tagarr(i,j,k,1)=SETtag
            end if
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   contains
      !> Vorticity at the (ii-1/2,jj-1/2) corner from the face velocities
      real(WP) function vort(ii,jj)
         integer, intent(in) :: ii,jj
         vort=dxi*(pV(ii,jj,k,1)-pV(ii-1,jj,k,1))-dyi*(pU(ii,jj,k,1)-pU(ii,jj-1,k,1))
      end function vort
      !> Vorticity x-component at the (jj-1/2,kk-1/2) edge of cell i from the face velocities
      real(WP) function vortx(jj,kk)
         integer, intent(in) :: jj,kk
         vortx=dyi*(pW(i,jj,kk,1)-pW(i,jj-1,kk,1))-dzi*(pV(i,jj,kk,1)-pV(i,jj,kk-1,1))
      end function vortx
      !> Vorticity y-component at the (ii-1/2,kk-1/2) edge of cell j from the face velocities
      real(WP) function vorty(ii,kk)
         integer, intent(in) :: ii,kk
         vorty=dzi*(pU(ii,j,kk,1)-pU(ii,j,kk-1,1))-dxi*(pW(ii,j,kk,1)-pW(ii-1,j,kk,1))
      end function vorty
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

   subroutine simulation_init
      use param, only: param_read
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
         end if
         select case (trim(relaxation_type))
         case ('p','pT','pTg')
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
      end block select_relax_model

      create_amrgrid: block
         use string, only: itoa
         character(len=str_medium) :: dom,fname,tag
         real(WP) :: L_dom,cpd_r
         character(len=str_medium) :: hstep
         call param_read('Dimension',ndim,default=2)
         if (ndim.ne.2.and.ndim.ne.3) call die('Dimension must be 2 or 3')
         call param_read('Base nx',amr%nx)
         call param_read('Max level',amr%maxlvl)
         call param_read('Drop diameter',D)
         if (D.le.0.0_WP) call die('Drop diameter must be positive')
         call param_read('Heat rate',heat_mode,default='fixed')
         call param_read('Reynolds number',Reynolds)
         call param_read('Mass step',mass_step,default=.false.)
         if (ndim.eq.2) then
            call param_read('Base ny',amr%ny)
            call param_read('Base nz',amr%nz)
            if (amr%nz.ne.1) call die('Require nz=1')
            if (amr%nx.ne.amr%ny) call die('Require square base cells: nx=ny')
            if (mod(amr%nx*2**amr%maxlvl,32).ne.0) call die('Cells per diameter nx*2**maxlvl/32 must be an integer')
            write(case_name,'("gas_over_liq_drop_cpd",i0)') amr%nx*2**amr%maxlvl/32
            if (mass_step) case_name=trim(case_name)//'_cfm'
            amr%name=trim(case_name)
            amr%xlo=0.0_WP
            amr%xhi=32.0_WP*D
            amr%ylo=-16.0_WP*D
            amr%yhi=16.0_WP*D
            x_c=8.0_WP*D; y_c=0.0_WP
            amr%zhi=0.5_WP*amr%xhi/real(amr%nx*2**amr%maxlvl,WP)
            amr%zlo=-amr%zhi
            amr%xper=.false.
            amr%yper=.false.
            amr%zper=.true.
            depth=amr%zhi-amr%zlo
         else
            ! Octant (Re=0) or quarter (Re>0) of a sphere in a cube of side Domain length*D
            call param_read('Domain',dom)
            select case (trim(dom))
            case ('octant'); octant=.true.
            case ('quarter'); octant=.false.
            case default; call die('Domain must be octant or quarter')
            end select
            if (octant.and.Reynolds.ne.0.0_WP) call die('Domain octant requires Reynolds number 0')
            if (.not.octant.and.Reynolds.le.0.0_WP) call die('Domain quarter requires Reynolds number > 0')
            call param_read('Domain length',L_dom,default=25.6_WP)
            call param_read('Isothermal companion',iso,default=.false.)
            amr%ny=amr%nx; amr%nz=amr%nx
            cpd_r=real(amr%nx*2**amr%maxlvl,WP)/L_dom
            if (abs(cpd_r-real(nint(cpd_r),WP)).gt.1.0e-9_WP) call die('Cells per diameter nx*2**maxlvl/Domain length must be an integer')
            select case (trim(heat_mode))
            case ('inst'); tag='inst'
            case ('resolved'); tag='res'
            case ('modeled'); tag='mod'
            case default; call die('Dimension 3 requires Heat rate inst, resolved or modeled')
            end select
            ! Heat step label: off, imp (implicit) or cf (coupled), cfm with the mass step
            call param_read('Heat step',hstep,default='off')
            select case (trim(hstep))
            case ('off');      tag=trim(tag)//'_off'
            case ('implicit'); tag=trim(tag)//'_imp'
            case ('coupled');  tag=trim(tag)//'_cf'; if (mass_step) tag=trim(tag)//'m'
            case default; call die('Heat step must be off, implicit or coupled')
            end select
            case_name='Re'//trim(itoa(nint(Reynolds)))//'_cpd'//trim(itoa(nint(cpd_r)))//'_'//trim(tag)
            if (iso) case_name=trim(case_name)//'_iso'
            ! The input file must be named after the case
            call param_read('input',fname,short='i')
            fname=fname(index(fname,'/',back=.true.)+1:)
            if (trim(fname).ne.'input_'//trim(case_name)) call die('Input file '//trim(fname)//' must be named input_'//trim(case_name))
            amr%name=trim(case_name)
            x_c=0.0_WP; y_c=0.0_WP; z_c=0.0_WP
            amr%xlo=0.0_WP; amr%xhi=L_dom*D
            if (.not.octant) then
               amr%xlo=-0.25_WP*L_dom*D; amr%xhi=0.75_WP*L_dom*D
            end if
            amr%ylo=0.0_WP; amr%yhi=L_dom*D
            amr%zlo=0.0_WP; amr%zhi=L_dom*D
            amr%xper=.false.
            amr%yper=.false.
            amr%zper=.false.
            f_sym=4.0_WP; if (octant) f_sym=8.0_WP
            depth=1.0_WP
         end if
         call amr%initialize()
      end block create_amrgrid

      init_eos_and_flow: block
         use messager, only: log
         use string, only: str_long
         character(len=str_long) :: message
         character(len=str_medium) :: flow
         real(WP) :: Ma,We,Re_mu
         real(WP) :: GammaL,PinfL,bL,CvL,qL,qpL
         real(WP) :: GammaA,CvA
         real(WP) :: GammaV,CvV,qV,qpV
         if (ndim.eq.2) then
            call param_read('Uinf',Uinf)
            call param_read('Surface tension',sigma)
            Uref=Uinf
         end if
         call param_read('Gas temperature',Tinf)
         call param_read('Drop temperature',Tdrop)
         call param_read('Gas pressure',pG1)
         ! The isothermal companion has the drop at the gas temperature
         if (iso) Tdrop=Tinf
         if (min(Tinf,Tdrop,pG1).le.0.0_WP.or.(ndim.eq.2.and.Uinf.le.0.0_WP)) call die('Require positive gas speed, temperatures and pressure')
         if (Tinf.eq.Tdrop.and..not.iso) call die('Heat-transfer diagnostic requires a temperature difference')
         ! Initial flow: impulsive crossflow or potential flow with a surface layer
         call param_read('Initial flow',flow)
         select case (trim(flow))
         case ('uniform'); initial_potential=.false.
            if (ndim.eq.3) call die('Initial flow uniform is not available in 3D')
         case ('potential'); initial_potential=.true.
         case default; call die('Initial flow must be uniform or potential')
         end select
         call param_read('Initial layer thickness',layer)
         if (initial_potential.and.layer.le.0.0_WP) call die('Initial layer thickness must be positive')
         call param_read('Interfacial cell dump',dump_cells,default=.false.)
         ! Air EoS parameters (ideal gas, carrier species)
         call param_read('GammaA',GammaA)
         call param_read('Air cv',CvA)
         ! Vapor EoS parameters
         call param_read('GammaV',GammaV)
         call param_read('Vapor cv',CvV)
         call param_read('Vapor q',qV)
         call param_read('Vapor qp',qpV)
         ! Liquid EoS parameters
         call param_read('GammaL',GammaL)
         call param_read('Liquid pinf',PinfL)
         call param_read('Liquid covolume',bL)
         call param_read('Liquid cv',CvL)
         call param_read('Liquid q',qL)
         call param_read('Liquid qp',qpL)
         if (trim(relaxation_type).eq.'pTg') then
            call param_read('Cavitation pressure threshold coefficient',p_cav_cof)
            call param_read('Condensation temperature tolerance',Tctol)
            relax_model%p_cav=-p_cav_cof*PinfL
            relax_model%Tctol=Tctol
         end if
         ! Build materials: gas = igmix (vapor + air); liquid = NASG
         call gas%initialize(gamma=[GammaV,GammaA],cv=[CvV,CvA],q=[qV,0.0_WP],qp=[qpV,0.0_WP],species_names=['vapor','air  '],name='gas')
         call water%initialize(gamma=GammaL,pinf=PinfL,b=bL,cv=CvL,q=qL,qp=qpL,name='liquid')
         water%brhomax=1e10_WP
         ! Initial states: Laplace jump across the 2D drop (4 sigma/D for the sphere)
         rhoG1=gas%get_rho_from_p_T(p=pG1,T=Tinf,y=[0.0_WP,1.0_WP])
         if (ndim.eq.3) then
            ! Reference speed from the Mach number and the pure-air sound speed, surface tension from the Weber number
            call param_read('Mach number',Ma)
            call param_read('Weber number',We)
            if (min(Ma,We).le.0.0_WP) call die('Require positive Mach and Weber numbers')
            Uref=Ma*gas%get_c_from_p_rho(p=pG1,rho=rhoG1,y=[0.0_WP,1.0_WP])
            Uinf=0.0_WP; if (Reynolds.gt.0.0_WP) Uinf=Uref
            sigma=rhoG1*Uref**2*D/We
            pL1=pG1+4.0_WP*sigma/D
         else
            pL1=pG1+2.0_WP*sigma/D
         end if
         rhoL1=water%get_rho_from_p_T(p=pL1,T=Tdrop,y=[1.0_WP])
         ! Viscous parameters: reference gas viscosity and conductivity at Tinf
         call param_read('Prandtl number',Pr)
         call param_read('Viscosity ratio',visc_ratio)
         call param_read('Diffusivity ratio',diff_ratio)
         call param_read('Sutherland exponent',Suth_n)
         call param_read('Sutherland temperature',Suth_T)
         if (min(Pr,visc_ratio,diff_ratio).le.0.0_WP.or.(ndim.eq.2.and.Reynolds.le.0.0_WP)) call die('Require positive Re, Pr, viscosity ratio and diffusivity ratio')
         if (ndim.eq.3) then
            ! Viscosity from the flow Reynolds number, or the property Reynolds number at Re=0
            Re_mu=Reynolds
            if (Reynolds.le.0.0_WP) call param_read('Property Reynolds number',Re_mu,default=100.0_WP)
            if (Re_mu.le.0.0_WP) call die('Property Reynolds number must be positive')
            mu_g=rhoG1*Uref*D/Re_mu
         else
            mu_g=rhoG1*Uinf*D/Reynolds
         end if
         if (mass_step) then
            call param_read('Schmidt number',Sc)
            if (Sc.le.0.0_WP) call die('Schmidt number must be positive')
         end if
         mu_l=visc_ratio*mu_g
         k_g=gas%cp(2)*mu_g/Pr
         k_l=diff_ratio*k_g
         Re_D=rhoG1*Uinf*D/mu_g
         ! Sponge parameters
         call param_read('Sponge radius',R_spg  ,default=3.0_WP)
         call param_read('Sponge length',L_spg  ,default=1.0_WP)
         call param_read('Sponge rate'  ,sig_spg,default=1.0_WP)
         if (ndim.eq.3) then
            if (octant.and.(R_spg+L_spg)*D.gt.amr%xhi) call die('Sponge radius + length must fit inside the domain')
            if (.not.octant.and.(R_spg+L_spg)*D.gt.min(amr%xhi-amr%xlo,x_c-amr%xlo)) call die('Sponge radius + length must fit inside the domain and the upstream length')
         else if ((R_spg+L_spg)*D.gt.min(0.5_WP*(amr%yhi-amr%ylo),x_c-amr%xlo)) then
            call die('Sponge radius + length must fit inside the half-width and the upstream length of the domain')
         end if
         c_inf=gas%get_c_from_p_rho(p=pG1,rho=rhoG1,y=[0.0_WP,1.0_WP])
         ! Log
         write(message,'("[Sponge] R=",es12.5," L=",es12.5," sigma=",es12.5," c_inf=",es12.5)') R_spg,L_spg,sig_spg,c_inf; call log(message)
         call water%print(); call gas%print()
         write(message,'(a,7es15.6)') '[Drop] Re_D, Pr, mu_g, mu_l, k_g, k_l, rhoG1 ',Re_D,gas%cp(2)*mu_g/k_g,mu_g,mu_l,k_g,k_l,rhoG1
         call log(message)
         write(message,'("[Visc]   Suth_n=",es12.5," Suth_T=",es12.5)') Suth_n,Suth_T; call log(message)
      end block init_eos_and_flow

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
         end if
         call param_read('Max steps',nsteps_diag,default=-1)
         if (nsteps_diag.gt.0) time%nmax=time%n+nsteps_diag
      end block initialize_timetracker

      ! Initialize staggered compressible multiphase solver
      create_solver: block
         use amrex_amr_module, only: amrex_bc_ext_dir,amrex_bc_foextrap,amrex_bc_reflect_even,amrex_bc_reflect_odd
         use amrmpcomp_class, only: BC_GAS,BC_REFLECT,film_off,film_bl,film_strain,film_hybrid,visc_edge_arithmetic,visc_edge_harmonic
         use relax_igmix_sg_class, only: Prelax,PTrelax,PTgrelax
         character(len=str_medium) :: film,visc_edge
         ! Assign materials
         fs%liq=>water; fs%gas=>gas
         ! Band momentum flux: CTU below the staggered phase fraction CTU alpha, MC elsewhere
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         ! Relaxation and build_plic keep the transported VF
         fs%reset_vf=.false.
         ! Gas supply step: off (default) or modeled; it needs the convected gas fluxes of the solver
         gas_supply_mode: block
            character(len=str_medium) :: sup
            call param_read('Gas supply',sup,default='off')
            select case (trim(sup))
            case ('off');     supply_on=.false.
            case ('modeled'); supply_on=.true.
            case default; call die('Gas supply must be off or modeled')
            end select
            fs%keep_gas_conv=supply_on
            call param_read('Profile conduction',profile_on,default=.false.)
            cell_layer: block
               character(len=str_medium) :: lay
               call param_read('Face layer',lay,default='fit')
               select case (trim(lay))
               case ('fit');  cell_layer_on=.false.
               case ('cell'); cell_layer_on=.true.
               case default; call die('Face layer must be fit or cell')
               end select
            end block cell_layer
            if (profile_on.and..not.supply_on) call die('Profile conduction requires Gas supply modeled')
         end block gas_supply_mode
         ! Create flow solver
         call fs%initialize(amr=amr,name=trim(case_name))
         ! Set surface tension coefficient
         fs%sigma=sigma
         call param_read('Film model',film)
         select case (trim(film))
         case ('off');       fs%film_model=film_off
         case ('bl'); fs%film_model=film_bl
         case ('strain');    fs%film_model=film_strain
         case ('hybrid');    fs%film_model=film_hybrid
         case default; call die('Film model must be off, bl, strain or hybrid')
         end select
         fs%film_mu_l=mu_l; fs%film_mu_g=mu_g
         ! Heat rate: fixed (default) or the local rate from the interface geometry, which replaces the film model
         heat_rate_mode: block
            use interface_heat_rate, only: HR_RESOLVED,HR_MODELED
            character(len=str_medium) :: heat
            heat=heat_mode
            select case (trim(heat))
            case ('fixed');    heat_rate=0
            case ('inst');     heat_rate=HR_INST
            case ('resolved'); heat_rate=HR_RESOLVED
            case ('modeled');  heat_rate=HR_MODELED
            case default; call die('Heat rate must be fixed, inst, resolved or modeled')
            end select
            if (heat_rate.ne.0.and.fs%film_model.ne.film_off) call die('Heat rate resolved/modeled requires Film model off')
            if (heat_rate.gt.0.and..not.fs%calculate_curv) call die('Heat rate resolved/modeled requires the surface density (calculate_curv)')
            ! Heat step: off (default), implicit or coupled
            call param_read('Heat step',heat,default='off')
            select case (trim(heat))
            case ('off');      heat_implicit=.false.
            case ('implicit'); heat_implicit=.true.
            case ('coupled');  heat_implicit=.true.; heat_coupled=.true.
            case default; call die('Heat step must be off, implicit or coupled')
            end select
            if (heat_implicit.and.heat_rate.eq.0) call die('Heat step implicit or coupled requires Heat rate inst, resolved or modeled')
            if (heat_rate.eq.HR_INST.and..not.heat_implicit) call die('Heat rate inst requires Heat step implicit or coupled')
            if (ndim.eq.3.and..not.heat_implicit) call die('Dimension 3 requires Heat step implicit or coupled')
            if (mass_step.and..not.(heat_coupled.and.heat_rate.gt.0)) call die('Mass step requires Heat step coupled and Heat rate resolved or modeled')
            if (ndim.eq.3.and.dump_cells) call die('Interfacial cell dump is 2D only')
            if (supply_on.and..not.(mass_step.and.heat_rate.eq.HR_MODELED)) call die('Gas supply modeled requires Mass step and Heat rate modeled')
         end block heat_rate_mode
         ! Layer profile of the effective gas distance and the outer flow fit that gives 1/ell
         layer_options: block
            use interface_heat_rate, only: hr_profile,hr_outer_fit,HR_EXPONENTIAL,HR_LEVEQUE,HR_ERF,HR_LAMINAR
            character(len=str_medium) :: opt
            call param_read('Layer profile',opt,default='exponential')
            select case (trim(opt))
            case ('exponential'); hr_profile=HR_EXPONENTIAL
            case ('leveque');     hr_profile=HR_LEVEQUE
            case default; call die('Layer profile must be exponential or leveque')
            end select
            call param_read('Outer flow fit',opt,default='erf')
            select case (trim(opt))
            case ('erf');     hr_outer_fit=HR_ERF
            case ('laminar'); hr_outer_fit=HR_LAMINAR
            case default; call die('Outer flow fit must be erf or laminar')
            end select
         end block layer_options
         ! Shape of the Leveque layer: flat (default) or curved
         layer_shape: block
            use interface_heat_rate, only: hr_profile,HR_LEVEQUE
            use gas_supply_tools,    only: gs_curved
            character(len=str_medium) :: opt
            call param_read('Layer shape',opt,default='flat')
            select case (trim(opt))
            case ('flat');   gs_curved=.false.
            case ('curved'); gs_curved=.true.
            case default; call die('Layer shape must be flat or curved')
            end select
            if (gs_curved.and.(hr_profile.ne.HR_LEVEQUE.or.(supply_on.and..not.cell_layer_on))) call die('Layer shape curved requires Layer profile leveque and Face layer cell')
         end block layer_shape
         ! Edge viscosity of the shear stresses
         call param_read('Edge viscosity',visc_edge,default='arithmetic')
         select case (trim(visc_edge))
         case ('arithmetic'); fs%visc_edge=visc_edge_arithmetic
         case ('harmonic');   fs%visc_edge=visc_edge_harmonic
         case default; call die('Edge viscosity must be arithmetic or harmonic')
         end select
         call param_read('Conduction into mixed cells',fs%conduct_mixed)
         call param_read('Interface distance conduction',fs%conduct_dist)
         ! Initialize relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=water,gas=gas,indV=1,indA=2)
         select case (trim(relaxation_type))
         case ('p');        relax_model%model=Prelax
         case ('pT');       relax_model%model=PTrelax
         case ('pTg');      relax_model%model=PTgrelax
         end select
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         ! Accommodation coefficient of the plane and equal sub-steps of the coupled step with the chemical transfer
         if (mass_step) then
            call param_read('Accommodation coefficient',relax_model%accom,default=1.0_WP)
            if (relax_model%accom.le.0.0_WP.or.relax_model%accom.gt.1.0_WP) call die('Accommodation coefficient must be in (0,1]')
            call param_read('Coupled sub-steps',relax_model%N_sub,default=1)
            if (relax_model%N_sub.lt.1) call die('Coupled sub-steps must be at least 1')
            ! Interface plane of the coupled step: linear (rate matrix at the start state) or nonlinear (solved at the end state)
            interface_plane: block
               character(len=str_medium) :: opt
               call param_read('Interface plane',opt,default='linear')
               select case (trim(opt))
               case ('linear');    relax_model%plane_nonlinear=.false.
               case ('nonlinear'); relax_model%plane_nonlinear=.true.
               case default; call die('Interface plane must be linear or nonlinear')
               end select
            end block interface_plane
         end if
         call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
         fs%relax=>relax_model
         ! Implicit heat step: the interfacial-cell faces belong to the heat step, and the relaxation is mechanical only
         implicit_heat_step: block
            use messager, only: log
            if (.not.heat_implicit) exit implicit_heat_step
            if (fs%conduct_mixed) call die('Heat step implicit requires Conduction into mixed cells false')
            ! The heat step owns only the faces of the interfacial cells: pure-pure faces in the band conduct as elsewhere
            fs%conduct_band=.true.
            relax_model%R_T=0.0_WP; relax_model%R_C=0.0_WP; relax_model%tau_T=-1.0_WP; relax_model%tauC=-1.0_WP
            tauC_is_dt=.false.; tauT_is_dt=.false.
            call log('[Heat step] implicit: the relaxation is mechanical only (R_T=R_C=0, tau keys ignored), R_T goes to the heat step')
            if (heat_coupled) then
               fs%relax_whole_cell=.true.
               call log('[Heat step] coupled: the interfacial cells take the exchange and the face conduction in one step, relax_whole_cell')
            end if
         end block implicit_heat_step
         fs%user_init=>drop_init
         fs%user_bc=>inlet_state
         fs%lo_bc(1)=BC_GAS
         fs%hi_bc(1)=BC_GAS
         fs%Q%lo_bc(1,:)=amrex_bc_ext_dir
         fs%U%lo_bc(1,:)=amrex_bc_ext_dir
         fs%V%lo_bc(1,:)=amrex_bc_ext_dir
         fs%W%lo_bc(1,:)=amrex_bc_ext_dir
         fs%Q%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%hi_bc(1,:)=amrex_bc_foextrap
         ! Outlet normal velocity: foextrap (solver DOF) or copied from the face one cell inside
         call param_read('Outlet face velocity',wall_bc_type,default='foextrap')
         select case (trim(wall_bc_type))
         case ('foextrap'); out_interior=.false.
         case ('interior'); out_interior=.true.; fs%U%hi_bc(1,:)=amrex_bc_ext_dir
         case default; call die('[simulation_init] Outlet face velocity must be foextrap or interior')
         end select
         ! Walls at y-lo and y-hi: Q mirrored, normal face velocity odd
         fs%lo_bc(2)=BC_REFLECT; fs%hi_bc(2)=BC_REFLECT
         fs%Q%lo_bc(2,:)=amrex_bc_reflect_even; fs%Q%hi_bc(2,:)=amrex_bc_reflect_even
         fs%V%lo_bc(2,:)=amrex_bc_reflect_odd;  fs%V%hi_bc(2,:)=amrex_bc_reflect_odd
         ! Tangential face velocities U, W at walls: slip vs no-slip
         call param_read('Wall BC',wall_bc_type,default='noslip')
         select case (trim(wall_bc_type))
         case ('noslip')
            fs%U%lo_bc(2,:)=amrex_bc_reflect_odd;  fs%U%hi_bc(2,:)=amrex_bc_reflect_odd
            fs%W%lo_bc(2,:)=amrex_bc_reflect_odd;  fs%W%hi_bc(2,:)=amrex_bc_reflect_odd
         case ('slip')
            fs%U%lo_bc(2,:)=amrex_bc_reflect_even; fs%U%hi_bc(2,:)=amrex_bc_reflect_even
            fs%W%lo_bc(2,:)=amrex_bc_reflect_even; fs%W%hi_bc(2,:)=amrex_bc_reflect_even
         case default
            call die('[simulation_init] Unknown Wall BC type: must be slip or noslip')
         end select
         ! 3D domains: symmetry faces at the lows (octant) or at y-lo and z-lo (quarter), far field at the highs
         domain_bc_3d: block
            if (ndim.ne.3) exit domain_bc_3d
            ! Symmetry (reflect) at the low faces y and z, as in the octant
            fs%lo_bc(2)=BC_REFLECT; fs%lo_bc(3)=BC_REFLECT
            fs%Q%lo_bc(2,:)=amrex_bc_reflect_even; fs%Q%lo_bc(3,:)=amrex_bc_reflect_even
            fs%U%lo_bc(2,:)=amrex_bc_reflect_even; fs%U%lo_bc(3,:)=amrex_bc_reflect_even
            fs%V%lo_bc(2,:)=amrex_bc_reflect_odd;  fs%V%lo_bc(3,:)=amrex_bc_reflect_even
            fs%W%lo_bc(2,:)=amrex_bc_reflect_even; fs%W%lo_bc(3,:)=amrex_bc_reflect_odd
            if (octant) then
               ! Symmetry at x-lo; gas Dirichlet Q with zero-gradient velocity at the high faces
               fs%lo_bc(1)=BC_REFLECT; fs%hi_bc(1)=BC_GAS; fs%hi_bc(2)=BC_GAS; fs%hi_bc(3)=BC_GAS
               fs%Q%lo_bc(1,:)=amrex_bc_reflect_even; fs%U%lo_bc(1,:)=amrex_bc_reflect_odd
               fs%V%lo_bc(1,:)=amrex_bc_reflect_even; fs%W%lo_bc(1,:)=amrex_bc_reflect_even
               fs%Q%hi_bc(1,:)=amrex_bc_ext_dir; fs%Q%hi_bc(2,:)=amrex_bc_ext_dir; fs%Q%hi_bc(3,:)=amrex_bc_ext_dir
               fs%U%hi_bc(1,:)=amrex_bc_foextrap; fs%U%hi_bc(2,:)=amrex_bc_foextrap; fs%U%hi_bc(3,:)=amrex_bc_foextrap
               fs%V%hi_bc(1,:)=amrex_bc_foextrap; fs%V%hi_bc(2,:)=amrex_bc_foextrap; fs%V%hi_bc(3,:)=amrex_bc_foextrap
               fs%W%hi_bc(1,:)=amrex_bc_foextrap; fs%W%hi_bc(2,:)=amrex_bc_foextrap; fs%W%hi_bc(3,:)=amrex_bc_foextrap
            else
               ! Quarter: inflow at x-lo and outflow at x-hi as in 2D; far walls at y-hi and z-hi
               fs%hi_bc(2)=BC_REFLECT; fs%hi_bc(3)=BC_REFLECT
               fs%Q%hi_bc(2,:)=amrex_bc_reflect_even; fs%Q%hi_bc(3,:)=amrex_bc_reflect_even
               fs%V%hi_bc(2,:)=amrex_bc_reflect_odd;  fs%W%hi_bc(3,:)=amrex_bc_reflect_odd
               ! Tangential velocities at the far walls follow Wall BC
               select case (trim(wall_bc_type))
               case ('noslip')
                  fs%U%hi_bc(2,:)=amrex_bc_reflect_odd;  fs%W%hi_bc(2,:)=amrex_bc_reflect_odd
                  fs%U%hi_bc(3,:)=amrex_bc_reflect_odd;  fs%V%hi_bc(3,:)=amrex_bc_reflect_odd
               case ('slip')
                  fs%U%hi_bc(2,:)=amrex_bc_reflect_even; fs%W%hi_bc(2,:)=amrex_bc_reflect_even
                  fs%U%hi_bc(3,:)=amrex_bc_reflect_even; fs%V%hi_bc(3,:)=amrex_bc_reflect_even
               end select
            end if
         end block domain_bc_3d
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
         call Tmix%initialize(amr,name='Tmix',ncomp=1,ng=0,interp=interp_none); call Tmix%register()
         call Rmix%initialize(amr,name='Rmix',ncomp=1,ng=0,interp=interp_none); call Rmix%register()
         call R_T%initialize(amr,name='R_T',ncomp=1,ng=0,interp=interp_const); call R_T%register()
         call mu_gas%initialize(amr,name='mu_gas',ncomp=1,ng=fs%visc%ng,interp=interp_const); call mu_gas%register()
         call tau_T%initialize(amr,name='tau_T',ncomp=1,ng=0,interp=interp_const); call tau_T%register()
         call R_C%initialize(amr,name='R_C',ncomp=1,ng=0,interp=interp_const); call R_C%register()
         if (dump_cells) then; call FD%initialize(amr,name='FD',ncomp=11,ng=0,interp=interp_none); call FD%register(); end if
         if (heat_implicit) then; call HQ%initialize(amr,name='HQ',ncomp=1,ng=0,interp=interp_none); call HQ%register(); call HQ%setval(val=0.0_WP); end if
         if (heat_rate.gt.0) then; call HR%initialize(amr,name='HR',ncomp=10,ng=0,interp=interp_none); call HR%register(); call HR%setval(val=0.0_WP); end if
         if (mass_step) then; call RA%initialize(amr,name='RA',ncomp=4,ng=0,interp=interp_none); call RA%register(); call RA%setval(val=0.0_WP); end if
      end block create_workspace

      ! Initialize regridding
      init_regridding: block
         use amrmpcomp_class, only: film_off
         ! KnapSack load balancing
         amr%lb_strat=1
         ! Create regridding event
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         ! Set case-specific tagging
         fs%user_tagging=>my_tagger
         call param_read('Tag vorticity value'  ,Vort_tag)
         call param_read('Tag temperature value',Temp_tag)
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
         ! Compute viscosities
         call get_viscosities()
         ! Compute Umag and Mach number
         call fs%get_cell_velocity()
         call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
         call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
         call get_mixture()
         ! Rates per cell start at the rates of the relaxation; the film model sets R_T each step
         if (tauC_is_dt) relax_model%tauC=time%dt
         if (tauT_is_dt) relax_model%tau_T=time%dt
         call R_C%setval(val=relax_model%R_C)
         if (fs%film_model.eq.film_off.and.heat_rate.eq.0) then
            call R_T%setval(val=relax_model%R_T); call tau_T%setval(val=relax_model%tau_T)
         else
            call R_T%setval(val=0.0_WP); call tau_T%setval(val=0.0_WP)
         end if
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
         call viz%add_scalar(Rmix,1,'RHO')
         call viz%add_scalar(fs%PL,1,'PL')
         call viz%add_scalar(fs%PG,1,'PG')
         call viz%add_scalar(fs%P,1,'P')
         call viz%add_scalar(fs%TL,1,'TL')
         call viz%add_scalar(fs%TG,1,'TG')
         call viz%add_scalar(Tmix,1,'T')
         call viz%add_scalar(fs%UVW,1,'U')
         call viz%add_scalar(fs%UVW,2,'V')
         call viz%add_scalar(fs%UVW,3,'W')
         call viz%add_scalar(Umag,1,'Umag')
         call viz%add_scalar(Mach,1,'Mach')
         if (mass_step) call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_scalar(fs%beta,1,'beta')
         call viz%add_scalar(R_T,1,'R_T')
         call viz%add_scalar(tau_T,1,'tau_T')
         ! if (heat_rate.gt.0) then
         !    call viz%add_scalar(HR,1,'HR_Sigma'); call viz%add_scalar(HR,2,'HR_dl'); call viz%add_scalar(HR,3,'HR_dg')
         !    call viz%add_scalar(HR,4,'HR_invell'); call viz%add_scalar(HR,5,'HR_deff'); call viz%add_scalar(HR,6,'HR_Us')
         !    call viz%add_scalar(HR,7,'HR_a'); call viz%add_scalar(HR,8,'HR_nfit'); call viz%add_scalar(HR,9,'HR_fallback'); call viz%add_scalar(HR,10,'HR_h')
         ! end if
         ! if (heat_implicit) call viz%add_scalar(HQ,1,'HQ')
         ! call viz%add_scalar(R_C,1,'R_C')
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
         call consfile%add_column(fs%nrelax_fail,'MT failed cells')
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
         ! Create sub-iteration convergence monitor
         cvgQ=0.0_WP; cvgU=0.0_WP
         app=restart_monitor(trim(case_name)//'_convergence')
         cvgfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_convergence',restart=app)
         call cvgfile%add_column(time%n,'Timestep number')
         call cvgfile%add_column(time%it,'Iteration')
         call cvgfile%add_column(time%t,'Time')
         call cvgfile%add_column(cvgQ,'dQ/Q')
         call cvgfile%add_column(cvgU,'drhoU/rhoU')
         ! Create Nusselt monitor: heat into the liquid per unit depth, actual (Q3 change) and predicted (R_T*(TG-TL))
         Hact=0.0_WP; Area=0.0_WP; Nu_act=0.0_WP
         app=restart_monitor(trim(case_name)//'_nusselt')
         nufile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_nusselt',restart=app)
         call nufile%add_column(time%n,'Step')
         call nufile%add_column(time%t,'Time')
         call nufile%add_column(Hact,'Heat act')
         call nufile%add_column(Area,'Area')
         call nufile%add_column(Nu_act,'Nu act')
         ! Liquid total energy per unit depth
         Eliq=f_sym*fs%Qint(3)/depth
         call nufile%add_column(Eliq,'Liquid energy')
         ! Drop shape: centroid shift and equivalent-ellipse axes, in D
         Xd=0.0_WP; Lxd=1.0_WP; Lyd=1.0_WP
         call nufile%add_column(Xd,'Drop dx/D')
         call nufile%add_column(Lxd,'Drop Lx/D')
         call nufile%add_column(Lyd,'Drop Ly/D')
         if (ndim.eq.3) then; Lzd=1.0_WP; call nufile%add_column(Lzd,'Drop Lz/D'); end if
         ! Time in diffusion times (Uinf=0) or flow times, exchange heat into the liquid, its Nusselt number and the liquid energy budget
         tstar=0.0_WP; Qexch=0.0_WP; TLmean=0.0_WP; Nu_exch=0.0_WP; dEliqdt=0.0_WP; Budget_err=0.0_WP
         call nufile%add_column(tstar,'t*')
         call nufile%add_column(Qexch,'Q exch')
         call nufile%add_column(TLmean,'TL mean')
         call nufile%add_column(Nu_exch,'Nu exch')
         call nufile%add_column(dEliqdt,'dEliq/dt')
         call nufile%add_column(Budget_err,'Budget err')
         Ts_int=0.0_WP; Nu_s=0.0_WP
         call nufile%add_column(Ts_int,'Ts')
         call nufile%add_column(Nu_s,'Nu Ts')
         if (.not.app) call nufile%write()
         ! Create heat step monitor: interfacial cells, heat exchanged, and the conservation residual of the last sub-iteration
         if (heat_implicit) then
            app=restart_monitor(trim(case_name)//'_heatstep')
            hsfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_heatstep',restart=app)
            call hsfile%add_column(time%t,'Time')
            call hsfile%add_column(time%n,'Step')
            call hsfile%add_column(hs_n,'Interfacial cells')
            call hsfile%add_column(hs_QV,'Sum Q V')
            call hsfile%add_column(hs_res,'Residual')
            call hsfile%add_column(hs_rel,'Relative residual')
            if (heat_coupled) call hsfile%add_column(hs_fail,'Failed cells')
            call hsfile%add_column(hs_fallback,'Fallback fraction')
            call hsfile%add_column(hs_layer,'Mean 2dg/ell')
            if (.not.app) call hsfile%write()
         end if
         ! Create mass step monitor: last sub-iteration of each step
         if (mass_step) then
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
            call spfile%add_column(sp_mon(6),'Passes Y')
            call spfile%add_column(sp_mon(7),'Passes T')
            call spfile%add_column(sp_mon(8),'Unconverged')
            call spfile%add_column(sp_mon(9),'Net dM max')
            call spfile%add_column(sp_mon(10),'dM max')
            call spfile%add_column(sp_mon(11),'dM dry max')
            call spfile%add_column(sp_mon(12),'dVapor')
            call spfile%add_column(sp_mon(13),'dEnergy')
            call spfile%add_column(sp_mon(14),'Sum|dVapor|')
            call spfile%add_column(sp_mon(15),'Sum|dEnergy|')
            call spfile%add_column(sp_mon(16),'Tg min')
            call spfile%add_column(sp_mon(17),'Tg max')
            call spfile%add_column(sp_mon(18),'Yv min')
            call spfile%add_column(sp_mon(19),'Yv max')
            call spfile%add_column(sp_mon(20),'Front share')
            call spfile%add_column(sp_mon(21),'Behind share')
            call spfile%add_column(sp_mon(22),'Strips out')
            call spfile%add_column(sp_mon(23),'Reach')
            call spfile%add_column(sp_mon(24),'Y out count')
            call spfile%add_column(sp_mon(25),'Y out max')
            call spfile%add_column(sp_mon(26),'T out count')
            call spfile%add_column(sp_mon(27),'T out max')
            call spfile%add_column(sp_mon(28),'u/um b0 0-30')
            call spfile%add_column(sp_mon(29),'u/um b0 30-60')
            call spfile%add_column(sp_mon(30),'u/um b0 60-90')
            call spfile%add_column(sp_mon(31),'u/um b0 >90')
            call spfile%add_column(sp_mon(32),'u/um 0-30')
            call spfile%add_column(sp_mon(33),'u/um 30-60')
            call spfile%add_column(sp_mon(34),'u/um 60-90')
            call spfile%add_column(sp_mon(35),'u/um >90')
            call spfile%add_column(sp_mon(36),'Cont. residual')
            call spfile%add_column(sp_mon(37),'Vdot-Umid')
            call spfile%add_column(sp_mon(38),'Cand. edges')
            call spfile%add_column(sp_mon(39),'Other faces')
            call spfile%add_column(sp_mon(40),'Empty upwind')
            call spfile%add_column(sp_mon(41),'Tg min I')
            call spfile%add_column(sp_mon(42),'Tg max I')
            call spfile%add_column(sp_mon(43),'Yv min I')
            call spfile%add_column(sp_mon(44),'Yv max I')
            call spfile%add_column(sp_mon(45),'Tg min F')
            call spfile%add_column(sp_mon(46),'Tg max F')
            call spfile%add_column(sp_mon(47),'Yv min F')
            call spfile%add_column(sp_mon(48),'Yv max F')
            call spfile%add_column(sp_mon(49),'End faces')
            call spfile%add_column(sp_mon(50),'End other')
            call spfile%add_column(sp_mon(51),'Profile faces')
            call spfile%add_column(sp_mon(52),'Two-point')
            call spfile%add_column(sp_mon(53),'Factor max')
            if (.not.app) call spfile%write()
         end if
      end block create_monitors

      ! Initialize angular heat-flux diagnostic
      init_theta_diag: block
         logical :: app
         S_A=0.0_WP; S_Hact=0.0_WP; S_TL=0.0_WP; S_TG=0.0_WP; S_PG=0.0_WP; S_n=0.0_WP
         Tacc=0.0_WP; nacc=0
         diag_evt=event(time=time,name='Diagnostic')
         call param_read('Diagnostic period',diag_evt%tper)
         if (amr%amRoot) then
            inquire(file='monitor/'//trim(case_name)//'_theta.txt',exist=app)
            app=app.and.restarted
            if (app) then
               call truncate_theta('monitor/'//trim(case_name)//'_theta.txt')
               open(newunit=theta_unit,file='monitor/'//trim(case_name)//'_theta.txt',form='formatted',status='old',position='append')
            else
               open(newunit=theta_unit,file='monitor/'//trim(case_name)//'_theta.txt',form='formatted',status='replace')
               write(theta_unit,'(a)') '# t k theta A q_act TL TG PG n'
            end if
         end if
      end block init_theta_diag

      ! Interfacial-cell dump of the initial field, relaxed once with the first-step dt
      initial_dump: block
         use amrmpcomp_class, only: film_off
         if (dump_cells) then
            call diag_before()
            if (fs%film_model.ne.film_off) then; call R_T%setval(val=0.0_WP); call tau_T%setval(val=0.0_WP); end if
            call set_heat_rate()
            if (heat_implicit) then
               call fs%apply_relax_splitremix(dt=time%dtmax,time=time%t,R_C=R_C,film_diag=FD)
            else
               call fs%apply_relax_splitremix(dt=time%dtmax,time=time%t,R_C=R_C,R_T=R_T,tau_T=tau_T,film_diag=FD)
            end if
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            call diag_after(initial=.true.)
         end if
      end block initial_dump

   end subroutine simulation_init

   !> Perform an NGA2 simulation
   subroutine simulation_run
      use amrmpcomp_class, only: film_off
      use interface_heat_rate, only: apply_heat_step
      use gas_supply,          only: apply_gas_supply,gs_gface
      use trace_mod
      implicit none

      ! Perform time integration
      do while (.not.time%done())

         ! Increment time
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         time%dt=min(time%dt,time%tmax-time%t)
         call time%increment()
         if (tauC_is_dt) relax_model%tauC=time%dt
         if (tauT_is_dt) then
            relax_model%tau_T=time%dt
            if (fs%film_model.eq.film_off.and.heat_rate.eq.0) call tau_T%setval(val=time%dt)
         end if

         ! Remember old state
         call fs%store_old()
         call tr_begin(fs,time%n,1)
         call tr_snap(fs,0)

         ! ======================= Iterative midpoint sub-iterations =======================
         do while (time%it.le.time%itmax)

            ! Midpoint state
            call fs%prepare_midpoint()
            tit=time%it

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
            call apply_sponge(dt=time%dt)
            call fs%Q%average_down(); call fs%Q%fill(time=time%t)

            ! Phasic total energies of the new iterate: transported internal energy, phasic work, and kinetic energy
            call fs%get_energy(dt=time%dt,time=time%t)

            ! Rebuild PLIC of the new iterate (the band sweep only uses the old PLIC)
            call fs%build_plic(time=time%t)

            ! Relaxation: the last sub-iteration's relaxation is the end-of-step one
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            call fs%get_cell_velocity()
            call tr_snap(fs,1)
            ! Stage T leaves R_T untouched where it is off, so clear the stale values
            if (fs%film_model.ne.film_off) then; call R_T%setval(val=0.0_WP); call tau_T%setval(val=0.0_WP); end if
            if (time%it.eq.time%itmax) call diag_before()
            if (heat_implicit) then
               ! Mechanical relaxation, heat step (conduction and thermal exchange), mechanical relaxation again
               if (dump_cells) then
                  call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C,film_diag=FD)
               else
                  call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C)
               end if
               call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
               call tr_snap(fs,2)
               call set_heat_rate()
               call tr_snap(fs,3,RA,R_T)
               ! Gas supply correction of the vapor and gas energy, before the heat step
               if (supply_on) then
                  call apply_gas_supply(fs=fs,dt=time%dt,time=time%t,mu_g=mu_g,rates=RA,profile=profile_on,cell_layer=cell_layer_on,stats=sp_mon,mu_field=mu_gas)
                  call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
               end if
               call tr_snap(fs,4,RA,R_T)
               if (mass_step) then
                  ! gs_gface is unallocated without profile conduction, so the argument is then absent
                  call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,heat=HQ,stats=hs,coupled=heat_coupled,rates=RA,mstats=ms,gface=gs_gface)
               else
                  call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,heat=HQ,stats=hs,coupled=heat_coupled)
               end if
               call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
               call tr_snap(fs,5,RA,R_T)
               call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C)
            else
               call set_heat_rate()
               if (dump_cells) then
                  call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C,R_T=R_T,tau_T=tau_T,film_diag=FD)
               else
                  call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_C=R_C,R_T=R_T,tau_T=tau_T)
               end if
            end if

            ! Get primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            call tr_snap(fs,6,RA,R_T); call tr_report(fs,time%it.eq.time%itmax)
            if (time%it.eq.time%itmax) call diag_after(initial=.false.)

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do
         ! =================================================================================

         call tr_end()
         ! Heat step monitor of the end-of-step sub-iteration
         if (heat_implicit) then
            hs_n=hs(1); hs_QV=hs(2); hs_res=hs(3); hs_rel=hs(3)/max(abs(hs(2)),tiny(1.0_WP)); hs_fail=hs(4)
            call layer_stats()
            call hsfile%write()
         end if
         if (mass_step) then
            ms_mon=ms; ms_acc=ms_acc+ms(1)
            call msfile%write()
         end if
         if (supply_on) call spfile%write()

         ! Stop on nonfinite or negative state
         call check_state()
         if (fs%film_model.ne.film_off.or.heat_rate.gt.0) then; call R_T%average_down(); call tau_T%average_down(); end if
         call R_C%average_down()

         ! Regrid if event triggers
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            call gridfile%write()
         end if

         ! Transport coefficients of the new state, after regrid so the next CFL sees them on every level
         call get_viscosities()

         ! Compute Umag and Mach number
         call fs%get_cell_velocity()
         call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
         call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
         call get_mixture()

         ! Visualization output; the heat rate diagnostics are recomputed on the regridded mesh
         if (viz_evt%occurs()) then
            call set_heat_rate()
            call viz%write(time=time%t)
         end if

         ! Checkpoint save
         if (save_evt%occurs()) then
            save_checkpoint: block
               use string, only: rtoa
               call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
            end block save_checkpoint
         end if

         ! Perform and output monitoring
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=(Etot-Etot0)/Etot0
         dEliqdt=(f_sym*fs%Qint(3)/depth-Eliq)/time%dt
         Eliq=f_sym*fs%Qint(3)/depth
         Budget_err=(dEliqdt-Qexch)/max(abs(Qexch),tiny(1.0_WP))
         tstar=time%t*Uinf/D; if (Uinf.eq.0.0_WP) tstar=time%t*k_g/(rhoG1*gas%cp(2))/D**2
         call mfile%write()
         call consfile%write()
         call cflfile%write()
         call tfile%write()
         call nufile%write()

         ! Angular heat-flux output
         if (diag_evt%occurs()) call write_theta()

      end do

      ! Save the final checkpoint
      save_final_checkpoint: block
         use string, only: rtoa
         call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
      end block save_final_checkpoint

   end subroutine simulation_run

   !> Copy the state the relaxation is about to change: VF, liquid energy, TL, TG, PG, RHOL, RHOG, PL of the finest level
   subroutine diag_before()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pC,pVF,pQ,pTL,pTG,pPG,pRHOL,pRHOG,pPL
      integer :: lvl,i,j,k
      lvl=amr%maxlvl
      if (amr%clvl().lt.lvl) return
      call amr%mfab_build(lvl=lvl,mfab=Cb,ncomp=8,nover=0)
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pC=>Cb%dataptr(mfi)
         pVF=>fs%VF%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi)
         pTL=>fs%TL%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi)
         pRHOL=>fs%RHOL%mf(lvl)%dataptr(mfi); pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi); pPL=>fs%PL%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            pC(i,j,k,1:8)=[pVF(i,j,k,1),pQ(i,j,k,3),pTL(i,j,k,1),pTG(i,j,k,1),pPG(i,j,k,1),pRHOL(i,j,k,1),pRHOG(i,j,k,1),pPL(i,j,k,1)]
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
   end subroutine diag_before

   !> Local heat rate: R_T from the interface geometry before each relaxation, tau_T zero so that the relaxation uses R_T as given
   subroutine set_heat_rate()
      use interface_heat_rate, only: get_heat_rate
      implicit none
      if (heat_rate.eq.0) return
      ! Instantaneous exchange: every cell equilibrates the two phase temperatures in the heat step
      if (heat_rate.eq.HR_INST) then
         call R_T%setval(val=huge(1.0_WP)); call tau_T%setval(val=0.0_WP)
         return
      end if
      call HR%setval(val=0.0_WP)
      if (mass_step) then
         call get_heat_rate(fs=fs,R_T=R_T,model=heat_rate,mu_g=mu_g,diag=HR,rates=RA,mu_field=mu_gas)
      else
         call get_heat_rate(fs=fs,R_T=R_T,model=heat_rate,mu_g=mu_g,diag=HR,mu_field=mu_gas)
      end if
      call tau_T%setval(val=0.0_WP)
   end subroutine set_heat_rate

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
      if (heat_rate.eq.0.or.amr%clvl().lt.lvl) return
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

   !> Heat into the liquid in each mixture cell, actual and predicted by R_T, accumulated in angle bins; interfacial-cell dump of the initial field
   subroutine diag_after(initial)
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,            only: MPI_REAL_WP
      use mathtools,           only: Pi
      use amrmpcomp_class, only: VFlo,VFhi,film_off
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pC,pQ,pSD,pPLIC,pCL,pCG,pR,pU,pV,pVF,pPL,pFD,pHQ
      real(WP), dimension(6,nbin) :: loc
      real(WP) :: dx,dy,dz,cv,x,y,z,A,Ha,theta,sig
      integer :: lvl,i,j,k,m,ierr,iunit
      logical, intent(in) :: initial
      logical :: dump
      character(len=str_medium) :: fname
      lvl=amr%maxlvl
      Hact=0.0_WP; Area=0.0_WP; Nu_act=0.0_WP; Qexch=0.0_WP; Nu_exch=0.0_WP; Ts_int=0.0_WP; Nu_s=0.0_WP
      if (amr%clvl().lt.lvl) return
      dx=amr%dx(lvl); dy=amr%dy(lvl); dz=amr%dz(lvl)
      ! Cell volume per unit depth: dx*dy in 2D
      cv=dx*dy; if (ndim.eq.3) cv=cv*dz
      ! Initial dump, and a step dump with the film diagnostics and the actual heat flux on the last step
      dump=(dump_cells.and.(initial.or.time%n.eq.time%nmax))
      if (dump.and.initial) then
         write(fname,'(a,i4.4,a)') 'monitor/'//trim(case_name)//'_interfacialcells_',amr%rank,'.txt'
         open(newunit=iunit,file=trim(fname),form='formatted',status='replace')
         write(iunit,'(a)') '# x y dx VF SD nx ny nz dplane sig RHOL RHOG TL TG PL PG ucx ucy R_T'
      else if (dump) then
         write(fname,'(a,i4.4,a)') 'monitor/'//trim(case_name)//'_interfacialcells_step_',amr%rank,'.txt'
         open(newunit=iunit,file=trim(fname),form='formatted',status='replace')
         write(iunit,'(a)') '# x y dx VF SD nx ny nz dplane sig RHOL RHOG TL TG PL PG ucx ucy R_T q_act T(y1) y1 y_e u1/U_e eta1 h_inv h_g h_l fT branch vr'
      end if
      loc=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pC=>Cb%dataptr(mfi)
         pQ=>fs%Q%mf(lvl)%dataptr(mfi); pSD=>fs%SD%dataptr(mfi); pR=>R_T%mf(lvl)%dataptr(mfi)
         pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPL=>fs%PL%mf(lvl)%dataptr(mfi)
         pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
         pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi)
         if (dump) pFD=>FD%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pSD(i,j,k,1).le.0.0_WP.or.pC(i,j,k,1).lt.VFlo.or.pC(i,j,k,1).gt.VFhi) cycle
            x=amr%xlo+(real(i,WP)+0.5_WP)*dx; y=amr%ylo+(real(j,WP)+0.5_WP)*dy; z=amr%zlo+(real(k,WP)+0.5_WP)*dz
            A=pSD(i,j,k,1)*cv
            ! Liquid heat = energy change plus the work p_l dV_l done by the liquid
            Ha=((pQ(i,j,k,3)-pC(i,j,k,2))+pPL(i,j,k,1)*(pVF(i,j,k,1)-pC(i,j,k,1)))*cv/time%dt
            if (ndim.eq.3) then
               theta=atan2(sqrt((y-y_c)**2+(z-z_c)**2),-(x-x_c))*180.0_WP/Pi
            else
               theta=atan2(abs(y-y_c),-(x-x_c))*180.0_WP/Pi
            end if
            m=min(int(theta/5.0_WP)+1,nbin)
            loc(:,m)=loc(:,m)+[A,Ha,pC(i,j,k,3)*A,pC(i,j,k,4)*A,pC(i,j,k,5)*A,1.0_WP]
            if (dump) then
               sig=sign(1.0_WP,dot_product(pPLIC(i,j,k,1:3),pCG(i,j,k,1:3)-pCL(i,j,k,1:3)))
               if (initial) then
                  write(iunit,'(19es24.16)') x,y,dx,pC(i,j,k,1),pSD(i,j,k,1),pPLIC(i,j,k,1:4),sig,pC(i,j,k,6:7),pC(i,j,k,3:4),pC(i,j,k,8),pC(i,j,k,5), &
                  &                          0.5_WP*(pU(i,j,k,1)+pU(i+1,j,k,1)),0.5_WP*(pV(i,j,k,1)+pV(i,j+1,k,1)),pR(i,j,k,1)
               else
                  write(iunit,'(31es24.16)') x,y,dx,pC(i,j,k,1),pSD(i,j,k,1),pPLIC(i,j,k,1:4),sig,pC(i,j,k,6:7),pC(i,j,k,3:4),pC(i,j,k,8),pC(i,j,k,5), &
                  &                          0.5_WP*(pU(i,j,k,1)+pU(i+1,j,k,1)),0.5_WP*(pV(i,j,k,1)+pV(i,j+1,k,1)),pR(i,j,k,1),Ha/A,pFD(i,j,k,1:11)
               end if
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call amr%mfab_destroy(Cb)
      if (dump) close(iunit)
      if (initial) return
      call MPI_ALLREDUCE(MPI_IN_PLACE,loc,6*nbin,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      call drop_shape()
      ! Step totals and dt-weighted bin sums
      Hact=f_sym*sum(loc(2,:)); Area=f_sym*sum(loc(1,:))
      if (Area.gt.0.0_WP.and.Tinf.ne.Tdrop) then
         Nu_act=Hact*D/(Area*k_g*(Tinf-Tdrop))
      end if
      ! Interface temperature: plane value of the two series resistances, T_l+(T_g-T_l)*d_l*h/k_l, Sigma-weighted over the interfacial cells
      interface_temperature: block
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pHR,pTL,pTG,pDL
         real(WP), dimension(2) :: sTs
         sTs=0.0_WP
         if (heat_rate.gt.0) then
            call amr%mfiter_build(lvl,mfi)
            do while (mfi%next())
               pHR=>HR%mf(lvl)%dataptr(mfi); pTL=>fs%TL%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi); pDL=>fs%diffL%mf(lvl)%dataptr(mfi)
               bx=mfi%tilebox()
               do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                  if (pHR(i,j,k,1).le.0.0_WP.or.pDL(i,j,k,1).le.0.0_WP) cycle
                  sTs(1)=sTs(1)+pHR(i,j,k,1)
                  sTs(2)=sTs(2)+pHR(i,j,k,1)*(pTL(i,j,k,1)+(pTG(i,j,k,1)-pTL(i,j,k,1))*pHR(i,j,k,2)*pHR(i,j,k,10)/pDL(i,j,k,1))
               end do; end do; end do
            end do
            call amr%mfiter_destroy(mfi)
            call MPI_ALLREDUCE(MPI_IN_PLACE,sTs,2,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
         end if
         if (sTs(1).gt.0.0_WP) Ts_int=sTs(2)/sTs(1)
      end block interface_temperature
      ! Exchange heat into the liquid from the heat step (positive from liquid to gas in HQ) and its Nusselt number
      exchange_heat: block
         real(WP) :: sHQ
         sHQ=0.0_WP
         if (heat_implicit) then
            call amr%mfiter_build(lvl,mfi)
            do while (mfi%next())
               pHQ=>HQ%mf(lvl)%dataptr(mfi)
               bx=mfi%tilebox()
               do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                  sHQ=sHQ+pHQ(i,j,k,1)
               end do; end do; end do
            end do
            call amr%mfiter_destroy(mfi)
            call MPI_ALLREDUCE(MPI_IN_PLACE,sHQ,1,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
         end if
         Qexch=f_sym*(0.0_WP-sHQ*amr%cell_vol(lvl))/time%dt/depth
         if (.not.iso.and.TLmean.gt.0.0_WP.and.Tinf.ne.TLmean) then
            if (ndim.eq.3) then
               Nu_exch=Qexch/(Pi*D*k_g*(Tinf-TLmean))
            else
               Nu_exch=Qexch/(Pi*k_g*(Tinf-TLmean))
            end if
         end if
         if (.not.iso.and.Ts_int.gt.0.0_WP.and.Tinf.ne.Ts_int) then
            if (ndim.eq.3) then
               Nu_s=Qexch/(Pi*D*k_g*(Tinf-Ts_int))
            else
               Nu_s=Qexch/(Pi*k_g*(Tinf-Ts_int))
            end if
         end if
      end block exchange_heat
      S_A=S_A+time%dt*loc(1,:); S_Hact=S_Hact+time%dt*loc(2,:)
      S_TL=S_TL+time%dt*loc(3,:); S_TG=S_TG+time%dt*loc(4,:); S_PG=S_PG+time%dt*loc(5,:); S_n=S_n+loc(6,:)
      Tacc=Tacc+time%dt; nacc=nacc+1
   end subroutine diag_after

   !> Drop centroid shift and equivalent-ellipse axes 4*sqrt(I/V) (D for a circle), from liquid volume moments over uncovered cells of all levels
   subroutine drop_shape()
      use amrex_amr_module, only: amrex_mfiter,amrex_box,amrex_imultifab,amrex_imultifab_build,amrex_imultifab_destroy
      use amrex_interface,  only: amrmask_make_fine
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,         only: MPI_REAL_WP
      use amrmpcomp_class, only: VFlo
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      type(amrex_imultifab) :: mask
      integer, dimension(:,:,:,:), contiguous, pointer :: pMask
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pQ,pTL
      real(WP), dimension(9) :: mom
      real(WP) :: dx,dy,dz,xr,yr,zr,w,cv,wl
      integer :: lvl,i,j,k,ierr
      mom=0.0_WP
      do lvl=0,amr%clvl()
         dx=amr%dx(lvl); dy=amr%dy(lvl); dz=amr%dz(lvl)
         ! Cell volume per unit depth: dx*dy in 2D
         cv=dx*dy; if (ndim.eq.3) cv=cv*dz
         if (lvl.lt.amr%clvl()) then
            call amrex_imultifab_build(mask,amr%ba(lvl),amr%dm(lvl),1,0)
            call amrmask_make_fine(mask,amr%ba(lvl+1),[amr%rrefx(lvl),amr%rrefy(lvl),amr%rrefz(lvl)],0,1)
         end if
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi); pTL=>fs%TL%mf(lvl)%dataptr(mfi)
            if (lvl.lt.amr%clvl()) pMask=>mask%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (lvl.lt.amr%clvl()) then; if (pMask(i,j,k,1).eq.0) cycle; end if
               xr=amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c; yr=amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c; zr=amr%zlo+(real(k,WP)+0.5_WP)*dz-z_c
               ! Moments about the initial drop centre; dx**2/12 is a full cell's own second moment
               w=pVF(i,j,k,1)*cv
               mom(1:7)=mom(1:7)+w*[1.0_WP,xr,yr,xr**2+dx**2/12.0_WP,yr**2+dy**2/12.0_WP,zr,zr**2+dz**2/12.0_WP]
               ! Liquid-mass-weighted liquid temperature of the cells that carry liquid
               if (pVF(i,j,k,1).ge.VFlo) then
                  wl=pQ(i,j,k,1)*cv
                  mom(8:9)=mom(8:9)+[wl*pTL(i,j,k,1),wl]
               end if
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
         if (lvl.lt.amr%clvl()) call amrex_imultifab_destroy(mask)
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,mom,9,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      if (mom(9).gt.0.0_WP) TLmean=mom(8)/mom(9)
      if (mom(1).gt.0.0_WP) then
         if (ndim.eq.3) then
            ! Symmetry planes at y=0, z=0 (and x=0 for the octant): second moments about them, no centroid subtracted
            if (octant) then
               Xd=0.0_WP
               Lxd=2.0_WP*sqrt(5.0_WP*max(mom(4)/mom(1),0.0_WP))/D
            else
               Xd=mom(2)/mom(1)/D
               Lxd=2.0_WP*sqrt(5.0_WP*max(mom(4)/mom(1)-(mom(2)/mom(1))**2,0.0_WP))/D
            end if
            ! Equivalent-ellipsoid axes: second moment a**2/5 per axis
            Lyd=2.0_WP*sqrt(5.0_WP*max(mom(5)/mom(1),0.0_WP))/D
            Lzd=2.0_WP*sqrt(5.0_WP*max(mom(7)/mom(1),0.0_WP))/D
         else
            Xd=mom(2)/mom(1)/D
            Lxd=4.0_WP*sqrt(max(mom(4)/mom(1)-(mom(2)/mom(1))**2,0.0_WP))/D
            Lyd=4.0_WP*sqrt(max(mom(5)/mom(1)-(mom(3)/mom(1))**2,0.0_WP))/D
         end if
      end if
   end subroutine drop_shape

   !> Mixture temperature T=VF*TL+(1-VF)*TG and density RHO=VF*RHOL+(1-VF)*RHOG of every level, for visualization
   subroutine get_mixture()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pT,pR,pVF,pTL,pTG,pRHOL,pRHOG
      integer :: lvl,i,j,k
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pT=>Tmix%mf(lvl)%dataptr(mfi); pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            pTL=>fs%TL%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi)
            pR=>Rmix%mf(lvl)%dataptr(mfi); pRHOL=>fs%RHOL%mf(lvl)%dataptr(mfi); pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pT(i,j,k,1)=pVF(i,j,k,1)*pTL(i,j,k,1)+(1.0_WP-pVF(i,j,k,1))*pTG(i,j,k,1)
               pR(i,j,k,1)=pVF(i,j,k,1)*pRHOL(i,j,k,1)+(1.0_WP-pVF(i,j,k,1))*pRHOG(i,j,k,1)
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_mixture

   !> Root appends the time-averaged bin rows (A, fluxes, area-weighted TL, TG, PG, cells per step) and every rank resets the sums
   subroutine write_theta()
      integer :: k
      real(WP) :: q_act,TL,TG,PG,cnt
      if (amr%amRoot.and.Tacc.gt.0.0_WP) then
         do k=1,nbin
            q_act=0.0_WP; TL=0.0_WP; TG=0.0_WP; PG=0.0_WP; cnt=0.0_WP
            if (S_A(k).gt.0.0_WP) then
               q_act=S_Hact(k)/S_A(k); TL=S_TL(k)/S_A(k); TG=S_TG(k)/S_A(k); PG=S_PG(k)/S_A(k)
               cnt=S_n(k)/real(nacc,WP)
            end if
            write(theta_unit,'(es15.7,i4,8es15.7)') time%t,k,2.5_WP+5.0_WP*real(k-1,WP),S_A(k)/Tacc,q_act,TL,TG,PG,cnt
         end do
         flush(theta_unit)
      end if
      S_A=0.0_WP; S_Hact=0.0_WP; S_TL=0.0_WP; S_TG=0.0_WP; S_PG=0.0_WP; S_n=0.0_WP
      Tacc=0.0_WP; nacc=0
   end subroutine write_theta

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

   !> On restart, root drops the rows of the angle-bin file written after the restart time (header lines start with #)
   subroutine truncate_theta(fname)
      use string, only: str_long
      implicit none
      character(len=*), intent(in) :: fname
      character(len=str_long) :: line
      integer :: ifile,iscr,ios
      real(WP) :: t
      open(newunit=ifile,file=fname,form='formatted',status='old',action='read')
      open(newunit=iscr,form='formatted',status='scratch',action='readwrite')
      do
         read(ifile,'(a)',iostat=ios) line
         if (ios.ne.0) exit
         read(line,*,iostat=ios) t
         if (ios.ne.0.or.t.le.restart_time) write(iscr,'(a)') trim(line)
      end do
      close(ifile)
      rewind(iscr)
      open(newunit=ifile,file=fname,form='formatted',status='replace',action='write')
      do
         read(iscr,'(a)',iostat=ios) line
         if (ios.ne.0) exit
         write(ifile,'(a)') trim(line)
      end do
      close(ifile)
      close(iscr)
   end subroutine truncate_theta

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
      call Tmix%finalize(); call Rmix%finalize()
      call R_T%finalize(); call mu_gas%finalize(); call tau_T%finalize(); call R_C%finalize()
      if (heat_rate.gt.0) call HR%finalize()
      if (heat_implicit) call HQ%finalize()
      if (mass_step) call RA%finalize()
      ! Finalize materials
      call water%finalize()
      call gas%finalize()
      ! Finalize visualization
      call viz%finalize()
      call viz_evt%finalize()
      ! Finalize checkpoint
      call save_evt%finalize()
      call io%finalize()
      ! Finalize monitoring
      call mfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
      call tfile%finalize()
      call cvgfile%finalize()
      call nufile%finalize()
      call diag_evt%finalize()
      if (amr%amRoot) close(theta_unit)
   end subroutine simulation_final

end module simulation
