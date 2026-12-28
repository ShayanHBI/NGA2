!> Two-dimensional gas crossflow over a circular liquid drop
module simulation
   use precision,              only: WP
   use string,                 only: str_medium
   use amrgrid_class,          only: amrgrid
   use amrmpcompstag_class,    only: amrmpcompstag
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
   type(amrmpcompstag), target :: fs
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt,Umag,Mach
   type(amrdata) :: R_T    !< Thermal rate per cell [W m^-3 K^-1]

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
   character(len=str_medium) :: case_name
   integer :: nsteps_diag
   real(WP) :: Uinf,D,Pr,Re_D,Tinf,Tdrop,mu_g,mu_l,k_g,k_l,sigma,x_c,y_c,rhoG1,rhoL1,pG1,pL1
   logical :: initial_potential,dump_cells
   real(WP) :: layer,band

   !> Heat-transfer diagnostics: step totals, bin sums weighted by dt (theta from the upstream stagnation point, 5 deg bins)
   integer, parameter :: nbin=36
   type(amrex_multifab) :: Cb
   type(monitor) :: nufile
   type(event) :: diag_evt
   integer :: theta_unit,nacc
   real(WP), target :: Hact,Hpre,Area,Nu_act,Nu_pre
   real(WP) :: Tacc
   real(WP), dimension(nbin) :: S_A,S_Hact,S_Hpre,S_TL,S_TG,S_PG,S_n

contains

   function circle_levelset(xyz,t) result(G)
      real(WP), intent(in) :: xyz(3),t
      real(WP) :: G
      G=0.5_WP*D-hypot(xyz(1)-x_c,xyz(2)-y_c)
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

   subroutine get_viscosities()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), contiguous, pointer :: pVF(:,:,:,:),pVisc(:,:,:,:)
      integer :: lvl,i,j,k
      call fs%diffG%setval(val=k_g)
      call fs%diffL%setval(val=k_l)
      call fs%beta%setval(val=0.0_WP)
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            pVisc=>fs%visc%mf(lvl)%dataptr(mfi)
            bx=mfi%growntilebox(fs%visc%ng)
            do k=bx%lo(3),bx%hi(3)
               do j=bx%lo(2),bx%hi(2)
                  do i=bx%lo(1),bx%hi(1)
                     pVisc(i,j,k,1)=1.0_WP/(pVF(i,j,k,1)/mu_l+(1.0_WP-pVF(i,j,k,1))/mu_g)
                  end do
               end do
            end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_viscosities

   subroutine drop_init(solver,lvl,time,ba,dm)
      use amrex_amr_module,    only: amrex_boxarray,amrex_distromap,amrex_mfiter,amrex_box
      use amrex_amr_module,    only: amrex_mfiter_build,amrex_mfiter_destroy
      use mms_geom,            only: initialize_volume_moments
      use amrmpcompstag_class, only: VFlo
      class(amrmpcompstag), intent(inout) :: solver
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
               pg=potential_pressure(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c)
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
            if (initial_potential) then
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
               pV(i,j,k,1)=layer_velocity(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+real(j,WP)*dy-y_c,2)
            end do; end do; end do
            pW=0.0_WP
         end if
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine drop_init

   subroutine inlet_state(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      integer :: i,j,k
      if (face.ne.1) return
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

   !> Tagger: refine a band around the cylinder surface, -8 cells to max(8 cells,'Refine band' diameters) from it
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,    only: c_ptr,c_char
      use amrex_amr_module, only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,    only: SETtag,CLRtag
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP) :: dx,dy,dr
      integer :: i,j,k
      tags=tags_ptr
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl)
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         tagarr=>tags%dataPtr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            dr=hypot(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx-x_c,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy-y_c)-0.5_WP*D
            if (dr.ge.-8.0_WP*dx.and.dr.le.max(8.0_WP*dx,band*D)) then
               tagarr(i,j,k,1)=SETtag
            else
               tagarr(i,j,k,1)=CLRtag
            end if
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine my_tagger

   subroutine simulation_init
      use param, only: param_read
      use messager, only: die
      implicit none

      create_amrgrid: block
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         call param_read('Max level',amr%maxlvl)
         call param_read('Drop diameter',D)
         if (D.le.0.0_WP) call die('Drop diameter must be positive')
         if (amr%nz.ne.1) call die('Require nz=1')
         if (amr%nx*16.ne.amr%ny*32) call die('Require square base cells: nx*16=ny*32')
         if (mod(amr%nx*2**amr%maxlvl,32).ne.0) call die('Cells per diameter nx*2**maxlvl/32 must be an integer')
         write(case_name,'("gas_over_liq_drop_cpd",i0)') amr%nx*2**amr%maxlvl/32
         amr%name=trim(case_name)
         amr%xlo=0.0_WP
         amr%xhi=32.0_WP*D
         amr%ylo=-8.0_WP*D
         amr%yhi=8.0_WP*D
         x_c=8.0_WP*D; y_c=0.0_WP
         amr%zhi=0.5_WP*amr%xhi/real(amr%nx*2**amr%maxlvl,WP)
         amr%zlo=-amr%zhi
         amr%xper=.false.
         amr%yper=.true.
         amr%zper=.true.
         call amr%initialize()
      end block create_amrgrid

      init_eos_and_flow: block
         use messager, only: log
         use string, only: str_long
         character(len=str_long) :: message
         real(WP) :: Reynolds,visc_ratio
         character(len=str_medium) :: flow
         call param_read('Uinf',Uinf)
         call param_read('Gas temperature',Tinf)
         call param_read('Drop temperature',Tdrop)
         call param_read('Gas pressure',pG1)
         call param_read('Reynolds number',Reynolds)
         call param_read('Prandtl number',Pr)
         call param_read('Viscosity ratio',visc_ratio)
         call param_read('Liquid conductivity',k_l)
         call param_read('Surface tension',sigma)
         if (min(Uinf,Tinf,Tdrop,pG1,Reynolds,Pr,visc_ratio,k_l).le.0.0_WP) call die('Require positive gas speed, temperatures, pressure, Re, Pr, viscosity ratio and liquid conductivity')
         if (Tinf.eq.Tdrop) call die('Heat-transfer diagnostic requires a temperature difference')
         ! Initial flow: impulsive crossflow or potential flow with a surface layer
         call param_read('Initial flow',flow)
         select case (trim(flow))
         case ('uniform'); initial_potential=.false.
         case ('potential'); initial_potential=.true.
         case default; call die('Initial flow must be uniform or potential')
         end select
         call param_read('Initial layer thickness',layer)
         if (initial_potential.and.layer.le.0.0_WP) call die('Initial layer thickness must be positive')
         call param_read('Refine band',band)
         call param_read('Cut cell dump',dump_cells,default=.false.)
         ! Vapor and dry air from the venturi EOS reference case; made-up fast liquid (rho~1000, c~350 m/s, cp=4070)
         call gas%initialize(gamma=[1.4963_WP,1.4_WP],cv=[929.06_WP,718.0_WP],q=[2.1442e6_WP,0.0_WP], &
            qp=[1.9413e4_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
         call water%initialize(gamma=1.1_WP,pinf=1.11e8_WP,b=0.0_WP,cv=3700.0_WP,q=-1.1711e6_WP,qp=0.0_WP,name='liquid')
         water%brhomax=1.0_WP
         pL1=pG1+2.0_WP*sigma/D
         rhoG1=gas%get_rho_from_p_T(p=pG1,T=Tinf,y=[0.0_WP,1.0_WP])
         rhoL1=water%get_rho_from_p_T(p=pL1,T=Tdrop,y=[1.0_WP])
         mu_g=rhoG1*Uinf*D/Reynolds
         mu_l=visc_ratio*mu_g
         k_g=gas%cp(2)*mu_g/Pr
         Re_D=rhoG1*Uinf*D/mu_g
         write(message,'(a,7es15.6)') '[Drop] Re_D, Pr, mu_g, mu_l, k_g, k_l, rhoG1 ',Re_D,gas%cp(2)*mu_g/k_g,mu_g,mu_l,k_g,k_l,rhoG1
         call log(message)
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
         use amrex_amr_module, only: amrex_bc_ext_dir,amrex_bc_foextrap
         use amrmpcompstag_class, only: BC_GAS,film_off,film_inversion,film_strain,film_hybrid
         use relax_igmix_sg_class, only: PTrelax
         character(len=str_medium) :: film
         ! Assign materials
         fs%liq=>water; fs%gas=>gas
         ! Band momentum flux: CTU below the staggered phase fraction CTU alpha, MC elsewhere
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         ! Relaxation and build_plic keep the transported VF
         fs%reset_vf=.false.
         ! Create flow solver
         call fs%initialize(amr=amr,name=trim(case_name))
         ! Set surface tension coefficient
         fs%sigma=sigma
         call param_read('Film model',film)
         select case (trim(film))
         case ('off');       fs%film_model=film_off
         case ('inversion'); fs%film_model=film_inversion
         case ('strain');    fs%film_model=film_strain
         case ('hybrid');    fs%film_model=film_hybrid
         case default; call die('Film model must be off, inversion, strain or hybrid')
         end select
         fs%film_mu_l=mu_l; fs%film_mu_g=mu_g
         call param_read('Conduction into mixed cells',fs%conduct_mixed)
         call param_read('Interface distance conduction',fs%conduct_dist)
         fs%relax_whole_cell=.true.
         call relax_model%initialize(liq=water,gas=gas,indV=1,indA=2)
         relax_model%model=PTrelax
         relax_model%R_M=huge(1.0_WP)
         relax_model%R_T=huge(1.0_WP)
         relax_model%R_C=0.0_WP
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         fs%user_init=>drop_init
         fs%user_tagging=>my_tagger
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

         call R_T%initialize(amr,name='R_T',ncomp=1,ng=0,interp=interp_const)
         call R_T%register()
      end block create_workspace

      ! Initialize regridding
      init_regridding: block
         use amrmpcompstag_class, only: film_off
         ! KnapSack load balancing
         amr%lb_strat=1
         ! Create regridding event
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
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
         ! Constant phasic transport for laminar crossflow.
         call get_viscosities()
         ! Compute Umag and Mach number
         call fs%get_cell_velocity()
         call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
         call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
         ! Thermal rate: instantaneous with the film off, otherwise set by the film model each step
         if (fs%film_model.eq.film_off) then
            call R_T%setval(val=huge(1.0_WP))
         else
            call R_T%setval(val=0.0_WP)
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
         call viz%add_scalar(R_T,1,'R_T')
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
         Hact=0.0_WP; Hpre=0.0_WP; Area=0.0_WP; Nu_act=0.0_WP; Nu_pre=0.0_WP
         app=restart_monitor(trim(case_name)//'_nusselt')
         nufile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_nusselt',restart=app)
         call nufile%add_column(time%n,'Step')
         call nufile%add_column(time%t,'Time')
         call nufile%add_column(Hact,'Heat act')
         call nufile%add_column(Hpre,'Heat pre')
         call nufile%add_column(Area,'Area')
         call nufile%add_column(Nu_act,'Nu act')
         call nufile%add_column(Nu_pre,'Nu pre')
         call nufile%add_column(fs%Qint(3),'Liquid energy')
         if (.not.app) call nufile%write()
      end block create_monitors

      ! Initialize angular heat-flux diagnostic
      init_theta_diag: block
         logical :: app
         S_A=0.0_WP; S_Hact=0.0_WP; S_Hpre=0.0_WP; S_TL=0.0_WP; S_TG=0.0_WP; S_PG=0.0_WP; S_n=0.0_WP
         Tacc=0.0_WP; nacc=0
         diag_evt=event(time=time,name='Diagnostic')
         call param_read('Diagnostic period',diag_evt%tper)
         if (amr%amRoot) then
            inquire(file='monitor/'//trim(case_name)//'_theta.txt',exist=app)
            app=app.and.restarted
            if (app) then
               open(newunit=theta_unit,file='monitor/'//trim(case_name)//'_theta.txt',form='formatted',status='old',position='append')
            else
               open(newunit=theta_unit,file='monitor/'//trim(case_name)//'_theta.txt',form='formatted',status='replace')
               write(theta_unit,'(a)') '# t k theta A q_act q_pre TL TG PG n'
            end if
         end if
      end block init_theta_diag

      ! Cut-cell dump of the initial field, relaxed once with the first-step dt
      initial_dump: block
         use amrmpcompstag_class, only: film_off
         if (dump_cells) then
            call diag_before()
            if (fs%film_model.ne.film_off) call R_T%setval(val=0.0_WP)
            call fs%apply_relax_splitremix(dt=time%dtmax,time=time%t,R_T=R_T)
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            call diag_after(initial=.true.)
         end if
      end block initial_dump

   end subroutine simulation_init

   !> Perform an NGA2 simulation
   subroutine simulation_run
      use amrmpcompstag_class, only: film_off
      implicit none

      ! Perform time integration
      do while (.not.time%done())

         ! Increment time
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         time%dt=min(time%dt,time%tmax-time%t)
         call time%increment()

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
            call fs%Q%average_down(); call fs%Q%fill(time=time%t)

            ! Phasic total energies of the new iterate: transported internal energy, phasic work, and kinetic energy
            call fs%get_energy(dt=time%dt,time=time%t)

            ! Rebuild PLIC of the new iterate (the band sweep only uses the old PLIC)
            call fs%build_plic(time=time%t)

            ! Relaxation: the last sub-iteration's relaxation is the end-of-step one
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            call fs%get_cell_velocity()
            ! Stage T leaves R_T untouched where it is off, so clear the stale values
            if (fs%film_model.ne.film_off) call R_T%setval(val=0.0_WP)
            if (time%it.eq.time%itmax) call diag_before()
            call fs%apply_relax_splitremix(dt=time%dt,time=time%t,R_T=R_T)

            ! Get primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            if (time%it.eq.time%itmax) call diag_after(initial=.false.)

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do
         ! =================================================================================

         ! Stop on nonfinite or negative state
         call check_state()
         if (fs%film_model.ne.film_off) call R_T%average_down()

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

   !> Heat into the liquid in each mixture cell, actual and predicted by R_T, accumulated in angle bins; cut-cell dump of the initial field
   subroutine diag_after(initial)
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,            only: MPI_REAL_WP
      use mathtools,           only: Pi
      use amrmpcompstag_class, only: VFlo,VFhi,film_off
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pC,pQ,pSD,pPLIC,pCL,pCG,pR,pU,pV,pVF,pPL
      real(WP), dimension(7,nbin) :: loc
      real(WP) :: dx,dy,x,y,A,Ha,Hp,theta,sig
      integer :: lvl,i,j,k,m,ierr,iunit
      logical, intent(in) :: initial
      logical :: dump
      character(len=str_medium) :: fname
      lvl=amr%maxlvl
      Hact=0.0_WP; Hpre=0.0_WP; Area=0.0_WP; Nu_act=0.0_WP; Nu_pre=0.0_WP
      if (amr%clvl().lt.lvl) return
      dx=amr%dx(lvl); dy=amr%dy(lvl)
      dump=(dump_cells.and.initial)
      if (dump) then
         write(fname,'(a,i4.4,a)') 'monitor/'//trim(case_name)//'_cutcells_',amr%rank,'.txt'
         open(newunit=iunit,file=trim(fname),form='formatted',status='replace')
         write(iunit,'(a)') '# x y dx VF SD nx ny nz dplane sig RHOL RHOG TL TG PL PG ucx ucy R_T'
      end if
      loc=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pC=>Cb%dataptr(mfi)
         pQ=>fs%Q%mf(lvl)%dataptr(mfi); pSD=>fs%SD%dataptr(mfi); pR=>R_T%mf(lvl)%dataptr(mfi)
         pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPL=>fs%PL%mf(lvl)%dataptr(mfi)
         pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
         pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pSD(i,j,k,1).le.0.0_WP.or.pC(i,j,k,1).lt.VFlo.or.pC(i,j,k,1).gt.VFhi) cycle
            x=amr%xlo+(real(i,WP)+0.5_WP)*dx; y=amr%ylo+(real(j,WP)+0.5_WP)*dy
            A=pSD(i,j,k,1)*dx*dy
            ! Liquid heat = energy change plus the work p_l dV_l done by the liquid
            Ha=((pQ(i,j,k,3)-pC(i,j,k,2))+pPL(i,j,k,1)*(pVF(i,j,k,1)-pC(i,j,k,1)))*dx*dy/time%dt
            Hp=0.0_WP; if (fs%film_model.ne.film_off) Hp=pR(i,j,k,1)*(pC(i,j,k,4)-pC(i,j,k,3))*dx*dy
            theta=atan2(abs(y-y_c),-(x-x_c))*180.0_WP/Pi
            m=min(int(theta/5.0_WP)+1,nbin)
            loc(:,m)=loc(:,m)+[A,Ha,Hp,pC(i,j,k,3)*A,pC(i,j,k,4)*A,pC(i,j,k,5)*A,1.0_WP]
            if (dump) then
               sig=sign(1.0_WP,dot_product(pPLIC(i,j,k,1:3),pCG(i,j,k,1:3)-pCL(i,j,k,1:3)))
               write(iunit,'(19es24.16)') x,y,dx,pC(i,j,k,1),pSD(i,j,k,1),pPLIC(i,j,k,1:4),sig,pC(i,j,k,6:7),pC(i,j,k,3:4),pC(i,j,k,8),pC(i,j,k,5), &
               &                          0.5_WP*(pU(i,j,k,1)+pU(i+1,j,k,1)),0.5_WP*(pV(i,j,k,1)+pV(i,j+1,k,1)),pR(i,j,k,1)
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call amr%mfab_destroy(Cb)
      if (dump) close(iunit)
      if (initial) return
      call MPI_ALLREDUCE(MPI_IN_PLACE,loc,7*nbin,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      ! Step totals and dt-weighted bin sums
      Hact=sum(loc(2,:)); Hpre=sum(loc(3,:)); Area=sum(loc(1,:))
      if (Area.gt.0.0_WP) then
         Nu_act=Hact*D/(Area*k_g*(Tinf-Tdrop)); Nu_pre=Hpre*D/(Area*k_g*(Tinf-Tdrop))
      end if
      S_A=S_A+time%dt*loc(1,:); S_Hact=S_Hact+time%dt*loc(2,:); S_Hpre=S_Hpre+time%dt*loc(3,:)
      S_TL=S_TL+time%dt*loc(4,:); S_TG=S_TG+time%dt*loc(5,:); S_PG=S_PG+time%dt*loc(6,:); S_n=S_n+loc(7,:)
      Tacc=Tacc+time%dt; nacc=nacc+1
   end subroutine diag_after

   !> Root appends the time-averaged bin rows (A, fluxes, area-weighted TL, TG, PG, cells per step) and every rank resets the sums
   subroutine write_theta()
      integer :: k
      real(WP) :: q_act,q_pre,TL,TG,PG,cnt
      if (amr%amRoot.and.Tacc.gt.0.0_WP) then
         do k=1,nbin
            q_act=0.0_WP; q_pre=0.0_WP; TL=0.0_WP; TG=0.0_WP; PG=0.0_WP; cnt=0.0_WP
            if (S_A(k).gt.0.0_WP) then
               q_act=S_Hact(k)/S_A(k); q_pre=S_Hpre(k)/S_A(k); TL=S_TL(k)/S_A(k); TG=S_TG(k)/S_A(k); PG=S_PG(k)/S_A(k)
               cnt=S_n(k)/real(nacc,WP)
            end if
            write(theta_unit,'(es15.7,i4,9es15.7)') time%t,k,2.5_WP+5.0_WP*real(k-1,WP),S_A(k)/Tacc,q_act,q_pre,TL,TG,PG,cnt
         end do
         flush(theta_unit)
      end if
      S_A=0.0_WP; S_Hact=0.0_WP; S_Hpre=0.0_WP; S_TL=0.0_WP; S_TG=0.0_WP; S_PG=0.0_WP; S_n=0.0_WP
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
      call R_T%finalize()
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
