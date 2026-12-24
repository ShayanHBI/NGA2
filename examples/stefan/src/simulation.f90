!> Two-phase Stefan problem (Welch & Wilson 2000 Sec. 4): evaporating saturated liquid behind a vapor layer on a heated wall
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

   !> Visualization
   type(event) :: viz_evt
   type(amrviz) :: viz

   ! Restart parameters
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical  :: restarted
   real(WP) :: restart_time
   integer  :: restart_step

   !> Simulation monitoring
   type(monitor) :: mfile,consfile,cflfile,gridfile,tfile,cvgfile,sfile

   !> Sub-iteration convergence: max over components of |X^{k+1}-X^k|/|X^{k+1}| (L-infinity)
   real(WP) :: cvgQ,cvgU
   type(amrdata) :: Qprev,rhoUprev

   !> Materials
   type(nasg),  target :: liquid
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: case_name

   !> Saturation state, wall temperature, and the saturated phase states
   real(WP) :: Tsat,psat,Twall,rhoL0,eL0,rhoV0

   !> Stefan solution: vapor diffusivity, cp, latent heat, lambda; the wall reference is the first cell centre
   real(WP) :: kG,kL,cpV,hlg,alphaV,lambda,xw,t0

   !> Coupled heat and mass step of the interfacial cells: rates of the plane, vapor diffusivity k_g/(cp_v*Le)
   real(WP) :: Le=1.0_WP
   type(amrdata) :: R_T   !< Local thermal rate
   type(amrdata) :: RA    !< Conductances of the plane [Upsilon_l,Upsilon_g,rho_g*D_v/d_v] and Sigma
   real(WP), dimension(4) :: hs=0.0_WP   !< Heat step sums [interfacial cells, sum Q*V, sum (dE_l+dE_g)*V, failed cells]
   real(WP), dimension(6) :: ms=0.0_WP   !< Mass step sums [evaporated mass, cells evaporated, condensed, held, mass and vapor residuals]
   real(WP), target :: ms_acc=0.0_WP,nfail=0.0_WP,nheld=0.0_WP,nevap=0.0_WP,ncond=0.0_WP   !< Evaporated mass and cell counts since the start
   type(monitor) :: msfile

   !> Monitored values: simulated and exact interface position, liquid velocity, interface pressure, wall heat per area, mixed cells
   real(WP) :: xI,xI_ex,xI_err,uL,uL_ex,PI,Qw_ex,dEw,nmix
   real(WP), target :: Qw=0.0_WP

   !> Mixture total energy, the sum of the phasic total energies
   real(WP), target :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP

contains

   !> Interface position of the Stefan solution (wall reference at xw)
   real(WP) function x_exact(t)
      real(WP), intent(in) :: t
      x_exact=xw+2.0_WP*lambda*sqrt(alphaV*t)
   end function x_exact

   !> Liquid velocity of the Stefan solution: mass balance with the vapor at rest
   real(WP) function u_exact(t)
      real(WP), intent(in) :: t
      ! Singular at t=0: zero before the start
      u_exact=0.0_WP
      if (t.gt.0.0_WP) u_exact=(1.0_WP-rhoV0/rhoL0)*lambda*sqrt(alphaV/t)
   end function u_exact

   !> Vapor temperature of the Stefan solution
   real(WP) function T_exact(x,t)
      real(WP), intent(in) :: x,t
      T_exact=Twall
      if (x.gt.xw) T_exact=Twall+(Tsat-Twall)*erf((x-xw)/(2.0_WP*sqrt(alphaV*t)))/erf(lambda)
   end function T_exact

   !> Wall heat per area from t0 to t of the Stefan solution: integral of k*dT/(erf(lambda)*sqrt(pi*alpha*t))
   real(WP) function Qwall_exact(t)
      real(WP), intent(in) :: t
      Qwall_exact=2.0_WP*kG*(Twall-Tsat)*(sqrt(t)-sqrt(t0))/(erf(lambda)*sqrt(acos(-1.0_WP)*alphaV))
   end function Qwall_exact

   !> Compute viscosities and heat diffusivities: no viscosity, constant phasic conductivities
   subroutine get_viscosities()
      call fs%visc%setval(val=0.0_WP)
      call fs%beta%setval(val=0.0_WP)
      call fs%diffL%setval(val=kL)
      call fs%diffG%setval(val=kG)
      call fs%rhoDG%setval(val=kG/(cpV*Le))
   end subroutine get_viscosities

   !> Heat and mass step: mechanical relaxation, coupled step of the interfacial cells with resolved distances, mechanical relaxation again
   subroutine apply_mass_step()
      use interface_heat_rate, only: get_heat_rate,apply_heat_step,HR_RESOLVED
      call fs%apply_relax_splitremix(dt=time%dt,time=time%t)
      call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
      ! No viscosity in this problem: mu_g only enters the modeled distances
      call get_heat_rate(fs=fs,R_T=R_T,model=HR_RESOLVED,mu_g=0.0_WP,rates=RA)
      call apply_heat_step(fs=fs,dt=time%dt,time=time%t,R_T=R_T,stats=hs,coupled=.true.,rates=RA,mstats=ms)
      call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
      call fs%apply_relax_splitremix(dt=time%dt,time=time%t)
   end subroutine apply_mass_step

   !> User init callback: Stefan solution at t0 (internal energies; total energies set after init), vapor at rest, liquid at u_exact(t0)
   subroutine stefan_init(solver,lvl,time,ba,dm)
      use amrex_amr_module, only: amrex_boxarray,amrex_distromap,amrex_mfiter,amrex_box
      use amrex_amr_module, only: amrex_mfiter_build,amrex_mfiter_destroy
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU
      real(WP) :: dx,dy,dz,xm,xp,xI0,uL0,TG,rhoG,yc,zc
      integer :: i,j,k
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      xI0=x_exact(t0); uL0=u_exact(t0)
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pQ =>solver%Q%mf(lvl)%dataptr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         if (lvl.eq.solver%amr%maxlvl) then
            pCL=>solver%CL%dataptr(mfi)
            pCG=>solver%CG%dataptr(mfi)
         end if
         bx=mfi%growntilebox(solver%nover)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            xm=solver%amr%xlo+real(i,WP)*dx; xp=xm+dx
            yc=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy; zc=solver%amr%zlo+(real(k,WP)+0.5_WP)*dz
            ! Liquid fraction of the cell, vapor at the exact temperature of its barycenter
            pVF(i,j,k,1)=min(max((xp-xI0)/dx,0.0_WP),1.0_WP)
            TG=Tsat
            if (pVF(i,j,k,1).lt.1.0_WP) TG=T_exact(0.5_WP*(xm+min(xp,xI0)),t0)
            rhoG=gas%get_rho_from_p_T(p=psat,T=TG,y=[1.0_WP,0.0_WP])
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=pVF(i,j,k,1)*rhoL0
            pQ(i,j,k,3)=pQ(i,j,k,1)*eL0
            pQ(i,j,k,2)=(1.0_WP-pVF(i,j,k,1))*rhoG
            pQ(i,j,k,4)=pQ(i,j,k,2)*gas%get_e_from_p_T(p=psat,T=TG,y=[1.0_WP,0.0_WP])
            pQ(i,j,k,solver%Yg_lo)=pQ(i,j,k,2)
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=[0.5_WP*(max(xm,xI0)+xp),yc,zc]
               pCG(i,j,k,:)=[0.5_WP*(xm+min(xp,xI0)),yc,zc]
               if (pVF(i,j,k,1).ge.1.0_WP) pCL(i,j,k,1)=0.5_WP*(xm+xp)
               if (pVF(i,j,k,1).le.0.0_WP) pCG(i,j,k,1)=0.5_WP*(xm+xp)
            end if
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! x-face velocity, ghosts included: vapor at rest, liquid faces at the exact liquid velocity
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            pU(i,j,k,1)=0.0_WP
            if (solver%amr%xlo+real(i,WP)*dx.ge.xI0) pU(i,j,k,1)=uL0
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine stefan_init

   !> Open end at x-high: saturated liquid at psat moving at the exact liquid velocity
   subroutine stefan_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      real(WP) :: rhoB,EB
      integer :: i,j,k
      if (face.ne.2.or.comp.ne.'Q') return
      ! Saturated liquid at psat
      rhoB=rhoL0; EB=eL0+0.5_WP*u_exact(max(time,t0))**2
      do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
         p(i,j,k,:)=0.0_WP
         p(i,j,k,1)=rhoB
         p(i,j,k,3)=rhoB*EB
      end do; end do; end do
   end subroutine stefan_bc

   !> Hold the first cell's vapor at Twall: shift its gas total energy by the internal energy change at fixed gas density
   !> (its liquid too, at fixed liquid density, when present)
   subroutine hold_wall_temperature()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,  only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel, only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pRHOG,pTG,pRHOL,pTL
      real(WP) :: yG(2),dE
      integer :: lvl,j,k,ierr
      dEw=0.0_WP
      lvl=amr%clvl()
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         bx=mfi%tilebox()
         if (bx%lo(1).ne.0) cycle
         pQ=>fs%Q%mf(lvl)%dataptr(mfi); pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi)
         pRHOL=>fs%RHOL%mf(lvl)%dataptr(mfi); pTL=>fs%TL%mf(lvl)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2)
            ! Each phase present is held at Twall
            if (pQ(0,j,k,2).gt.0.0_WP.and.pTG(0,j,k,1).gt.0.0_WP) then
               yG(1)=min(max(pQ(0,j,k,fs%Yg_lo)/pQ(0,j,k,2),0.0_WP),1.0_WP); yG(2)=1.0_WP-yG(1)
               dE=pQ(0,j,k,2)*(gas%get_e_from_p_T(p=gas%get_p_from_rho_T(rho=pRHOG(0,j,k,1),T=Twall,y=yG),T=Twall,y=yG) &
               &              -gas%get_e_from_p_T(p=gas%get_p_from_rho_T(rho=pRHOG(0,j,k,1),T=pTG(0,j,k,1),y=yG),T=pTG(0,j,k,1),y=yG))
               pQ(0,j,k,4)=pQ(0,j,k,4)+dE
               dEw=dEw+dE*amr%dx(lvl)
            end if
            if (pQ(0,j,k,1).gt.0.0_WP.and.pTL(0,j,k,1).gt.0.0_WP) then
               dE=pQ(0,j,k,1)*(liquid%get_e_from_p_T(p=liquid%get_p_from_rho_T(rho=pRHOL(0,j,k,1),T=Twall,y=[1.0_WP]),T=Twall,y=[1.0_WP]) &
               &              -liquid%get_e_from_p_T(p=liquid%get_p_from_rho_T(rho=pRHOL(0,j,k,1),T=pTL(0,j,k,1),y=[1.0_WP]),T=pTL(0,j,k,1),y=[1.0_WP]))
               pQ(0,j,k,3)=pQ(0,j,k,3)+dE
               dEw=dEw+dE*amr%dx(lvl)
            end if
         end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,dEw,1,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      ! Per unit cross-section area (each y-z column contributes dE*dx)
      dEw=dEw/real(amr%ny*amr%nz,WP)
      call fs%Q%fill(time=time%t)
   end subroutine hold_wall_temperature

   !> Value of a cell-centered field in the finest cell containing x (y and z: first cell)
   function probe(field,x) result(val)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_MAX
      use parallel,         only: MPI_REAL_WP
      type(amrdata), intent(in) :: field
      real(WP), intent(in) :: x
      real(WP) :: val
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pF
      integer :: lvl,i,ierr
      val=-huge(1.0_WP)
      lvl=amr%clvl()
      i=min(floor((x-amr%xlo)/amr%dx(lvl)),amr%nx-1)
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         bx=mfi%tilebox()
         if (i.lt.bx%lo(1).or.i.gt.bx%hi(1)) cycle
         if (bx%lo(2).ne.0.or.bx%lo(3).ne.0) cycle
         pF=>field%mf(lvl)%dataptr(mfi)
         val=pF(i,0,0,1)
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,val,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
   end function probe

   !> Interface position (gas length), liquid velocity at the last cell, interface-cell pressure, and the exact values
   subroutine get_stefan()
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use amrmpcomp_class, only: VFlo,VFhi
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,            only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
      real(WP) :: area
      integer :: i,j,k,ierr
      ! Number of mixed cells (one for a single sharp interface; more means nucleation elsewhere)
      nmix=0.0_WP
      call amr%mfiter_build(amr%clvl(),mfi)
      do while (mfi%next())
         bx=mfi%tilebox(); pVF=>fs%VF%mf(amr%clvl())%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).ge.VFlo.and.pVF(i,j,k,1).le.VFhi) nmix=nmix+1.0_WP
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,nmix,1,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      nmix=nmix/real(amr%ny*amr%nz,WP)
      area=(amr%yhi-amr%ylo)*(amr%zhi-amr%zlo)
      xI=(amr%vol-fs%VFint)/area
      xI_ex=x_exact(time%t)
      xI_err=xI/xI_ex-1.0_WP
      call fs%get_cell_velocity()
      uL=probe(fs%UVW,amr%xhi-0.5_WP*amr%dx(amr%clvl()))
      uL_ex=u_exact(time%t)
      PI=probe(fs%P,xI)
      Qw_ex=Qwall_exact(time%t)
   end subroutine get_stefan

   !> Initialization of problem solver
   subroutine simulation_init
      use param,    only: param_read
      use messager, only: die
      implicit none

      ! Determine case name from the resolution and an optional run label
      determine_case_name: block
         use string, only: itoa
         character(len=str_medium) :: run_label
         integer :: nx
         call param_read('Base nx',nx)
         call param_read('Run label',run_label,default='')
         case_name='stefan_nx'//trim(itoa(nx))
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: wall at x=0; cubic cells in y and z
      create_amrgrid: block
         real(WP) :: Lx
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         call param_read('Domain length',Lx)
         if (amr%maxlvl.ne.0) call die('[simulation_init] Single level only (Max level : 0)')
         amr%xlo=0.0_WP; amr%xhi=Lx
         amr%ylo=-0.5_WP*Lx*real(amr%ny,WP)/real(amr%nx,WP); amr%yhi=-amr%ylo
         amr%zlo=-0.5_WP*Lx*real(amr%nz,WP)/real(amr%nx,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.true.; amr%zper=.true.
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS and transport parameters (SI units)
      init_eos: block
         real(WP) :: GammaL,PinfL,bL,CvL,qL,qpL
         real(WP) :: GammaV,CvV,qV,qpV
         real(WP) :: GammaA,CvA
         ! Liquid (stiffened gas through NASG with b=0)
         call param_read('Liquid gamma',GammaL)
         call param_read('Liquid pinf',PinfL)
         call param_read('Liquid covolume',bL,default=0.0_WP)
         call param_read('Liquid cv',CvL)
         call param_read('Liquid q',qL)
         call param_read('Liquid qp',qpL)
         ! Vapor (ideal gas, transported species 1)
         call param_read('Vapor gamma',GammaV)
         call param_read('Vapor cv',CvV)
         call param_read('Vapor q',qV)
         call param_read('Vapor qp',qpV)
         ! Air (ideal gas, zero-mass carrier species 2)
         call param_read('Air gamma',GammaA)
         call param_read('Air cv',CvA)
         call gas%initialize(gamma=[GammaV,GammaA],cv=[CvV,CvA],q=[qV,0.0_WP],qp=[qpV,0.0_WP],species_names=['vapor','air  '],name='gas')
         call liquid%initialize(gamma=GammaL,pinf=PinfL,b=bL,cv=CvL,q=qL,qp=qpL,name='liquid')
         ! Max-ent pTg requires the unclamped NASG liquid
         liquid%brhomax=1.0_WP
         ! Conductivities
         call param_read('Liquid thermal conductivity',kL,default=0.0_WP)
         call param_read('Gas thermal conductivity',kG)
         call liquid%print(); call gas%print()
      end block init_eos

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

      ! Initialize time tracker: the run starts at the time t0 of the initial vapor thickness (set below)
      initialize_timetracker: block
         time=timetracker(amRoot=amr%amRoot)
         call param_read('Max time',time%tmax)
         call param_read('Max dt',time%dtmax)
         time%dt=time%dtmax
         call param_read('Max CFL',time%cflmax)
         call param_read('Subiterations',time%itmax,default=3)
         if (time%itmax.lt.1) call die('Require at least one sub-iteration')
         if (restarted) then
            call io%get_scalar('dt',time%dt)
            time%t=restart_time
            time%n=restart_step
         end if
      end block initialize_timetracker

      ! Initialize staggered compressible multiphase solver
      create_solver: block
         use amrex_amr_module,     only: amrex_bc_reflect_even,amrex_bc_reflect_odd,amrex_bc_foextrap,amrex_bc_ext_dir
         use amrmpcomp_class,      only: BC_REFLECT,BC_LIQ
         use relax_igmix_sg_class, only: Prelax
         ! Assign materials
         fs%liq=>liquid; fs%gas=>gas
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         fs%reset_vf=.false.
         ! Create flow solver
         call fs%initialize(amr=amr,name=trim(case_name))
         fs%sigma=0.0_WP
         call param_read('Sliver fraction',fs%sliver_frac,default=fs%sliver_frac)
         ! Relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         ! Mechanical relaxation only: the faces of the interfacial cells and the heat and mass transfer belong to the coupled step
         if (amr%ny.lt.2) call die('[simulation_init] The coupled step requires Base ny > 1')
         fs%conduct_band=.true.
         fs%relax_whole_cell=.true.
         relax_model%model=Prelax
         relax_model%R_T=0.0_WP; relax_model%R_C=0.0_WP; relax_model%tau_T=-1.0_WP; relax_model%tauC=-1.0_WP
         ! The kinetic resistance of the plane scales with (2-eps)/(2*eps): eps -> 2 is the limit of the Stefan solution, interface at Tsat
         call param_read('Accommodation coefficient',relax_model%accom,default=1.0_WP)
         if (relax_model%accom.le.0.0_WP.or.relax_model%accom.ge.2.0_WP) call die('[simulation_init] Accommodation coefficient must be in (0,2)')
         call param_read('Coupled sub-steps',relax_model%N_sub,default=1)
         if (relax_model%N_sub.lt.1) call die('[simulation_init] Coupled sub-steps must be at least 1')
         call param_read('Lewis number',Le,default=1.0_WP)
         if (Le.le.0.0_WP) call die('[simulation_init] Lewis number must be positive')
         ! Nucleation thresholds: the case must not nucleate
         call param_read('Cavitation pressure threshold',relax_model%p_cav)
         call param_read('Condensation temperature tolerance',relax_model%Tctol)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         ! Initial conditions
         fs%user_init=>stefan_init
         ! Wall at x-low (Q mirrored, U odd); open end at x-high (saturated liquid at psat in the ghosts, zero-gradient velocity)
         fs%lo_bc(1)=BC_REFLECT; fs%hi_bc(1)=BC_LIQ
         fs%Q%lo_bc(1,:)=amrex_bc_reflect_even; fs%Q%hi_bc(1,:)=amrex_bc_ext_dir
         fs%U%lo_bc(1,:)=amrex_bc_reflect_odd;  fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%lo_bc(1,:)=amrex_bc_reflect_even; fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(1,:)=amrex_bc_reflect_even; fs%W%hi_bc(1,:)=amrex_bc_foextrap
         fs%user_bc=>stefan_bc
      end block create_solver

      ! Saturation state from the relaxation model, Stefan solution from the EOS at saturation
      init_stefan: block
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         real(WP) :: dTw,delta0,a,b
         logical :: conv
         integer :: it
         call param_read('Saturation temperature',Tsat)
         call param_read('Wall superheat',dTw)
         call param_read('Initial vapor thickness',delta0)
         if (delta0.le.0.0_WP) call die('[simulation_init] Initial vapor thickness must be positive')
         Twall=Tsat+dTw
         call relax_model%get_psat(Tsat,psat,conv)
         if (.not.conv) call die('[simulation_init] No saturation pressure at Tsat')
         rhoL0=liquid%get_rho_from_p_T(p=psat,T=Tsat,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=psat,rho=rhoL0,y=[1.0_WP])
         rhoV0=gas%get_rho_from_p_T(p=psat,T=Tsat,y=[1.0_WP,0.0_WP])
         cpV=gas%cp(1)
         hlg=gas%get_h_from_p_T(p=psat,T=Tsat,y=[1.0_WP,0.0_WP])-liquid%get_h_from_p_T(p=psat,T=Tsat,y=[1.0_WP])
         alphaV=kG/(rhoV0*cpV)
         ! lambda*exp(lambda^2)*erf(lambda)=St/sqrt(pi), St=cp_v*dTw/hlg (bisection)
         a=0.0_WP; b=2.0_WP
         do it=1,200
            lambda=0.5_WP*(a+b)
            if (lambda*exp(lambda**2)*erf(lambda).gt.cpV*dTw/(hlg*sqrt(acos(-1.0_WP)))) then; b=lambda; else; a=lambda; end if
         end do
         ! Wall reference at the first cell centre; the run starts when the vapor layer is delta0 thick
         xw=0.5_WP*amr%dx(amr%maxlvl)
         t0=(delta0/(2.0_WP*lambda))**2/alphaV
         if (.not.restarted) time%t=t0
         write(message,'("[Stefan] Tsat=",es12.5," psat=",es12.5," Twall=",es12.5," rhoL=",es12.5," rhoV=",es12.5)') Tsat,psat,Twall,rhoL0,rhoV0; call log(message)
         write(message,'("[Stefan] cpV=",es12.5," hlg=",es12.5," alphaV=",es12.5," St=",es12.5," lambda=",es12.5)') cpV,hlg,alphaV,cpV*dTw/hlg,lambda; call log(message)
         write(message,'("[Stefan] t0=",es12.5," xI(t0)=",es12.5," uL(t0)=",es12.5," xI(tmax)=",es12.5)') t0,x_exact(t0),u_exact(t0),x_exact(time%tmax); call log(message)
         if (x_exact(time%tmax).gt.amr%xhi-amr%dx(amr%maxlvl)) call die('[simulation_init] The interface leaves the domain before Max time')
      end block init_stefan

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
         call Qprev%initialize   (amr,name='Qprev'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call Qprev%register()
         call rhoUprev%initialize(amr,name='rhoUprev',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call rhoUprev%register()
         call Umag%initialize(amr,name='Umag',ncomp=1,ng=0,interp=interp_none); call Umag%register()
         call Mach%initialize(amr,name='Mach',ncomp=1,ng=0,interp=interp_none); call Mach%register()
         call R_T%initialize(amr,name='R_T',ncomp=1,ng=0,interp=interp_none); call R_T%register()
         call RA%initialize (amr,name='RA' ,ncomp=4,ng=0,interp=interp_none); call RA%register()
      end block create_workspace

      ! Initialize grid (single level)
      init_grid: block
         amr%lb_strat=1
         if (restarted) then
            ! Restore grid and solver state from checkpoint
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            call fs%build_plic(time%t)
         else
            call amr%init_from_scratch(time=time%t)
            call fs%get_total_energy(time=time%t)
            call fs%build_plic(time%t)
         end if
         call get_viscosities()
         ! Compute Umag and Mach number
         call fs%get_cell_velocity()
         call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
         call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
      end block init_grid

      ! Initialize checkpoint save event
      init_checkpoint: block
         ! Create checkpoint save event
         save_evt=event(time=time,name='Checkpoint')
         call param_read('Checkpoint period',save_evt%tper,default=-1.0_WP)
         ! Let solver self-register for checkpointing
         call fs%register_checkpoint(io)
         ! Add dt to checkpoint save
         call io%add_scalar(name='dt',value=time%dt)
         ! Add the initial total energy so the energy drift stays relative to the start across restarts
         call io%add_scalar(name='Etot0',value=Etot0)
         ! Add the sums accumulated since the start
         call io%add_scalar(name='Qw',value=Qw)
         call io%add_scalar(name='ms_acc',value=ms_acc)
         call io%add_scalar(name='nfail',value=nfail)
         call io%add_scalar(name='nheld',value=nheld)
         call io%add_scalar(name='nevap',value=nevap)
         call io%add_scalar(name='ncond',value=ncond)
      end block init_checkpoint

      ! Initialize visualization
      create_viz: block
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
         call viz%add_surfmesh(fs%smesh,'plic')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         ! Write initial state (t0 is not a multiple of the output period)
         if (.not.restarted.or.viz_evt%occurs()) call viz%write(time=time%t)
      end block create_viz

      ! Create monitors
      create_monitors: block
         logical :: app
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4)
         ! Reference total energy and sums since the start, restored from the checkpoint on restart
         Etot0=Etot; Qw=0.0_WP
         if (restarted) then
            call io%get_scalar('Etot0',Etot0)
            call io%get_scalar('Qw',Qw)
            call io%get_scalar('ms_acc',ms_acc)
            call io%get_scalar('nfail',nfail)
            call io%get_scalar('nheld',nheld)
            call io%get_scalar('nevap',nevap)
            call io%get_scalar('ncond',ncond)
         end if
         dEtot=(Etot-Etot0)/Etot0
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call get_stefan()
         ! Simulation monitor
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
         ! Stefan monitor: simulated and exact values
         app=restart_monitor(trim(case_name)//'_interface')
         sfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_interface',restart=app)
         call sfile%add_column(time%n,'Timestep number')
         call sfile%add_column(time%t,'Time')
         call sfile%add_column(xI,'xI')
         call sfile%add_column(xI_ex,'xI exact')
         call sfile%add_column(xI_err,'xI/xI_ex-1')
         call sfile%add_column(uL,'uL')
         call sfile%add_column(uL_ex,'uL exact')
         call sfile%add_column(PI,'P interface')
         call sfile%add_column(Qw,'Wall heat')
         call sfile%add_column(Qw_ex,'Wall heat exact')
         call sfile%add_column(nmix,'Mixed cells')
         if (.not.app) call sfile%write()
         ! CFL monitor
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
         ! Conservation monitor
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
         ! Grid monitor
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
         ! Timing monitor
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
         ! Sub-iteration convergence monitor
         cvgQ=0.0_WP; cvgU=0.0_WP
         app=restart_monitor(trim(case_name)//'_convergence')
         cvgfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_convergence',restart=app)
         call cvgfile%add_column(time%n,'Timestep number')
         call cvgfile%add_column(time%it,'Iteration')
         call cvgfile%add_column(time%t,'Time')
         call cvgfile%add_column(cvgQ,'dQ/Q')
         call cvgfile%add_column(cvgU,'drhoU/rhoU')
         ! Mass step monitor: last sub-iteration of each step, counts accumulated over the steps
         app=restart_monitor(trim(case_name)//'_massstep')
         msfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_massstep',restart=app)
         call msfile%add_column(time%n,'Timestep number')
         call msfile%add_column(time%t,'Time')
         call msfile%add_column(ms(1),'Evap mass')
         call msfile%add_column(ms_acc,'Evap total')
         call msfile%add_column(nfail,'Failed total')
         call msfile%add_column(nheld,'Held total')
         call msfile%add_column(nevap,'Evap cells total')
         call msfile%add_column(ncond,'Cond cells total')
         call msfile%add_column(ms(5),'Mass residual')
         call msfile%add_column(ms(6),'Vapor residual')
         call msfile%add_column(hs(3),'Energy residual')
         if (.not.app) call msfile%write()
      end block create_monitors

   end subroutine simulation_init

   !> Perform an NGA2 simulation
   subroutine simulation_run
      implicit none

      do while (.not.time%done())

         ! Increment time
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         call time%increment()

         ! Remember old state
         call fs%store_old()

         ! ======================= Iterative midpoint sub-iterations =======================
         do while (time%it.le.time%itmax)

            ! Midpoint state
            call fs%prepare_midpoint()

            ! RHS at the midpoint
            call fs%get_dQdt(dQdt=dQdt,drhoUdt=drhoUdt,drhoVdt=drhoVdt,drhoWdt=drhoWdt,dt=time%dt,time=time%t)

            ! Update conserved variables from the old state
            call Qprev%copy(src=fs%Q); call rhoUprev%copy(src=fs%rhoU)
            call fs%Q%lincomb   (a=1.0_WP,src1=fs%Qold   ,b=time%dt,src2=dQdt)
            call fs%rhoU%lincomb(a=1.0_WP,src1=fs%rhoUold,b=time%dt,src2=drhoUdt)
            call fs%rhoV%lincomb(a=1.0_WP,src1=fs%rhoVold,b=time%dt,src2=drhoVdt)
            call fs%rhoW%lincomb(a=1.0_WP,src1=fs%rhoWold,b=time%dt,src2=drhoWdt)
            call fs%Q%average_down(); call fs%Q%fill(time=time%t)

            ! Phasic total energies of the new iterate
            call fs%get_energy(dt=time%dt,time=time%t)

            ! Rebuild PLIC of the new iterate
            call fs%build_plic(time=time%t)

            ! Mechanical relaxation and the coupled heat and mass step
            call apply_mass_step()

            ! Primitive variables, then the wall temperature of the first cell and the primitive variables again
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            call hold_wall_temperature()
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            time%it=time%it+1

         end do
         ! =================================================================================

         ! Wall heat of the step: the last sub-iteration's reset is the one kept
         Qw=Qw+dEw
         ms_acc=ms_acc+ms(1); nfail=nfail+hs(4)
         nevap=nevap+ms(2); ncond=ncond+ms(3); nheld=nheld+ms(4)

         ! Stop on nonfinite or negative state
         call check_state()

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

         ! Monitoring
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=(Etot-Etot0)/Etot0
         call get_stefan()
         call mfile%write()
         call sfile%write()
         call consfile%write()
         call cflfile%write()
         call tfile%write()
         call msfile%write()

      end do

      ! Save the final checkpoint
      save_final_checkpoint: block
         use string, only: rtoa
         call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
      end block save_final_checkpoint

   end subroutine simulation_run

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
      call time%finalize()
      call amr%finalize()
      call fs%finalize()
      call dQdt%finalize(); call drhoUdt%finalize(); call drhoVdt%finalize(); call drhoWdt%finalize()
      call Qprev%finalize(); call rhoUprev%finalize()
      call Umag%finalize()
      call Mach%finalize()
      call R_T%finalize(); call RA%finalize()
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      ! Finalize checkpoint
      call save_evt%finalize()
      call io%finalize()
      ! Finalize monitoring
      call mfile%finalize()
      call sfile%finalize()
      call msfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
      call tfile%finalize()
      call cvgfile%finalize()
   end subroutine simulation_final

end module simulation
