!> Water cavitation tube (Pelanti 2022, Sec. 8.2.1), staggered solver, starting from pure liquid: nucleation creates the vapor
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
   implicit none
   private

   public :: simulation_init,simulation_run,simulation_final

   !> AMR grid
   type(amrgrid), target :: amr

   !> Timetracker and staggered compressible multiphase solver
   type(timetracker) :: time
   type(amrmpcompstag), target :: fs
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt

   !> Previous sub-iterate, for the convergence monitor
   type(amrdata) :: Qprev,rhoUprev

   !> Phasic chemical potentials (Pelanti 2022 Fig. 5): liquid g_l(p_l,T_l), vapor g_v(p_v,T_g)
   type(amrdata) :: GL,GG

   !> Visualization
   type(event) :: viz_evt
   type(amrviz) :: viz

   ! Regrid parameters
   type(event) :: regrid_evt

   ! Restart parameters
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical :: restarted
   real(WP) :: restart_time
   integer  :: restart_step

   !> Simulation monitoring
   type(monitor) :: mfile,consfile,cflfile,gridfile,tfile,cvgfile,probefile

   !> Sub-iteration convergence: max over components of |X^{k+1}-X^k|/|X^{k+1}| (L-infinity)
   real(WP) :: cvgQ,cvgU

   !> Mixture total energy, the sum of the phasic total energies
   real(WP) :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP
   !> Mass and energy errors with the outflow of the unperturbed initial state through both ends added back
   real(WP) :: Mtot0=0.0_WP,Merr=0.0_WP,Eerr=0.0_WP,t_start=0.0_WP

   !> Probes: pressure and temperatures in the cell right of x0, gas length and vapor mass per area, mixed and gas cells
   real(WP) :: Pc,TLc,TGc,Lgas,Lvap,nmix,ngas

   !> Near-end liquid fold: after each relaxation, gas within wall_band finest cells of a non-periodic end is folded into the liquid
   logical  :: wall_fold=.false.
   integer  :: wall_band=0
   real(WP), dimension(2) :: wfold_acc=0.0_WP   !< this rank's cumulative folded cells / gas mass
   real(WP) :: wfold_n=0.0_WP,wfold_m=0.0_WP    !< all-rank totals for the conservation monitor

   !> Non-reflecting ends: end-face velocity from the outgoing characteristic of the initial liquid, U_b=+-[u0+(P_end-p0)/(rho0*c0)]
   logical  :: nonrefl_ends=.false.
   real(WP) :: Z0=0.0_WP                  !< Acoustic impedance rho0*c0 of the initial liquid
   real(WP), dimension(2) :: Pend=0.0_WP  !< Mean pressure of the low and high end cells (finest level holding them)

   !> Materials
   type(nasg),  target :: liquid
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name

   !> Flow parameters
   real(WP) :: p0,T0,rho0,e0          !< Initial liquid pressure, temperature, density and specific internal energy
   real(WP) :: u0,x0                  !< Expansion velocity magnitude and location of the velocity jump (a cell face)
   real(WP) :: wramp                  !< Width in finest-level cells of the tanh velocity ramp around x0 (0: sharp jump)
   real(WP) :: Wref                   !< Width of the window around x0 kept at the finest level

   !> Transport properties (constant) and subgrid models
   real(WP) :: muL,muG                !< Dynamic viscosities
   real(WP) :: kL,kG                  !< Thermal conductivities
   real(WP) :: Cartif                 !< Artificial bulk viscosity coefficient (0: off)
   real(WP) :: Cvisc                  !< Artificial shear-to-bulk viscosity ratio
   real(WP) :: max_visc_cfl           !< Viscous CFL clipping of the artificial viscosity

contains

   !> Compute viscosities and heat diffusivities: constant phasic values, harmonic VF blend for viscosity
   subroutine get_viscosities()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pVisc,pBeta,pDiffL,pDiffG
      real(WP), parameter :: myeps=1.0e-15_WP
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            pVisc=>fs%visc%mf(lvl)%dataptr(mfi)
            pBeta=>fs%beta%mf(lvl)%dataptr(mfi)
            pDiffL=>fs%diffL%mf(lvl)%dataptr(mfi)
            pDiffG=>fs%diffG%mf(lvl)%dataptr(mfi)
            bx=mfi%growntilebox(min(fs%visc%ng,fs%beta%ng,fs%diffL%ng,fs%diffG%ng))
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pVisc(i,j,k,1)=1.0_WP/(pVF(i,j,k,1)/max(muL,myeps)+(1.0_WP-pVF(i,j,k,1))/max(muG,myeps))
               pBeta(i,j,k,1)=0.0_WP
               pDiffL(i,j,k,1)=kL
               pDiffG(i,j,k,1)=kG
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_viscosities

   !> User init callback: pure liquid at (p0,T0) everywhere (internal energies; total energies set after init), face velocity -u0|0|+u0 around x0
   subroutine cavtube_init(solver,lvl,time,ba,dm)
      use amrex_amr_module, only: amrex_boxarray,amrex_distromap,amrex_mfiter,amrex_box
      use amrex_amr_module, only: amrex_mfiter_build,amrex_mfiter_destroy
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU
      real(WP) :: dx,dy,dz,x_f
      integer :: i,j,k
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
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
            pVF(i,j,k,1)=1.0_WP
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=[solver%amr%xlo+(real(i,WP)+0.5_WP)*dx,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy,solver%amr%zlo+(real(k,WP)+0.5_WP)*dz]
               pCG(i,j,k,:)=pCL(i,j,k,:)
            end if
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=rho0
            pQ(i,j,k,3)=rho0*e0
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! x-face velocity, ghosts included: zero on the face at x0, -u0 left and +u0 right of it; V and W are zero (on_init)
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            x_f=solver%amr%xlo+real(i,WP)*dx
            pU(i,j,k,1)=0.0_WP
            if (wramp.gt.0.0_WP) then
               pU(i,j,k,1)=u0*tanh((x_f-x0)/(wramp*solver%amr%dx(solver%amr%maxlvl)))
            else if (abs(x_f-x0).gt.0.5_WP*dx) then
               pU(i,j,k,1)=sign(u0,x_f-x0)
            end if
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine cavtube_init

   !> PLIC normal of a nucleated cell: along x, gas on the side facing x0
   function cavtube_seed_normal(xyz) result(n)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), dimension(3) :: n
      n=[sign(1.0_WP,x0-xyz(1)),0.0_WP,0.0_WP]
   end function cavtube_seed_normal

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
      i=floor((x-amr%xlo)/amr%dx(lvl))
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

   !> Probes next to x0, gas length (gas volume per cross section), vapor mass per area, mixed and pure-gas cells of the finest level
   subroutine get_probes()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use amrmpcompstag_class, only: VFlo,VFhi
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,         only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
      real(WP) :: dxf,area,buf(2)
      integer :: lvl,i,j,k,ierr
      lvl=amr%clvl()
      dxf=amr%dx(lvl)
      Pc=probe(fs%P,x0+0.5_WP*dxf)
      TLc=probe(fs%TL,x0+0.5_WP*dxf)
      TGc=probe(fs%TG,x0+0.5_WP*dxf)
      area=(amr%yhi-amr%ylo)*(amr%zhi-amr%zlo)
      Lgas=(amr%vol-fs%VFint)/area
      Lvap=fs%Qint(fs%Yg_lo)/area
      buf=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         bx=mfi%tilebox(); pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).ge.VFlo.and.pVF(i,j,k,1).le.VFhi) buf(1)=buf(1)+1.0_WP
            if (pVF(i,j,k,1).lt.VFlo) buf(2)=buf(2)+1.0_WP
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,buf,2,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      nmix=buf(1); ngas=buf(2)
   end subroutine get_probes

   !> Chemical potentials for output: g_l(PL,TL) where liquid exists, g_v(x_v*PG,TG) of pure vapor where gas exists, 0 elsewhere
   subroutine get_chemical_potentials()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use amrmpcompstag_class, only: VFlo,VFhi
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPL,pTL,pPG,pTG,pYg,pGL,pGG
      real(WP) :: Yv
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            pPL=>fs%PL%mf(lvl)%dataptr(mfi); pTL=>fs%TL%mf(lvl)%dataptr(mfi)
            pPG=>fs%PG%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi)
            pYg=>fs%Yg%mf(lvl)%dataptr(mfi)
            pGL=>GL%mf(lvl)%dataptr(mfi); pGG=>GG%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pGL(i,j,k,1)=0.0_WP; pGG(i,j,k,1)=0.0_WP
               if (pVF(i,j,k,1).ge.VFlo.and.pTL(i,j,k,1).gt.0.0_WP) pGL(i,j,k,1)=liquid%get_g_from_p_T(p=pPL(i,j,k,1),T=pTL(i,j,k,1),y=[1.0_WP])
               if (pVF(i,j,k,1).le.VFhi.and.pTG(i,j,k,1).gt.0.0_WP) then
                  Yv=min(max(pYg(i,j,k,1),0.0_WP),1.0_WP)
                  if (Yv.gt.0.0_WP) pGG(i,j,k,1)=gas%get_g_from_p_T(p=relax_model%get_xv(Yv)*pPG(i,j,k,1),T=pTG(i,j,k,1),y=[1.0_WP,0.0_WP])
               end if
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_chemical_potentials

   !> Tagger: the window around x0, every cell holding gas, and liquid eligible for nucleation (p_l<=p_cav, p_vsat(p_l,T_l)>p_l)
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,       only: c_ptr,c_char
      use amrex_amr_module,    only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,       only: SETtag
      use amrmpcompstag_class, only: VFhi
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPL,pTL
      real(WP) :: dx,xc
      integer :: i,j,k
      dx=solver%amr%dx(lvl)
      tags=tags_ptr
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         tagarr=>tags%dataPtr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         pPL=>solver%PL%mf(lvl)%dataptr(mfi)
         pTL=>solver%TL%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            xc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx
            if (abs(xc-x0).lt.0.5_WP*Wref) tagarr(i,j,k,1)=SETtag
            if (pVF(i,j,k,1).le.VFhi) tagarr(i,j,k,1)=SETtag
            if (pTL(i,j,k,1).gt.0.0_WP.and.pPL(i,j,k,1).le.relax_model%p_cav) then
               if (relax_model%get_pvsat(pPL(i,j,k,1),pTL(i,j,k,1)).gt.pPL(i,j,k,1)) tagarr(i,j,k,1)=SETtag
            end if
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine my_tagger

   !> Initialization of problem solver
   subroutine simulation_init
      use param,    only: param_read
      use messager, only: die
      implicit none

      ! Determine case name from relaxation type and an optional run label
      determine_case_name: block
         character(len=str_medium) :: run_label
         call param_read('Relaxation type',relaxation_type)
         call param_read('Run label',run_label,default='')
         case_name='cavtube_stag_relax_'//trim(relaxation_type)
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: tube along x; a single-cell y or z direction is one finest cell thick
      create_amrgrid: block
         real(WP) :: Lx
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         call param_read('Domain length',Lx)
         amr%xlo=0.0_WP; amr%xhi=Lx
         amr%ylo=-0.5_WP*Lx/real(amr%nx*2**amr%maxlvl,WP); amr%yhi=-amr%ylo
         amr%zlo=-0.5_WP*Lx/real(amr%nx*2**amr%maxlvl,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.true.; amr%zper=.true.
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS and flow parameters (SI units)
      init_eos_and_flow: block
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         real(WP) :: GammaL,PinfL,bL,CvL,qL,qpL
         real(WP) :: GammaV,CvV,qV,qpV
         real(WP) :: GammaA,CvA,nface
         ! Liquid (NASG)
         call param_read('Liquid gamma',GammaL)
         call param_read('Liquid pinf',PinfL)
         call param_read('Liquid covolume',bL)
         call param_read('Liquid cv',CvL)
         call param_read('Liquid q',qL)
         call param_read('Liquid qp',qpL)
         ! Vapor (ideal gas, transported species 1)
         call param_read('Vapor gamma',GammaV)
         call param_read('Vapor cv',CvV)
         call param_read('Vapor q',qV)
         call param_read('Vapor qp',qpV)
         ! Air (ideal gas, carrier species 2)
         call param_read('Air gamma',GammaA)
         call param_read('Air cv',CvA)
         call gas%initialize(gamma=[GammaV,GammaA],cv=[CvV,CvA],q=[qV,0.0_WP],qp=[qpV,0.0_WP],species_names=['vapor','air  '],name='gas')
         call liquid%initialize(gamma=GammaL,pinf=PinfL,b=bL,cv=CvL,q=qL,qp=qpL,name='water')
         ! Max-ent pTg requires the unclamped NASG liquid
         liquid%brhomax=1.0_WP
         ! Initial liquid state and expansion
         call param_read('Initial pressure',p0)
         call param_read('Initial temperature',T0)
         call param_read('Expansion velocity',u0)
         call param_read('Expansion location',x0)
         call param_read('Velocity ramp width',wramp,default=0.0_WP)
         nface=(x0-amr%xlo)/amr%dx(amr%maxlvl)
         if (abs(nface-real(nint(nface),WP)).gt.1.0e-6_WP) call die('[simulation_init] Expansion location must be a face of the finest level')
         rho0=liquid%get_rho_from_p_T(p=p0,T=T0,y=[1.0_WP])
         e0=liquid%get_e_from_p_rho(p=p0,rho=rho0,y=[1.0_WP])
         ! Transport properties and subgrid models
         call param_read('Liquid viscosity',muL,default=0.0_WP)
         call param_read('Gas viscosity',muG,default=0.0_WP)
         call param_read('Liquid thermal conductivity',kL,default=0.0_WP)
         call param_read('Gas thermal conductivity',kG,default=0.0_WP)
         call param_read('Artificial bulk viscosity coefficient',Cartif,default=0.0_WP)
         call param_read('Artificial viscosity coefficient',Cvisc,default=0.0_WP)
         call param_read('Max viscous CFL',max_visc_cfl,default=0.5_WP)
         ! Log the state and the linear-acoustic tension without cavitation
         write(message,'("[Liquid] p0=",es12.5," T0=",es12.5," rho0=",es12.5," c0=",es12.5)') p0,T0,rho0,liquid%get_c_from_p_rho(p=p0,rho=rho0,y=[1.0_WP]); call log(message)
         write(message,'("[Expansion] u0=",es12.5," x0=",es12.5," p0-rho*c*u0=",es12.5," ramp width (cells)=",es12.5)') u0,x0,p0-rho0*liquid%get_c_from_p_rho(p=p0,rho=rho0,y=[1.0_WP])*u0,wramp; call log(message)
         call liquid%print(); call gas%print()
      end block init_eos_and_flow

      ! Handle restart/saves here
      handle_restart: block
         call io%initialize(amr=amr,nfiles=1)
         call param_read('Restart from',restart_dir,default='')
         restarted=(len_trim(restart_dir).gt.0)
         if (restarted) restart_dir='restart/'//trim(case_name)//'/'//trim(adjustl(restart_dir))
         if (restarted) call io%read_header(dirname=trim(restart_dir),time=restart_time,step=restart_step)
      end block handle_restart

      ! Initialize time tracker
      initialize_timetracker: block
         time=timetracker(amRoot=amr%amRoot)
         call param_read('Max time',time%tmax)
         call param_read('Max dt',time%dtmax)
         time%dt=time%dtmax
         call param_read('Max CFL',time%cflmax)
         ! Iterative midpoint sub-iterations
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
         use amrex_amr_module,     only: amrex_bc_foextrap,amrex_bc_ext_dir
         use amrmpcompstag_class,  only: BC_LIQ
         use messager,             only: log
         use string,               only: str_long
         use relax_igmix_sg_class, only: Prelax,PTrelax,PTgrelax
         use relax_igmix_max_ent_finite_class, only: restore_faster_eq,energy_split
         character(len=str_long) :: message
         character(len=str_medium) :: closure_name
         real(WP) :: psat0,Tsat0
         logical :: conv
         integer :: it
         ! Assign materials
         fs%liq=>liquid; fs%gas=>gas
         ! Band momentum flux: CTU below the staggered phase fraction CTU alpha, MC elsewhere
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         ! Relaxation and build_plic keep the transported VF
         fs%reset_vf=.false.
         ! Create flow solver
         call fs%initialize(amr=amr,name=trim(case_name))
         fs%sigma=0.0_WP
         ! Gas fraction below which the sliver step resets the gas energy (0: off)
         call param_read('Sliver fraction',fs%sliver_frac,default=fs%sliver_frac)
         ! Every cell relaxes whole (no split-remix, near-pure mixed cells included)
         call param_read('Whole-cell relaxation',fs%relax_whole_cell,default=.false.)
         ! Bulk face internal energy: WENO of the midpoint cell rhoe instead of the EOS at the WENO density and pressure
         call param_read('Interpolate phasic rhoe',fs%interp_rhoe,default=.false.)
         ! Split-remix only: cells with abs(VF-0.5)<VFrb relax whole
         call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
         ! Nucleated cells get their PLIC normal along x with the gas facing x0 instead of a random normal
         seed_normal: block
            logical :: seed_toward_x0
            call param_read('Seed normal toward expansion',seed_toward_x0,default=.false.)
            if (seed_toward_x0) fs%user_seed_normal=>cavtube_seed_normal
            write(message,'("[Nucleation] seed normal toward x0=",l1)') seed_toward_x0; call log(message)
         end block seed_normal
         write(message,'("[Relaxation] sliver_frac=",es12.5," whole-cell=",l1," interp_rhoe=",l1)') fs%sliver_frac,fs%relax_whole_cell,fs%interp_rhoe; call log(message)
         ! Initialize relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         select case (trim(relaxation_type))
         case ('p');   relax_model%model=Prelax
         case ('pT');  relax_model%model=PTrelax
         case ('pTg'); relax_model%model=PTgrelax
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
         ! Finite relaxation rates (Pelanti 2022: lambda, vartheta, nu); omitted = instantaneous
         call param_read('Mechanical relaxation rate',relax_model%MRR,default=huge(1.0_WP))
         call param_read('Thermal relaxation rate',relax_model%TRR,default=huge(1.0_WP))
         call param_read('Chemical relaxation rate',relax_model%CRR,default=huge(1.0_WP))
         ! Closure of a finite-rate step: Pelanti's mixture-energy closure (energy_split) or restore the faster equilibria
         call param_read('Finite-rate closure',closure_name,default='energy_split')
         select case (trim(closure_name))
         case ('energy_split');      relax_model%closure=energy_split
         case ('restore_faster_eq'); relax_model%closure=restore_faster_eq
         case default; call die('[simulation_init] Finite-rate closure must be energy_split or restore_faster_eq')
         end select
         write(message,'("[Relaxation rates] MRR=",es12.5," TRR=",es12.5," CRR=",es12.5," closure=",a)') relax_model%MRR,relax_model%TRR,relax_model%CRR,trim(closure_name)
         call log(message)
         ! Nucleation thresholds in SI: liquid pressure [Pa] below which cavitation seeds, superheat and condensation tolerances [K]
         if (trim(relaxation_type).eq.'pTg') then
            call param_read('Cavitation pressure threshold',relax_model%p_cav)
            call param_read('Cavitation superheat tolerance',relax_model%Tstol,default=0.0_WP)
            call param_read('Condensation temperature tolerance',relax_model%Tctol)
         end if
         ! Saturation reference of the EOS pair: psat at T0 and Tsat at p0 (pure vapor)
         call relax_model%get_psat(T0,psat0,conv)
         call relax_model%get_Tsat(p0,p0,T0,Tsat0,conv,it)
         write(message,'("[Saturation] psat(T0)=",es12.5," Tsat(p0)=",es12.5," p_cav=",es12.5)') psat0,Tsat0,relax_model%p_cav; call log(message)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         ! Set relaxation model for the flow solver
         fs%relax=>relax_model
         ! Near-end liquid fold: cells within wall_band finest cells of an end are kept pure liquid
         call param_read('Wall liquid fold',wall_fold,default=.false.)
         call param_read('Wall liquid band',wall_band,default=4)
         write(message,'("[Wall fold] active=",l1," band=",i0)') wall_fold,wall_band; call log(message)
         ! Set initial conditions
         fs%user_init=>cavtube_init
         ! Transmissive (foextrap) liquid ends in x
         fs%lo_bc(1)=BC_LIQ; fs%hi_bc(1)=BC_LIQ
         fs%Q%lo_bc(1,:)=amrex_bc_foextrap; fs%Q%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%lo_bc(1,:)=amrex_bc_foextrap; fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%lo_bc(1,:)=amrex_bc_foextrap; fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(1,:)=amrex_bc_foextrap; fs%W%hi_bc(1,:)=amrex_bc_foextrap
         ! Non-reflecting ends: the end-face velocity is set by cavtube_bc from the end-cell pressure
         call param_read('Non-reflecting ends',nonrefl_ends,default=.false.)
         Z0=rho0*liquid%get_c_from_p_rho(p=p0,rho=rho0,y=[1.0_WP])
         Pend=p0
         if (nonrefl_ends) then
            fs%U%lo_bc(1,:)=amrex_bc_ext_dir; fs%U%hi_bc(1,:)=amrex_bc_ext_dir
            fs%user_bc=>cavtube_bc
         end if
         write(message,'("[Ends] non-reflecting=",l1," rho0*c0=",es12.5)') nonrefl_ends,Z0; call log(message)
      end block create_solver

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
         call Qprev%initialize   (amr,name='Qprev'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call Qprev%register()
         call rhoUprev%initialize(amr,name='rhoUprev',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call rhoUprev%register()
         call GL%initialize(amr,name='GL',ncomp=1,ng=0,interp=interp_none); call GL%register()
         call GG%initialize(amr,name='GG',ncomp=1,ng=0,interp=interp_none); call GG%register()
      end block create_workspace

      ! Initialize grid: the finest level covers the window around x0, the gas and the liquid eligible for nucleation
      init_grid: block
         amr%lb_strat=1
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         call param_read('Refined window width',Wref,default=1.0_WP)
         fs%user_tagging=>my_tagger
         if (restarted) then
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
         call get_end_pressure()
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)
         call fs%get_cell_velocity()
      end block init_grid

      ! Initialize checkpoint save event
      init_checkpoint: block
         save_evt=event(time=time,name='Checkpoint')
         call param_read('Checkpoint period',save_evt%tper,default=-1.0_WP)
         call fs%register_checkpoint(io)
         call io%add_scalar(name='dt',value=time%dt)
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
         call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_scalar(GL,1,'GL')
         call viz%add_scalar(GG,1,'GG')
         call viz%add_scalar(fs%beta,1,'beta')
         call viz%add_surfmesh(fs%smesh,'plic')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         if (viz_evt%occurs()) then
            call get_chemical_potentials()
            call viz%write(time=time%t)
         end if
      end block create_viz

      ! Create monitors
      create_monitors: block
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); Etot0=Etot; dEtot=0.0_WP
         Mtot0=fs%Qint(1)+fs%Qint(2); t_start=time%t; Merr=0.0_WP; Eerr=0.0_WP
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call get_probes()
         ! Create simulation monitor
         mfile=monitor(amRoot=amr%amRoot,name='simulation')
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%PLmin,'PLmin')
         call mfile%add_column(fs%PLmax,'PLmax')
         call mfile%add_column(fs%TLmin,'TLmin')
         call mfile%add_column(fs%TLmax,'TLmax')
         call mfile%add_column(fs%PGmin,'PGmin')
         call mfile%add_column(fs%PGmax,'PGmax')
         call mfile%add_column(fs%TGmin,'TGmin')
         call mfile%add_column(fs%TGmax,'TGmax')
         call mfile%add_column(fs%dPmax,'dPmax')
         call mfile%write()
         ! Create probe monitor
         probefile=monitor(amRoot=amr%amRoot,name='probes')
         call probefile%add_column(time%n,'Timestep number')
         call probefile%add_column(time%t,'Time')
         call probefile%add_column(Pc,'P center')
         call probefile%add_column(TLc,'TL center')
         call probefile%add_column(TGc,'TG center')
         call probefile%add_column(Lgas,'Gas length')
         call probefile%add_column(Lvap,'Vapor mass/area')
         call probefile%add_column(nmix,'Mixed cells')
         call probefile%add_column(ngas,'Gas cells')
         call probefile%write()
         ! Create CFL monitor
         cflfile=monitor(amRoot=amr%amRoot,name='cfl')
         call cflfile%add_column(time%n,'Timestep')
         call cflfile%add_column(time%t,'Time')
         call cflfile%add_column(time%dt,'dt')
         call cflfile%add_column(fs%CFLc_x,'CFLc_x')
         call cflfile%add_column(fs%CFLa_x,'CFLa_x')
         call cflfile%add_column(fs%CFLv_x,'CFLv_x')
         call cflfile%write()
         ! Create conservation monitor
         consfile=monitor(amRoot=amr%amRoot,name='conservation')
         call consfile%add_column(time%n,'Timestep number')
         call consfile%add_column(time%t,'Time')
         call consfile%add_column(fs%VFint,'VFint')
         call consfile%add_column(fs%Qint(1),'Liquid Mass')
         call consfile%add_column(fs%Qint(2),'Gas Mass')
         call consfile%add_column(fs%Qint(fs%Yg_lo),'Vapor Mass')
         call consfile%add_column(Etot,'Total energy')
         call consfile%add_column(dEtot,'Energy drift')
         call consfile%add_column(Merr,'Mass error')
         call consfile%add_column(Eerr,'Energy error')
         call consfile%add_column(fs%rhoUint,'U Momentum')
         call consfile%add_column(fs%rhoKint,'Kinetic energy')
         call consfile%add_column(fs%nvf_guard,'VF guard cells')
         call consfile%add_column(fs%nsliver,'Sliver cells')
         call consfile%add_column(fs%nrelax_fail,'Unrelaxed cells')
         call consfile%add_column(wfold_n,'WallFold n')
         call consfile%add_column(wfold_m,'WallFold dm')
         call consfile%write()
         ! Create grid monitor
         gridfile=monitor(amRoot=amr%amRoot,name='grid')
         call gridfile%add_column(time%n,'Timestep')
         call gridfile%add_column(time%t,'Time')
         call gridfile%add_column(amr%nlevels,'Nlvl')
         call gridfile%add_column(amr%nboxes,'Nbox')
         call gridfile%add_column(amr%ncells,'Ncell')
         call gridfile%add_column(amr%compression,'Compression')
         call gridfile%write()
         ! Create timing monitor
         tfile=monitor(amRoot=amr%amRoot,name='timing')
         call tfile%add_column(time%n,'Timestep')
         call tfile%add_column(time%t,'Time')
         call tfile%add_column(fs%wtmax_dQdt,'dQdt_max')
         call tfile%add_column(fs%wtmax_relax,'relax_max')
         call tfile%write()
         ! Create sub-iteration convergence monitor
         cvgQ=0.0_WP; cvgU=0.0_WP
         cvgfile=monitor(amRoot=amr%amRoot,name='convergence')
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

         ! Remember old state
         call fs%store_old()

         ! Transport coefficients from the start-of-step state
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)

         ! ======================= Iterative midpoint sub-iterations =======================
         do while (time%it.le.time%itmax)

            ! Midpoint state
            call fs%prepare_midpoint()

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
            call fs%apply_relax_splitremix(dt=time%dt,time=time%t)

            ! Near-end liquid fold
            call fold_wall_vapor(time%t)

            ! Get primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            ! End-cell pressures for the next end-face velocity fill
            call get_end_pressure()

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do
         ! =================================================================================

         ! Stop on nonfinite or negative state
         call check_state()

         ! Regrid if event triggers
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            ! Remade levels hold unset transport coefficients: recompute them before the next get_cfl
            call get_viscosities()
            if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)
            call gridfile%write()
         end if

         ! Visualization output
         if (viz_evt%occurs()) then
            call fs%get_cell_velocity()
            call get_chemical_potentials()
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
         call get_outflow_errors()
         call get_probes()
         call get_fold_census()
         call mfile%write()
         call probefile%write()
         call consfile%write()
         call cflfile%write()
         call tfile%write()

      end do

   end subroutine simulation_run

   !> Mass and energy errors: the ends see the initial state (p0,rho0,+-u0) until the rarefaction arrives, so the outflow is known
   subroutine get_outflow_errors()
      real(WP) :: area,tt
      area=(amr%yhi-amr%ylo)*(amr%zhi-amr%zlo)
      tt=time%t-t_start
      Merr=(fs%Qint(1)+fs%Qint(2)+2.0_WP*rho0*u0*area*tt-Mtot0)/Mtot0
      Eerr=(Etot+2.0_WP*u0*area*(rho0*(e0+0.5_WP*u0**2)+p0)*tt-Etot0)/Etot0
   end subroutine get_outflow_errors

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

   !> Fold all gas into the liquid for cells within wall_band finest cells of a non-periodic boundary (from examples/cavitation).
   !> Conserves mass and phasic total energy; momentum lives on faces and is untouched.
   subroutine fold_wall_vapor(t)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      implicit none
      real(WP), intent(in) :: t
      integer :: lvl,i,j,k,d
      integer, dimension(3) :: dlo,dhi,ind
      logical, dimension(3) :: per
      logical :: near
      real(WP) :: dx,dy,dz,dV
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pQ,pCL,pCG,pPLIC
      if (.not.wall_fold.or.wall_band.le.0) return
      ! Relaxation only runs once the finest level exists
      if (amr%clvl().lt.amr%maxlvl) return
      lvl=amr%maxlvl
      dx=amr%dx(lvl)
      dy=amr%dy(lvl)
      dz=amr%dz(lvl)
      dV=amr%cell_vol(lvl)
      dlo=amr%geom(lvl)%domain%lo
      dhi=amr%geom(lvl)%domain%hi
      per=[amr%xper,amr%yper,amr%zper]
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         pQ=>fs%Q%mf(lvl)%dataptr(mfi)
         pCL=>fs%CL%dataptr(mfi)
         pCG=>fs%CG%dataptr(mfi)
         pPLIC=>fs%PLIC%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            ! Only cells holding gas, with liquid to fold it into
            if (pVF(i,j,k,1).ge.1.0_WP.or.pQ(i,j,k,1).le.0.0_WP) cycle
            ! Within wall_band cells of a non-periodic boundary?
            ind=[i,j,k]
            near=.false.
            do d=1,3
               if (per(d)) cycle
               if (ind(d)-dlo(d).lt.wall_band.or.dhi(d)-ind(d).lt.wall_band) near=.true.
            end do
            if (.not.near) cycle
            ! Census
            wfold_acc(1)=wfold_acc(1)+1.0_WP
            wfold_acc(2)=wfold_acc(2)+pQ(i,j,k,2)*dV
            ! Fold gas mass and total energy into the liquid
            pQ(i,j,k,1)=pQ(i,j,k,1)+pQ(i,j,k,2)
            pQ(i,j,k,2)=0.0_WP
            pQ(i,j,k,3)=pQ(i,j,k,3)+pQ(i,j,k,4)
            pQ(i,j,k,4)=0.0_WP
            if (fs%gas%ns.gt.1) pQ(i,j,k,fs%Yg_lo:fs%Yg_hi)=0.0_WP
            ! Pure-liquid snap, same convention as the solver's relaxation
            pVF(i,j,k,1)=1.0_WP
            pCL(i,j,k,1:3)=[amr%xlo+(real(i,WP)+0.5_WP)*dx,amr%ylo+(real(j,WP)+0.5_WP)*dy,amr%zlo+(real(k,WP)+0.5_WP)*dz]
            pCG(i,j,k,1:3)=pCL(i,j,k,1:3)
            pPLIC(i,j,k,:)=[0.0_WP,0.0_WP,0.0_WP,+1.0e10_WP]
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      ! Sync and apply BC, as the relaxation does
      call fs%VF%average_down()
      call fs%fill(lvl=amr%maxlvl,time=t)
      call fs%Q%average_down()
      call fs%Q%fill(time=t)
   end subroutine fold_wall_vapor

   !> Mean pressure of the end cells in x, taken on the finest level that holds them
   subroutine get_end_pressure()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,  only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel, only: MPI_REAL_WP
      integer :: lvl,j,k,s,ierr
      integer, dimension(2) :: iend
      real(WP), dimension(4,0:amr%maxlvl) :: buf
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pP
      if (.not.nonrefl_ends) return
      ! Per level: sum of P and cell count at the low (1:2) and high (3:4) ends
      buf=0.0_WP
      do lvl=0,amr%clvl()
         iend=[amr%geom(lvl)%domain%lo(1),amr%geom(lvl)%domain%hi(1)]
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            bx=mfi%tilebox(); pP=>fs%P%mf(lvl)%dataptr(mfi)
            do s=1,2
               if (iend(s).lt.bx%lo(1).or.iend(s).gt.bx%hi(1)) cycle
               do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2)
                  buf(2*s-1,lvl)=buf(2*s-1,lvl)+pP(iend(s),j,k,1)
                  buf(2*s  ,lvl)=buf(2*s  ,lvl)+1.0_WP
               end do; end do
            end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,buf,size(buf),MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      ! Finest level holding each end
      do s=1,2
         do lvl=amr%clvl(),0,-1
            if (buf(2*s,lvl).gt.0.0_WP) then
               Pend(s)=buf(2*s-1,lvl)/buf(2*s,lvl)
               exit
            end if
         end do
      end do
   end subroutine get_end_pressure

   !> User BC: end-face velocity from the outgoing acoustic characteristic of the initial liquid (non-reflecting ends)
   subroutine cavtube_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      real(WP) :: Ub
      if (comp.ne.'U') return
      select case (face)
      case (1); Ub=-u0-(Pend(1)-p0)/Z0
      case (2); Ub=+u0+(Pend(2)-p0)/Z0
      case default; return
      end select
      p(bx%lo(1):bx%hi(1),bx%lo(2):bx%hi(2),bx%lo(3):bx%hi(3),1)=Ub
   end subroutine cavtube_bc

   !> All-rank totals of the near-end fold census
   subroutine get_fold_census()
      use mpi_f08,  only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel, only: MPI_REAL_WP
      real(WP), dimension(2) :: tmp
      integer :: ierr
      tmp=wfold_acc
      call MPI_ALLREDUCE(MPI_IN_PLACE,tmp,2,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      wfold_n=tmp(1)
      wfold_m=tmp(2)
   end subroutine get_fold_census

   !> Finalize the NGA2 simulation
   subroutine simulation_final
      implicit none
      call time%finalize()
      call amr%finalize()
      call regrid_evt%finalize()
      call fs%finalize()
      call dQdt%finalize(); call drhoUdt%finalize(); call drhoVdt%finalize(); call drhoWdt%finalize()
      call Qprev%finalize(); call rhoUprev%finalize()
      call GL%finalize(); call GG%finalize()
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call save_evt%finalize()
      call io%finalize()
      call mfile%finalize()
      call probefile%finalize()
      call cflfile%finalize()
      call gridfile%finalize()
      call consfile%finalize()
      call tfile%finalize()
      call cvgfile%finalize()
   end subroutine simulation_final

end module simulation
