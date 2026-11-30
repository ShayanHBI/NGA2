!> 2D water column hit by a decaying planar blast (Sembian, Liverts, Tillmark & Apazidis, Phys. Fluids 28, 056102, 2016), staggered solver, SI units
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
   use bubbly_liquid_class,    only: bubbly_liquid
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
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt,Umag,Mach,Schlieren
   type(amrdata) :: CRRloc,tauCloc    !< Local chemical rate and chemical relaxation time

   !> Visualization
   type(event)  :: viz_evt
   type(amrviz) :: viz

   ! Regrid parameters
   type(event) :: regrid_evt
   real(WP) :: Rho_tag                !< Mixture density laplacian error above which a cell is refined (shocks in the gas)

   ! Restart parameters
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical  :: restarted
   real(WP) :: restart_time
   integer  :: restart_step

   !> Simulation monitoring
   type(monitor) :: mfile,consfile,cflfile,gridfile,colfile

   !> Mixture total energy, the sum of the phasic total energies
   real(WP) :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP

   !> Materials
   type(nasg),  target :: liquid
   type(bubbly_liquid), target :: bliq   !< Liquid with the dispersed void of growth-limited relief
   logical :: bubbly=.false.
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name

   !> Column and initial state
   real(WP) :: Rc                     !< Column radius (centre at the origin, symmetry plane y=0)
   real(WP) :: T0                     !< Liquid temperature, that of the ambient gas
   real(WP) :: rhoL0,eL0              !< Initial liquid density and specific internal energy at p_amb+sigma/Rc and T0
   real(WP) :: Yv0                    !< Initial vapor mass fraction seeded into interfacial cells' gas phase
   real(WP) :: pL0,c0                 !< Initial liquid pressure and sound speed

   !> Optional right-going linear acoustic pulse in the liquid (verification): amplitude, Gaussian half-width, centre x, window radii/Rc
   real(WP) :: Apulse=0.0_WP,wpulse=1.0_WP,xpulse=0.0_WP,rwin(2)=[0.75_WP,0.95_WP]

   !> Blast table (1D solution of Sembian eq. 1): position and gas density, velocity, pressure
   real(WP), dimension(:), allocatable :: xb,rhob,ub,pb

   !> Transport properties (constant), surface tension and subgrid models
   real(WP) :: muL,muG                !< Dynamic viscosities
   real(WP) :: kL,kG                  !< Thermal conductivities
   real(WP) :: sigma                  !< Surface tension coefficient
   real(WP) :: Cartif                 !< Artificial bulk viscosity coefficient (0: off)
   real(WP) :: Cvisc                  !< Artificial shear-to-bulk viscosity ratio
   real(WP) :: max_visc_cfl           !< Viscous CFL clipping of the artificial viscosity

   !> Column diagnostics (finest level): bulk-liquid pressure minimum and location, and its running minimum over time
   real(WP) :: PLliq,xPLliq,yPLliq
   real(WP) :: PLrun=huge(1.0_WP),tPLrun=0.0_WP,xPLrun=0.0_WP,yPLrun=0.0_WP

contains

   !> Levelset of the column, positive in the liquid
   function column_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      G=Rc-sqrt(xyz(1)**2+xyz(2)**2)
   end function column_levelset

   !> Pressure perturbation of the liquid pulse: Gaussian in x times a cos^2 radial window from rwin(1)*Rc to rwin(2)*Rc
   function pulse_p(x,y) result(dp)
      real(WP), intent(in) :: x,y
      real(WP) :: dp,s
      s=min(max((sqrt(x**2+y**2)/Rc-rwin(1))/(rwin(2)-rwin(1)),0.0_WP),1.0_WP)
      dp=Apulse*exp(-((x-xpulse)/wpulse)**2)*cos(0.5_WP*acos(-1.0_WP)*s)**2
   end function pulse_p

   !> Blast state at x, linear in the table, clipped to its ends
   subroutine blast_state(x,rho,u,p)
      real(WP), intent(in)  :: x
      real(WP), intent(out) :: rho,u,p
      real(WP) :: w
      integer :: i,n
      n=size(xb)
      if (x.le.xb(1)) then
         rho=rhob(1); u=ub(1); p=pb(1); return
      end if
      if (x.ge.xb(n)) then
         rho=rhob(n); u=ub(n); p=pb(n); return
      end if
      ! Uniform table spacing
      i=min(max(1+int((x-xb(1))/(xb(2)-xb(1))),1),n-1)
      w=(x-xb(i))/(xb(i+1)-xb(i))
      rho=(1.0_WP-w)*rhob(i)+w*rhob(i+1)
      u  =(1.0_WP-w)*ub(i)  +w*ub(i+1)
      p  =(1.0_WP-w)*pb(i)  +w*pb(i+1)
   end subroutine blast_state

   !> Read the blast table: a header line, the row count, then rows x rho u p
   subroutine read_blast_table(fname)
      use messager, only: die
      character(len=*), intent(in) :: fname
      integer :: iunit,ierr,n,i
      open(newunit=iunit,file=trim(fname),status='old',action='read',iostat=ierr)
      if (ierr.ne.0) call die('[read_blast_table] Cannot open '//trim(fname))
      read(iunit,*)
      read(iunit,*) n
      allocate(xb(n),rhob(n),ub(n),pb(n))
      do i=1,n
         read(iunit,*) xb(i),rhob(i),ub(i),pb(i)
      end do
      close(iunit)
   end subroutine read_blast_table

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

   !> User init callback: VF/barycenters from the column levelset, liquid at rest at (p_amb+sigma/Rc,T0), gas from the blast table
   !> (total energies are set after init), x-face velocity from the blast table in the gas
   subroutine column_init(solver,lvl,time,ba,dm)
      use amrex_amr_module,    only: amrex_boxarray,amrex_distromap,amrex_mfiter,amrex_box
      use amrex_amr_module,    only: amrex_mfiter_build,amrex_mfiter_destroy
      use mms_geom,            only: initialize_volume_moments
      use amrmpcompstag_class, only: VFlo,VFhi
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU
      real(WP), dimension(3) :: BL,BG
      real(WP) :: dx,dy,dz,myVF,x_cc,y_cc,x_f,rhoG,uG,pG,yG,dpL,rhoL,eL
      integer :: i,j,k
      integer, parameter :: nref=3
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
            call initialize_volume_moments(lo=[solver%amr%xlo+real(i  ,WP)*dx,solver%amr%ylo+real(j  ,WP)*dy,solver%amr%zlo+real(k  ,WP)*dz], &
            &                              hi=[solver%amr%xlo+real(i+1,WP)*dx,solver%amr%ylo+real(j+1,WP)*dy,solver%amr%zlo+real(k+1,WP)*dz], &
            &                              levelset=column_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            pVF(i,j,k,1)=myVF
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            ! Gas from the blast table at the cell centre; interfacial cells' gas seeded with Yv0
            x_cc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx
            call blast_state(x_cc,rhoG,uG,pG)
            yG=merge(Yv0,0.0_WP,myVF.gt.VFlo.and.myVF.lt.VFhi)
            if (yG.gt.0.0_WP) rhoG=gas%get_rho_from_p_T(p=pG,T=gas%get_T_from_p_rho(p=pG,rho=rhoG,y=[0.0_WP,1.0_WP]),y=[yG,1.0_WP-yG])
            ! Liquid at rest, or carrying the linear pulse (isentropic to first order: drho=dp/c0^2)
            rhoL=rhoL0; eL=eL0
            if (Apulse.ne.0.0_WP) then
               y_cc=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy
               dpL=pulse_p(x_cc,y_cc)
               rhoL=rhoL0+dpL/c0**2
               eL=liquid%get_e_from_p_rho(p=pL0+dpL,rho=rhoL,y=[1.0_WP])
            end if
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=(       myVF)*rhoL
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoG
            pQ(i,j,k,3)=pQ(i,j,k,1)*eL
            pQ(i,j,k,4)=pQ(i,j,k,2)*gas%get_e_from_p_rho(p=pG,rho=rhoG,y=[yG,1.0_WP-yG])
            pQ(i,j,k,solver%Yg_lo)=yG*pQ(i,j,k,2)
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! x-face velocity from the blast table (the gas near the column is still at rest); V and W are zero (on_init)
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            x_f=solver%amr%xlo+real(i,WP)*dx
            call blast_state(x_f,rhoG,uG,pG)
            pU(i,j,k,1)=uG
            ! Right-going pulse in the liquid: u=dp/(rho0*c0)
            if (Apulse.ne.0.0_WP) then
               y_cc=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy
               if (column_levelset([x_f,y_cc,0.0_WP],time).gt.0.0_WP) pU(i,j,k,1)=pulse_p(x_f,y_cc)/(rhoL0*c0)
            end if
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine column_init

   !> Tagger: liquid and interface cells (any VF>=VFlo in the 3x3x3 neighbourhood) and mixture density laplacian error (gas shocks)
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,       only: c_ptr,c_char
      use amrex_amr_module,    only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,       only: SETtag
      use amrtag,              only: lap_error
      use amrmpcompstag_class, only: VFlo
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pQ
      real(WP), parameter :: Reps=1.0e-2_WP
      integer :: i,j,k
      tags=tags_ptr
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         tagarr=>tags%dataPtr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         pQ =>solver%Q%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (any(pVF(i-1:i+1,j-1:j+1,k-1:k+1,1).ge.VFlo)) tagarr(i,j,k,1)=SETtag
            if (lap_error(sum(pQ(i,j,k,1:2)),sum(pQ(i-1,j,k,1:2)),sum(pQ(i+1,j,k,1:2)),sum(pQ(i,j-1,k,1:2)),sum(pQ(i,j+1,k,1:2)), &
            &   sum(pQ(i,j,k-1,1:2)),sum(pQ(i,j,k+1,1:2)),Reps).gt.Rho_tag) tagarr(i,j,k,1)=SETtag
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine my_tagger

   !> Numerical schlieren: magnitude of the mixture density gradient, central differences of Q(1)+Q(2)
   subroutine get_schlieren()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pS
      real(WP) :: dxi,dyi,dzi
      do lvl=0,amr%clvl()
         dxi=0.5_WP/amr%dx(lvl); dyi=0.5_WP/amr%dy(lvl); dzi=0.5_WP/amr%dz(lvl)
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pQ=>fs%Q%mf(lvl)%dataptr(mfi)
            pS=>Schlieren%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pS(i,j,k,1)=sqrt((dxi*(sum(pQ(i+1,j,k,1:2))-sum(pQ(i-1,j,k,1:2))))**2+ &
               &                (dyi*(sum(pQ(i,j+1,k,1:2))-sum(pQ(i,j-1,k,1:2))))**2+ &
               &                (dzi*(sum(pQ(i,j,k+1,1:2))-sum(pQ(i,j,k-1,1:2))))**2)
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_schlieren

   !> Bulk-liquid (VF>=0.5) pressure minimum and its location on the finest level (it holds all liquid), and its running minimum over time
   subroutine get_column_diagnostics()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_MAX,MPI_MIN
      use parallel,         only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPL
      real(WP), dimension(2) :: loc
      real(WP) :: dx,dy,myPL,myx,myy
      integer :: lvl,i,j,k,ierr
      real(WP), parameter :: VFliq=0.5_WP
      lvl=amr%clvl(); dx=amr%dx(lvl); dy=amr%dy(lvl)
      myPL=huge(1.0_WP); myx=0.0_WP; myy=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         pPL=>fs%PL%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).lt.VFliq) cycle
            if (pPL(i,j,k,1).lt.myPL) then
               myPL=pPL(i,j,k,1); myx=amr%xlo+(real(i,WP)+0.5_WP)*dx; myy=amr%ylo+(real(j,WP)+0.5_WP)*dy
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      PLliq=myPL; call MPI_ALLREDUCE(MPI_IN_PLACE,PLliq,1,MPI_REAL_WP,MPI_MIN,amr%comm,ierr)
      loc=-huge(1.0_WP)
      if (myPL.eq.PLliq) loc=[myx,myy]
      call MPI_ALLREDUCE(MPI_IN_PLACE,loc,2,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      xPLliq=loc(1); yPLliq=loc(2)
      if (PLliq.lt.PLrun) then
         PLrun=PLliq; tPLrun=time%t; xPLrun=xPLliq; yPLrun=yPLliq
      end if
   end subroutine get_column_diagnostics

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
         case_name='sembian_column_'//trim(relaxation_type)
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: symmetry plane y=0, channel side wall at y=Ly, open x boundaries, quasi-2D (one finest cell thick, periodic z)
      create_amrgrid: block
         real(WP) :: Lx,Ly,xup
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         if (amr%nz.ne.1) call die('[simulation_init] The water column is 2D: Base nz must be 1')
         call param_read('Max level',amr%maxlvl)
         ! Length along the flow (x), upstream extent from the column centre, half-width of the channel (y)
         call param_read('Domain length',Lx)
         call param_read('Domain upstream length',xup)
         call param_read('Domain half-width',Ly)
         amr%xlo=-xup; amr%xhi=Lx-xup
         amr%ylo=0.0_WP; amr%yhi=Ly
         amr%zlo=-0.5_WP*Ly/real(amr%ny*2**amr%maxlvl,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.false.; amr%zper=.true.
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS, column, blast and transport parameters (SI units)
      init_eos_and_flow: block
         use messager,  only: log
         use string,    only: str_long
         character(len=str_long) :: message
         character(len=str_medium) :: blast_file
         real(WP) :: GammaL,PinfL,bL,CvL,qL,qpL
         real(WP) :: GammaV,CvV,qV,qpV
         real(WP) :: GammaA,CvA
         real(WP) :: D,pamb,rhoamb,uamb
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
         ! NAGM cavitation: the liquid carries the nuclei moments M0-M3, the peak tension and optionally the gas-nuclei moments G0-G3 (NASG ignores composition)
         block
            character(len=str_medium) :: cav_name0,relief0
            real(WP) :: Ngas
            call param_read('Cavitation model',cav_name0,default='constant')
            call param_read('Gas nuclei density',Ngas,default=0.0_WP)
            call param_read('Cavitation relief',relief0,default='gate')
            bubbly=(trim(cav_name0).eq.'NAGM'.and.trim(relief0).eq.'growth')
            if (trim(cav_name0).eq.'NAGM'.and.Ngas.gt.0.0_WP) then
               call liquid%add_species(['nagM0  ','nagM1  ','nagM2  ','nagM3  ','nagSmax','gasG0  ','gasG1  ','gasG2  ','gasG3  '])
            else if (trim(cav_name0).eq.'NAGM') then
               call liquid%add_species(['nagM0  ','nagM1  ','nagM2  ','nagM3  ','nagSmax'])
            end if
            ! Growth-limited relief: the void per liquid mass and the bubble wall velocity are the last passive species, the solver sees the bubbly liquid
            if (bubbly) then
               call liquid%add_species(['bubVoid','bubVel ','bubVelN'])
               liquid%species_names=[liquid%species_names(4:liquid%ns-1),liquid%species_names(1:3),liquid%species_names(liquid%ns)]
               block
                  logical :: keb
                  integer :: ig3
                  call param_read('Bubble kinetic energy',keb,default=.false.)
                  ig3=0; if (Ngas.gt.0.0_WP) ig3=9
                  call bliq%initialize(base=liquid,iw=liquid%ns-3,iM3=4,iG3=ig3,iU=liquid%ns-2,iUn=liquid%ns-1,ke_b=keb)
               end block
            end if
         end block
         ! Max-ent pTg requires the unclamped NASG liquid
         liquid%brhomax=1.0_WP
         ! Column
         call param_read('Column diameter',D); Rc=0.5_WP*D
         call param_read('Initial vapor mass fraction',Yv0,default=0.0_WP)
         if (Rc.ge.amr%yhi.or.Rc.ge.amr%xhi.or.-Rc.le.amr%xlo) call die('[simulation_init] The column must lie inside the domain')
         ! Blast table; its downstream end is the ambient gas
         call param_read('Blast table',blast_file)
         call read_blast_table(blast_file)
         call blast_state(huge(1.0_WP),rhoamb,uamb,pamb)
         ! Transport properties and surface tension
         call param_read('Liquid viscosity',muL,default=0.0_WP)
         call param_read('Gas viscosity',muG,default=0.0_WP)
         call param_read('Liquid thermal conductivity',kL,default=0.0_WP)
         call param_read('Gas thermal conductivity',kG,default=0.0_WP)
         call param_read('Surface tension',sigma,default=0.0_WP)
         call param_read('Artificial bulk viscosity coefficient',Cartif,default=0.0_WP)
         call param_read('Artificial viscosity coefficient',Cvisc,default=0.0_WP)
         call param_read('Max viscous CFL',max_visc_cfl,default=0.5_WP)
         ! Liquid at rest at the ambient gas temperature and the 2D Laplace pressure p_amb+sigma/Rc
         T0=gas%get_T_from_p_rho(p=pamb,rho=rhoamb,y=[0.0_WP,1.0_WP])
         pL0=pamb+sigma/Rc
         rhoL0=liquid%get_rho_from_p_T(p=pL0,T=T0,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=pL0,rho=rhoL0,y=[1.0_WP])
         c0=liquid%get_c_from_p_rho(p=pL0,rho=rhoL0,y=[1.0_WP])
         write(message,'("[Blast] ",a,": ",i0," rows, ambient p=",es12.5," rho=",es12.5," T=",es12.5)') trim(blast_file),size(xb),pamb,rhoamb,T0; call log(message)
         write(message,'("[Blast] peak p=",es12.5," at x=",es12.5)') maxval(pb),xb(maxloc(pb,1)); call log(message)
         write(message,'("[Liquid] pL0=",es12.5," T0=",es12.5," rhoL0=",es12.5," c0=",es12.5)') pL0,T0,rhoL0,c0; call log(message)
         write(message,'("[Sembian 2016] FREx 4.2 mm from the downstream interface: x=",es12.5)') Rc-4.2e-3_WP; call log(message)
         ! Optional linear acoustic pulse in the liquid (verification against the Fourier-Bessel solution)
         call param_read('Liquid pulse amplitude',Apulse,default=0.0_WP)
         if (Apulse.ne.0.0_WP) then
            call param_read('Liquid pulse width',wpulse)
            call param_read('Liquid pulse location',xpulse)
            call param_read('Liquid pulse window radii',rwin,default=[0.75_WP,0.95_WP])
            write(message,'("[Pulse] A=",es12.5," w=",es12.5," x=",es12.5," window=",2es12.5)') Apulse,wpulse,xpulse,rwin; call log(message)
         end if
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
         use amrex_amr_module,     only: amrex_bc_foextrap,amrex_bc_reflect_even,amrex_bc_reflect_odd
         use amrmpcompstag_class,  only: BC_REFLECT
         use messager,             only: log
         use string,               only: str_long
         use relax_igmix_sg_class, only: Prelax,PTrelax,PTgrelax,CAV_CONSTANT,CAV_CNT
         use relax_igmix_max_ent_finite_class, only: restore_faster_eq,energy_split
         character(len=str_long) :: message
         character(len=str_medium) :: closure_name,cav_name
         real(WP) :: psat0,Tsat0,pamb,rhoamb,uamb
         logical :: conv
         integer :: it
         fs%liq=>liquid; fs%gas=>gas
         if (bubbly) fs%liq=>bliq
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         fs%reset_vf=.false.
         call fs%initialize(amr=amr,name=trim(case_name))
         fs%sigma=sigma
         call param_read('Sliver fraction',fs%sliver_frac,default=fs%sliver_frac)
         call param_read('Kinetic-energy dual faces',fs%ke_dual,default=fs%ke_dual)
         call param_read('Whole-cell relaxation',fs%relax_whole_cell,default=.false.)
         call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
         ! Relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         select case (trim(relaxation_type))
         case ('p');   relax_model%model=Prelax
         case ('pT');  relax_model%model=PTrelax
         case ('pTg'); relax_model%model=PTgrelax
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
         call param_read('Mechanical relaxation rate',relax_model%MRR,default=huge(1.0_WP))
         call param_read('Thermal relaxation rate',relax_model%TRR,default=huge(1.0_WP))
         call param_read('Chemical relaxation rate',relax_model%CRR,default=huge(1.0_WP))
         call param_read('Finite-rate closure',closure_name,default='restore_faster_eq')
         select case (trim(closure_name))
         case ('energy_split');      relax_model%closure=energy_split
         case ('restore_faster_eq'); relax_model%closure=restore_faster_eq
         case default; call die('[simulation_init] Finite-rate closure must be energy_split or restore_faster_eq')
         end select
         ! Nucleation: cavitation threshold constant [Pa] or CNT (De Andrade et al. 2021), superheat and condensation tolerances [K]
         if (trim(relaxation_type).eq.'pTg') then
            call param_read('Cavitation model',cav_name)
            select case (trim(cav_name))
            case ('constant')
               relax_model%cav_model=CAV_CONSTANT
               call param_read('Cavitation pressure threshold',relax_model%p_cav)
            case ('CNT')
               relax_model%cav_model=CAV_CNT
               call param_read('Cavitation lambda',relax_model%cav_lambda,default=1.0_WP)
               call param_read('Cavitation Vtau',relax_model%cav_Vtau,default=2.4e-18_WP)
            case ('NAGM')
               ! Nucleation and inertial growth carried with the liquid gates cavitation (relax_igmix_sg%nag_rate, Herbert et al. 2006 sites)
               relax_model%cav_model=CAV_CONSTANT
               call param_read('Cavitation lambda',relax_model%cav_lambda,default=1.0_WP)
               call param_read('Cavitation Vtau',relax_model%cav_Vtau,default=2.4e-18_WP)
               call param_read('Cavitation site density',relax_model%cav_n0,default=-1.0_WP)
               fs%nag_hist=.true.
               ! Relief: gate, or growth (bubble growth relieves the liquid), with bubble inertia and inertial collapse
               block
                  character(len=str_medium) :: relief,coll
                  call param_read('Cavitation relief',relief,default='gate')
                  fs%nag_growth=(trim(relief).eq.'growth')
                  if (fs%nag_growth) call param_read('Bubble inertia',fs%nag_inertia,default=.false.)
                  call param_read('Bubble collapse',coll,default='instantaneous')
                  fs%nag_collapse_in=(fs%nag_inertia.and.trim(coll).eq.'inertial')
                  fs%nag_mu=muL
               end block
               ! Gas nuclei: count, exponent and radius range of N(R0)=a*R0^-b, measured at the ambient pressure
               call param_read('Gas nuclei density',relax_model%cav_gas_N,default=0.0_WP)
               if (relax_model%cav_gas_N.gt.0.0_WP) then
                  fs%nag_gas=.true.
                  call param_read('Gas nuclei exponent',relax_model%cav_gas_b)
                  call param_read('Gas nuclei min radius',relax_model%cav_gas_Rlo)
                  call param_read('Gas nuclei max radius',relax_model%cav_gas_Rhi)
                  call blast_state(huge(1.0_WP),rhoamb,uamb,pamb)
                  relax_model%cav_gas_p0=pamb
               end if
            case default
               call die('[simulation_init] Cavitation model must be constant, CNT or NAGM')
            end select
            call param_read('Cavitation superheat tolerance',relax_model%Tstol,default=0.0_WP)
            call param_read('Condensation temperature tolerance',relax_model%Tctol)
            write(message,'("[Cavitation] model=",a," lambda=",es12.5," Vtau=",es12.5)') trim(cav_name),relax_model%cav_lambda,relax_model%cav_Vtau; call log(message)
         end if
         call relax_model%get_psat(T0,psat0,conv)
         call blast_state(huge(1.0_WP),rhoamb,uamb,pamb)
         call relax_model%get_Tsat(pamb,pamb,T0,Tsat0,conv,it)
         write(message,'("[Saturation] psat(T0)=",es12.5," Tsat(p0)=",es12.5," p_cav(T0)=",es12.5)') psat0,Tsat0,relax_model%get_p_cav(T0); call log(message)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         fs%user_init=>column_init
         ! Symmetry plane at y-: Q mirrored, normal face velocity odd, tangential even
         fs%lo_bc(2)=BC_REFLECT
         fs%Q%lo_bc(2,:)=amrex_bc_reflect_even
         fs%U%lo_bc(2,:)=amrex_bc_reflect_even
         fs%V%lo_bc(2,:)=amrex_bc_reflect_odd
         fs%W%lo_bc(2,:)=amrex_bc_reflect_even
         ! Inviscid channel side wall at y+: slip, same as a symmetry plane
         fs%hi_bc(2)=BC_REFLECT
         fs%Q%hi_bc(2,:)=amrex_bc_reflect_even
         fs%U%hi_bc(2,:)=amrex_bc_reflect_even
         fs%V%hi_bc(2,:)=amrex_bc_reflect_odd
         fs%W%hi_bc(2,:)=amrex_bc_reflect_even
         ! Neumann at both x ends: the upstream end is far enough that its error reaches the column after Max time
         fs%lo_bc(1)=BC_REFLECT; fs%hi_bc(1)=BC_REFLECT
         fs%Q%lo_bc(1,:)=amrex_bc_foextrap; fs%Q%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%lo_bc(1,:)=amrex_bc_foextrap; fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%lo_bc(1,:)=amrex_bc_foextrap; fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(1,:)=amrex_bc_foextrap; fs%W%hi_bc(1,:)=amrex_bc_foextrap
      end block create_solver

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none,interp_const
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
         call Umag%initialize(amr,name='Umag',ncomp=1,ng=0,interp=interp_none); call Umag%register()
         call Mach%initialize(amr,name='Mach',ncomp=1,ng=0,interp=interp_none); call Mach%register()
         call Schlieren%initialize(amr,name='DensityGradient',ncomp=1,ng=0,interp=interp_none); call Schlieren%register()
         call CRRloc%initialize(amr,name='CRR',ncomp=1  ,ng=0,interp=interp_const); call CRRloc%register()
         call tauCloc%initialize(amr,name='tauC',ncomp=1,ng=0,interp=interp_const); call tauCloc%register()
      end block create_workspace

      ! Initialize grid: the finest level holds all liquid, the interface and the gas shocks
      init_grid: block
         amr%lb_strat=1
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         call param_read('Tag density error',Rho_tag)
         fs%user_tagging=>my_tagger
         if (restarted) then
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            call fs%build_plic(time%t)
         else
            call amr%init_from_scratch(time=time%t)
            call fs%get_total_energy(time=time%t)
            call fs%build_plic(time%t)
         end if
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)
         call fs%get_cell_velocity()
         call CRRloc%setval(val=0.0_WP)
         call tauCloc%setval(val=0.0_WP)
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
         call viz%add_scalar(fs%UVW,2,'V')
         call viz%add_scalar(Mach,1,'Mach')
         call viz%add_scalar(Schlieren,1,'DensityGradient')
         call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_surfmesh(fs%smesh,'plic')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         if (viz_evt%occurs()) call write_visualization()
      end block create_viz

      ! Create monitors
      create_monitors: block
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); Etot0=Etot; dEtot=0.0_WP
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call get_column_diagnostics()
         mfile=monitor(amRoot=amr%amRoot,name='simulation')
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%Vmax,'Vmax')
         call mfile%add_column(fs%PLmin,'PLmin')
         call mfile%add_column(fs%PLmax,'PLmax')
         call mfile%add_column(fs%TLmin,'TLmin')
         call mfile%add_column(fs%TLmax,'TLmax')
         call mfile%add_column(fs%PGmin,'PGmin')
         call mfile%add_column(fs%PGmax,'PGmax')
         call mfile%add_column(fs%Ygmax(1),'Yvmax')
         call mfile%write()
         ! Column monitor: bulk-liquid pressure minimum, its location, its running minimum over time, vapor mass
         colfile=monitor(amRoot=amr%amRoot,name='column')
         call colfile%add_column(time%n,'Timestep number')
         call colfile%add_column(time%t,'Time')
         call colfile%add_column(PLliq,'Bulk liquid PLmin')
         call colfile%add_column(xPLliq,'PLmin x')
         call colfile%add_column(yPLliq,'PLmin y')
         call colfile%add_column(PLrun,'Running PLmin')
         call colfile%add_column(tPLrun,'Running PLmin t')
         call colfile%add_column(xPLrun,'Running PLmin x')
         call colfile%add_column(yPLrun,'Running PLmin y')
         call colfile%add_column(fs%Qint(fs%Yg_lo),'Vapor Mass')
         call colfile%write()
         cflfile=monitor(amRoot=amr%amRoot,name='cfl')
         call cflfile%add_column(time%n,'Timestep')
         call cflfile%add_column(time%t,'Time')
         call cflfile%add_column(time%dt,'dt')
         call cflfile%add_column(fs%CFLc_x,'CFLc_x')
         call cflfile%add_column(fs%CFLc_y,'CFLc_y')
         call cflfile%add_column(fs%CFLa_x,'CFLa_x')
         call cflfile%add_column(fs%CFLa_y,'CFLa_y')
         call cflfile%add_column(fs%CFLv_x,'CFLv_x')
         call cflfile%add_column(fs%CFLv_y,'CFLv_y')
         call cflfile%write()
         consfile=monitor(amRoot=amr%amRoot,name='conservation')
         call consfile%add_column(time%n,'Timestep number')
         call consfile%add_column(time%t,'Time')
         call consfile%add_column(fs%VFint,'VFint')
         call consfile%add_column(fs%Qint(1),'Liquid Mass')
         call consfile%add_column(fs%Qint(2),'Gas Mass')
         call consfile%add_column(fs%Qint(fs%Yg_lo),'Vapor Mass')
         call consfile%add_column(Etot,'Total energy')
         call consfile%add_column(dEtot,'Energy drift')
         call consfile%add_column(fs%nrelax_fail,'Unrelaxed cells')
         call consfile%write()
         gridfile=monitor(amRoot=amr%amRoot,name='grid')
         call gridfile%add_column(time%n,'Timestep')
         call gridfile%add_column(time%t,'Time')
         call gridfile%add_column(amr%nlevels,'Nlvl')
         call gridfile%add_column(amr%nboxes,'Nbox')
         call gridfile%add_column(amr%ncells,'Ncell')
         call gridfile%add_column(amr%compression,'Compression')
         call gridfile%write()
      end block create_monitors

   end subroutine simulation_init

   !> Perform an NGA2 simulation
   subroutine simulation_run
      implicit none

      do while (.not.time%done())

         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         call time%increment()

         call fs%store_old()

         ! Transport coefficients from the start-of-step state
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)

         ! ======================= Iterative midpoint sub-iterations =======================
         do while (time%it.le.time%itmax)
            call fs%prepare_midpoint()
            if (fs%sigma.gt.0.0_WP) call fs%add_surface_tension_jump()
            call fs%get_dQdt(dQdt=dQdt,drhoUdt=drhoUdt,drhoVdt=drhoVdt,drhoWdt=drhoWdt,dt=time%dt,time=time%t)
            call fs%Q%lincomb   (a=1.0_WP,src1=fs%Qold   ,b=time%dt,src2=dQdt)
            call fs%rhoU%lincomb(a=1.0_WP,src1=fs%rhoUold,b=time%dt,src2=drhoUdt)
            call fs%rhoV%lincomb(a=1.0_WP,src1=fs%rhoVold,b=time%dt,src2=drhoVdt)
            call fs%rhoW%lincomb(a=1.0_WP,src1=fs%rhoWold,b=time%dt,src2=drhoWdt)
            call fs%Q%average_down(); call fs%Q%fill(time=time%t)
            call fs%get_energy(dt=time%dt,time=time%t)
            call fs%build_plic(time=time%t)
            call fs%apply_relax_splitremix(dt=time%dt,time=time%t,CRR=CRRloc,tauC=tauCloc)
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
            time%it=time%it+1
         end do
         ! =================================================================================

         call check_state()

         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            call get_viscosities()
            if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)
            call gridfile%write()
         end if

         call fs%get_cell_velocity()

         if (viz_evt%occurs()) call write_visualization()

         if (save_evt%occurs()) then
            save_checkpoint: block
               use string, only: rtoa
               call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
            end block save_checkpoint
         end if

         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=(Etot-Etot0)/Etot0
         call get_column_diagnostics()
         call mfile%write()
         call colfile%write()
         call consfile%write()
         call cflfile%write()

      end do

   end subroutine simulation_run

   !> Velocity magnitude, Mach number and numerical schlieren from the current cell velocity, then write
   subroutine write_visualization()
      implicit none
      call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
      call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
      call get_schlieren()
      call viz%write(time=time%t)
   end subroutine write_visualization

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

   !> Finalize the NGA2 simulation
   subroutine simulation_final
      implicit none
      call time%finalize()
      call amr%finalize()
      call regrid_evt%finalize()
      call fs%finalize()
      call dQdt%finalize(); call drhoUdt%finalize(); call drhoVdt%finalize(); call drhoWdt%finalize()
      call Umag%finalize(); call Mach%finalize(); call Schlieren%finalize()
      call CRRloc%finalize(); call tauCloc%finalize()
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call save_evt%finalize()
      call io%finalize()
      call mfile%finalize()
      call colfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
   end subroutine simulation_final

end module simulation
