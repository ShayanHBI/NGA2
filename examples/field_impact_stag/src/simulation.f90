!> 2D water cylinder impacting a rigid wall (Field, Dear & Ogren, J. Appl. Phys. 65, 533, 1989), staggered solver, SI units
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
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt,Umag,Mach,Schlieren
   type(amrdata) :: CRRloc,tauCloc    !< Local chemical rate and chemical relaxation time
   type(amrdata) :: PLMIN,TPLMIN      !< Running minimum of the bulk liquid pressure (VF>=0.5) and its time

   !> Previous sub-iterate, for the convergence monitor
   type(amrdata) :: Qprev,rhoUprev

   !> Visualization
   type(event)  :: viz_evt
   type(amrviz) :: viz

   ! Regrid parameters
   type(event) :: regrid_evt
   real(WP) :: Wwall                  !< Cells whose centre is closer than Wwall to the wall are refined to the finest level

   ! Restart parameters
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical  :: restarted
   real(WP) :: restart_time
   integer  :: restart_step

   !> Simulation monitoring
   type(monitor) :: mfile,consfile,cflfile,gridfile,tfile,cvgfile,impfile

   !> Sub-iteration convergence: max over components of |X^{k+1}-X^k|/|X^{k+1}| (L-infinity)
   real(WP) :: cvgQ,cvgU

   !> Mixture total energy, the sum of the phasic total energies
   real(WP) :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP

   !> Materials
   type(nasg),  target :: liquid
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name

   !> Drop and impact parameters
   real(WP) :: Rd                     !< Drop radius
   real(WP) :: yd                     !< Drop centre height: wall gap plus radius (the wall is y=0)
   real(WP) :: Vimp                   !< Impact velocity: drop and air move toward the wall at -Vimp
   real(WP) :: p0,T0                  !< Ambient pressure and temperature
   real(WP) :: rhoL0,eL0              !< Initial liquid density and specific internal energy at p0+sigma/Rd and T0
   real(WP) :: Yv0                    !< Initial vapor mass fraction seeded into interfacial cells' gas phase

   !> Transport properties (constant), surface tension and subgrid models
   real(WP) :: muL,muG                !< Dynamic viscosities
   real(WP) :: kL,kG                  !< Thermal conductivities
   real(WP) :: sigma                  !< Surface tension coefficient
   real(WP) :: Cartif                 !< Artificial bulk viscosity coefficient (0: off)
   real(WP) :: Cvisc                  !< Artificial shear-to-bulk viscosity ratio
   real(WP) :: max_visc_cfl           !< Viscous CFL clipping of the artificial viscosity
   real(WP) :: Cfloor                 !< Sound-speed floor of the artificial viscosity sensor's vorticity, in units of c/dx
   logical  :: use_vreman             !< Vreman SGS eddy viscosity

   !> Field et al. comparison (finest level): wall-row pressure, wetted half-width a and angle beta=asin(a/R),
   !> fastest lateral liquid speed, and the minimum bulk-liquid pressure with its location
   real(WP) :: Pwall,xPwall,Paxis,a_wet,beta_wet,Vlat,PLliq,xPLliq,yPLliq

   !> Field et al. Fig. 5 frame times gap/V+t_a+(n-1)*dt_frame, written exactly whatever the output period
   real(WP), dimension(:), allocatable :: frame_time
   integer :: frame_next=1

contains

   !> Levelset of the drop, positive in the liquid: a cylinder along z centered at (0,yd)
   function get_liq_pcav(Tl) result(pcav)
      real(WP), intent(in) :: Tl
      real(WP) :: pcav
      real(WP), parameter :: Tr0=273.15_WP,Tr1=288.15_WP
      real(WP), parameter :: pr0=-115000000.0_WP,pr1=-100000000.0_WP
      pcav=pr1+(pr0-pr1)*(Tl-Tr1)/(Tr0-Tr1)
   end function get_liq_pcav

   !> Levelset of the drop, positive in the liquid: a cylinder along z centered at (0,yd)
   function drop_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      G=Rd-sqrt(xyz(1)**2+(xyz(2)-yd)**2)
   end function drop_levelset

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

   !> User init callback: VF/barycenters from the drop levelset, phasic internal contents at (p0,T0) (total energies are set after init),
   !> y-face velocity -Vimp in the domain and zero on the wall face
   subroutine field_init(solver,lvl,time,ba,dm)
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
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pV
      real(WP), dimension(3) :: BL,BG
      real(WP), dimension(2) :: Yv,rhoG,eG
      real(WP) :: dx,dy,dz,myVF,y_f
      integer :: i,j,k,n
      integer, parameter :: nref=3
      ! Get mesh size
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      ! Gas at (p0,T0): dry (1) and seeded with Yv0 in interfacial cells (2)
      Yv=[0.0_WP,Yv0]
      do n=1,2
         rhoG(n)=gas%get_rho_from_p_T(p=p0,T=T0,y=[Yv(n),1.0_WP-Yv(n)])
         eG(n)=gas%get_e_from_p_rho(p=p0,rho=rhoG(n),y=[Yv(n),1.0_WP-Yv(n)])
      end do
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
            &                              levelset=drop_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            ! Store volume fraction
            pVF(i,j,k,1)=myVF
            ! Store barycenters
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            ! Seeded gas in interfacial cells
            n=merge(2,1,myVF.gt.VFlo.and.myVF.lt.VFhi)
            ! Phasic masses, internal contents and vapor partial density; momentum is staggered
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=(       myVF)*rhoL0
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoG(n)
            pQ(i,j,k,3)=pQ(i,j,k,1)*eL0
            pQ(i,j,k,4)=pQ(i,j,k,2)*eG(n)
            pQ(i,j,k,solver%Yg_lo)=Yv(n)*pQ(i,j,k,2)
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! y-face velocity, ghosts included: -Vimp for drop and air, zero on the wall face and beyond; U and W are zero (on_init)
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pV=>solver%V%mf(lvl)%dataptr(mfi)
         do k=lbound(pV,3),ubound(pV,3); do j=lbound(pV,2),ubound(pV,2); do i=lbound(pV,1),ubound(pV,1)
            y_f=solver%amr%ylo+real(j,WP)*dy
            pV(i,j,k,1)=0.0_WP
            if (y_f.gt.solver%amr%ylo+0.5_WP*dy) pV(i,j,k,1)=-Vimp
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine field_init

   !> Tagger: liquid and interface cells (any VF>=VFlo in the 3x3x3 neighbourhood) and the wall strip y<Wwall
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,       only: c_ptr,c_char
      use amrex_amr_module,    only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,       only: SETtag
      use amrmpcompstag_class, only: VFlo
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
      real(WP) :: yc
      integer :: i,j,k
      tags=tags_ptr
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         tagarr=>tags%dataPtr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            yc=solver%amr%ylo+(real(j,WP)+0.5_WP)*solver%amr%dy(lvl)
            if (yc.lt.Wwall) tagarr(i,j,k,1)=SETtag
            if (any(pVF(i-1:i+1,j-1:j+1,k-1:k+1,1).ge.VFlo)) tagarr(i,j,k,1)=SETtag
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

   !> Field et al. comparison on the finest level (it holds the wall strip and all liquid): wall-row pressure maximum, its x and the axis value,
   !> wetted half-width (largest |x| of wall-row cells with VF>=0.5) and beta, fastest lateral (x) liquid speed, bulk-liquid pressure minimum and location
   subroutine get_impact_diagnostics()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_MAX,MPI_MIN,MPI_SUM
      use parallel,         only: MPI_REAL_WP
      use mathtools,        only: Pi
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pP,pPL,pUVW
      real(WP), dimension(3) :: rmax,loc
      real(WP), dimension(2) :: axis
      real(WP) :: dx,dy,xc,yc,myPwall,myxPwall,myPL,myxPL,myyPL
      integer :: lvl,i,j,k,jwall,ierr
      real(WP), parameter :: VFliq=0.5_WP
      lvl=amr%clvl(); dx=amr%dx(lvl); dy=amr%dy(lvl)
      jwall=amr%geom(lvl)%domain%lo(2)
      myPwall=-huge(1.0_WP); myxPwall=0.0_WP; myPL=huge(1.0_WP); myxPL=0.0_WP; myyPL=0.0_WP
      rmax=0.0_WP; axis=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         pP=>fs%P%mf(lvl)%dataptr(mfi)
         pPL=>fs%PL%mf(lvl)%dataptr(mfi)
         pUVW=>fs%UVW%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            xc=amr%xlo+(real(i,WP)+0.5_WP)*dx
            yc=amr%ylo+(real(j,WP)+0.5_WP)*dy
            ! Wall row
            if (j.eq.jwall) then
               if (pP(i,j,k,1).gt.myPwall) then
                  myPwall=pP(i,j,k,1); myxPwall=xc
               end if
               if (abs(xc).lt.dx) axis=axis+[pP(i,j,k,1),1.0_WP]
               if (pVF(i,j,k,1).ge.VFliq) rmax(1)=max(rmax(1),abs(xc))
            end if
            ! Bulk liquid
            if (pVF(i,j,k,1).lt.VFliq) cycle
            rmax(2)=max(rmax(2),abs(pUVW(i,j,k,1)))
            if (pPL(i,j,k,1).lt.myPL) then
               myPL=pPL(i,j,k,1); myxPL=xc; myyPL=yc
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      ! Reductions, then the location of each extremum from the rank that holds it
      Pwall=myPwall; call MPI_ALLREDUCE(MPI_IN_PLACE,Pwall,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      PLliq=myPL;    call MPI_ALLREDUCE(MPI_IN_PLACE,PLliq,1,MPI_REAL_WP,MPI_MIN,amr%comm,ierr)
      loc=-huge(1.0_WP)
      if (myPwall.eq.Pwall) loc(1)=myxPwall
      if (myPL.eq.PLliq) loc(2:3)=[myxPL,myyPL]
      call MPI_ALLREDUCE(MPI_IN_PLACE,loc,3,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,rmax,3,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,axis,2,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      xPwall=loc(1); xPLliq=loc(2); yPLliq=loc(3)
      a_wet=rmax(1); Vlat=rmax(2)
      beta_wet=asin(min(a_wet/Rd,1.0_WP))*180.0_WP/Pi
      Paxis=0.0_WP; if (axis(2).gt.0.0_WP) Paxis=axis(1)/axis(2)
   end subroutine get_impact_diagnostics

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

      ! Determine case name from relaxation type and an optional run label
      ! field_ followed by each active stage letter and its rate if finite, the cavitation threshold (pTg), cells per diameter, e.g. field_MT_cpd1024
      determine_case_name: block
         use messager, only: log
         character(len=str_medium) :: run_label,Mlabel,Tlabel,Clabel,val
         real(WP) :: rate,D,Lx
         integer :: nx,maxlvl
         call param_read('Relaxation type',relaxation_type)
         call read_rate('Mechanical relaxation rate',rate,Mlabel)
         call read_rate('Thermal relaxation rate',rate,Tlabel)
         call read_rate('Chemical relaxation rate',rate,Clabel)
         select case (trim(relaxation_type))
         case ('p');   case_name='field_M'//trim(Mlabel)
         case ('pT');  case_name='field_M'//trim(Mlabel)//'T'//trim(Tlabel)
         case ('pTg')
            ! Cavitation threshold as written: a pressure [Pa], function or CNT
            call param_read('Cavitation pressure threshold',val)
            case_name='field_M'//trim(Mlabel)//'T'//trim(Tlabel)//'C'//trim(Clabel)//'_pcav'//trim(adjustl(val))
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
         ! Cells per drop diameter on the finest level, from the grid inputs
         call param_read('Base nx',nx)
         call param_read('Max level',maxlvl)
         call param_read('Domain width',Lx)
         call param_read('Drop diameter',D)
         write(val,'(i0)') nint(D*real(nx*2**maxlvl,WP)/Lx)
         case_name=trim(case_name)//'_cpd'//trim(val)
         call param_read('Run label',run_label,default='')
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
         call log('[Case name] '//trim(case_name))
      end block determine_case_name

      ! Initialize AMR grid: wall at y=0, open y+ and x boundaries, quasi-2D (one finest cell thick, periodic z)
      create_amrgrid: block
         real(WP) :: Lx,Ly
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         if (amr%nz.ne.1) call die('[simulation_init] Field et al. drops are 2D cylinders: Base nz must be 1')
         call param_read('Max level',amr%maxlvl)
         ! Length normal to the wall (y), width along the wall (x)
         call param_read('Domain length',Ly)
         call param_read('Domain width',Lx)
         amr%xlo=-0.5_WP*Lx; amr%xhi=+0.5_WP*Lx
         amr%ylo=0.0_WP; amr%yhi=Ly
         amr%zlo=-0.5_WP*Lx/real(amr%nx*2**amr%maxlvl,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.false.; amr%zper=.true.
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS, drop and transport parameters (SI units)
      init_eos_and_flow: block
         use messager,  only: log
         use string,    only: str_long
         use mathtools, only: Pi
         character(len=str_long) :: message
         real(WP) :: GammaL,PinfL,bL,CvL,qL,qpL
         real(WP) :: GammaV,CvV,qV,qpV
         real(WP) :: GammaA,CvA
         real(WP) :: D,gap,pL0,c0,Cs,beta_c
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
         ! Drop and impact
         call param_read('Drop diameter',D); Rd=0.5_WP*D
         call param_read('Wall gap',gap); yd=gap+Rd
         call param_read('Impact velocity',Vimp)
         call param_read('Initial pressure',p0)
         call param_read('Initial temperature',T0)
         call param_read('Initial vapor mass fraction',Yv0,default=0.0_WP)
         if (gap.le.0.0_WP) call die('[simulation_init] Wall gap must be positive')
         if (yd+Rd.ge.amr%yhi.or.Rd.ge.amr%xhi) call die('[simulation_init] The drop must lie inside the domain')
         ! Transport properties, surface tension and subgrid models
         call param_read('Liquid viscosity',muL,default=0.0_WP)
         call param_read('Gas viscosity',muG,default=0.0_WP)
         call param_read('Liquid thermal conductivity',kL,default=0.0_WP)
         call param_read('Gas thermal conductivity',kG,default=0.0_WP)
         call param_read('Surface tension',sigma,default=0.0_WP)
         call param_read('Artificial bulk viscosity coefficient',Cartif,default=0.0_WP)
         call param_read('Artificial viscosity coefficient',Cvisc,default=0.0_WP)
         call param_read('Max viscous CFL',max_visc_cfl,default=0.5_WP)
         call param_read('Artificial viscosity sound-speed floor',Cfloor,default=0.05_WP)
         call param_read('Vreman SGS model',use_vreman,default=.false.)
         ! Liquid at T0 and the 2D Laplace pressure p0+sigma/Rd
         pL0=p0+sigma/Rd
         rhoL0=liquid%get_rho_from_p_T(p=pL0,T=T0,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=pL0,rho=rhoL0,y=[1.0_WP])
         c0=liquid%get_c_from_p_rho(p=pL0,rho=rhoL0,y=[1.0_WP])
         write(message,'("[Liquid] pL0=",es12.5," T0=",es12.5," rhoL0=",es12.5," c0=",es12.5)') pL0,T0,rhoL0,c0; call log(message)
         write(message,'("[Drop] D=",es12.5," wall gap=",es12.5," centre y=",es12.5," V=",es12.5)') D,gap,yd,Vimp; call log(message)
         ! Field et al. estimates: shock speed C=c0+2V (eq. 7, k=2), water hammer rho*C*V (eq. 1), shock detachment angle (eq. 4), radius (eq. 5) and time (eq. 6)
         Cs=c0+2.0_WP*Vimp
         beta_c=asin(Vimp/Cs)
         write(message,'("[Field 1989] C=c0+2V=",es12.5," rho*C*V=",es12.5," beta_c [deg]=",es12.5)') Cs,rhoL0*Cs*Vimp,beta_c*180.0_WP/Pi; call log(message)
         write(message,'("[Field 1989] x_c=R*V/C=",es12.5," t_c=R*V/(2C^2)=",es12.5)') Rd*Vimp/Cs,Rd*Vimp/(2.0_WP*Cs**2); call log(message)
         ! Geometric-optics focus of the reflected tension wave, d/3 below the top of the drop
         write(message,'("[Field 1989] tension focus F at y=",es12.5)') yd+Rd/3.0_WP; call log(message)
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

      ! Field et al. Fig. 5 frame times after the geometric contact gap/V; frames already passed (restart) are skipped
      init_frames: block
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         real(WP) :: gap,frame_a,frame_dt
         integer :: n
         call param_read('Wall gap',gap)
         call param_read('Frame a time after contact',frame_a,default=0.0_WP)
         call param_read('Frame interval',frame_dt,default=1.0e-6_WP)
         call param_read('Frame count',n,default=0)
         allocate(frame_time(n))
         do n=1,size(frame_time)
            frame_time(n)=gap/Vimp+frame_a+real(n-1,WP)*frame_dt
         end do
         frame_next=1
         do while (frame_next.le.size(frame_time))
            if (frame_time(frame_next).gt.time%t) exit
            frame_next=frame_next+1
         end do
         do n=1,size(frame_time)
            write(message,'("[Frames] frame ",i0," at t=",es12.5," (t-gap/V=",es12.5,")")') n,frame_time(n),frame_time(n)-gap/Vimp
            call log(message)
         end do
         if (size(frame_time).gt.0) then
            if (frame_time(size(frame_time)).gt.time%tmax) call log('[Frames] the last frames are after Max time and will not be written')
         end if
      end block init_frames

      ! Initialize staggered compressible multiphase solver
      create_solver: block
         use amrex_amr_module,     only: amrex_bc_foextrap,amrex_bc_reflect_even,amrex_bc_reflect_odd
         use amrmpcompstag_class,  only: BC_REFLECT
         use messager,             only: log
         use string,               only: str_short,str_long
         use relax_igmix_sg_class, only: Prelax,PTrelax,PTgrelax,CAV_CNT
         use relax_igmix_max_ent_finite_class, only: restore_faster_eq,energy_split
         character(len=str_long) :: message
         character(len=str_medium) :: closure_name,wall_bc_type,rate_label
         character(len=str_short)  :: pl_cav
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
         fs%sigma=sigma
         ! Gas fraction below which the sliver step resets the gas energy (0: off)
         call param_read('Sliver fraction',fs%sliver_frac,default=fs%sliver_frac)
         ! Every cell relaxes whole (no split-remix, near-pure mixed cells included)
         call param_read('Whole-cell relaxation',fs%relax_whole_cell,default=.false.)
         ! Split-remix only: cells with abs(VF-0.5)<VFrb relax whole
         call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
         write(message,'("[Relaxation] sliver_frac=",es12.5," whole-cell=",l1," VFrb=",es12.5)') fs%sliver_frac,fs%relax_whole_cell,fs%VFrb; call log(message)
         ! Initialize relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         select case (trim(relaxation_type))
         case ('p');   relax_model%model=Prelax
         case ('pT');  relax_model%model=PTrelax
         case ('pTg'); relax_model%model=PTgrelax
         case default; call die('[simulation_init] Relaxation type must be p, pT, or pTg')
         end select
         ! Finite relaxation rates (Pelanti 2022: lambda, vartheta, nu); omitted = instantaneous
         call read_rate('Mechanical relaxation rate',relax_model%MRR,rate_label)
         call read_rate('Thermal relaxation rate',relax_model%TRR,rate_label)
         call read_rate('Chemical relaxation rate',relax_model%CRR,rate_label)
         ! Closure of a finite-rate step: restore the faster equilibria or Pelanti's mixture-energy closure (energy_split)
         call param_read('Finite-rate closure',closure_name,default='restore_faster_eq')
         select case (trim(closure_name))
         case ('energy_split');      relax_model%closure=energy_split
         case ('restore_faster_eq'); relax_model%closure=restore_faster_eq
         case default; call die('[simulation_init] Finite-rate closure must be energy_split or restore_faster_eq')
         end select
         write(message,'("[Relaxation rates] MRR=",es12.5," TRR=",es12.5," CRR=",es12.5," closure=",a)') relax_model%MRR,relax_model%TRR,relax_model%CRR,trim(closure_name)
         call log(message)
         ! Nucleation thresholds in SI: liquid pressure [Pa] below which cavitation seeds, superheat and condensation tolerances [K]
         if (trim(relaxation_type).eq.'pTg') then
            call param_read('Cavitation pressure threshold',pl_cav)
            select case (trim(pl_cav))
            case ('function')
               relax_model%user_p_cav=>get_liq_pcav
            case ('CNT')
               ! CNT threshold: stretched volume times tension duration Vtau [m^3 s], no default
               relax_model%cav_model=CAV_CNT
               call param_read('Cavitation Vtau',relax_model%cav_Vtau)
               ! Activity factor Psi=a-b*T[K] of the water (default: De Andrade 2021 eq. 17)
               call param_read('Cavitation Psi a',relax_model%cav_psi_a,default=relax_model%cav_psi_a)
               call param_read('Cavitation Psi b',relax_model%cav_psi_b,default=relax_model%cav_psi_b)
            case default
               read(pl_cav,*) relax_model%p_cav
            end select
            call param_read('Cavitation superheat tolerance',relax_model%Tstol,default=0.0_WP)
            call param_read('Condensation temperature tolerance',relax_model%Tctol)
         end if
         ! Saturation reference of the EOS pair: psat at T0 and Tsat at p0 (pure vapor)
         call relax_model%get_psat(T0,psat0,conv)
         call relax_model%get_Tsat(p0,p0,T0,Tsat0,conv,it)
         write(message,'("[Saturation] psat(T0)=",es12.5," Tsat(p0)=",es12.5," p_cav(T0)=",es12.5)') psat0,Tsat0,relax_model%get_p_cav(T0); call log(message)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         ! Set relaxation model for the flow solver
         fs%relax=>relax_model
         ! Set initial conditions
         fs%user_init=>field_init
         ! Rigid wall at y-: Q mirrored, normal face velocity odd (apply_momentum_bc zeroes the wall momentum)
         fs%lo_bc(2)=BC_REFLECT
         fs%Q%lo_bc(2,:)=amrex_bc_reflect_even
         fs%V%lo_bc(2,:)=amrex_bc_reflect_odd
         ! Tangential face velocities U, W at the wall: slip vs no-slip
         call param_read('Wall BC',wall_bc_type,default='slip')
         select case (trim(wall_bc_type))
         case ('noslip')
            fs%U%lo_bc(2,:)=amrex_bc_reflect_odd
            fs%W%lo_bc(2,:)=amrex_bc_reflect_odd
         case ('slip')
            fs%U%lo_bc(2,:)=amrex_bc_reflect_even
            fs%W%lo_bc(2,:)=amrex_bc_reflect_even
         case default
            call die('[simulation_init] Unknown Wall BC type: must be slip or noslip')
         end select
         ! Neumann at y+ (the ambient air enters at -Vimp) and at both x sides
         fs%hi_bc(2)=BC_REFLECT
         fs%Q%hi_bc(2,:)=amrex_bc_foextrap
         fs%U%hi_bc(2,:)=amrex_bc_foextrap
         fs%V%hi_bc(2,:)=amrex_bc_foextrap
         fs%W%hi_bc(2,:)=amrex_bc_foextrap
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
         call Qprev%initialize   (amr,name='Qprev'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call Qprev%register()
         call rhoUprev%initialize(amr,name='rhoUprev',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call rhoUprev%register()
         call Umag%initialize(amr,name='Umag',ncomp=1,ng=0,interp=interp_none); call Umag%register()
         call Mach%initialize(amr,name='Mach',ncomp=1,ng=0,interp=interp_none); call Mach%register()
         call Schlieren%initialize(amr,name='DensityGradient',ncomp=1,ng=0,interp=interp_none); call Schlieren%register()
         call CRRloc%initialize(amr,name='CRR',ncomp=1  ,ng=0,interp=interp_const); call CRRloc%register()
         call tauCloc%initialize(amr,name='tauC',ncomp=1,ng=0,interp=interp_const); call tauCloc%register()
         call PLMIN%initialize (amr,name='PLMIN' ,ncomp=1,ng=0,interp=interp_const); call PLMIN%register()
         call TPLMIN%initialize(amr,name='TPLMIN',ncomp=1,ng=0,interp=interp_const); call TPLMIN%register()
      end block create_workspace

      ! Initialize grid: the finest level holds all liquid, the interface and the wall strip
      init_grid: block
         amr%lb_strat=1
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         call param_read('Wall refinement width',Wwall,default=0.0_WP)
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
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl,Cfloor=Cfloor)
         if (use_vreman) call fs%add_vreman(dt=time%dt)
         call fs%get_cell_velocity()
         call CRRloc%setval(val=0.0_WP)
         call tauCloc%setval(val=0.0_WP)
         ! Running minimum from the checkpoint on restart
         if (restarted) then
            call io%read_data(dirname=trim(restart_dir),data=PLMIN,dataname='PLMIN')
            call io%read_data(dirname=trim(restart_dir),data=TPLMIN,dataname='TPLMIN')
         else
            call PLMIN%setval(val=huge(1.0_WP)); call TPLMIN%setval(val=0.0_WP)
         end if
      end block init_grid

      ! Initialize checkpoint save event
      init_checkpoint: block
         save_evt=event(time=time,name='Checkpoint')
         call param_read('Checkpoint period',save_evt%tper,default=-1.0_WP)
         call fs%register_checkpoint(io)
         call io%add_data(PLMIN,'PLMIN')
         call io%add_data(TPLMIN,'TPLMIN')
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
         call viz%add_scalar(Umag,1,'Umag')
         call viz%add_scalar(Mach,1,'Mach')
         call viz%add_scalar(Schlieren,1,'DensityGradient')
         call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_scalar(fs%beta,1,'beta')
         call viz%add_scalar(CRRloc,1,'CRR')
         call viz%add_scalar(tauCloc,1,'tauC')
         call viz%add_scalar(PLMIN,1,'PLMIN')
         call viz%add_scalar(TPLMIN,1,'TPLMIN')
         call viz%add_surfmesh(fs%smesh,'plic')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         if (viz_evt%occurs()) call write_visualization()
      end block create_viz

      ! Create monitors
      create_monitors: block
         logical :: app
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); Etot0=Etot; dEtot=0.0_WP
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call get_impact_diagnostics()
         ! Create simulation monitor
         app=restart_monitor(trim(case_name)//'_simulation')
         mfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_simulation',restart=app)
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%Vmax,'Vmax')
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
         call mfile%write()
         ! Create impact monitor (comparison with Field et al.)
         app=restart_monitor(trim(case_name)//'_impact')
         impfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_impact',restart=app)
         call impfile%add_column(time%n,'Timestep number')
         call impfile%add_column(time%t,'Time')
         call impfile%add_column(Pwall,'Wall Pmax')
         call impfile%add_column(xPwall,'Wall Pmax x')
         call impfile%add_column(Paxis,'Wall P axis')
         call impfile%add_column(a_wet,'Wetted half-width')
         call impfile%add_column(beta_wet,'beta [deg]')
         call impfile%add_column(Vlat,'Max lateral liquid speed')
         call impfile%add_column(PLliq,'Bulk liquid PLmin')
         call impfile%add_column(xPLliq,'PLmin x')
         call impfile%add_column(yPLliq,'PLmin y')
         call impfile%add_column(fs%Qint(fs%Yg_lo),'Vapor Mass')
         call impfile%write()
         ! Create CFL monitor
         app=restart_monitor(trim(case_name)//'_cfl')
         cflfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_cfl',restart=app)
         call cflfile%add_column(time%n,'Timestep')
         call cflfile%add_column(time%t,'Time')
         call cflfile%add_column(time%dt,'dt')
         call cflfile%add_column(fs%CFLc_x,'CFLc_x')
         call cflfile%add_column(fs%CFLc_y,'CFLc_y')
         call cflfile%add_column(fs%CFLa_x,'CFLa_x')
         call cflfile%add_column(fs%CFLa_y,'CFLa_y')
         call cflfile%add_column(fs%CFLv_x,'CFLv_x')
         call cflfile%add_column(fs%CFLv_y,'CFLv_y')
         call cflfile%add_column(fs%CFLp  ,'CFLp'  )
         call cflfile%add_column(fs%CFLst ,'CFLst' )
         call cflfile%write()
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
         call consfile%add_column(fs%rhoKint,'Kinetic energy')
         call consfile%add_column(fs%nvf_guard,'VF guard cells')
         call consfile%add_column(fs%nsliver,'Sliver cells')
         call consfile%add_column(fs%nrelax_fail,'Unrelaxed cells')
         call consfile%write()
         ! Create grid monitor
         app=restart_monitor(trim(case_name)//'_grid')
         gridfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_grid',restart=app)
         call gridfile%add_column(time%n,'Timestep')
         call gridfile%add_column(time%t,'Time')
         call gridfile%add_column(amr%nlevels,'Nlvl')
         call gridfile%add_column(amr%nboxes,'Nbox')
         call gridfile%add_column(amr%ncells,'Ncell')
         call gridfile%add_column(amr%compression,'Compression')
         call gridfile%write()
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
         call tfile%write()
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
      logical :: viz_due

      ! Perform time integration
      do while (.not.time%done())

         ! Increment time, the step ending exactly on the next frame time
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         call land_on_frame()
         call time%increment()

         ! Remember old state
         call fs%store_old()

         ! Transport coefficients from the start-of-step state
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl,Cfloor=Cfloor)
         if (use_vreman) call fs%add_vreman(dt=time%dt)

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
            call fs%apply_relax_splitremix(dt=time%dt,time=time%t,CRR=CRRloc,tauC=tauCloc)

            ! Get primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do
         ! =================================================================================

         ! Stop on nonfinite or negative state
         call check_state()

         ! Running minimum of the bulk liquid pressure
         call update_plmin()

         ! Regrid if event triggers
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            ! Remade levels hold unset transport coefficients: recompute them before the next get_cfl
            call get_viscosities()
            if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl,Cfloor=Cfloor)
            if (use_vreman) call fs%add_vreman(dt=time%dt)
            call gridfile%write()
         end if

         ! Cell velocity for the impact diagnostics and the visualization
         call fs%get_cell_velocity()

         ! Visualization output at the output period and at the frame times (both checks run every step)
         viz_due=viz_evt%occurs()
         if (frame_reached()) viz_due=.true.
         if (viz_due) call write_visualization()

         ! Checkpoint save
         if (save_evt%occurs()) then
            save_checkpoint: block
               use string, only: rtoa
               call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
            end block save_checkpoint
         end if

         ! Perform and output monitoring
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=(Etot-Etot0)/Etot0
         call get_impact_diagnostics()
         call mfile%write()
         call impfile%write()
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

   !> Shorten the step so it ends exactly on the next frame time; two equal steps instead of one short one
   subroutine land_on_frame()
      implicit none
      real(WP) :: dtf
      if (frame_next.gt.size(frame_time)) return
      dtf=frame_time(frame_next)-time%t
      if (dtf.le.time%dt) then
         time%dt=dtf
      else if (dtf.lt.2.0_WP*time%dt) then
         time%dt=0.5_WP*dtf
      end if
   end subroutine land_on_frame

   !> True once per frame, on the step that ends on its time
   logical function frame_reached()
      implicit none
      frame_reached=.false.
      if (frame_next.gt.size(frame_time)) return
      if (time%t.lt.frame_time(frame_next)-1.0e-6_WP*time%dt) return
      frame_reached=.true.
      frame_next=frame_next+1
   end function frame_reached

   !> Velocity magnitude, Mach number and numerical schlieren from the current cell velocity, then write
   subroutine write_visualization()
      implicit none
      call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
      call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
      call get_schlieren()
      call viz%write(time=time%t)
   end subroutine write_visualization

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

   !> Running minimum of the liquid pressure over cells with VF>=0.5, on every level, and the time it occurred
   subroutine update_plmin()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), contiguous, pointer :: pVF(:,:,:,:),pPL(:,:,:,:),pM(:,:,:,:),pT(:,:,:,:)
      integer :: i,j,k,lvl
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while(mfi%next())
            bx=mfi%tilebox()
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPL=>fs%PL%mf(lvl)%dataptr(mfi)
            pM=>PLMIN%mf(lvl)%dataptr(mfi); pT=>TPLMIN%mf(lvl)%dataptr(mfi)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (pVF(i,j,k,1).lt.0.5_WP) cycle
               if (pPL(i,j,k,1).lt.pM(i,j,k,1)) then
                  pM(i,j,k,1)=pPL(i,j,k,1); pT(i,j,k,1)=time%t
               end if
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine update_plmin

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
      call Qprev%finalize(); call rhoUprev%finalize()
      call Umag%finalize(); call Mach%finalize(); call Schlieren%finalize()
      call CRRloc%finalize(); call tauCloc%finalize()
      call PLMIN%finalize(); call TPLMIN%finalize()
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call save_evt%finalize()
      call io%finalize()
      call mfile%finalize()
      call impfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
      call tfile%finalize()
      call cvgfile%finalize()
   end subroutine simulation_final

   !> On restart, keep the monitor rows up to the restart step and append; returns false for a fresh run or a new file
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

end module simulation
