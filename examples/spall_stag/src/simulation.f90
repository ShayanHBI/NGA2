!> 1D planar spall of water (Bogach & Utkin 2000, J. Appl. Mech. Tech. Phys. 41, 752): a right-going compression pulse reflects at a free surface into air, staggered solver, SI units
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
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt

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
   type(monitor) :: mfile,consfile,cflfile,gridfile,sfile

   !> Materials
   type(nasg),  target :: liquid
   type(bubbly_liquid), target :: bliq   !< Liquid with the dispersed void of growth-limited relief
   logical :: bubbly=.false.
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name

   !> Ambient state: liquid and air at (p0,T0)
   real(WP) :: p0,T0,rhoL0,eL0,sL0,c0,rhoA0,eA0

   !> Geometry: free surface at xfs (liquid on the left), pulse front at xf with a linear velocity ramp over Lp behind it
   real(WP) :: xfs,xf,Lp

   !> Pulse particle velocity at the front (W0/2) and the ambient-isentrope table u(p) of the right-going simple wave
   real(WP) :: u0
   !> Pulse shape: linear ramp, or sine-exp p-p0=PA*sin(pi*xi/Tp)*exp(-xi/T1p) for 0<xi<Tp with xi=(xf-x)/c0 (Kedrinskii 2005 eq. 6.12)
   character(len=str_medium) :: pulse_shape
   real(WP) :: PA,Tp,T1p
   integer :: ntab
   real(WP), dimension(:), allocatable :: ptab,utab

   !> Transport properties (constant) and subgrid models
   real(WP) :: muL,muG                !< Dynamic viscosities
   real(WP) :: kL,kG                  !< Thermal conductivities
   real(WP) :: Cartif                 !< Artificial bulk viscosity coefficient (0: off)
   real(WP) :: Cvisc                  !< Artificial shear-to-bulk viscosity ratio
   real(WP) :: max_visc_cfl           !< Viscous CFL clipping of the artificial viscosity

   !> Surface diagnostics: free-surface position and velocity, bulk-liquid pressure minimum, its running minimum, interior gas length
   real(WP) :: xsurf,Wsurf,PLliq,xPLliq,Lgas
   real(WP) :: Lvoid=0.0_WP   !< Dispersed void per area of the bubbly liquid (growth-limited relief)
   real(WP) :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP   !< Sum of the phasic total energies, its initial value and change
   real(WP) :: PLrun=huge(1.0_WP),tPLrun=0.0_WP,xPLrun=0.0_WP

   !> Tagging parameter
   real(WP) :: Rho_tag=huge(1.0_WP)
   real(WP) :: P_tag=huge(1.0_WP)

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

   !> Planar levelset of the free surface: positive in the liquid (x<xfs)
   function planar_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      G=xfs-xyz(1)
   end function planar_levelset

   !> Liquid density and specific internal energy on the ambient isentrope s=sL0 at pressure p
   subroutine isentrope_state(p,rho,e)
      real(WP), intent(in) :: p
      real(WP), intent(out) :: rho,e
      real(WP) :: Ta,Tb,Tm
      integer :: it
      ! Bisection in ln(T) for s(p,T)=sL0 (s increases with T at fixed p)
      Ta=1.0e-2_WP*T0; Tb=1.0e2_WP*T0
      do it=1,100
         Tm=sqrt(Ta*Tb)
         if (liquid%get_s_from_p_T(p=p,T=Tm,y=[1.0_WP]).gt.sL0) then
            Tb=Tm
         else
            Ta=Tm
         end if
      end do
      rho=liquid%get_rho_from_p_T(p=p,T=sqrt(Ta*Tb),y=[1.0_WP])
      e=liquid%get_e_from_p_rho(p=p,rho=rho,y=[1.0_WP])
   end subroutine isentrope_state

   !> Table of the right-going simple wave from rest: u(p)=int_p0^p dp'/(rho c) along the ambient isentrope, up to u>=u0
   subroutine build_simple_wave_table()
      use messager, only: die
      real(WP), dimension(:), allocatable :: tmp
      real(WP) :: dp,rho,e,f,fold
      integer :: n
      integer, parameter :: nmax=200000
      dp=1.0e5_WP
      allocate(ptab(nmax),utab(nmax))
      ptab(1)=p0; utab(1)=0.0_WP
      call isentrope_state(p0,rho,e); fold=1.0_WP/(rho*liquid%get_c_from_p_rho(p=p0,rho=rho,y=[1.0_WP]))
      n=1
      do while (utab(n).lt.u0)
         if (n.eq.nmax) call die('[build_simple_wave_table] Pulse velocity not reached')
         ptab(n+1)=ptab(n)+dp
         call isentrope_state(ptab(n+1),rho,e)
         f=1.0_WP/(rho*liquid%get_c_from_p_rho(p=ptab(n+1),rho=rho,y=[1.0_WP]))
         utab(n+1)=utab(n)+0.5_WP*dp*(f+fold)
         fold=f; n=n+1
      end do
      ntab=n
      allocate(tmp(ntab)); tmp=ptab(1:ntab); call move_alloc(tmp,ptab)
      allocate(tmp(ntab)); tmp=utab(1:ntab); call move_alloc(tmp,utab)
   end subroutine build_simple_wave_table

   !> Pulse particle velocity at x: linear from 0 at xf-Lp to u0 at the front xf, zero elsewhere
   function pulse_u(x) result(u)
      use mathtools, only: Pi
      real(WP), intent(in) :: x
      real(WP) :: u
      real(WP) :: xi,p,w
      integer :: n
      u=0.0_WP
      if (trim(pulse_shape).eq.'sine-exp') then
         xi=(xf-x)/c0
         if (xi.le.0.0_WP.or.xi.ge.Tp) return
         p=p0+PA*sin(Pi*xi/Tp)*exp(-xi/T1p)
         n=1
         do while (n.lt.ntab-1.and.ptab(n+1).lt.p)
            n=n+1
         end do
         w=(p-ptab(n))/(ptab(n+1)-ptab(n))
         u=(1.0_WP-w)*utab(n)+w*utab(n+1)
      else
         if (x.gt.xf-Lp.and.x.lt.xf) u=u0*(x-(xf-Lp))/Lp
      end if
   end function pulse_u

   !> Pressure of the simple wave at particle velocity u, by linear interpolation in the table
   function pulse_p(u) result(p)
      real(WP), intent(in) :: u
      real(WP) :: p,w
      integer :: n
      p=p0
      if (u.le.0.0_WP) return
      n=1
      do while (n.lt.ntab-1.and.utab(n+1).lt.u)
         n=n+1
      end do
      w=(u-utab(n))/(utab(n+1)-utab(n))
      p=(1.0_WP-w)*ptab(n)+w*ptab(n+1)
   end function pulse_p

   !> User init callback: liquid at rest at (p0,T0) carrying the pulse left of xfs, air at (p0,T0) right of it
   subroutine spall_init(solver,lvl,time,ba,dm)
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
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU
      real(WP), dimension(3) :: BL,BG
      real(WP) :: dx,dy,dz,myVF,rhoL,eL,x_cc,x_f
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
            &                              levelset=planar_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            pVF(i,j,k,1)=myVF
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            ! Liquid on the ambient isentrope at the simple-wave pressure of the local pulse velocity; air at ambient
            x_cc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx
            call isentrope_state(pulse_p(pulse_u(x_cc)),rhoL,eL)
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=myVF*rhoL
            pQ(i,j,k,3)=myVF*rhoL*eL
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoA0
            pQ(i,j,k,4)=(1.0_WP-myVF)*rhoA0*eA0
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! x-face velocity of the pulse; V and W are zero (on_init)
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            x_f=solver%amr%xlo+real(i,WP)*dx
            pU(i,j,k,1)=pulse_u(x_f)
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine spall_init

   !> Tagger based on density and pressure errors
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,    only: c_ptr,c_char
      use amrex_amr_module, only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,    only: SETtag
      use amrtag,           only: lap_error,grd_error
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pPL,pVF
      real(WP) :: rho_cc,rho_xp,rho_xm,rho_yp,rho_ym,rho_zp,rho_zm
      integer :: i,j,k
      real(WP), parameter :: Reps=1.0e-2_WP
      real(WP), parameter :: Peps=1.0e-2_WP
      tags=tags_ptr
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         tagarr=>tags%dataPtr(mfi)
         pQ =>solver%Q%mf(lvl)%dataptr(mfi)
         pPL=>solver%PL%mf(lvl)%dataptr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            ! Mixture density laplacian error
            rho_cc=sum(pQ(i  ,j,  k,  1:2))
            rho_xp=sum(pQ(i+1,j,  k,  1:2)); rho_xm=sum(pQ(i-1,j,  k,  1:2))
            rho_yp=sum(pQ(i,  j+1,k,  1:2)); rho_ym=sum(pQ(i,  j-1,k,  1:2))
            rho_zp=sum(pQ(i,  j,  k+1,1:2)); rho_zm=sum(pQ(i,  j,  k-1,1:2))
            if (lap_error(rho_cc,rho_xm,rho_xp,rho_ym,rho_yp,rho_zm,rho_zp,Reps).gt.Rho_tag) tagarr(i,j,k,1)=SETtag
            ! Liquid pressure gradient
            if (pVF(i,j,k,1).gt.0.0_WP) then
               if (grd_error(pPL(i,j,k,1),pPL(i-1,j,k,1),pPL(i+1,j,k,1),pPL(i,j-1,k,1),pPL(i,j+1,k,1),pPL(i,j,k-1,1),pPL(i,j,k+1,1),Peps).gt.P_tag) tagarr(i,j,k,1)=SETtag
            end if
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine my_tagger

   !> Finest-level diagnostics: free surface (right face of the rightmost VF>=0.5 cell) and its velocity, bulk-liquid pressure minimum, interior gas length
   subroutine get_surface_diagnostics()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_MAX,MPI_MIN,MPI_SUM
      use parallel,         only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPL,pU,pQ
      real(WP) :: dx,x,myx,myW,myPL,myxPL,buf
      integer :: lvl,i,j,k,ierr
      real(WP), parameter :: VFliq=0.5_WP
      lvl=amr%clvl(); dx=amr%dx(lvl)
      myx=-huge(1.0_WP); myW=0.0_WP; myPL=huge(1.0_WP); myxPL=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         pPL=>fs%PL%mf(lvl)%dataptr(mfi)
         pU =>fs%U%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).lt.VFliq) cycle
            x=amr%xlo+real(i+1,WP)*dx
            if (x.gt.myx) then
               myx=x; myW=pU(i+1,j,k,1)
            end if
            if (pPL(i,j,k,1).lt.myPL) then
               myPL=pPL(i,j,k,1); myxPL=x-0.5_WP*dx
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      ! Free surface and its face velocity from the rank holding it
      xsurf=myx; call MPI_ALLREDUCE(MPI_IN_PLACE,xsurf,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      buf=-huge(1.0_WP); if (myx.eq.xsurf) buf=myW
      call MPI_ALLREDUCE(buf,Wsurf,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      ! Bulk-liquid pressure minimum and its running minimum
      PLliq=myPL; call MPI_ALLREDUCE(MPI_IN_PLACE,PLliq,1,MPI_REAL_WP,MPI_MIN,amr%comm,ierr)
      buf=-huge(1.0_WP); if (myPL.eq.PLliq) buf=myxPL
      call MPI_ALLREDUCE(buf,xPLliq,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      if (PLliq.lt.PLrun) then
         PLrun=PLliq; tPLrun=time%t; xPLrun=xPLliq
      end if
      ! Gas length inside the liquid, more than two cells left of the free surface
      buf=0.0_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (amr%xlo+real(i+1,WP)*dx.lt.xsurf-2.0_WP*dx) buf=buf+(1.0_WP-pVF(i,j,k,1))*dx
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(buf,Lgas,1,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      ! Dispersed void: VF*rho*w per cell from the void species (y=cw*w, cw=1000)
      if (bubbly) then
         buf=0.0_WP
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pQ=>fs%Q%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               buf=buf+max(pQ(i,j,k,fs%Yl_lo+bliq%iw-1),0.0_WP)/bliq%cw*dx
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
         call MPI_ALLREDUCE(buf,Lvoid,1,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      end if
   end subroutine get_surface_diagnostics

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
         case_name='spall_'//trim(relaxation_type)
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: 1D along x, one finest cell thick in y and z
      create_amrgrid: block
         real(WP) :: Lx
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         amr%ny=1; amr%nz=1
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         call param_read('Domain length',Lx)
         amr%xlo=0.0_WP; amr%xhi=Lx
         amr%ylo=-0.5_WP*Lx/real(amr%nx*2**amr%maxlvl,WP); amr%yhi=-amr%ylo
         amr%zlo=-0.5_WP*Lx/real(amr%nx*2**amr%maxlvl,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.true.; amr%zper=.true.
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS, ambient state, pulse and transport parameters (SI units)
      init_eos_and_flow: block
         use mathtools, only: Pi
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         real(WP) :: GammaL,PinfL,bL,CvL,qL,qpL
         real(WP) :: GammaV,CvV,qV,qpV
         real(WP) :: GammaA,CvA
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
         ! NAGM cavitation: the liquid carries the nuclei moments M0-M3 as passive species (the NASG EOS ignores composition)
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
         ! Ambient state of liquid and air
         call param_read('Ambient pressure',p0)
         call param_read('Ambient temperature',T0)
         rhoL0=liquid%get_rho_from_p_T(p=p0,T=T0,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=p0,rho=rhoL0,y=[1.0_WP])
         sL0=liquid%get_s_from_p_T(p=p0,T=T0,y=[1.0_WP])
         c0=liquid%get_c_from_p_rho(p=p0,rho=rhoL0,y=[1.0_WP])
         rhoA0=gas%get_rho_from_p_T(p=p0,T=T0,y=[0.0_WP,1.0_WP])
         eA0=gas%get_e_from_p_rho(p=p0,rho=rhoA0,y=[0.0_WP,1.0_WP])
         ! Free surface, pulse front, pulse length and front particle velocity
         call param_read('Free surface location',xfs)
         call param_read('Pulse front location',xf)
         call param_read('Pulse shape',pulse_shape,default='linear')
         if (trim(pulse_shape).eq.'sine-exp') then
            ! Peak overpressure Pm, duration Tp and decay time T1p; PA from the peak at xi=(Tp/pi)*atan(pi*T1p/Tp)
            call param_read('Pulse amplitude',PA)
            call param_read('Pulse duration',Tp)
            call param_read('Pulse decay time',T1p)
            PA=PA/(sin(atan(Pi*T1p/Tp))*exp(-Tp/(Pi*T1p)*atan(Pi*T1p/Tp)))
            Lp=c0*Tp
            u0=1.2_WP*PA/(rhoL0*c0)
         else
            call param_read('Pulse length',Lp)
            call param_read('Pulse velocity',u0)
         end if
         if (xf.gt.xfs) call die('[simulation_init] The pulse front must lie in the liquid')
         call build_simple_wave_table()
         ! Transport properties and subgrid models
         call param_read('Liquid viscosity',muL,default=0.0_WP)
         fs%nag_mu=muL
         call param_read('Gas viscosity',muG,default=0.0_WP)
         call param_read('Liquid thermal conductivity',kL,default=0.0_WP)
         call param_read('Gas thermal conductivity',kG,default=0.0_WP)
         call param_read('Artificial bulk viscosity coefficient',Cartif,default=0.0_WP)
         call param_read('Artificial viscosity coefficient',Cvisc,default=0.0_WP)
         call param_read('Max viscous CFL',max_visc_cfl,default=0.5_WP)
         ! Log
         write(message,'("[Ambient liquid] p=",es12.5," T=",es12.5," rho=",es12.5," c=",es12.5)') p0,T0,rhoL0,c0; call log(message)
         write(message,'("[Ambient air] rho=",es12.5)') rhoA0; call log(message)
         write(message,'("[Pulse] u0=",es12.5," p(u0)=",es12.5," front=",es12.5," length=",es12.5," free surface=",es12.5)') u0,pulse_p(u0),xf,Lp,xfs; call log(message)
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
         use amrex_amr_module,     only: amrex_bc_foextrap
         use amrmpcompstag_class,  only: BC_LIQ,BC_GAS
         use messager,             only: log
         use string,               only: str_long
         use relax_igmix_sg_class, only: Prelax,PTrelax,PTgrelax,CAV_CONSTANT,CAV_CNT
         use relax_igmix_max_ent_finite_class, only: restore_faster_eq,energy_split
         character(len=str_long) :: message
         character(len=str_medium) :: closure_name,cav_name
         real(WP) :: sigma,psat0
         logical :: conv
         ! Assign materials
         fs%liq=>liquid; fs%gas=>gas
         if (bubbly) fs%liq=>bliq
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         fs%reset_vf=.false.
         call fs%initialize(amr=amr,name=trim(case_name))
         call param_read('Surface tension',sigma,default=0.0_WP)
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
               ! Relief: gate (instantaneous pTg once the bubbles would stop the tension rise) or growth (bubble growth relieves the liquid)
               block
                  character(len=str_medium) :: relief
                  call param_read('Cavitation relief',relief,default='gate')
                  fs%nag_growth=(trim(relief).eq.'growth')
                  ! Bubble inertia: shared wall velocity with R32*dU/dt+1.5*U^2=s/rho_l (otherwise the quasi-steady Rayleigh velocity)
                  if (fs%nag_growth) call param_read('Bubble inertia',fs%nag_inertia,default=.false.)
                  ! Collapse of the void: instantaneous once the walls are at rest, or inertial (walls keep their velocity, U<0)
                  block
                     character(len=str_medium) :: coll
                     call param_read('Bubble collapse',coll,default='instantaneous')
                     fs%nag_collapse_in=(fs%nag_inertia.and.trim(coll).eq.'inertial')
                  end block
               end block
               ! Gas nuclei: count, exponent and radius range of N(R0)=a*R0^-b, measured at the ambient pressure
               call param_read('Gas nuclei density',relax_model%cav_gas_N,default=0.0_WP)
               if (relax_model%cav_gas_N.gt.0.0_WP) then
                  fs%nag_gas=.true.
                  call param_read('Gas nuclei exponent',relax_model%cav_gas_b)
                  call param_read('Gas nuclei min radius',relax_model%cav_gas_Rlo)
                  call param_read('Gas nuclei max radius',relax_model%cav_gas_Rhi)
                  relax_model%cav_gas_p0=p0
               end if
            case default
               call die('[simulation_init] Cavitation model must be constant, CNT or NAGM')
            end select
            call param_read('Cavitation superheat tolerance',relax_model%Tstol,default=0.0_WP)
            call param_read('Condensation temperature tolerance',relax_model%Tctol)
            write(message,'("[Cavitation] model=",a," lambda=",es12.5," Vtau=",es12.5)') trim(cav_name),relax_model%cav_lambda,relax_model%cav_Vtau; call log(message)
         end if
         call relax_model%get_psat(T0,psat0,conv)
         write(message,'("[Saturation] psat(T0)=",es12.5," p_cav(T0)=",es12.5)') psat0,relax_model%get_p_cav(T0); call log(message)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         ! Set initial conditions
         fs%user_init=>spall_init
         ! Transmissive (foextrap) ends in x: liquid on the left, air on the right
         fs%lo_bc(1)=BC_LIQ; fs%hi_bc(1)=BC_GAS
         fs%Q%lo_bc(1,:)=amrex_bc_foextrap; fs%Q%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%lo_bc(1,:)=amrex_bc_foextrap; fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%lo_bc(1,:)=amrex_bc_foextrap; fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(1,:)=amrex_bc_foextrap; fs%W%hi_bc(1,:)=amrex_bc_foextrap
      end block create_solver

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
      end block create_workspace

      ! Initialize regridding
      init_regridding: block
         amr%lb_strat=1
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         fs%user_tagging=>my_tagger
         call param_read('Tag density error' ,Rho_tag,default=huge(1.0_WP))
         call param_read('Tag pressure error',P_tag,default=huge(1.0_WP))
         if (restarted) then
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            call fs%build_plic(time%t)
         else
            ! Fresh start: post_regrid builds momentum from the pulse face velocity and the primitive variables
            call amr%init_from_scratch(time=time%t)
            ! Phasic total energies from the internal contents written by user_init and the initial kinetic energy
            call fs%get_total_energy(time=time%t)
            call fs%build_plic(time%t)
         end if
         call get_viscosities()
         if (Cartif.gt.0.0_WP) call fs%add_viscartif(dt=time%dt,Cartif=Cartif,Cvisc=Cvisc,max_cfl=max_visc_cfl)
         call fs%get_cell_velocity()
      end block init_regridding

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
         call viz%add_scalar(fs%beta,1,'beta')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         if (viz_evt%occurs()) call viz%write(time=time%t)
      end block create_viz

      ! Create monitors
      create_monitors: block
         call fs%get_info()
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call get_surface_diagnostics()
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
         call mfile%add_column(fs%Ygmax(1),'Yvmax')
         call mfile%write()
         ! Create surface monitor: free surface, its velocity, bulk-liquid pressure minimum and its running minimum, interior gas
         sfile=monitor(amRoot=amr%amRoot,name='surface')
         call sfile%add_column(time%n,'Timestep number')
         call sfile%add_column(time%t,'Time')
         call sfile%add_column(xsurf,'Free surface x')
         call sfile%add_column(Wsurf,'Free surface W')
         call sfile%add_column(PLliq,'Bulk liquid PLmin')
         call sfile%add_column(xPLliq,'PLmin x')
         call sfile%add_column(PLrun,'Running PLmin')
         call sfile%add_column(tPLrun,'Running PLmin t')
         call sfile%add_column(xPLrun,'Running PLmin x')
         call sfile%add_column(Lgas,'Interior gas length')
         call sfile%add_column(Lvoid,'Dispersed void length')
         call sfile%write()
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
         call consfile%add_column(fs%rhoUint,'U Momentum')
         Etot=fs%Qint(3)+fs%Qint(4); Etot0=Etot; dEtot=0.0_WP
         call consfile%add_column(Etot,'Total energy')
         call consfile%add_column(dEtot,'Energy change')
         call consfile%write()
         ! Create grid monitor
         gridfile=monitor(amRoot=amr%amRoot,name='grid')
         call gridfile%add_column(time%n,'Timestep')
         call gridfile%add_column(time%t,'Time')
         call gridfile%add_column(amr%nlevels,'Nlvl')
         call gridfile%add_column(amr%ncells,'Ncell')
         call gridfile%write()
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

            ! Surface tension pressure jump on the finest-level faces
            if (fs%sigma.gt.0.0_WP) call fs%add_surface_tension_jump()

            ! RHS at the midpoint: semi-Lagrangian band transport from the old state and bulk fluxes
            call fs%get_dQdt(dQdt=dQdt,drhoUdt=drhoUdt,drhoVdt=drhoVdt,drhoWdt=drhoWdt,dt=time%dt,time=time%t)

            ! Update conserved variables from the old state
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

            ! Get primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do
         ! =================================================================================

         ! Stop on nonfinite or negative state
         call check_state()

         ! Regrid if event triggers
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            call gridfile%write()
         end if

         ! Visualization output
         if (viz_evt%occurs()) then
            call fs%get_cell_velocity()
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
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=Etot-Etot0
         call get_surface_diagnostics()
         call mfile%write()
         call sfile%write()
         call consfile%write()
         call cflfile%write()

      end do

   end subroutine simulation_run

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
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call save_evt%finalize()
      call io%finalize()
      call mfile%finalize()
      call sfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
   end subroutine simulation_final

end module simulation
