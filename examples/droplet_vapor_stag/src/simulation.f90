!> 2D droplet in its own superheated vapor (staggered solver): quasi-steady d^2 law of a circular drop in a finite domain,
!> heat-transfer analogue of Pathak & Raessi 2018 Sec. 2 (eqs. 9-14), Dirichlet outer boundary from their Fig. 2 construction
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

   !> Visualization
   type(event) :: viz_evt
   type(amrviz) :: viz

   !> Regrid parameters
   type(event) :: regrid_evt

   !> Restart parameters
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical  :: restarted
   real(WP) :: restart_time
   integer  :: restart_step

   !> Simulation monitoring (written every Monitor period)
   type(event) :: mon_evt
   type(monitor) :: mfile,consfile,cflfile,dfile,gridfile,tfile

   !> Materials
   type(nasg),  target :: liquid
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name

   !> Saturation state, far-field temperature, and the saturated phase states
   real(WP) :: Tsat,psat,Tinf,rhoL0,eL0,rhoV0

   !> Quasi-steady solution: conductivities, vapor cp, latent heat, Spalding number B_T, decay constant, radius of the
   !> circle circumscribing the quarter domain (Pathak & Raessi Fig. 2), initial and current drop radius
   real(WP), target :: kG,kL,cpV,hlg,BT,Kd,Re,R0,Rs

   !> Monitored values: drop radius and its exact value, evaporation rate per unit depth (full drop) and its exact value,
   !> vapor temperature at two probe radii on the x-axis and their exact values, mixed cells, extreme pressures
   real(WP) :: Rs_ex,Rs_err,mdot,mdot_ex,mL,mL_old,t_old
   real(WP) :: rp1,rp2,Tp1,Tp1_ex,Tp2,Tp2_ex,nmix

   !> Total energy
   real(WP) :: Etot

   !> Initial vapor state (quasi-steady or uniform) and outer boundary values (quasi-steady or reference table)
   character(len=str_medium) :: init_gas,outer_bc

   !> Reference solution from radial_model.py: times, radii, drop radius, psi=1+cp*(T-Tsat)/hlg at (r,t)
   real(WP), dimension(:), allocatable :: tab_time,tab_rad,tab_Rdrop
   real(WP), dimension(:,:), allocatable :: tab_psi

contains

   !> Index n with x(n)<=v<x(n+1) on an increasing grid, clipped to [1,size(x)-1]
   integer function locate(x,v)
      real(WP), dimension(:), intent(in) :: x
      real(WP), intent(in) :: v
      integer :: lo,hi,mid
      lo=1; hi=size(x)
      do while (hi-lo.gt.1)
         mid=(lo+hi)/2
         if (v.ge.x(mid)) then
            lo=mid
         else
            hi=mid
         end if
      end do
      locate=lo
   end function locate

   !> Reference vapor temperature at (t,r): bilinear in the table, t clipped to its range, linear extrapolation beyond its last radius
   real(WP) function T_ref(t,r)
      real(WP), intent(in) :: t,r
      real(WP) :: wt,wr,psi
      integer :: n,j
      n=locate(tab_time,t); j=locate(tab_rad,r)
      wt=min(max((t-tab_time(n))/(tab_time(n+1)-tab_time(n)),0.0_WP),1.0_WP)
      wr=(r-tab_rad(j))/(tab_rad(j+1)-tab_rad(j))
      psi=(1.0_WP-wt)*((1.0_WP-wr)*tab_psi(j,n)+wr*tab_psi(j+1,n))+wt*((1.0_WP-wr)*tab_psi(j,n+1)+wr*tab_psi(j+1,n+1))
      T_ref=Tsat+(hlg/cpV)*(psi-1.0_WP)
   end function T_ref

   !> Reference drop radius at time t (linear in the table, t clipped to its range)
   real(WP) function Rd_ref(t)
      real(WP), intent(in) :: t
      real(WP) :: wt
      integer :: n
      n=locate(tab_time,t)
      wt=min(max((t-tab_time(n))/(tab_time(n+1)-tab_time(n)),0.0_WP),1.0_WP)
      Rd_ref=(1.0_WP-wt)*tab_Rdrop(n)+wt*tab_Rdrop(n+1)
   end function Rd_ref

   !> Read the reference table and check that it describes this case (R0, outer radius, density ratio, 1+B_T, k/(rho_v*cp))
   subroutine read_reference(fname)
      use messager, only: die
      character(len=*), intent(in) :: fname
      real(WP) :: R0t,ret,ratio,psie,Dt,dRdt
      integer :: iunit,ierr,nt,nr,n
      open(newunit=iunit,file=trim(fname),status='old',action='read',iostat=ierr)
      if (ierr.ne.0) call die('[read_reference] Cannot open '//trim(fname))
      read(iunit,*)
      read(iunit,*) nt,nr,R0t,ret,ratio,psie,Dt
      allocate(tab_time(nt),tab_rad(nr),tab_Rdrop(nt),tab_psi(nr,nt))
      read(iunit,*) tab_rad
      do n=1,nt
         read(iunit,*) tab_time(n),tab_Rdrop(n),dRdt,tab_psi(:,n)
      end do
      close(iunit)
      if (abs(R0t/R0-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table drop radius differs from Drop radius')
      if (abs(ret/Re-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table outer radius differs from sqrt(2)*Domain length')
      if (abs(ratio/(rhoL0/rhoV0)-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table density ratio differs from rhoL/rhoV at saturation')
      if (abs(psie/(1.0_WP+BT)-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table psi_e differs from 1+B_T')
      if (abs(Dt/(kG/(rhoV0*cpV))-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table D differs from k/(rhoV*cpV)')
   end subroutine read_reference

   !> Exponent of the quasi-steady temperature profile for drop radius R: A=ln(1+B_T)/ln(Re/R) (analogue of eq. 14)
   real(WP) function A_qs(R)
      real(WP), intent(in) :: R
      A_qs=log(1.0_WP+BT)/log(Re/R)
   end function A_qs

   !> Quasi-steady vapor temperature at radius r around a drop of radius Rd: Tsat+(hlg/cp)*((r/Rd)^A-1)
   real(WP) function T_qs(r,Rd)
      real(WP), intent(in) :: r,Rd
      T_qs=Tsat
      if (r.gt.Rd) T_qs=Tsat+(hlg/cpV)*((r/Rd)**A_qs(Rd)-1.0_WP)
   end function T_qs

   !> Quasi-steady evaporation rate per unit depth of the full drop: 2*pi*(k/cp)*ln(1+B_T)/ln(Re/R) (analogue of eq. 10)
   real(WP) function mdot_qs(R)
      real(WP), intent(in) :: R
      mdot_qs=2.0_WP*acos(-1.0_WP)*(kG/cpV)*A_qs(R)
   end function mdot_qs

   !> Radial vapor velocity at radius r around a drop of radius Rd: constant mass flow rate through every circle
   real(WP) function u_qs(r,Rd)
      real(WP), intent(in) :: r,Rd
      u_qs=0.0_WP
      if (r.gt.Rd) u_qs=mdot_qs(Rd)/(2.0_WP*acos(-1.0_WP)*r*gas%get_rho_from_p_T(p=psat,T=T_qs(r,Rd),y=[1.0_WP,0.0_WP]))
   end function u_qs

   !> Integrated drop decay (analogue of eq. 12): F(R)=R^2/2*(ln(Re/R)+1/2), F(R0)-F(R)=Kd*t
   real(WP) function F_qs(R)
      real(WP), intent(in) :: R
      F_qs=0.5_WP*R**2*(log(Re/R)+0.5_WP)
   end function F_qs

   !> Exact drop radius at time t (bisection on F, monotonic for R<Re/sqrt(e)); zero once the drop is gone
   real(WP) function R_exact(t)
      real(WP), intent(in) :: t
      real(WP) :: a,b,Ft
      integer :: it
      R_exact=0.0_WP
      Ft=F_qs(R0)-Kd*t
      if (Ft.le.0.0_WP) return
      a=0.0_WP; b=R0
      do it=1,200
         R_exact=0.5_WP*(a+b)
         if (F_qs(R_exact).gt.Ft) then
            b=R_exact
         else
            a=R_exact
         end if
      end do
   end function R_exact

   !> Levelset of the drop centered at the origin (2D)
   function drop_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      G=R0-sqrt(xyz(1)**2+xyz(2)**2)
   end function drop_levelset

   !> Compute viscosities and heat diffusivities: no viscosity, constant phasic conductivities
   subroutine get_viscosities()
      call fs%visc%setval(val=0.0_WP)
      call fs%beta%setval(val=0.0_WP)
      call fs%diffL%setval(val=kL)
      call fs%diffG%setval(val=kG)
   end subroutine get_viscosities

   !> User init callback: saturated liquid drop at rest, vapor at the quasi-steady temperature and radial velocity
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
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pVF,pCL,pCG,pU,pV
      real(WP), dimension(3) :: BL,BG
      real(WP) :: dx,dy,dz,myVF,TG,rhoG,xf,yf,r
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
            &                              levelset=drop_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            pVF(i,j,k,1)=myVF
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            ! Vapor at the quasi-steady temperature of its barycenter radius, or at the far-field temperature
            TG=T_qs(sqrt(BG(1)**2+BG(2)**2),R0)
            if (trim(init_gas).eq.'uniform') TG=Tinf
            rhoG=gas%get_rho_from_p_T(p=psat,T=TG,y=[1.0_WP,0.0_WP])
            ! Phasic masses and internal contents (total energies are set after init), pure vapor
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=myVF*rhoL0
            pQ(i,j,k,3)=pQ(i,j,k,1)*eL0
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoG
            pQ(i,j,k,4)=pQ(i,j,k,2)*gas%get_e_from_p_T(p=psat,T=TG,y=[1.0_WP,0.0_WP])
            pQ(i,j,k,solver%Yg_lo)=pQ(i,j,k,2)
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! Face velocities, ghosts included: radial vapor velocity outside the drop, liquid at rest; uniform start at rest
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            xf=solver%amr%xlo+real(i,WP)*dx; yf=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy; r=sqrt(xf**2+yf**2)
            pU(i,j,k,1)=0.0_WP
            if (r.gt.R0.and.trim(init_gas).ne.'uniform') pU(i,j,k,1)=u_qs(r,R0)*xf/r
         end do; end do; end do
         pV=>solver%V%mf(lvl)%dataptr(mfi)
         do k=lbound(pV,3),ubound(pV,3); do j=lbound(pV,2),ubound(pV,2); do i=lbound(pV,1),ubound(pV,1)
            xf=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx; yf=solver%amr%ylo+real(j,WP)*dy; r=sqrt(xf**2+yf**2)
            pV(i,j,k,1)=0.0_WP
            if (r.gt.R0.and.trim(init_gas).ne.'uniform') pV(i,j,k,1)=u_qs(r,R0)*yf/r
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine drop_init

   !> Outer boundaries (x-high, y-high): vapor at psat and the quasi-steady temperature of the current drop radius
   !> (Dirichlet values from the circle circumscribing the domain, Pathak & Raessi Fig. 2)
   !> or the reference temperature at (t,r) without kinetic energy (about 1e-9 of the internal energy)
   subroutine drop_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      real(WP) :: dx,dy,xc,yc,r,TB,rhoB
      integer :: i,j,k
      if (comp.ne.'Q') return
      if (face.ne.2.and.face.ne.4) return
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl)
      do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
         xc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx; yc=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy; r=sqrt(xc**2+yc**2)
         p(i,j,k,:)=0.0_WP
         if (trim(outer_bc).eq.'reference') then
            TB=T_ref(time,r)
            rhoB=gas%get_rho_from_p_T(p=psat,T=TB,y=[1.0_WP,0.0_WP])
            p(i,j,k,4)=rhoB*gas%get_e_from_p_T(p=psat,T=TB,y=[1.0_WP,0.0_WP])
         else
            TB=T_qs(r,Rs)
            rhoB=gas%get_rho_from_p_T(p=psat,T=TB,y=[1.0_WP,0.0_WP])
            p(i,j,k,4)=rhoB*(gas%get_e_from_p_T(p=psat,T=TB,y=[1.0_WP,0.0_WP])+0.5_WP*u_qs(r,Rs)**2)
         end if
         p(i,j,k,2)=rhoB
         p(i,j,k,solver%Yg_lo)=rhoB
      end do; end do; end do
   end subroutine drop_bc

   !> Tagger: refine the interfacial (mixed) cells only; clears the solver's interface buffer band
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,       only: c_ptr,c_char
      use amrex_amr_module,    only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,       only: SETtag,CLRtag
      use amrmpcompstag_class, only: VFlo,VFhi
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
      integer :: i,j,k
      tags=tags_ptr
      call solver%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         tagarr=>tags%dataPtr(mfi)
         pVF=>solver%VF%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).ge.VFlo.and.pVF(i,j,k,1).le.VFhi) then
               tagarr(i,j,k,1)=SETtag
            else
               tagarr(i,j,k,1)=CLRtag
            end if
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine my_tagger

   !> Value of a cell-centered field in the cell containing x on the first row (y and z: first cell)
   !> on the finest level that holds that cell, and the centre (xc,yc) of that cell
   subroutine probe(field,x,val,xc,yc)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_MAX
      use parallel,         only: MPI_REAL_WP
      type(amrdata), intent(in) :: field
      real(WP), intent(in) :: x
      real(WP), intent(out) :: val,xc,yc
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pF
      integer :: lvl,i,ierr
      do lvl=amr%clvl(),0,-1
         val=-huge(1.0_WP)
         i=min(floor((x-amr%xlo)/amr%dx(lvl)),nint((amr%xhi-amr%xlo)/amr%dx(lvl))-1)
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
         if (val.gt.-huge(1.0_WP)) exit
      end do
      xc=amr%xlo+(real(i,WP)+0.5_WP)*amr%dx(lvl); yc=amr%ylo+0.5_WP*amr%dy(lvl)
   end subroutine probe

   !> Drop radius from the liquid volume of the quarter domain
   subroutine get_radius()
      Rs=sqrt(4.0_WP*fs%VF%get_sum(lvl=0)*amr%dx(0)*amr%dy(0)/acos(-1.0_WP))
   end subroutine get_radius

   !> Drop diagnostics: radius, evaporation rate from the liquid mass change over the monitor period, probe temperatures
   subroutine get_drop()
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use amrmpcompstag_class, only: VFlo,VFhi
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,            only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
      real(WP) :: xc,yc
      integer :: i,j,k,ierr
      ! Number of mixed cells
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
      ! Radius and its exact value
      call get_radius()
      Rs_ex=R_exact(time%t)
      if (trim(outer_bc).eq.'reference') Rs_ex=Rd_ref(time%t)
      Rs_err=Rs/Rs_ex-1.0_WP
      ! Evaporation rate per unit depth of the full drop (4 quarters)
      mL=4.0_WP*fs%Q%get_sum(lvl=0,comp=1)*amr%dx(0)*amr%dy(0)
      mdot=0.0_WP
      if (time%t.gt.t_old) mdot=-(mL-mL_old)/(time%t-t_old)
      mL_old=mL; t_old=time%t
      mdot_ex=mdot_qs(Rs)
      ! Probe temperatures at the cell centres of the first row
      call probe(fs%TG,rp1,Tp1,xc,yc)
      Tp1_ex=T_qs(sqrt(xc**2+yc**2),Rs)
      if (trim(outer_bc).eq.'reference') Tp1_ex=T_ref(time%t,sqrt(xc**2+yc**2))
      call probe(fs%TG,rp2,Tp2,xc,yc)
      Tp2_ex=T_qs(sqrt(xc**2+yc**2),Rs)
      if (trim(outer_bc).eq.'reference') Tp2_ex=T_ref(time%t,sqrt(xc**2+yc**2))
   end subroutine get_drop

   !> Initialization of problem solver
   subroutine simulation_init
      use param,    only: param_read
      use messager, only: die
      implicit none

      ! Determine case name from the resolution and an optional run label
      determine_case_name: block
         use string, only: itoa
         character(len=str_medium) :: run_label
         integer :: nx,maxlvl
         call param_read('Base nx',nx)
         call param_read('Max level',maxlvl)
         call param_read('Run label',run_label,default='')
         case_name='drp_nx'//trim(itoa(nx))
         ! AMR runs carry their number of levels, single-level runs keep the base name
         if (maxlvl.gt.0) case_name=trim(case_name)//'_lvl'//trim(itoa(maxlvl))
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: quarter domain [0,L]^2 with the drop at the origin, one finest-level cell thick in z
      create_amrgrid: block
         real(WP) :: L
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         amr%ny=amr%nx; amr%nz=1
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         call param_read('Domain length',L)
         amr%xlo=0.0_WP; amr%xhi=L
         amr%ylo=0.0_WP; amr%yhi=L
         amr%zlo=-0.5_WP*L/real(amr%nx*2**amr%maxlvl,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.false.; amr%zper=.true.
         call amr%initialize()
         ! Circle circumscribing the quarter domain
         Re=sqrt(2.0_WP)*L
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
         use amrex_amr_module,     only: amrex_bc_reflect_even,amrex_bc_reflect_odd,amrex_bc_foextrap,amrex_bc_ext_dir
         use amrmpcompstag_class,  only: BC_REFLECT,BC_GAS
         use relax_igmix_sg_class, only: PTgrelax
         ! Assign materials
         fs%liq=>liquid; fs%gas=>gas
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         fs%reset_vf=.false.
         ! Create flow solver
         call fs%initialize(amr=amr,name=trim(case_name))
         fs%sigma=0.0_WP
         call param_read('Sliver fraction',fs%sliver_frac,default=fs%sliver_frac)
         ! Split-remix: rigid remix (default), VF relaxation band
         call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
         ! Phasic conduction into interface cells
         call param_read('Conduction into mixed cells',fs%conduct_mixed,default=.false.)
         ! Pure-to-mixed faces: heat flux over the 1D distance from the pure cell centre to the interface
         call param_read('Interface distance conduction',fs%conduct_dist,default=.false.)
         ! Relaxation model: species 1=vapor (transported), 2=air (carrier); pTg at instantaneous rates
         call param_read('Relaxation type',relaxation_type,default='pTg')
         if (trim(relaxation_type).ne.'pTg') call die('[simulation_init] The evaporating drop needs pTg relaxation')
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         relax_model%model=PTgrelax
         call param_read('Cavitation pressure threshold',relax_model%p_cav)
         call param_read('Condensation temperature tolerance',relax_model%Tctol)
         call param_read('Cavitation superheat tolerance',relax_model%Tstol,default=0.0_WP)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         ! Initial conditions
         fs%user_init=>drop_init
         ! Symmetry at x-low and y-low; vapor Dirichlet (Q) with zero-gradient velocity at x-high and y-high
         fs%lo_bc(1)=BC_REFLECT; fs%hi_bc(1)=BC_GAS
         fs%lo_bc(2)=BC_REFLECT; fs%hi_bc(2)=BC_GAS
         fs%Q%lo_bc(1,:)=amrex_bc_reflect_even; fs%Q%hi_bc(1,:)=amrex_bc_ext_dir
         fs%Q%lo_bc(2,:)=amrex_bc_reflect_even; fs%Q%hi_bc(2,:)=amrex_bc_ext_dir
         fs%U%lo_bc(1,:)=amrex_bc_reflect_odd;  fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%lo_bc(2,:)=amrex_bc_reflect_even; fs%U%hi_bc(2,:)=amrex_bc_foextrap
         fs%V%lo_bc(1,:)=amrex_bc_reflect_even; fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%lo_bc(2,:)=amrex_bc_reflect_odd;  fs%V%hi_bc(2,:)=amrex_bc_foextrap
         fs%W%lo_bc(1,:)=amrex_bc_reflect_even; fs%W%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(2,:)=amrex_bc_reflect_even; fs%W%hi_bc(2,:)=amrex_bc_foextrap
         fs%user_bc=>drop_bc
         fs%user_tagging=>my_tagger
      end block create_solver

      ! Saturation state from the relaxation model, quasi-steady solution from the EOS at saturation
      init_drop: block
         use messager, only: mlog=>log
         use string,   only: str_long
         character(len=str_long) :: message
         real(WP) :: dTinf
         logical :: conv
         call param_read('Saturation temperature',Tsat)
         call param_read('Far-field superheat',dTinf)
         call param_read('Drop radius',R0)
         Tinf=Tsat+dTinf
         call relax_model%get_psat(Tsat,psat,conv)
         if (.not.conv) call die('[simulation_init] No saturation pressure at Tsat')
         rhoL0=liquid%get_rho_from_p_T(p=psat,T=Tsat,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=psat,rho=rhoL0,y=[1.0_WP])
         rhoV0=gas%get_rho_from_p_T(p=psat,T=Tsat,y=[1.0_WP,0.0_WP])
         cpV=gas%cp(1)
         hlg=gas%get_h_from_p_T(p=psat,T=Tsat,y=[1.0_WP,0.0_WP])-liquid%get_h_from_p_T(p=psat,T=Tsat,y=[1.0_WP])
         BT=cpV*dTinf/hlg
         Kd=kG*log(1.0_WP+BT)/(rhoL0*cpV)
         Rs=R0
         call param_read('Probe radius 1',rp1,default=1.5_WP*R0)
         call param_read('Probe radius 2',rp2,default=3.0_WP*R0)
         ! Initial vapor state and outer boundary values
         call param_read('Initial gas state',init_gas,default='quasi-steady')
         if (trim(init_gas).ne.'quasi-steady'.and.trim(init_gas).ne.'uniform') call die('[simulation_init] Initial gas state: quasi-steady or uniform')
         call param_read('Outer boundary',outer_bc,default='quasi-steady')
         if (trim(outer_bc).ne.'quasi-steady'.and.trim(outer_bc).ne.'reference') call die('[simulation_init] Outer boundary: quasi-steady or reference')
         if (trim(outer_bc).eq.'reference') then
            reference_table: block
               character(len=str_medium) :: fname
               call param_read('Reference table',fname)
               call read_reference(fname)
            end block reference_table
         end if
         write(message,'("[Drop] Tsat=",es12.5," psat=",es12.5," Tinf=",es12.5," rhoL=",es12.5," rhoV=",es12.5)') Tsat,psat,Tinf,rhoL0,rhoV0; call mlog(message)
         write(message,'("[Drop] cpV=",es12.5," hlg=",es12.5," B_T=",es12.5," Re=",es12.5," mdot(R0)=",es12.5)') cpV,hlg,BT,Re,mdot_qs(R0); call mlog(message)
         write(message,'("[Drop] lifetime=",es12.5," Ja_g=",es12.5," Re^2/alphaV=",es12.5)') F_qs(R0)/Kd,BT*rhoV0/rhoL0,Re**2*rhoV0*cpV/kG; call mlog(message)
      end block init_drop

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
      end block create_workspace

      ! Initialize grid and regridding; the exact solution starts from the discrete initial liquid volume
      init_grid: block
         amr%lb_strat=1
         ! Regrid event: the solver tags the interface band (amrvof tagging), no case tagging
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         if (restarted) then
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            call fs%build_plic(time%t)
            ! Discrete initial radius of the fresh start
            call io%get_scalar('R0',R0)
            call get_radius()
         else
            call amr%init_from_scratch(time=time%t)
            call fs%get_total_energy(time=time%t)
            call fs%build_plic(time%t)
            call get_radius(); R0=Rs
         end if
         call get_viscosities()
         call fs%get_cell_velocity()
      end block init_grid

      ! Initialize checkpoint save event
      init_checkpoint: block
         save_evt=event(time=time,name='Checkpoint')
         call param_read('Checkpoint period',save_evt%tper,default=-1.0_WP)
         call fs%register_checkpoint(io)
         call io%add_scalar(name='dt',value=time%dt)
         call io%add_scalar(name='R0',value=R0)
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
         call viz%add_surfmesh(fs%smesh,'plic')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         if (viz_evt%occurs()) call viz%write(time=time%t)
      end block create_viz

      ! Create monitors
      create_monitors: block
         logical :: app
         mon_evt=event(time=time,name='Monitor output')
         call param_read('Monitor period',mon_evt%tper)
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4)
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         mL_old=4.0_WP*fs%Q%get_sum(lvl=0,comp=1)*amr%dx(0)*amr%dy(0); t_old=time%t
         call get_drop()
         ! Simulation monitor
         app=restart_monitor('simulation_'//trim(case_name))
         mfile=monitor(amRoot=amr%amRoot,name='simulation_'//trim(case_name),restart=app)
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
         if (.not.app) call mfile%write()
         ! Drop monitor: simulated and exact values
         app=restart_monitor('drop_'//trim(case_name))
         dfile=monitor(amRoot=amr%amRoot,name='drop_'//trim(case_name),restart=app)
         call dfile%add_column(time%n,'Timestep number')
         call dfile%add_column(time%t,'Time')
         call dfile%add_column(Rs,'R')
         call dfile%add_column(Rs_ex,'R exact')
         call dfile%add_column(Rs_err,'R/R_ex-1')
         call dfile%add_column(mdot,'mdot')
         call dfile%add_column(mdot_ex,'mdot qs(R)')
         call dfile%add_column(Tp1,'T probe1')
         call dfile%add_column(Tp1_ex,'T probe1 '//merge('ref','qs ',trim(outer_bc).eq.'reference'))
         call dfile%add_column(Tp2,'T probe2')
         call dfile%add_column(Tp2_ex,'T probe2 '//merge('ref','qs ',trim(outer_bc).eq.'reference'))
         call dfile%add_column(nmix,'Mixed cells')
         if (.not.app) call dfile%write()
         ! CFL monitor
         app=restart_monitor('cfl_'//trim(case_name))
         cflfile=monitor(amRoot=amr%amRoot,name='cfl_'//trim(case_name),restart=app)
         call cflfile%add_column(time%n,'Timestep')
         call cflfile%add_column(time%t,'Time')
         call cflfile%add_column(time%dt,'dt')
         call cflfile%add_column(fs%CFLc_x,'CFLc_x')
         call cflfile%add_column(fs%CFLa_x,'CFLa_x')
         call cflfile%add_column(fs%CFLv_x,'CFLv_x')
         if (.not.app) call cflfile%write()
         ! Conservation monitor
         app=restart_monitor('conservation_'//trim(case_name))
         consfile=monitor(amRoot=amr%amRoot,name='conservation_'//trim(case_name),restart=app)
         call consfile%add_column(time%n,'Timestep number')
         call consfile%add_column(time%t,'Time')
         call consfile%add_column(fs%VFint,'VFint')
         call consfile%add_column(fs%Qint(1),'Liquid Mass')
         call consfile%add_column(fs%Qint(2),'Gas Mass')
         call consfile%add_column(fs%Qint(fs%Yg_lo),'Vapor Mass')
         call consfile%add_column(Etot,'Total energy')
         call consfile%add_column(fs%nvf_guard,'VF guard cells')
         call consfile%add_column(fs%nsliver,'Sliver cells')
         if (.not.app) call consfile%write()
         ! Grid monitor
         app=restart_monitor('grid_'//trim(case_name))
         gridfile=monitor(amRoot=amr%amRoot,name='grid_'//trim(case_name),restart=app)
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
         ! Timing monitor: wall time spent over each monitor period
         app=restart_monitor('timing_'//trim(case_name))
         tfile=monitor(amRoot=amr%amRoot,name='timing_'//trim(case_name),restart=app)
         call tfile%add_column(time%n,'Timestep')
         call tfile%add_column(time%t,'Time')
         call tfile%add_column(fs%wtmax_dQdt,'dQdt_max')
         call tfile%add_column(fs%wtmax_slflux,'slflux_max')
         call tfile%add_column(fs%wtmax_prim,'prim_max')
         call tfile%add_column(fs%wtmax_plic,'plic_max')
         call tfile%add_column(fs%wtmax_relax,'relax_max')
         if (.not.app) call tfile%write()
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
            call fs%Q%lincomb   (a=1.0_WP,src1=fs%Qold   ,b=time%dt,src2=dQdt)
            call fs%rhoU%lincomb(a=1.0_WP,src1=fs%rhoUold,b=time%dt,src2=drhoUdt)
            call fs%rhoV%lincomb(a=1.0_WP,src1=fs%rhoVold,b=time%dt,src2=drhoVdt)
            call fs%rhoW%lincomb(a=1.0_WP,src1=fs%rhoWold,b=time%dt,src2=drhoWdt)
            call fs%Q%average_down(); call fs%Q%fill(time=time%t)

            ! Phasic total energies of the new iterate
            call fs%get_energy(dt=time%dt,time=time%t)

            ! Rebuild PLIC of the new iterate
            call fs%build_plic(time=time%t)

            ! Relaxation
            call fs%apply_relax_splitremix(dt=time%dt,time=time%t)

            ! Primitive variables
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            time%it=time%it+1

         end do
         ! =================================================================================

         ! Drop radius for the outer boundary values of the next step
         call get_radius()

         ! Stop on nonfinite or negative state
         call check_state()

         ! Regrid if event triggers; remade levels hold zero conductivities until get_viscosities
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            call get_viscosities()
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

         ! Monitoring
         if (mon_evt%occurs().or.time%done()) then
            call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4)
            call get_drop()
            call mfile%write()
            call dfile%write()
            call consfile%write()
            call cflfile%write()
            call gridfile%write()
            call tfile%write()
         end if

      end do

      ! Save the final checkpoint
      save_final_checkpoint: block
         use string, only: rtoa
         call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
      end block save_final_checkpoint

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
      call regrid_evt%finalize()
      call fs%finalize()
      call dQdt%finalize(); call drhoUdt%finalize(); call drhoVdt%finalize(); call drhoWdt%finalize()
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call save_evt%finalize()
      call io%finalize()
      call mon_evt%finalize()
      call mfile%finalize()
      call dfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
      call tfile%finalize()
   end subroutine simulation_final

end module simulation
