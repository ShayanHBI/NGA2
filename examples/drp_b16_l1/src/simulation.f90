!> Water drop evaporating in hot air (staggered solver): Pathak & Raessi 2018 Sec. 4.1 / Tanguy et al. 2007 Sec. 4.1,
!> 3D octant inscribed in the outer sphere r_e, outer faces from the reference model table (water_model.py), scaled fluid (fluid_fit)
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

   !> Real drop and far-field temperatures, temperature shift, density ratio, pressure, initial liquid state (shifted T)
   real(WP) :: Td0,Te,Tsh,Xrho,pamb,rhoL0,eL0

   !> Conductivities, gas species rho*D, drop radius, outer radius, initial liquid mass and volume of the full drop
   real(WP) :: kG,kL,rhoD,R0,Re,mL0,VL0

   !> Phasic dynamic viscosities
   real(WP) :: muL,muG

   !> Monitored values: mass- and volume-based (d/d0)^2 and the reference, interface T (real) and Y and the reference,
   !> evaporation rate of the full drop and the reference, probes, mixed cells, interface spread
   real(WP) :: d2m,d2v,d2_ref,TI,TI_ref,YI,YI_ref,mdot,mdot_ref,mL,mL_old,t_old,R_old
   real(WP) :: rp1,rp2,Tp1,Tp1_ref,Yp1,Yp1_ref,Tp2,Tp2_ref,Yp2,Yp2_ref,nmix,rl_max,rg_min,spread

   !> Total energy
   real(WP) :: Etot

   !> Reference solution: times, radii, drop radius, interface T+S and Y, T+S and Y at (r,t)
   real(WP), dimension(:), allocatable :: tab_time,tab_rad,tab_Rdrop,tab_TI,tab_YI
   real(WP), dimension(:,:), allocatable :: tab_T,tab_Y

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

   !> Reference field f at (t,r): bilinear in the table, t clipped to its range, linear extrapolation beyond its last radius
   real(WP) function ref2(f,t,r)
      real(WP), dimension(:,:), intent(in) :: f
      real(WP), intent(in) :: t,r
      real(WP) :: wt,wr
      integer :: n,j
      n=locate(tab_time,t); j=locate(tab_rad,r)
      wt=min(max((t-tab_time(n))/(tab_time(n+1)-tab_time(n)),0.0_WP),1.0_WP)
      wr=(r-tab_rad(j))/(tab_rad(j+1)-tab_rad(j))
      ref2=(1.0_WP-wt)*((1.0_WP-wr)*f(j,n)+wr*f(j+1,n))+wt*((1.0_WP-wr)*f(j,n+1)+wr*f(j+1,n+1))
   end function ref2

   !> Reference value of a time series f at time t (linear, t clipped to the table range)
   real(WP) function ref1(f,t)
      real(WP), dimension(:), intent(in) :: f
      real(WP), intent(in) :: t
      real(WP) :: wt
      integer :: n
      n=locate(tab_time,t)
      wt=min(max((t-tab_time(n))/(tab_time(n+1)-tab_time(n)),0.0_WP),1.0_WP)
      ref1=(1.0_WP-wt)*f(n)+wt*f(n+1)
   end function ref1

   !> Read the reference table and check that it describes this case (R0, r_e, density ratio, Te, Td0, shift)
   subroutine read_reference(fname)
      use messager, only: die
      character(len=*), intent(in) :: fname
      real(WP) :: R0t,ret,Xt,Tet,Td0t,St
      integer :: iunit,ierr,nt,nr,n
      open(newunit=iunit,file=trim(fname),status='old',action='read',iostat=ierr)
      if (ierr.ne.0) call die('[read_reference] Cannot open '//trim(fname))
      read(iunit,*)
      read(iunit,*) nt,nr,R0t,ret,Xt,Tet,Td0t,St
      allocate(tab_time(nt),tab_rad(nr),tab_Rdrop(nt),tab_TI(nt),tab_YI(nt),tab_T(nr,nt),tab_Y(nr,nt))
      read(iunit,*) tab_rad
      do n=1,nt
         read(iunit,*) tab_time(n),tab_Rdrop(n),tab_TI(n),tab_YI(n),tab_T(:,n),tab_Y(:,n)
      end do
      close(iunit)
      if (abs(R0t/R0-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table drop radius differs from Drop radius')
      if (abs(ret/Re-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table outer radius differs from Outer radius / R0')
      if (abs(Xt/Xrho-1.0_WP).gt.1.0e-6_WP) call die('[read_reference] Table density ratio differs from Density ratio')
      if (abs(Tet-Te).gt.1.0e-6_WP.or.abs(Td0t-Td0).gt.1.0e-6_WP.or.abs(St-Tsh).gt.1.0e-6_WP) call die('[read_reference] Table temperatures differ from the input')
   end subroutine read_reference

   !> Levelset of the drop centered at the origin
   function drop_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      G=R0-sqrt(xyz(1)**2+xyz(2)**2+xyz(3)**2)
   end function drop_levelset

   !> Transport properties: constant phasic conductivities and gas species rho*D, viscosity harmonic in VF
   subroutine get_viscosities()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pVisc
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pVisc=>fs%visc%mf(lvl)%dataptr(mfi)
            bx=mfi%growntilebox(fs%visc%ng)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pVisc(i,j,k,1)=0.0_WP
               if (muL.gt.0.0_WP.and.muG.gt.0.0_WP) pVisc(i,j,k,1)=1.0_WP/(pVF(i,j,k,1)/muL+(1.0_WP-pVF(i,j,k,1))/muG)
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
      call fs%beta%setval(val=0.0_WP)
      call fs%diffL%setval(val=kL)
      call fs%diffG%setval(val=kG)
      call fs%rhoDG%setval(val=rhoD)
   end subroutine get_viscosities

   !> User init callback: liquid drop at Td0+S, dry air at Te+S, at rest, uniform pressure (paper's initial state)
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
      real(WP) :: dx,dy,dz,myVF,rhoG,eG
      integer :: i,j,k
      integer, parameter :: nref=3
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      rhoG=gas%get_rho_from_p_T(p=pamb,T=Te+Tsh,y=[0.0_WP,1.0_WP])
      eG=gas%get_e_from_p_T(p=pamb,T=Te+Tsh,y=[0.0_WP,1.0_WP])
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
            ! Phasic masses and internal contents (total energies are set after init); the gas holds no vapor
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=myVF*rhoL0
            pQ(i,j,k,3)=pQ(i,j,k,1)*eL0
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoG
            pQ(i,j,k,4)=pQ(i,j,k,2)*eG
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! Face velocities at rest, ghosts included
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi); pU=0.0_WP
         pV=>solver%V%mf(lvl)%dataptr(mfi); pV=0.0_WP
         pW=>solver%W%mf(lvl)%dataptr(mfi); pW=0.0_WP
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine drop_init

   !> Outer boundaries (x-high, y-high, z-high): gas at p_amb and the reference T and Y at (t,r), without kinetic energy
   subroutine drop_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      real(WP) :: dx,dy,dz,r,TB,YB,rhoB
      integer :: i,j,k
      if (comp.ne.'Q') return
      if (face.ne.2.and.face.ne.4.and.face.ne.6) return
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
         r=sqrt((solver%amr%xlo+(real(i,WP)+0.5_WP)*dx)**2+(solver%amr%ylo+(real(j,WP)+0.5_WP)*dy)**2+(solver%amr%zlo+(real(k,WP)+0.5_WP)*dz)**2)
         TB=ref2(tab_T,time,r)
         YB=min(max(ref2(tab_Y,time,r),0.0_WP),1.0_WP)
         rhoB=gas%get_rho_from_p_T(p=pamb,T=TB,y=[YB,1.0_WP-YB])
         p(i,j,k,:)=0.0_WP
         p(i,j,k,2)=rhoB
         p(i,j,k,4)=rhoB*gas%get_e_from_p_T(p=pamb,T=TB,y=[YB,1.0_WP-YB])
         p(i,j,k,solver%Yg_lo)=rhoB*YB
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

   !> Value of a cell-centered field component in the cell containing x on the x-axis row (j=k=0), on the finest level
   !> that holds that cell, and the radius of that cell centre
   subroutine probe(field,comp,x,val,rc)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_MAX
      use parallel,         only: MPI_REAL_WP
      type(amrdata), intent(in) :: field
      integer, intent(in) :: comp
      real(WP), intent(in) :: x
      real(WP), intent(out) :: val,rc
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
            val=pF(i,0,0,comp)
         end do
         call amr%mfiter_destroy(mfi)
         call MPI_ALLREDUCE(MPI_IN_PLACE,val,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
         if (val.gt.-huge(1.0_WP)) exit
      end do
      rc=sqrt((amr%xlo+(real(i,WP)+0.5_WP)*amr%dx(lvl))**2+2.0_WP*(0.5_WP*amr%dx(lvl))**2)
   end subroutine probe

   !> Liquid mass and volume of the full drop (8 octants) from level-0 sums
   subroutine get_liquid(m,V)
      real(WP), intent(out) :: m,V
      m=8.0_WP*fs%Q%get_sum(lvl=0,comp=1)*amr%cell_vol(0)
      V=8.0_WP*fs%VF%get_sum(lvl=0)*amr%cell_vol(0)
   end subroutine get_liquid

   !> Drop diagnostics: (d/d0)^2 from the liquid mass and volume, evaporation rate over the monitor period, interface-cell
   !> means of T and Y, interface spread (outermost liquid minus innermost gas cell radius, finest cells), probes
   subroutine get_drop()
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use amrmpcompstag_class, only: VFlo,VFhi
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM,MPI_MAX,MPI_MIN
      use parallel,            only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pTG,pYg
      real(WP) :: VL,rc,R_ref,dx,sums(3)
      integer :: i,j,k,ierr,lvl
      ! Interface-cell means, mixed-cell count and interface spread on the finest level
      lvl=amr%clvl(); dx=amr%dx(lvl)
      sums=0.0_WP; rl_max=0.0_WP; rg_min=huge(1.0_WP)
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         bx=mfi%tilebox(); pVF=>fs%VF%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi); pYg=>fs%Yg%mf(lvl)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            rc=dx*sqrt((real(i,WP)+0.5_WP)**2+(real(j,WP)+0.5_WP)**2+(real(k,WP)+0.5_WP)**2)
            if (pVF(i,j,k,1).ge.VFlo) rl_max=max(rl_max,rc)
            if (pVF(i,j,k,1).le.VFhi) rg_min=min(rg_min,rc)
            if (pVF(i,j,k,1).ge.VFlo.and.pVF(i,j,k,1).le.VFhi) sums=sums+[1.0_WP,pTG(i,j,k,1),pYg(i,j,k,1)]
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,sums,3,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,rl_max,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,rg_min,1,MPI_REAL_WP,MPI_MIN,amr%comm,ierr)
      nmix=sums(1); TI=sums(2)/max(sums(1),1.0_WP)-Tsh; YI=sums(3)/max(sums(1),1.0_WP)
      spread=(rl_max-rg_min)/dx
      TI_ref=ref1(tab_TI,time%t)-Tsh; YI_ref=ref1(tab_YI,time%t)
      ! (d/d0)^2 from the liquid mass (exact for a constant-density drop) and volume, and the reference
      call get_liquid(mL,VL)
      d2m=(mL/mL0)**(2.0_WP/3.0_WP); d2v=(VL/VL0)**(2.0_WP/3.0_WP)
      R_ref=ref1(tab_Rdrop,time%t); d2_ref=(R_ref/R0)**2
      ! Evaporation rate of the full drop over the monitor period; reference from the table radius at constant density
      mdot=0.0_WP; mdot_ref=0.0_WP
      if (time%t.gt.t_old) then
         mdot=-(mL-mL_old)/(time%t-t_old)
         mdot_ref=-mL0*((R_ref/R0)**3-(R_old/R0)**3)/(time%t-t_old)
      end if
      mL_old=mL; t_old=time%t; R_old=R_ref
      ! Probes on the x-axis
      call probe(fs%TG,1,rp1,Tp1,rc); Tp1=Tp1-Tsh; Tp1_ref=ref2(tab_T,time%t,rc)-Tsh; Yp1_ref=ref2(tab_Y,time%t,rc)
      call probe(fs%Yg,1,rp1,Yp1,rc)
      call probe(fs%TG,1,rp2,Tp2,rc); Tp2=Tp2-Tsh; Tp2_ref=ref2(tab_T,time%t,rc)-Tsh; Yp2_ref=ref2(tab_Y,time%t,rc)
      call probe(fs%Yg,1,rp2,Yp2,rc)
   end subroutine get_drop

   !> Initialization of problem solver
   subroutine simulation_init
      use param,    only: param_read
      use messager, only: die
      implicit none

      ! Determine case name from the base resolution, the number of levels and an optional run label
      determine_case_name: block
         use string, only: itoa
         character(len=str_medium) :: run_label
         integer :: nx,maxlvl
         call param_read('Base nx',nx)
         call param_read('Max level',maxlvl)
         call param_read('Run label',run_label,default='')
         case_name='drp_b'//trim(itoa(nx))//'_l'//trim(itoa(maxlvl))
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: octant cube [0,L]^3 inscribed in the outer sphere, L=r_e/sqrt(3), drop at the origin
      create_amrgrid: block
         real(WP) :: L,reR0
         call param_read('Drop radius',R0)
         call param_read('Outer radius / R0',reR0)
         Re=reR0*R0; L=Re/sqrt(3.0_WP)
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         amr%ny=amr%nx; amr%nz=amr%nx
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         amr%xlo=0.0_WP; amr%xhi=L
         amr%ylo=0.0_WP; amr%yhi=L
         amr%zlo=0.0_WP; amr%zhi=L
         amr%xper=.false.; amr%yper=.false.; amr%zper=.false.
         call amr%initialize()
      end block create_amrgrid

      ! Read EoS and transport parameters (SI units, shifted temperatures)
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
         ! Air (ideal gas, carrier species 2)
         call param_read('Air gamma',GammaA)
         call param_read('Air cv',CvA)
         call gas%initialize(gamma=[GammaV,GammaA],cv=[CvV,CvA],q=[qV,0.0_WP],qp=[qpV,0.0_WP],species_names=['vapor','air  '],name='gas')
         call liquid%initialize(gamma=GammaL,pinf=PinfL,b=bL,cv=CvL,q=qL,qp=qpL,name='liquid')
         ! Max-ent pTg requires the unclamped NASG liquid
         liquid%brhomax=1.0_WP
         ! Conductivities and gas species rho*D
         call param_read('Liquid thermal conductivity',kL)
         call param_read('Gas thermal conductivity',kG)
         call param_read('Gas rhoD',rhoD)
         call param_read('Liquid viscosity',muL,default=0.0_WP)
         call param_read('Gas viscosity',muG,default=0.0_WP)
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
         ! Phasic conduction (and gas species diffusion) into interface cells
         call param_read('Conduction into mixed cells',fs%conduct_mixed,default=.false.)
         ! Pure-to-mixed faces: fluxes over the 1D distance from the pure cell centre to the interface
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
         ! Symmetry at the low faces; gas Dirichlet (Q) with zero-gradient velocity at the high faces
         fs%lo_bc(1)=BC_REFLECT; fs%hi_bc(1)=BC_GAS
         fs%lo_bc(2)=BC_REFLECT; fs%hi_bc(2)=BC_GAS
         fs%lo_bc(3)=BC_REFLECT; fs%hi_bc(3)=BC_GAS
         fs%Q%lo_bc(1,:)=amrex_bc_reflect_even; fs%Q%hi_bc(1,:)=amrex_bc_ext_dir
         fs%Q%lo_bc(2,:)=amrex_bc_reflect_even; fs%Q%hi_bc(2,:)=amrex_bc_ext_dir
         fs%Q%lo_bc(3,:)=amrex_bc_reflect_even; fs%Q%hi_bc(3,:)=amrex_bc_ext_dir
         fs%U%lo_bc(1,:)=amrex_bc_reflect_odd;  fs%U%hi_bc(1,:)=amrex_bc_foextrap
         fs%U%lo_bc(2,:)=amrex_bc_reflect_even; fs%U%hi_bc(2,:)=amrex_bc_foextrap
         fs%U%lo_bc(3,:)=amrex_bc_reflect_even; fs%U%hi_bc(3,:)=amrex_bc_foextrap
         fs%V%lo_bc(1,:)=amrex_bc_reflect_even; fs%V%hi_bc(1,:)=amrex_bc_foextrap
         fs%V%lo_bc(2,:)=amrex_bc_reflect_odd;  fs%V%hi_bc(2,:)=amrex_bc_foextrap
         fs%V%lo_bc(3,:)=amrex_bc_reflect_even; fs%V%hi_bc(3,:)=amrex_bc_foextrap
         fs%W%lo_bc(1,:)=amrex_bc_reflect_even; fs%W%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(2,:)=amrex_bc_reflect_even; fs%W%hi_bc(2,:)=amrex_bc_foextrap
         fs%W%lo_bc(3,:)=amrex_bc_reflect_odd;  fs%W%hi_bc(3,:)=amrex_bc_foextrap
         fs%user_bc=>drop_bc
         fs%user_tagging=>my_tagger
      end block create_solver

      ! Problem temperatures, initial liquid state, reference table
      init_drop: block
         use messager, only: mlog=>log
         use string,   only: str_long
         character(len=str_long) :: message
         character(len=str_medium) :: fname
         call param_read('Drop temperature',Td0)
         call param_read('Gas temperature',Te)
         call param_read('Temperature shift',Tsh)
         call param_read('Density ratio',Xrho)
         call param_read('Pressure',pamb)
         rhoL0=liquid%get_rho_from_p_T(p=pamb,T=Td0+Tsh,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=pamb,rho=rhoL0,y=[1.0_WP])
         call param_read('Probe radius 1',rp1,default=1.5_WP*R0)
         call param_read('Probe radius 2',rp2,default=2.0_WP*R0)
         call param_read('Reference table',fname)
         call read_reference(fname)
         write(message,'("[Drop] p=",es12.5," rhoL=",es12.5," rhoA(Te)=",es12.5," L=",es12.5," Re=",es12.5)') pamb,rhoL0,gas%get_rho_from_p_T(p=pamb,T=Te+Tsh,y=[0.0_WP,1.0_WP]),amr%xhi,Re
         call mlog(message)
      end block init_drop

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
      end block create_workspace

      ! Initialize grid and regridding; (d/d0)^2 is measured against the discrete initial liquid mass and volume
      init_grid: block
         amr%lb_strat=1
         ! Regrid event: the solver tags the interface band (amrvof tagging), no case tagging
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid nsteps',regrid_evt%nper)
         if (restarted) then
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            call fs%build_plic(time%t)
            call io%get_scalar('mL0',mL0)
            call io%get_scalar('VL0',VL0)
         else
            call amr%init_from_scratch(time=time%t)
            call fs%get_total_energy(time=time%t)
            call fs%build_plic(time%t)
            call get_liquid(mL0,VL0)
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
         call io%add_scalar(name='mL0',value=mL0)
         call io%add_scalar(name='VL0',value=VL0)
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
         call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_scalar(fs%UVW,1,'U')
         call viz%add_scalar(fs%UVW,2,'V')
         call viz%add_scalar(fs%UVW,3,'W')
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
         t_old=time%t; mL_old=mL0; R_old=ref1(tab_Rdrop,time%t)
         call get_drop()
         ! Simulation monitor
         app=restart_monitor('simulation_'//trim(case_name))
         mfile=monitor(amRoot=amr%amRoot,name='simulation_'//trim(case_name),restart=app)
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%Vmax,'Vmax')
         call mfile%add_column(fs%Wmax,'Wmax')
         call mfile%add_column(fs%PLmin,'PLmin')
         call mfile%add_column(fs%PLmax,'PLmax')
         call mfile%add_column(fs%TLmin,'TLmin')
         call mfile%add_column(fs%TLmax,'TLmax')
         call mfile%add_column(fs%PGmin,'PGmin')
         call mfile%add_column(fs%PGmax,'PGmax')
         call mfile%add_column(fs%TGmin,'TGmin')
         call mfile%add_column(fs%TGmax,'TGmax')
         call mfile%add_column(fs%Ygmin(1),'Yvmin')
         call mfile%add_column(fs%Ygmax(1),'Yvmax')
         if (.not.app) call mfile%write()
         ! Drop monitor: simulated and reference values (real temperatures)
         app=restart_monitor('drop_'//trim(case_name))
         dfile=monitor(amRoot=amr%amRoot,name='drop_'//trim(case_name),restart=app)
         call dfile%add_column(time%n,'Timestep number')
         call dfile%add_column(time%t,'Time')
         call dfile%add_column(d2m,'d2 mass')
         call dfile%add_column(d2v,'d2 volume')
         call dfile%add_column(d2_ref,'d2 ref')
         call dfile%add_column(TI,'T_I')
         call dfile%add_column(TI_ref,'T_I ref')
         call dfile%add_column(YI,'Y_I')
         call dfile%add_column(YI_ref,'Y_I ref')
         call dfile%add_column(mdot,'mdot')
         call dfile%add_column(mdot_ref,'mdot ref')
         call dfile%add_column(Tp1,'T probe1')
         call dfile%add_column(Tp1_ref,'T probe1 ref')
         call dfile%add_column(Yp1,'Y probe1')
         call dfile%add_column(Yp1_ref,'Y probe1 ref')
         call dfile%add_column(Tp2,'T probe2')
         call dfile%add_column(Tp2_ref,'T probe2 ref')
         call dfile%add_column(Yp2,'Y probe2')
         call dfile%add_column(Yp2_ref,'Y probe2 ref')
         call dfile%add_column(nmix,'Mixed cells')
         call dfile%add_column(spread,'Spread/dx')
         if (.not.app) call dfile%write()
         ! CFL monitor: every direction
         app=restart_monitor('cfl_'//trim(case_name))
         cflfile=monitor(amRoot=amr%amRoot,name='cfl_'//trim(case_name),restart=app)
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
         if (.not.app) call cflfile%write()
         ! Conservation monitor (open outer faces: totals change through them)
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

         ! Stop on nonfinite or negative state
         call check_state()

         ! Viscosity follows the new VF
         call get_viscosities()

         ! Regrid if event triggers; remade levels hold zero transport coefficients until get_viscosities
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
