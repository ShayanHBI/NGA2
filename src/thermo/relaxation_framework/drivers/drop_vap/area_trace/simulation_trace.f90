!> Drop evaporating in air (staggered solver, coupled heat and mass step): 3D octant of a fictitious fast fluid against the transient radial model
!> of Pathak & Raessi 2018 (reference table); input variants: 2D quarter drop, drop in its own vapor, uniform or quasi-steady start, local pTg relaxation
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
   type(amrdata) :: dQdt,drhoUdt,drhoVdt,drhoWdt

   !> Visualization fields: velocity magnitude, Mach number, VF-averaged mixture temperature
   type(amrdata) :: Umag,Mach,Tmix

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

   !> Simulation monitoring
   type(monitor) :: mfile,consfile,cflfile,dfile,gridfile,tfile,cvgfile

   !> Sub-iteration convergence: max over components of |X^{k+1}-X^k|/|X^{k+1}| (L-infinity)
   real(WP) :: cvgQ,cvgU
   type(amrdata) :: Qprev,rhoUprev

   !> Materials
   type(nasg),  target :: liquid
   type(igmix), target :: gas

   !> Relaxation model
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model
   character(len=str_medium) :: relaxation_type,case_name

   !> Coupled heat and mass step of the interfacial cells: thermal rate, conductances of the plane, and its monitored values
   !> (step values of apply_heat_step, sums over the steps of the evaporated mass and of the failed, held, evaporated and condensed cells)
   logical :: coupled_step
   type(amrdata) :: R_T,RA
   integer :: dtest=0
   type(amrdata) :: stg   ! scratch diag: VF after transport, 1st relax, heat step
   type(monitor) :: msfile
   real(WP), dimension(4) :: hs=0.0_WP
   real(WP), dimension(6) :: ms=0.0_WP
   real(WP), target :: ms_acc=0.0_WP,nfail=0.0_WP,nheld=0.0_WP,nevap=0.0_WP,ncond=0.0_WP

   !> Dimension (2: quarter domain one finest cell thick in z, 3: octant cube)
   integer :: ndim

   !> Real drop and far-field temperatures, temperature shift, far-field vapor mass fraction, density ratio, pressure,
   !> initial liquid state (shifted T)
   real(WP) :: Td0,Te,Tsh,Ye,Xrho,pamb,rhoL0,eL0

   !> Conductivities, gas species rho*D, drop radius, outer radius, initial liquid mass and volume of the full drop
   real(WP) :: kG,kL,rhoD,R0,Re
   real(WP), target :: mL0,VL0

   !> Phasic dynamic viscosities
   real(WP) :: muL,muG

   !> Initial gas state (uniform, quasi-steady or reference) and outer boundary values (reference or quasi-steady)
   character(len=str_medium) :: init_gas,outer_bc

   !> Start from the reference solution: start time, drop radius and its rate there (Rini=R0 otherwise)
   real(WP) :: tini,Rini,Rdotini

   !> 2D quasi-steady solution in the own vapor: vapor cp, latent heat, Spalding number B_T, decay constant,
   !> discrete initial and current drop radius
   real(WP) :: cpV,hlg,BT,Kd,Rq0,Rs

   !> Monitored values: mass- and volume-based (d/d0)^2 and the reference, interface T (real) and Y and the reference,
   !> evaporation rate of the full drop (per unit depth in 2D) and the reference, probes, mixed cells, interface spread
   real(WP) :: d2m,d2v,d2_ref,TI,TI_ref,YI,YI_ref,mdot,mdot_ref,mL,mL_old,t_old,R_old
   real(WP) :: TI_pl=0.0_WP,YI_pl=0.0_WP   !< Area means of T (real) and Y_v at the interface plane, coupled step
   real(WP) :: rp1,rp2,Tp1,Tp1_ref,Yp1,Yp1_ref,Tp2,Tp2_ref,Yp2,Yp2_ref,nmix,rl_max,rg_min,spread

   !> Liquid temperature (real) in the drop-centre cell and the reference
   real(WP) :: Tc,Tc_ref

   !> Mixture total energy, the sum of the phasic total energies (open outer faces: it also changes through them)
   real(WP), target :: Etot=0.0_WP,Etot0=0.0_WP,dEtot=0.0_WP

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

   !> Exponent of the 2D quasi-steady vapor temperature for drop radius R: A=ln(1+B_T)/ln(Re/R) (analogue of PR eq. 14)
   real(WP) function A_qs(R)
      real(WP), intent(in) :: R
      A_qs=log(1.0_WP+BT)/log(Re/R)
   end function A_qs

   !> 2D quasi-steady vapor temperature at radius r around a drop of radius Rd: Td0+(hlg/cp)*((r/Rd)^A-1)
   real(WP) function T_qs(r,Rd)
      real(WP), intent(in) :: r,Rd
      T_qs=Td0
      if (r.gt.Rd) T_qs=Td0+(hlg/cpV)*((r/Rd)**A_qs(Rd)-1.0_WP)
   end function T_qs

   !> 2D quasi-steady evaporation rate per unit depth of the full drop: 2*pi*(k/cp)*ln(1+B_T)/ln(Re/R) (analogue of PR eq. 10)
   real(WP) function mdot_qs(R)
      real(WP), intent(in) :: R
      mdot_qs=2.0_WP*acos(-1.0_WP)*(kG/cpV)*A_qs(R)
   end function mdot_qs

   !> 2D quasi-steady radial vapor velocity at radius r around a drop of radius Rd: constant mass flow rate through every circle
   real(WP) function u_qs(r,Rd)
      real(WP), intent(in) :: r,Rd
      u_qs=0.0_WP
      if (r.gt.Rd) u_qs=mdot_qs(Rd)/(2.0_WP*acos(-1.0_WP)*r*gas%get_rho_from_p_T(p=pamb,T=T_qs(r,Rd),y=[1.0_WP,0.0_WP]))
   end function u_qs

   !> Integrated 2D drop decay (analogue of PR eq. 12): F(R)=R^2/2*(ln(Re/R)+1/2), F(R0)-F(R)=Kd*t
   real(WP) function F_qs(R)
      real(WP), intent(in) :: R
      F_qs=0.5_WP*R**2*(log(Re/R)+0.5_WP)
   end function F_qs

   !> Exact 2D quasi-steady drop radius at time t (bisection on F, monotonic for R<Re/sqrt(e)); zero once the drop is gone
   real(WP) function R_exact(t)
      real(WP), intent(in) :: t
      real(WP) :: a,b,Ft
      integer :: it
      R_exact=0.0_WP
      Ft=F_qs(Rq0)-Kd*t
      if (Ft.le.0.0_WP) return
      a=0.0_WP; b=Rq0
      do it=1,200
         R_exact=0.5_WP*(a+b)
         if (F_qs(R_exact).gt.Ft) then
            b=R_exact
         else
            a=R_exact
         end if
      end do
   end function R_exact

   !> Levelset of the drop centered at the origin (circle in 2D, sphere in 3D)
   function drop_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      if (ndim.eq.3) then
         G=Rini-sqrt(xyz(1)**2+xyz(2)**2+xyz(3)**2)
      else
         G=Rini-sqrt(xyz(1)**2+xyz(2)**2)
      end if
   end function drop_levelset

   !> Initial radial gas velocity at radius r: 2D quasi-steady, or the reference model's Stefan flow (1-X)*dR/dt*(R/r)^(ndim-1)
   real(WP) function u_init(r)
      real(WP), intent(in) :: r
      u_init=0.0_WP
      if (r.le.Rini) return
      if (trim(init_gas).eq.'quasi-steady') u_init=u_qs(r,R0)
      if (trim(init_gas).eq.'reference') u_init=(1.0_WP-Xrho)*Rdotini*(Rini/r)**(ndim-1)
      ! Scratch test: velocity of the 1D model with the gas density of the EOS
      eos_start: block
         real(WP), dimension(:), allocatable, save :: ru,uu
         integer :: iu,nu,n
         if (iand(dtest,32).eq.0) exit eos_start
         if (.not.allocated(ru)) then
            open(newunit=iu,file='u0.dat',status='old',action='read'); read(iu,*) nu; allocate(ru(nu),uu(nu))
            do n=1,nu; read(iu,*) ru(n),uu(n); end do
            close(iu)
         end if
         if (r.ge.ru(size(ru))) then
            u_init=uu(size(uu))*(ru(size(ru))/r)**2
         else if (r.le.ru(1)) then
            u_init=uu(1)
         else
            n=locate(ru,r); u_init=uu(n)+(uu(n+1)-uu(n))*(r-ru(n))/(ru(n+1)-ru(n))
         end if
      end block eos_start
   end function u_init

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

   !> Relaxation of the new iterate: local pTg, or mechanical relaxation, coupled heat and mass step with resolved distances, mechanical relaxation again
   subroutine apply_relaxation()
      use interface_heat_rate, only: get_heat_rate,apply_heat_step,HR_RESOLVED
      integer :: m,nsub
      real(WP) :: dts
      real(WP), dimension(4) :: h1
      real(WP), dimension(6) :: m1
      nsub=1; if (iand(dtest,8).ne.0) nsub=8
      dts=time%dt/real(nsub,WP)
      if (iand(dtest,2).ne.0) call open_on_time()
      call keep(1)
      if (iand(dtest,4).ne.0) call swept_area()
      call fs%apply_relax_splitremix(dt=time%dt,time=time%t)
      call keep(2); call keep(3)
      if (.not.coupled_step) return
      hs=0.0_WP; ms=0.0_WP
      do m=1,nsub
         ! Scratch test: geometry (polygons, open face fractions, distances) follows the plane between the sub-steps
         if (m.gt.1) then
            if (iand(dtest,2).ne.0) call open_on_time()
            if (iand(dtest,16).eq.0) call fs%build_polygons()
         end if
         if (iand(dtest,16).ne.0) call hold_geometry(m.eq.1)
         call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
         call get_heat_rate(fs=fs,R_T=R_T,model=HR_RESOLVED,mu_g=muG,rates=RA)
         if (iand(dtest,1).eq.0) then
            call apply_heat_step(fs=fs,dt=dts,time=time%t,R_T=R_T,stats=h1,coupled=.true.,rates=RA,mstats=m1)
            ms=ms+m1
         else
            call apply_heat_step(fs=fs,dt=dts,time=time%t,R_T=R_T,stats=h1,coupled=.true.)
         end if
         hs=hs+h1
         call keep(3)
         call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)
         call fs%apply_relax_splitremix(dt=dts,time=time%t)
      end do
   end subroutine apply_relaxation

   !> Scratch counterfactual: a pure liquid cell whose far corner is passed by the mean plane of its mixed neighbours gets a trace of their gas
   subroutine open_on_time()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use amrmpcomp_class, only: VFlo,VFhi
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), parameter :: g=1.0e-6_WP
      real(WP), dimension(:,:,:,:), contiguous, pointer :: v,pp,q,cl,cg
      real(WP), dimension(4) :: pl
      real(WP), dimension(3) :: xc,xn
      real(WP), dimension(fs%nQ) :: qn
      real(WP) :: dx,w,wt,rg
      integer :: lvl,i,j,k,a,b,c
      lvl=amr%maxlvl; dx=amr%dx(lvl)
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         v=>fs%VF%mf(lvl)%dataptr(mfi); pp=>fs%PLIC%dataptr(mfi); q=>fs%Q%mf(lvl)%dataptr(mfi)
         cl=>fs%CL%dataptr(mfi); cg=>fs%CG%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pp(i,j,k,4).lt.1.0e9_WP) cycle
            pl=0.0_WP; wt=0.0_WP; qn=0.0_WP
            do c=k-1,k+1; do b=j-1,j+1; do a=i-1,i+1
               if (abs(pp(a,b,c,4)).gt.1.0e9_WP) cycle
               if (v(a,b,c,1).lt.0.02_WP.or.v(a,b,c,1).gt.0.98_WP.or.q(a,b,c,2).le.0.0_WP) cycle
               w=v(a,b,c,1)*(1.0_WP-v(a,b,c,1)); wt=wt+w
               pl=pl+w*pp(a,b,c,:); qn=qn+w*q(a,b,c,:)/(1.0_WP-v(a,b,c,1))
            end do; end do; end do
            if (wt.le.0.0_WP) cycle
            pl=pl/wt; qn=qn/wt; w=norm2(pl(1:3)); if (w.le.0.0_WP) cycle; pl=pl/w
            xc=[amr%xlo,amr%ylo,amr%zlo]+(real([i,j,k],WP)+0.5_WP)*dx
            xn=xc+0.5_WP*dx*sign(1.0_WP,pl(1:3))
            if (dot_product(pl(1:3),xn)-pl(4).lt.0.01_WP*dx) cycle
            v(i,j,k,1)=1.0_WP-g; cl(i,j,k,1:3)=xc; cg(i,j,k,1:3)=xn-0.005_WP*dx*sign(1.0_WP,pl(1:3))
            q(i,j,k,1)=q(i,j,k,1)*(1.0_WP-g); q(i,j,k,3)=q(i,j,k,3)*(1.0_WP-g)
            q(i,j,k,2)=g*qn(2); q(i,j,k,4)=g*qn(4); q(i,j,k,5)=g*qn(5)
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call fs%Q%average_down(); call fs%Q%fill(time=time%t)
      call fs%VF%average_down(); call fs%fill(lvl=lvl,time=time%t)
      call fs%build_plic(time=time%t)
   end subroutine open_on_time

   !> Scratch counterfactual: area density averaged over the motion of the plane in the step (known speed 0.018 dx per 3.5e-8 s on 16+2)
   subroutine swept_area()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use amrvof_geometry, only: cut_hex_vol
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pp,sd
      real(WP), dimension(3,8) :: hex
      real(WP), dimension(3) :: lo,hi,b1,b2
      real(WP), dimension(4) :: pl
      real(WP) :: dx,del,v0,v1,vg
      integer :: lvl,i,j,k
      lvl=amr%maxlvl; dx=amr%dx(lvl); del=0.018_WP*4.0595e-6_WP*time%dt/3.5e-8_WP
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pp=>fs%PLIC%dataptr(mfi); sd=>fs%SD%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (abs(pp(i,j,k,4)).gt.1.0e9_WP.or.sd(i,j,k,1).le.0.0_WP) cycle
            lo=[amr%xlo,amr%ylo,amr%zlo]+real([i,j,k],WP)*dx; hi=lo+dx
            hex(:,1)=[lo(1),lo(2),lo(3)]; hex(:,2)=[hi(1),lo(2),lo(3)]; hex(:,3)=[hi(1),hi(2),lo(3)]; hex(:,4)=[lo(1),hi(2),lo(3)]
            hex(:,5)=[lo(1),lo(2),hi(3)]; hex(:,6)=[hi(1),lo(2),hi(3)]; hex(:,7)=[hi(1),hi(2),hi(3)]; hex(:,8)=[lo(1),hi(2),hi(3)]
            pl=pp(i,j,k,:); call cut_hex_vol(hex,pl,v0,vg,b1,b2)
            pl(4)=pl(4)-del; call cut_hex_vol(hex,pl,v1,vg,b1,b2)
            sd(i,j,k,1)=max((v0-v1)/(del*dx**3),1.0e-6_WP*sd(i,j,k,1))
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call fs%SD%fill_boundary(amr%geom(lvl))
   end subroutine swept_area

   !> Scratch control: save (first) or restore the plane, barycenters and area density of the start of the step
   subroutine hold_geometry(first)
      use amrex_amr_module, only: amrex_mfiter,amrex_multifab,amrex_multifab_destroy
      logical, intent(in) :: first
      type(amrex_multifab), save :: G
      logical, save :: built=.false.
      type(amrex_mfiter) :: mfi
      real(WP), dimension(:,:,:,:), contiguous, pointer :: a,p,l,c,d
      integer :: lvl,i,j,k
      lvl=amr%maxlvl
      if (first) then
         if (built) call amrex_multifab_destroy(G)
         call amr%mfab_build(lvl=lvl,mfab=G,ncomp=11,nover=1); built=.true.
      end if
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         a=>G%dataptr(mfi); p=>fs%PLIC%dataptr(mfi); l=>fs%CL%dataptr(mfi); c=>fs%CG%dataptr(mfi); d=>fs%SD%dataptr(mfi)
         do k=lbound(a,3),ubound(a,3); do j=lbound(a,2),ubound(a,2); do i=lbound(a,1),ubound(a,1)
            if (first) then
               a(i,j,k,1:4)=p(i,j,k,1:4); a(i,j,k,5:7)=l(i,j,k,1:3); a(i,j,k,8:10)=c(i,j,k,1:3); a(i,j,k,11)=d(i,j,k,1)
            else
               p(i,j,k,1:4)=a(i,j,k,1:4); l(i,j,k,1:3)=a(i,j,k,5:7); c(i,j,k,1:3)=a(i,j,k,8:10); d(i,j,k,1)=a(i,j,k,11)
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
   end subroutine hold_geometry

   !> Scratch diag: fields of the finest cells
   subroutine dump_fields()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use string, only: itoa
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: v,pl,pg,tl,tg,yg,u,vv,w,rg
      integer :: lvl,i,j,k
      integer, save :: iu=0
      real(WP) :: rr,dx,ur
      lvl=amr%maxlvl; dx=amr%dx(lvl)
      if (iu.eq.0) open(newunit=iu,file='dump/f'//trim(itoa(amr%rank))//'.bin',access='stream',form='unformatted',status='replace')
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         v=>fs%VF%mf(lvl)%dataptr(mfi); pl=>fs%PL%mf(lvl)%dataptr(mfi); pg=>fs%PG%mf(lvl)%dataptr(mfi)
         tl=>fs%TL%mf(lvl)%dataptr(mfi); tg=>fs%TG%mf(lvl)%dataptr(mfi); yg=>fs%Yg%mf(lvl)%dataptr(mfi); rg=>fs%RHOG%mf(lvl)%dataptr(mfi)
         u=>fs%U%mf(lvl)%dataptr(mfi); vv=>fs%V%mf(lvl)%dataptr(mfi); w=>fs%W%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            rr=norm2([real(i,WP),real(j,WP),real(k,WP)]+0.5_WP)
            ur=0.5_WP*((u(i,j,k,1)+u(i+1,j,k,1))*(real(i,WP)+0.5_WP)+(vv(i,j,k,1)+vv(i,j+1,k,1))*(real(j,WP)+0.5_WP)+(w(i,j,k,1)+w(i,j,k+1,1))*(real(k,WP)+0.5_WP))/rr
            write(iu) real(time%n,WP),time%t,rr*dx,v(i,j,k,1),pl(i,j,k,1),pg(i,j,k,1),tl(i,j,k,1),tg(i,j,k,1),yg(i,j,k,1),rg(i,j,k,1),ur
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      flush(iu)
   end subroutine dump_fields

   subroutine keep(n)
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer, intent(in) :: n
      type(amrex_mfiter) :: mfi
      real(WP), dimension(:,:,:,:), contiguous, pointer :: a,b,c
      integer :: lvl
      lvl=amr%maxlvl
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         a=>stg%mf(lvl)%dataptr(mfi); b=>fs%VF%mf(lvl)%dataptr(mfi)
         a(:,:,:,n)=b(lbound(a,1):ubound(a,1),lbound(a,2):ubound(a,2),lbound(a,3):ubound(a,3),1)
         if (n.eq.1) then
            c=>fs%SD%dataptr(mfi)
            a(:,:,:,4)=c(lbound(a,1):ubound(a,1),lbound(a,2):ubound(a,2),lbound(a,3):ubound(a,3),1)
         end if
      end do
      call amr%mfiter_destroy(mfi)
   end subroutine keep

   !> Scratch diag: all cells within 3.5 dx of the volume radius
   subroutine dump()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use string, only: itoa
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: a,v,vo,pp,q,qo,u,vv,w
      integer :: lvl,i,j,k
      integer, save :: iu=0
      real(WP) :: m,V0,R,rr,dx
      lvl=amr%maxlvl; dx=amr%dx(lvl)
      call get_liquid(m,V0); R=R0*(V0/VL0)**(1.0_WP/3.0_WP)
      if (iu.eq.0) open(newunit=iu,file='dump/r'//trim(itoa(amr%rank))//'.bin',access='stream',form='unformatted',status='replace')
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         a=>stg%mf(lvl)%dataptr(mfi); v=>fs%VF%mf(lvl)%dataptr(mfi); vo=>fs%VFold%mf(lvl)%dataptr(mfi)
         pp=>fs%PLIC%dataptr(mfi); q=>fs%Q%mf(lvl)%dataptr(mfi); qo=>fs%Qold%mf(lvl)%dataptr(mfi)
         u=>fs%U%mf(lvl)%dataptr(mfi); vv=>fs%V%mf(lvl)%dataptr(mfi); w=>fs%W%mf(lvl)%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            rr=dx*norm2([real(i,WP),real(j,WP),real(k,WP)]+0.5_WP)
            if (abs(rr-R).gt.3.5_WP*dx) cycle
            write(iu) real(time%n,WP),time%t,time%dt,dx,R,real(i,WP),real(j,WP),real(k,WP),vo(i,j,k,1),a(i,j,k,1:3),v(i,j,k,1),a(i,j,k,4),pp(i,j,k,1:4),q(i,j,k,1:2),&
            & u(i,j,k,1),u(i+1,j,k,1),vv(i,j,k,1),vv(i,j+1,k,1),w(i,j,k,1),w(i,j,k+1,1)
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      flush(iu)
   end subroutine dump

   !> User init callback: liquid drop at Td0+S at rest; gas at Te+S with the far-field vapor fraction at rest (uniform),
   !> or own vapor at the 2D quasi-steady temperature of the cell's gas barycenter radius and the radial velocity, or the
   !> reference solution at the start time (phasic T and Y at the phase barycenter radius, Stefan flow)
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
      real(WP) :: dx,dy,dz,myVF,TG,rhoG,eG,xf,yf,zf,r,rhoL,eL,TL,YG
      integer :: i,j,k
      integer, parameter :: nref=3
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl); dz=solver%amr%dz(lvl)
      rhoG=gas%get_rho_from_p_T(p=pamb,T=Te+Tsh,y=[Ye,1.0_WP-Ye])
      eG=gas%get_e_from_p_T(p=pamb,T=Te+Tsh,y=[Ye,1.0_WP-Ye])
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
            ! Own vapor at the quasi-steady temperature of its barycenter radius
            if (trim(init_gas).eq.'quasi-steady') then
               TG=T_qs(sqrt(BG(1)**2+BG(2)**2),R0)
               rhoG=gas%get_rho_from_p_T(p=pamb,T=TG,y=[1.0_WP,0.0_WP])
               eG=gas%get_e_from_p_T(p=pamb,T=TG,y=[1.0_WP,0.0_WP])
            end if
            ! Reference solution at the start time: shifted table T and Y at each phase's barycenter radius
            rhoL=rhoL0; eL=eL0; YG=Ye
            if (trim(init_gas).eq.'reference') then
               TL=ref2(tab_T,tini,norm2(BL(1:ndim)))
               rhoL=liquid%get_rho_from_p_T(p=pamb,T=TL,y=[1.0_WP]); eL=liquid%get_e_from_p_T(p=pamb,T=TL,y=[1.0_WP])
               TG=ref2(tab_T,tini,norm2(BG(1:ndim))); YG=min(max(ref2(tab_Y,tini,norm2(BG(1:ndim))),0.0_WP),1.0_WP)
               rhoG=gas%get_rho_from_p_T(p=pamb,T=TG,y=[YG,1.0_WP-YG]); eG=gas%get_e_from_p_T(p=pamb,T=TG,y=[YG,1.0_WP-YG])
            end if
            ! Phasic masses and internal contents (total energies are set after init), vapor partial density
            pQ(i,j,k,:)=0.0_WP
            pQ(i,j,k,1)=myVF*rhoL
            pQ(i,j,k,3)=pQ(i,j,k,1)*eL
            pQ(i,j,k,2)=(1.0_WP-myVF)*rhoG
            pQ(i,j,k,4)=pQ(i,j,k,2)*eG
            pQ(i,j,k,solver%Yg_lo)=pQ(i,j,k,2)*YG
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! Face velocities, ghosts included: at rest, or the radial gas velocity outside the drop (2D quasi-steady or reference)
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi); pU=0.0_WP
         pV=>solver%V%mf(lvl)%dataptr(mfi); pV=0.0_WP
         pW=>solver%W%mf(lvl)%dataptr(mfi); pW=0.0_WP
         if (trim(init_gas).eq.'quasi-steady'.or.trim(init_gas).eq.'reference') then
            do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
               xf=solver%amr%xlo+real(i,WP)*dx; yf=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy; zf=solver%amr%zlo+(real(k,WP)+0.5_WP)*dz
               r=sqrt(xf**2+yf**2+real(ndim-2,WP)*zf**2)
               if (r.gt.Rini) pU(i,j,k,1)=u_init(r)*xf/r
            end do; end do; end do
            do k=lbound(pV,3),ubound(pV,3); do j=lbound(pV,2),ubound(pV,2); do i=lbound(pV,1),ubound(pV,1)
               xf=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx; yf=solver%amr%ylo+real(j,WP)*dy; zf=solver%amr%zlo+(real(k,WP)+0.5_WP)*dz
               r=sqrt(xf**2+yf**2+real(ndim-2,WP)*zf**2)
               if (r.gt.Rini) pV(i,j,k,1)=u_init(r)*yf/r
            end do; end do; end do
            if (ndim.eq.3) then
               do k=lbound(pW,3),ubound(pW,3); do j=lbound(pW,2),ubound(pW,2); do i=lbound(pW,1),ubound(pW,1)
                  xf=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx; yf=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy; zf=solver%amr%zlo+real(k,WP)*dz
                  r=sqrt(xf**2+yf**2+zf**2)
                  if (r.gt.Rini) pW(i,j,k,1)=u_init(r)*zf/r
               end do; end do; end do
            end if
         end if
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine drop_init

   !> Outer boundaries (high faces): gas at pamb with the reference T and Y at (t,r), without kinetic energy, or own vapor at
   !> the 2D quasi-steady temperature and velocity of the current drop radius (circle circumscribing the domain, PR Fig. 2)
   subroutine drop_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcomp), intent(inout) :: solver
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
         if (ndim.eq.3) then
            r=sqrt((solver%amr%xlo+(real(i,WP)+0.5_WP)*dx)**2+(solver%amr%ylo+(real(j,WP)+0.5_WP)*dy)**2+(solver%amr%zlo+(real(k,WP)+0.5_WP)*dz)**2)
         else
            r=sqrt((solver%amr%xlo+(real(i,WP)+0.5_WP)*dx)**2+(solver%amr%ylo+(real(j,WP)+0.5_WP)*dy)**2)
         end if
         p(i,j,k,:)=0.0_WP
         if (trim(outer_bc).eq.'reference') then
            TB=ref2(tab_T,time,r)
            YB=min(max(ref2(tab_Y,time,r),0.0_WP),1.0_WP)
            rhoB=gas%get_rho_from_p_T(p=pamb,T=TB,y=[YB,1.0_WP-YB])
            p(i,j,k,4)=rhoB*gas%get_e_from_p_T(p=pamb,T=TB,y=[YB,1.0_WP-YB])
         else
            TB=T_qs(r,Rs); YB=1.0_WP
            rhoB=gas%get_rho_from_p_T(p=pamb,T=TB,y=[1.0_WP,0.0_WP])
            p(i,j,k,4)=rhoB*(gas%get_e_from_p_T(p=pamb,T=TB,y=[1.0_WP,0.0_WP])+0.5_WP*u_qs(r,Rs)**2)
         end if
         p(i,j,k,2)=rhoB
         p(i,j,k,solver%Yg_lo)=rhoB*YB
      end do; end do; end do
   end subroutine drop_bc

   !> Tagger: refine the interfacial (mixed) cells only; clears the solver's interface buffer band
   subroutine my_tagger(solver,lvl,time,tags_ptr)
      use iso_c_binding,       only: c_ptr,c_char
      use amrex_amr_module,    only: amrex_mfiter,amrex_box,amrex_tagboxarray
      use amrgrid_class,       only: SETtag,CLRtag
      use amrmpcomp_class, only: VFlo,VFhi
      class(amrmpcomp), intent(inout) :: solver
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
      rc=sqrt((amr%xlo+(real(i,WP)+0.5_WP)*amr%dx(lvl))**2+real(ndim-1,WP)*(0.5_WP*amr%dx(lvl))**2)
   end subroutine probe

   !> Liquid mass and volume of the full drop (8 octants in 3D, 4 quarters per unit depth in 2D) from level-0 sums
   subroutine get_liquid(m,V)
      real(WP), intent(out) :: m,V
      if (ndim.eq.3) then
         m=8.0_WP*fs%Q%get_sum(lvl=0,comp=1)*amr%cell_vol(0)
         V=8.0_WP*fs%VF%get_sum(lvl=0)*amr%cell_vol(0)
      else
         m=4.0_WP*fs%Q%get_sum(lvl=0,comp=1)*amr%dx(0)*amr%dy(0)
         V=4.0_WP*fs%VF%get_sum(lvl=0)*amr%dx(0)*amr%dy(0)
      end if
   end subroutine get_liquid

   !> 2D drop radius from the liquid volume of the quarter domain (quasi-steady outer boundary)
   subroutine get_radius()
      Rs=sqrt(4.0_WP*fs%VF%get_sum(lvl=0)*amr%dx(0)*amr%dy(0)/acos(-1.0_WP))
   end subroutine get_radius

   !> Drop diagnostics: (d/d0)^2 from the liquid mass and volume, evaporation rate over the step, means of T and Y
   !> over interface cells without slivers (sliver<=VF<=1-sliver, relaxed), interface spread (outermost liquid minus innermost
   !> gas cell radius, finest cells), drop-centre liquid T, probes
   subroutine get_drop()
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use amrmpcomp_class, only: VFlo,VFhi
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM,MPI_MAX,MPI_MIN
      use parallel,            only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pTL,pYg
      real(WP) :: VL,rc,R_ref,dx,sums(3),zk,Yc_ref
      integer :: i,j,k,ierr,lvl
      ! Interface-cell means, mixed-cell count and interface spread on the finest level
      lvl=amr%clvl(); dx=amr%dx(lvl)
      sums=0.0_WP; nmix=0.0_WP; rl_max=0.0_WP; rg_min=huge(1.0_WP)
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         bx=mfi%tilebox(); pVF=>fs%VF%mf(lvl)%dataptr(mfi); pTL=>fs%TL%mf(lvl)%dataptr(mfi); pYg=>fs%Yg%mf(lvl)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            zk=0.0_WP; if (ndim.eq.3) zk=real(k,WP)+0.5_WP
            rc=dx*sqrt((real(i,WP)+0.5_WP)**2+(real(j,WP)+0.5_WP)**2+zk**2)
            if (pVF(i,j,k,1).ge.VFlo) rl_max=max(rl_max,rc)
            if (pVF(i,j,k,1).le.VFhi) rg_min=min(rg_min,rc)
            if (pVF(i,j,k,1).ge.VFlo.and.pVF(i,j,k,1).le.VFhi) nmix=nmix+1.0_WP
            if (pVF(i,j,k,1).ge.fs%sliver_frac.and.pVF(i,j,k,1).le.1.0_WP-fs%sliver_frac) sums=sums+[1.0_WP,pTL(i,j,k,1),pYg(i,j,k,1)]
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,sums,3,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,nmix,1,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,rl_max,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,rg_min,1,MPI_REAL_WP,MPI_MIN,amr%comm,ierr)
      TI=sums(2)/max(sums(1),1.0_WP)-Tsh; YI=sums(3)/max(sums(1),1.0_WP)
      spread=(rl_max-rg_min)/dx
      if (coupled_step) call get_plane()
      ! (d/d0)^2 from the liquid mass (exact for a constant-density drop) and volume
      call get_liquid(mL,VL)
      d2m=(mL/mL0)**(2.0_WP/real(ndim,WP)); d2v=(VL/VL0)**(2.0_WP/real(ndim,WP))
      ! Reference: table, or the 2D quasi-steady solution of the current radius
      if (trim(outer_bc).eq.'reference') then
         TI_ref=ref1(tab_TI,time%t)-Tsh; YI_ref=ref1(tab_YI,time%t)
         R_ref=ref1(tab_Rdrop,time%t)
      else
         TI_ref=Td0; YI_ref=1.0_WP
         R_ref=R_exact(time%t)
      end if
      d2_ref=(R_ref/R0)**2
      ! Evaporation rate of the full drop over the step; reference from the table radius at constant density
      mdot=0.0_WP; mdot_ref=0.0_WP
      if (time%t.gt.t_old) then
         mdot=-(mL-mL_old)/(time%t-t_old)
         mdot_ref=-mL0*((R_ref/R0)**ndim-(R_old/R0)**ndim)/(time%t-t_old)
      end if
      if (trim(outer_bc).ne.'reference') mdot_ref=mdot_qs(sqrt(VL/acos(-1.0_WP)))
      mL_old=mL; t_old=time%t; R_old=R_ref
      ! Drop-centre liquid temperature
      call probe(fs%TL,1,0.0_WP,Tc,rc); Tc=Tc-Tsh; call probe_ref(rc,Tc_ref,Yc_ref)
      ! Probes on the x-axis
      call probe(fs%TG,1,rp1,Tp1,rc); Tp1=Tp1-Tsh; call probe_ref(rc,Tp1_ref,Yp1_ref)
      call probe(fs%Yg,1,rp1,Yp1,rc)
      call probe(fs%TG,1,rp2,Tp2,rc); Tp2=Tp2-Tsh; call probe_ref(rc,Tp2_ref,Yp2_ref)
      call probe(fs%Yg,1,rp2,Yp2,rc)
   contains
      !> Reference T (real) and Y at radius r
      subroutine probe_ref(r,Tr,Yr)
         real(WP), intent(in) :: r
         real(WP), intent(out) :: Tr,Yr
         if (trim(outer_bc).eq.'reference') then
            Tr=ref2(tab_T,time%t,r)-Tsh; Yr=ref2(tab_Y,time%t,r)
         else
            Tr=T_qs(r,sqrt(VL/acos(-1.0_WP))); Yr=1.0_WP
         end if
      end subroutine probe_ref
   end subroutine get_drop

   !> Temperature and vapor mass fraction at the interface plane (chemical_rate.tex, eqs. cr_FCm to cr_dif), area means over the interfacial cells
   subroutine get_plane()
      use interface_heat_rate, only: get_heat_rate,HR_RESOLVED
      use amrex_amr_module,    only: amrex_mfiter,amrex_box
      use amrmpcomp_class,     only: VFlo,VFhi
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use parallel,            only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pQ,pRHOL,pRHOG,pPL,pPG,pRA
      real(WP), dimension(fs%nQ+3) :: qc
      real(WP), dimension(3) :: sums
      real(WP), dimension(2) :: y
      real(WP) :: UC,mdotI,Tpl
      integer :: i,j,k,ierr,lvl
      TI_pl=0.0_WP; YI_pl=0.0_WP; sums=0.0_WP
      ! The drop is gone: no finest level
      if (amr%clvl().lt.amr%maxlvl) return
      ! Conductances of the plane at the present state
      call get_heat_rate(fs=fs,R_T=R_T,model=HR_RESOLVED,mu_g=muG,rates=RA)
      lvl=amr%maxlvl
      call amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         bx=mfi%tilebox()
         pVF=>fs%VF%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi); pRA=>RA%mf(lvl)%dataptr(mfi)
         pRHOL=>fs%RHOL%mf(lvl)%dataptr(mfi); pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi); pPL=>fs%PL%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (pVF(i,j,k,1).lt.VFlo.or.pVF(i,j,k,1).gt.VFhi.or.minval(pQ(i,j,k,1:2)).le.0.0_WP.or.pRA(i,j,k,4).le.0.0_WP) cycle
            ! State of the cell in the relaxation layout, internal energies
            y(1)=min(max(pQ(i,j,k,fs%Yg_lo)/pQ(i,j,k,2),0.0_WP),1.0_WP); y(2)=1.0_WP-y(1)
            qc=0.0_WP
            qc(1:2)=pQ(i,j,k,1:2)
            qc(3)=pQ(i,j,k,1)*liquid%get_e_from_p_rho(p=pPL(i,j,k,1),rho=pRHOL(i,j,k,1),y=[1.0_WP])
            qc(4)=pQ(i,j,k,2)*gas%get_e_from_p_rho(p=pPG(i,j,k,1),rho=pRHOG(i,j,k,1),y=y)
            qc(8:)=pQ(i,j,k,5:fs%nQ)
            call relax_model%get_UpsilonC(VF=pVF(i,j,k,1),Q=qc,Pjump=0.0_WP,Ul=pRA(i,j,k,1),Ug=pRA(i,j,k,2),kap=pRA(i,j,k,3),UC=UC,ierr=ierr,mdot=mdotI,TI=Tpl)
            if (ierr.ne.0.or.Tpl.le.0.0_WP) cycle
            ! Eq. cr_dif: Y_v at the plane from the mass flux
            sums(1:3)=sums(1:3)+pRA(i,j,k,4)*[1.0_WP,Tpl,1.0_WP-y(2)*exp(-mdotI/pRA(i,j,k,3))]
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,sums,3,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      if (sums(1).le.0.0_WP) return
      TI_pl=sums(2)/sums(1)-Tsh; YI_pl=sums(3)/sums(1)
   end subroutine get_plane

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
         ! Relaxation: local instantaneous pTg, or the coupled heat and mass step
         call param_read('Relaxation type',relaxation_type,default='pTg')
         if (trim(relaxation_type).ne.'pTg'.and.trim(relaxation_type).ne.'coupled') call die('[simulation_init] Relaxation type: pTg or coupled')
         coupled_step=trim(relaxation_type).eq.'coupled'
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Initialize AMR grid: 3D octant cube [0,L]^3 inscribed in the outer sphere (L=r_e/sqrt(3)), or 2D quarter [0,L]^2
      ! inscribed in the outer circle (L=r_e/sqrt(2)) one finest-level cell thick in z; drop at the origin
      create_amrgrid: block
         real(WP) :: L,reR0
         call param_read('Dimension',ndim)
         if (ndim.ne.2.and.ndim.ne.3) call die('[simulation_init] Dimension: 2 or 3')
         call param_read('Drop radius',R0)
         call param_read('Outer radius / R0',reR0)
         Re=reR0*R0; L=Re/sqrt(real(ndim,WP))
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         amr%ny=amr%nx; amr%nz=amr%nx
         if (ndim.eq.2) amr%nz=1
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         amr%xlo=0.0_WP; amr%xhi=L
         amr%ylo=0.0_WP; amr%yhi=L
         amr%zlo=0.0_WP; amr%zhi=L
         amr%xper=.false.; amr%yper=.false.; amr%zper=.false.
         if (ndim.eq.2) then
            amr%zlo=-0.5_WP*L/real(amr%nx*2**amr%maxlvl,WP); amr%zhi=-amr%zlo
            amr%zper=.true.
         end if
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
         ! Conductivities, gas species rho*D and viscosities
         call param_read('Liquid thermal conductivity',kL,default=0.0_WP)
         call param_read('Gas thermal conductivity',kG)
         call param_read('Gas rhoD',rhoD,default=0.0_WP)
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
         use amrmpcomp_class,      only: BC_REFLECT,BC_GAS,visc_edge_arithmetic,visc_edge_harmonic
         use relax_igmix_sg_class, only: Prelax,PTgrelax
         character(len=str_medium) :: visc_edge
         ! Assign materials
         fs%liq=>liquid; fs%gas=>gas
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         fs%reset_vf=.false.
         ! Create flow solver
         call fs%initialize(amr=amr,name=trim(case_name))
         fs%sigma=0.0_WP
         call param_read('Sliver fraction',fs%sliver_frac,default=fs%sliver_frac)
         ! Edge viscosity of the shear stresses
         call param_read('Edge viscosity',visc_edge,default='arithmetic')
         select case (trim(visc_edge))
         case ('arithmetic'); fs%visc_edge=visc_edge_arithmetic
         case ('harmonic');   fs%visc_edge=visc_edge_harmonic
         case default; call die('[simulation_init] Edge viscosity must be arithmetic or harmonic')
         end select
         ! Relaxation model: species 1=vapor (transported), 2=air (carrier)
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         if (coupled_step) then
            ! Mechanical relaxation only: the faces of the interfacial cells and the heat and mass transfer belong to the coupled step
            fs%conduct_band=.true.
            fs%relax_whole_cell=.true.
            relax_model%model=Prelax
            relax_model%R_T=0.0_WP; relax_model%R_C=0.0_WP; relax_model%tau_T=-1.0_WP; relax_model%tauC=-1.0_WP
            ! The kinetic resistance of the plane scales with (2-eps)/(2*eps): eps -> 2 is the interface at saturation of the reference
            call param_read('Accommodation coefficient',relax_model%accom,default=1.0_WP)
            if (relax_model%accom.le.0.0_WP.or.relax_model%accom.ge.2.0_WP) call die('[simulation_init] Accommodation coefficient must be in (0,2)')
            call param_read('Coupled sub-steps',relax_model%N_sub,default=1)
            if (relax_model%N_sub.lt.1) call die('[simulation_init] Coupled sub-steps must be at least 1')
         else
            ! Split-remix: rigid remix (default), VF relaxation band
            call param_read('VF relaxation band',fs%VFrb,default=0.0_WP)
            ! Phasic conduction (and gas species diffusion) into interface cells
            call param_read('Conduction into mixed cells',fs%conduct_mixed,default=.false.)
            ! Pure-to-mixed faces: fluxes over the 1D distance from the pure cell centre to the interface
            call param_read('Interface distance conduction',fs%conduct_dist,default=.false.)
            ! pTg at instantaneous rates
            relax_model%model=PTgrelax
         end if
         call param_read('Cavitation pressure threshold',relax_model%p_cav)
         call param_read('Condensation temperature tolerance',relax_model%Tctol)
         call param_read('Cavitation superheat tolerance',relax_model%Tstol,default=0.0_WP)
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         ! Initial conditions
         fs%user_init=>drop_init
         ! Symmetry at the low faces; gas Dirichlet (Q) with zero-gradient velocity at the high faces (z periodic in 2D)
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
         if (ndim.eq.3) then
            fs%lo_bc(3)=BC_REFLECT; fs%hi_bc(3)=BC_GAS
            fs%Q%lo_bc(3,:)=amrex_bc_reflect_even; fs%Q%hi_bc(3,:)=amrex_bc_ext_dir
            fs%U%lo_bc(3,:)=amrex_bc_reflect_even; fs%U%hi_bc(3,:)=amrex_bc_foextrap
            fs%V%lo_bc(3,:)=amrex_bc_reflect_even; fs%V%hi_bc(3,:)=amrex_bc_foextrap
            fs%W%lo_bc(3,:)=amrex_bc_reflect_odd;  fs%W%hi_bc(3,:)=amrex_bc_foextrap
         end if
         fs%user_bc=>drop_bc
         fs%user_tagging=>my_tagger
      end block create_solver

      ! Problem temperatures and composition, pressure (default: saturation at the drop temperature), initial liquid state,
      ! reference table or 2D quasi-steady solution
      init_drop: block
         use messager, only: mlog=>log
         use string,   only: str_long
         character(len=str_long) :: message
         character(len=str_medium) :: fname
         logical :: conv
         call param_read('Drop temperature',Td0)
         call param_read('Gas temperature',Te)
         call param_read('Temperature shift',Tsh,default=0.0_WP)
         call param_read('Gas vapor fraction',Ye,default=0.0_WP)
         call param_read('Pressure',pamb,default=-1.0_WP)
         if (pamb.le.0.0_WP) then
            call relax_model%get_psat(Td0+Tsh,pamb,conv)
            if (.not.conv) call die('[simulation_init] No saturation pressure at the drop temperature')
         end if
         rhoL0=liquid%get_rho_from_p_T(p=pamb,T=Td0+Tsh,y=[1.0_WP])
         eL0=liquid%get_e_from_p_rho(p=pamb,rho=rhoL0,y=[1.0_WP])
         call param_read('Probe radius 1',rp1,default=1.5_WP*R0)
         call param_read('Probe radius 2',rp2,default=2.0_WP*R0)
         call param_read('Initial gas state',init_gas,default='uniform')
         if (trim(init_gas).ne.'uniform'.and.trim(init_gas).ne.'quasi-steady'.and.trim(init_gas).ne.'reference') call die('[simulation_init] Initial gas state: uniform, quasi-steady or reference')
         call param_read('Outer boundary',outer_bc,default='reference')
         if (trim(outer_bc).ne.'reference'.and.trim(outer_bc).ne.'quasi-steady') call die('[simulation_init] Outer boundary: reference or quasi-steady')
         if (trim(outer_bc).eq.'reference') then
            call param_read('Density ratio',Xrho)
            call param_read('Reference table',fname)
            call read_reference(fname)
         end if
         ! Start from the reference solution at the start time: drop radius and its rate from the table
         Rini=R0; tini=0.0_WP; Rdotini=0.0_WP
         if (trim(init_gas).eq.'reference') then
            if (trim(outer_bc).ne.'reference') call die('[simulation_init] Initial gas state reference needs Outer boundary reference')
            call param_read('Start time',tini)
            Rini=ref1(tab_Rdrop,tini)
            start_rate: block
               integer :: n
               n=locate(tab_time,tini)
               Rdotini=(tab_Rdrop(n+1)-tab_Rdrop(n))/(tab_time(n+1)-tab_time(n))
            end block start_rate
            if (.not.restarted) time%t=tini
            write(message,'("[Drop] start from the reference at t=",es12.5,": R=",es12.5," dR/dt=",es12.5)') tini,Rini,Rdotini
            call mlog(message)
         end if
         ! 2D quasi-steady solution in the own vapor from the EOS at the drop temperature
         if (trim(init_gas).eq.'quasi-steady'.or.trim(outer_bc).eq.'quasi-steady') then
            if (ndim.ne.2.or.Ye.ne.1.0_WP.or.Tsh.ne.0.0_WP) call die('[simulation_init] The quasi-steady solution needs Dimension 2, Gas vapor fraction 1, no temperature shift')
            cpV=gas%cp(1)
            hlg=gas%get_h_from_p_T(p=pamb,T=Td0,y=[1.0_WP,0.0_WP])-liquid%get_h_from_p_T(p=pamb,T=Td0,y=[1.0_WP])
            BT=cpV*(Te-Td0)/hlg
            Kd=kG*log(1.0_WP+BT)/(rhoL0*cpV)
            Rs=R0
            write(message,'("[Drop] cpV=",es12.5," hlg=",es12.5," B_T=",es12.5," mdot(R0)=",es12.5," lifetime=",es12.5)') cpV,hlg,BT,mdot_qs(R0),F_qs(R0)/Kd
            call mlog(message)
         end if
         write(message,'("[Drop] p=",es12.5," rhoL=",es12.5," rhoG(Te)=",es12.5," L=",es12.5," Re=",es12.5)') pamb,rhoL0,gas%get_rho_from_p_T(p=pamb,T=Te+Tsh,y=[Ye,1.0_WP-Ye]),amr%xhi,Re
         call mlog(message)
      end block init_drop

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
         call Tmix%initialize(amr,name='Tmix',ncomp=1,ng=0,interp=interp_none); call Tmix%register()
         call param_read('Diag test',dtest,default=0)
         call stg%initialize(amr,name='stg',ncomp=4,ng=0,interp=interp_none); call stg%register()
         if (coupled_step) then
            call R_T%initialize(amr,name='R_T',ncomp=1,ng=0,interp=interp_none); call R_T%register()
            call RA%initialize (amr,name='RA' ,ncomp=4,ng=0,interp=interp_none); call RA%register()
         end if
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
            ! Started from the reference: liquid of the R0 drop from the discrete initial one
            mL0=mL0*(R0/Rini)**ndim; VL0=VL0*(R0/Rini)**ndim
         end if
         ! Discrete initial and current 2D radius for the quasi-steady solution
         if (ndim.eq.2) then
            Rq0=sqrt(VL0/acos(-1.0_WP))
            call get_radius()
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
         ! Add the initial total energy so the energy drift stays relative to the start across restarts
         call io%add_scalar(name='Etot0',value=Etot0)
         call io%add_scalar(name='mL0',value=mL0)
         call io%add_scalar(name='VL0',value=VL0)
         ! Sums of the coupled step since the start
         if (coupled_step) then
            if (restarted) then
               call io%get_scalar('ms_acc',ms_acc)
               call io%get_scalar('nfail',nfail)
               call io%get_scalar('nheld',nheld)
               call io%get_scalar('nevap',nevap)
               call io%get_scalar('ncond',ncond)
            end if
            call io%add_scalar(name='ms_acc',value=ms_acc)
            call io%add_scalar(name='nfail',value=nfail)
            call io%add_scalar(name='nheld',value=nheld)
            call io%add_scalar(name='nevap',value=nevap)
            call io%add_scalar(name='ncond',value=ncond)
         end if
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
         call viz%add_scalar(Tmix,1,'T')
         call viz%add_scalar(fs%Yg,1,'Yv')
         call viz%add_scalar(fs%UVW,1,'U')
         call viz%add_scalar(fs%UVW,2,'V')
         call viz%add_scalar(fs%UVW,3,'W')
         call viz%add_scalar(Umag,1,'Umag')
         call viz%add_scalar(Mach,1,'Mach')
         call viz%add_surfmesh(fs%smesh,'plic')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         if (viz_evt%occurs().or..not.restarted) call write_viz()
      end block create_viz

      ! Create monitors
      create_monitors: block
         logical :: app
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4)
         ! Reference total energy, restored from the checkpoint on restart
         Etot0=Etot
         if (restarted) call io%get_scalar('Etot0',Etot0)
         dEtot=(Etot-Etot0)/Etot0
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         t_old=time%t
         monitor_start: block
            real(WP) :: VLs
            call get_liquid(mL_old,VLs)
         end block monitor_start
         if (trim(outer_bc).eq.'reference') then
            R_old=ref1(tab_Rdrop,time%t)
         else
            R_old=R_exact(time%t)
         end if
         call get_drop()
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
         ! Drop monitor: simulated and reference values (real temperatures)
         app=restart_monitor(trim(case_name)//'_drop')
         dfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_drop',restart=app)
         call dfile%add_column(time%n,'Timestep number')
         call dfile%add_column(time%t,'Time')
         call dfile%add_column(d2m,'d2 mass')
         call dfile%add_column(d2v,'d2 volume')
         call dfile%add_column(d2_ref,'d2 ref')
         call dfile%add_column(TI,'T_I')
         call dfile%add_column(TI_ref,'T_I ref')
         call dfile%add_column(YI,'Y_I')
         call dfile%add_column(YI_ref,'Y_I ref')
         call dfile%add_column(Tc,'T centre')
         call dfile%add_column(Tc_ref,'T centre ref')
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
         if (coupled_step) then
            call dfile%add_column(TI_pl,'T_I plane')
            call dfile%add_column(YI_pl,'Y_I plane')
         end if
         if (.not.app) call dfile%write()
         ! CFL monitor: every direction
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
         ! Conservation monitor (open outer faces: totals change through them)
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
         ! Timing monitor: wall time spent over each step
         app=restart_monitor(trim(case_name)//'_timing')
         tfile=monitor(amRoot=amr%amRoot,name=trim(case_name)//'_timing',restart=app)
         call tfile%add_column(time%n,'Timestep')
         call tfile%add_column(time%t,'Time')
         call tfile%add_column(fs%wtmax_dQdt,'dQdt_max')
         call tfile%add_column(fs%wtmax_slflux,'slflux_max')
         call tfile%add_column(fs%wtmax_prim,'prim_max')
         call tfile%add_column(fs%wtmax_plic,'plic_max')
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
         ! Mass step monitor (octant or quarter): last sub-iteration of the step, sums over the steps
         if (coupled_step) then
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
            call msfile%add_column(fs%nrelax_fail,'Unrelaxed cells')
            if (.not.app) call msfile%write()
         end if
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

            ! Relaxation
            call apply_relaxation()

            ! Primitive variables
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            ! Monitor convergence of the sub-iterations
            call get_convergence()
            call cvgfile%write()

            time%it=time%it+1

         end do
         ! =================================================================================

         ! Sums of the coupled step: the last sub-iteration is the one kept
         if (coupled_step) then
            ms_acc=ms_acc+ms(1); nfail=nfail+hs(4)
            nevap=nevap+ms(2); ncond=ncond+ms(3); nheld=nheld+ms(4)
         end if

         ! 2D drop radius for the quasi-steady outer boundary values of the next step
         if (ndim.eq.2) call get_radius()

         ! Stop on nonfinite or negative state
         call check_state()

         ! Viscosity follows the new VF
         call get_viscosities()

         ! Regrid if event triggers; remade levels hold zero transport coefficients until get_viscosities
         if (regrid_evt%occurs()) then
            call amr%regrid(baselvl=0,time=time%t)
            call get_viscosities()
            call gridfile%write()
         end if

         ! Visualization output
         if (viz_evt%occurs()) then
            call fs%get_cell_velocity()
            call write_viz()
         end if

         ! Checkpoint save
         if (save_evt%occurs()) then
            save_checkpoint: block
               use string, only: rtoa
               call io%write(dirname='restart/'//trim(case_name)//'/'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
            end block save_checkpoint
         end if

         ! Monitoring
         call fs%get_info(); Etot=fs%Qint(3)+fs%Qint(4); dEtot=(Etot-Etot0)/Etot0
         call get_drop()
         call dump()
         if (time%n.le.2.or.mod(time%n,5).eq.0) call dump_fields()
         call mfile%write()
         call dfile%write()
         call consfile%write()
         call cflfile%write()
         call tfile%write()
         if (coupled_step) call msfile%write()

         ! The drop is gone: no interfacial cell is left to refine
         if (amr%clvl().lt.amr%maxlvl) exit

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

   !> Velocity magnitude, Mach number and VF-averaged mixture temperature (shifted, like TL and TG) from the current state, then write
   subroutine write_viz()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pT,pVF,pTL,pTG
      integer :: lvl,i,j,k
      call Umag%get_magnitude(srcX=fs%UVW,srcY=fs%UVW,srcZ=fs%UVW,compX=1,compY=2,compZ=3)
      call Mach%copy(src=Umag); call Mach%divide(src=fs%C)
      do lvl=0,amr%clvl()
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            bx=mfi%tilebox()
            pT=>Tmix%mf(lvl)%dataptr(mfi); pVF=>fs%VF%mf(lvl)%dataptr(mfi); pTL=>fs%TL%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi)
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pT(i,j,k,1)=pVF(i,j,k,1)*pTL(i,j,k,1)+(1.0_WP-pVF(i,j,k,1))*pTG(i,j,k,1)
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
      call viz%write(time=time%t)
   end subroutine write_viz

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
      call Qprev%finalize(); call rhoUprev%finalize()
      call Umag%finalize(); call Mach%finalize(); call Tmix%finalize()
      if (coupled_step) then; call R_T%finalize(); call RA%finalize(); call msfile%finalize(); end if
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call save_evt%finalize()
      call io%finalize()
      call mfile%finalize()
      call dfile%finalize()
      call cflfile%finalize()
      call consfile%finalize()
      call gridfile%finalize()
      call tfile%finalize()
      call cvgfile%finalize()
   end subroutine simulation_final

end module simulation
