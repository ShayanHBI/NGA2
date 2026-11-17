!> Planar two-fluid stagnation counterflow (staggered solver): gas from y-high, liquid from y-low, flat interface, symmetry at x=0.
!> Initial and boundary data from the exact similarity solution (similarity.py); measures the cell strain du/dx near the interface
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

   !> Visualization and profile output
   type(event) :: viz_evt
   type(amrviz) :: viz
   character(len=str_medium) :: case_name

   !> Monitoring
   type(event) :: mon_evt
   type(monitor) :: mfile,sfile

   !> Materials and relaxation model (mechanical only)
   type(nasg),  target :: liquid
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: relax_model

   !> Reference state, densities, viscosities, outer strains a_g and a_l, interface strain a_s, viscous lengths, interface height
   real(WP) :: p0,T0,rhoL0,rhoG0,muL,muG,ag,al,as,dg,dl,yI,dpj

   !> Similarity table: f and f' of each phase on a uniform eta grid
   integer :: ntab
   real(WP) :: deta,fgp0,flp0
   real(WP), dimension(:), allocatable :: tfg,tfgp,tfl,tflp

   !> Row-averaged cell strain du/dx, its exact value, row VF; interface row jI; monitored ratios and velocity error
   real(WP), dimension(:), allocatable :: Srow,Sex,VFrow
   integer :: jI
   real(WP) :: rI,rg1,rg2,rl1,rl2,Uerr,xUerr,yUerr

contains

   !> f and f' at eta from a table (linear; f'=1 beyond the table)
   subroutine sim_f(tf,tfp,eta,f,fp)
      real(WP), dimension(:), intent(in) :: tf,tfp
      real(WP), intent(in) :: eta
      real(WP), intent(out) :: f,fp
      real(WP) :: s
      integer :: n
      if (eta.ge.deta*real(ntab-1,WP)) then
         f=tf(ntab)+(eta-deta*real(ntab-1,WP)); fp=1.0_WP
         return
      end if
      n=int(eta/deta)+1; s=eta/deta-real(n-1,WP)
      f=(1.0_WP-s)*tf(n)+s*tf(n+1); fp=(1.0_WP-s)*tfp(n)+s*tfp(n+1)
   end subroutine sim_f

   !> Exact gas state at (x,y): velocity and pressure of the Hiemenz-type similarity solution above the interface
   subroutine exact_gas(x,y,u,v,p)
      real(WP), intent(in) :: x,y
      real(WP), intent(out) :: u,v,p
      real(WP) :: f,fp
      call sim_f(tfg,tfgp,max(y-yI,0.0_WP)/dg,f,fp)
      u=ag*x*fp; v=-ag*dg*f
      p=p0-0.5_WP*rhoG0*ag**2*x**2-rhoG0*(ag*dg)**2*(0.5_WP*f**2+fp-fgp0)
   end subroutine exact_gas

   !> Exact liquid state at (x,y) below the interface; normal-stress balance sets the pressure jump dpj
   subroutine exact_liq(x,y,u,v,p)
      real(WP), intent(in) :: x,y
      real(WP), intent(out) :: u,v,p
      real(WP) :: f,fp
      call sim_f(tfl,tflp,max(yI-y,0.0_WP)/dl,f,fp)
      u=al*x*fp; v=al*dl*f
      p=p0+dpj-0.5_WP*rhoL0*al**2*x**2-rhoL0*(al*dl)**2*(0.5_WP*f**2+fp-flp0)
   end subroutine exact_liq

   !> Exact velocity at (x,y) on the side of the interface the point lies on
   subroutine exact_vel(x,y,u,v)
      real(WP), intent(in) :: x,y
      real(WP), intent(out) :: u,v
      real(WP) :: p
      if (y.ge.yI) then
         call exact_gas(x,y,u,v,p)
      else
         call exact_liq(x,y,u,v,p)
      end if
   end subroutine exact_vel

   !> Exact cell strain du/dx at height y
   real(WP) function exact_strain(y)
      real(WP), intent(in) :: y
      real(WP) :: u,v
      call exact_vel(1.0_WP,y,u,v)
      exact_strain=u
   end function exact_strain

   !> Levelset of the flat interface: liquid below yI
   function flat_levelset(xyz,t) result(G)
      real(WP), dimension(3), intent(in) :: xyz
      real(WP), intent(in) :: t
      real(WP) :: G
      G=yI-xyz(2)
   end function flat_levelset

   !> Compute viscosities and heat diffusivities: constant phasic values, harmonic VF blend for viscosity, no conduction
   subroutine get_viscosities()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pVisc,pBeta,pDiffL,pDiffG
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
               pVisc(i,j,k,1)=1.0_WP/(pVF(i,j,k,1)/muL+(1.0_WP-pVF(i,j,k,1))/muG)
               pBeta(i,j,k,1)=0.0_WP
               pDiffL(i,j,k,1)=0.0_WP
               pDiffG(i,j,k,1)=0.0_WP
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
   end subroutine get_viscosities

   !> User init callback: exact similarity state; phasic states at their barycenters (internal energies, totals set after init)
   subroutine cflow_init(solver,lvl,time,ba,dm)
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
      real(WP) :: dx,dy,dz,myVF,u,v,p,rho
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
            &                              levelset=flat_levelset,time=time,level=nref,VFlo=VFlo,VF=myVF,BL=BL,BG=BG)
            pVF(i,j,k,1)=myVF
            if (lvl.eq.solver%amr%maxlvl) then
               pCL(i,j,k,:)=BL
               pCG(i,j,k,:)=BG
            end if
            pQ(i,j,k,:)=0.0_WP
            ! Liquid at its barycenter pressure, T0
            call exact_liq(BL(1),BL(2),u,v,p)
            rho=liquid%get_rho_from_p_T(p=p,T=T0,y=[1.0_WP])
            pQ(i,j,k,1)=myVF*rho
            pQ(i,j,k,3)=pQ(i,j,k,1)*liquid%get_e_from_p_rho(p=p,rho=rho,y=[1.0_WP])
            ! Gas (air carrier, no vapor) at its barycenter pressure, T0
            call exact_gas(BG(1),BG(2),u,v,p)
            rho=gas%get_rho_from_p_T(p=p,T=T0,y=[0.0_WP,1.0_WP])
            pQ(i,j,k,2)=(1.0_WP-myVF)*rho
            pQ(i,j,k,4)=pQ(i,j,k,2)*gas%get_e_from_p_T(p=p,T=T0,y=[0.0_WP,1.0_WP])
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
      ! Face velocities, ghosts included
      call amrex_mfiter_build(mfi,ba,dm,tiling=.false.)
      do while (mfi%next())
         pU=>solver%U%mf(lvl)%dataptr(mfi)
         do k=lbound(pU,3),ubound(pU,3); do j=lbound(pU,2),ubound(pU,2); do i=lbound(pU,1),ubound(pU,1)
            call exact_vel(solver%amr%xlo+real(i,WP)*dx,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy,pU(i,j,k,1),v)
         end do; end do; end do
         pV=>solver%V%mf(lvl)%dataptr(mfi)
         do k=lbound(pV,3),ubound(pV,3); do j=lbound(pV,2),ubound(pV,2); do i=lbound(pV,1),ubound(pV,1)
            call exact_vel(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx,solver%amr%ylo+real(j,WP)*dy,u,pV(i,j,k,1))
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine cflow_init

   !> User BC: exact velocity on x-high, y-low and y-high; pure inflow states (total energy) on y-low (liquid) and y-high (gas)
   subroutine cflow_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      real(WP) :: dx,dy,xc,yc,u,v,pr,rho
      integer :: i,j,k
      if (face.lt.2.or.face.gt.4) return
      dx=solver%amr%dx(lvl); dy=solver%amr%dy(lvl)
      do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
         select case (comp)
         case ('U')
            call exact_vel(solver%amr%xlo+real(i,WP)*dx,solver%amr%ylo+(real(j,WP)+0.5_WP)*dy,p(i,j,k,1),v)
         case ('V')
            call exact_vel(solver%amr%xlo+(real(i,WP)+0.5_WP)*dx,solver%amr%ylo+real(j,WP)*dy,u,p(i,j,k,1))
         case ('W')
            p(i,j,k,1)=0.0_WP
         case ('Q')
            if (face.eq.2) cycle
            xc=solver%amr%xlo+(real(i,WP)+0.5_WP)*dx; yc=solver%amr%ylo+(real(j,WP)+0.5_WP)*dy
            p(i,j,k,:)=0.0_WP
            if (face.eq.3) then
               call exact_liq(xc,yc,u,v,pr)
               rho=liquid%get_rho_from_p_T(p=pr,T=T0,y=[1.0_WP])
               p(i,j,k,1)=rho
               p(i,j,k,3)=rho*(liquid%get_e_from_p_rho(p=pr,rho=rho,y=[1.0_WP])+0.5_WP*(u**2+v**2))
            else
               call exact_gas(xc,yc,u,v,pr)
               rho=gas%get_rho_from_p_T(p=pr,T=T0,y=[0.0_WP,1.0_WP])
               p(i,j,k,2)=rho
               p(i,j,k,4)=rho*(gas%get_e_from_p_T(p=pr,T=T0,y=[0.0_WP,1.0_WP])+0.5_WP*(u**2+v**2))
            end if
         end select
      end do; end do; end do
   end subroutine cflow_bc

   !> VOF BC at x-high (outflow): copy the last interior column, barycenters and plane shifted along x
   subroutine cflow_vofbc(solver,lvl,time,face,bx,pVF,pCL,pCG,pPLIC)
      use amrex_amr_module, only: amrex_box
      class(amrmpcompstag), intent(inout) :: solver
      integer, intent(in) :: lvl,face
      real(WP), intent(in) :: time
      type(amrex_box), intent(in) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pCL,pCG,pPLIC
      real(WP) :: s
      integer :: i,j,k,ihi
      if (face.ne.2) return
      ihi=solver%amr%geom(lvl)%domain%hi(1)
      do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
         pVF(i,j,k,1)=pVF(ihi,j,k,1)
         if (associated(pCL)) then
            s=real(i-ihi,WP)*solver%amr%dx(lvl)
            pCL(i,j,k,:)=pCL(ihi,j,k,:); pCL(i,j,k,1)=pCL(i,j,k,1)+s
            pCG(i,j,k,:)=pCG(ihi,j,k,:); pCG(i,j,k,1)=pCG(i,j,k,1)+s
            pPLIC(i,j,k,:)=pPLIC(ihi,j,k,:); pPLIC(i,j,k,4)=pPLIC(i,j,k,4)+pPLIC(i,j,k,1)*s
         end if
      end do; end do; end do
   end subroutine cflow_vofbc

   !> Row averages of the cell strain (U(i+1)-U(i))/dx over columns nx/8..nx/2-1 (away from the axis and the pinned outflow) and of VF,
   !> ratios near the interface row, max face-velocity error
   subroutine get_strain()
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use mpi_f08,          only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM,MPI_MAX
      use parallel,         only: MPI_REAL_WP
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pVF
      real(WP) :: dx,dy,u,v,e,Uloc
      integer :: i,j,k,ierr,i1,i2
      dx=amr%dx(0); dy=amr%dy(0)
      i1=amr%nx/8; i2=max(amr%nx/2-1,i1)
      Srow=0.0_WP; VFrow=0.0_WP; Uerr=0.0_WP; xUerr=-huge(1.0_WP); yUerr=-huge(1.0_WP)
      call amr%mfiter_build(0,mfi)
      do while (mfi%next())
         bx=mfi%tilebox()
         pU=>fs%U%mf(0)%dataptr(mfi); pVF=>fs%VF%mf(0)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (i.ge.i1.and.i.le.i2) Srow(j)=Srow(j)+(pU(i+1,j,k,1)-pU(i,j,k,1))/dx
            VFrow(j)=VFrow(j)+pVF(i,j,k,1)
            call exact_vel(amr%xlo+real(i,WP)*dx,amr%ylo+(real(j,WP)+0.5_WP)*dy,u,v)
            e=abs(pU(i,j,k,1)-u)
            if (e.gt.Uerr) then
               Uerr=e; xUerr=amr%xlo+real(i,WP)*dx; yUerr=amr%ylo+(real(j,WP)+0.5_WP)*dy
            end if
         end do; end do; end do
      end do
      call amr%mfiter_destroy(mfi)
      call MPI_ALLREDUCE(MPI_IN_PLACE,Srow,amr%ny,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,VFrow,amr%ny,MPI_REAL_WP,MPI_SUM,amr%comm,ierr)
      Uloc=Uerr
      call MPI_ALLREDUCE(MPI_IN_PLACE,Uerr,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      ! Location of the largest error (rank holding the maximum)
      if (Uloc.lt.Uerr) then
         xUerr=-huge(1.0_WP); yUerr=-huge(1.0_WP)
      end if
      call MPI_ALLREDUCE(MPI_IN_PLACE,xUerr,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,yUerr,1,MPI_REAL_WP,MPI_MAX,amr%comm,ierr)
      Srow=Srow/real((i2-i1+1)*amr%nz,WP); VFrow=VFrow/real(amr%nx*amr%nz,WP)
      Uerr=Uerr/(ag*(amr%xhi-amr%xlo))
      rI=Srow(jI)/as
      rg1=Srow(jI+1)/ag; rg2=Srow(jI+2)/ag
      rl1=Srow(jI-1)/al; rl2=Srow(jI-2)/al
   end subroutine get_strain

   !> Append the strain profile (y, VF, simulated and exact cell strain) to profile_<case>.txt
   subroutine write_profile()
      integer :: j,u
      real(WP) :: yc
      if (.not.amr%amRoot) return
      open(newunit=u,file='profile_'//trim(case_name)//'.txt',position='append',status='unknown')
      write(u,'(a,es16.8,a,i0)') '# t=',time%t,' n=',time%n
      write(u,'(a)') '# y  VF  dudx  dudx_exact'
      do j=0,amr%ny-1
         yc=amr%ylo+(real(j,WP)+0.5_WP)*amr%dy(0)
         write(u,'(4es24.15)') yc,VFrow(j),Srow(j),Sex(j)
      end do
      close(u)
   end subroutine write_profile

   !> Initialization of problem solver
   subroutine simulation_init
      use param,    only: param_read
      use messager, only: die
      implicit none

      ! Determine case name from the resolution, the interface-cell VF and an optional run label
      determine_case_name: block
         use string, only: itoa
         character(len=str_medium) :: run_label
         character(len=8) :: vfstr
         integer :: nx
         real(WP) :: VFI
         call param_read('Base nx',nx)
         call param_read('Interface cell VF',VFI)
         call param_read('Run label',run_label,default='')
         write(vfstr,'(f4.2)') VFI
         case_name='cflow_nx'//trim(itoa(nx))//'_vf'//trim(vfstr)
         if (len_trim(run_label).gt.0) case_name=trim(case_name)//'_'//trim(run_label)
      end block determine_case_name

      ! Materials and outer flows: densities and sound speeds set the fictitious EOS pair at (p0,T0)
      init_eos: block
         real(WP) :: cG,cL,GammaL,GammaG,pinfL,cvL,cvG
         call param_read('Temperature',T0)
         call param_read('Gas density',rhoG0)
         call param_read('Gas sound speed',cG)
         call param_read('Gas viscosity',muG)
         call param_read('Liquid density',rhoL0)
         call param_read('Liquid sound speed',cL)
         call param_read('Liquid gamma',GammaL)
         call param_read('Liquid viscosity',muL)
         ! Air: ideal gas, c^2=gamma*p0/rho
         GammaG=1.4_WP
         p0=rhoG0*cG**2/GammaG
         cvG=p0/(rhoG0*T0*(GammaG-1.0_WP))
         ! Liquid: stiffened gas, c^2=gamma*(p0+pinf)/rho, rho=(p0+pinf)/((gamma-1)*cv*T0)
         pinfL=rhoL0*cL**2/GammaL-p0
         if (pinfL.lt.0.0_WP) call die('[simulation_init] Liquid sound speed too low for p0')
         cvL=(p0+pinfL)/((GammaL-1.0_WP)*rhoL0*T0)
         call gas%initialize(gamma=[GammaG,GammaG],cv=[cvG,cvG],q=[0.0_WP,0.0_WP],qp=[0.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
         call liquid%initialize(gamma=GammaL,pinf=pinfL,b=0.0_WP,cv=cvL,q=0.0_WP,qp=0.0_WP,name='liquid')
         liquid%brhomax=1.0_WP
         call liquid%print(); call gas%print()
         ! Outer strains from the stagnation-pressure balance rho_g a_g^2=rho_l a_l^2, viscous lengths
         call param_read('Gas strain rate',ag)
         al=ag*sqrt(rhoG0/rhoL0)
         dg=sqrt(muG/(rhoG0*ag)); dl=sqrt(muL/(rhoL0*al))
      end block init_eos

      ! Read the similarity table and check it matches this input
      read_similarity: block
         use messager, only: mlog=>log
         use string,   only: str_long
         character(len=str_long) :: message
         character(len=str_medium) :: fname
         real(WP) :: r,K,etamax
         integer :: u,n
         call param_read('Similarity file',fname,default='similarity.dat')
         open(newunit=u,file=trim(fname),status='old',action='read')
         read(u,*) r,K,ntab,etamax
         allocate(tfg(ntab),tfgp(ntab),tfl(ntab),tflp(ntab))
         do n=1,ntab
            read(u,*) tfg(n),tfgp(n),tfl(n),tflp(n)
         end do
         close(u)
         deta=etamax/real(ntab-1,WP)
         if (abs(r/sqrt(rhoL0/rhoG0)-1.0_WP).gt.1.0e-10_WP.or.abs(K/(sqrt(muL/muG)*(rhoG0/rhoL0)**0.25_WP)-1.0_WP).gt.1.0e-10_WP) &
         &  call die('[simulation_init] Similarity table does not match the input: rerun similarity.py')
         fgp0=tfgp(1); flp0=tflp(1)
         as=ag*fgp0
         ! Normal-stress balance with v_y=-a_s on both sides: p_l-p_g=-2*a_s*(mu_l-mu_g)
         dpj=-2.0_WP*as*(muL-muG)
         write(message,'("[Counterflow] p0=",es12.5," a_g=",es12.5," a_l=",es12.5," a_s=",es12.5," delta_g=",es12.5," delta_l=",es12.5)') p0,ag,al,as,dg,dl
         call mlog(message)
      end block read_similarity

      ! Initialize AMR grid: x in [0,W], y in [-H,H] (multiples of delta_g), one cell thick in z; interface inside row ny/2
      create_amrgrid: block
         real(WP) :: W,H,VFI
         amr%name=trim(case_name)
         call param_read('Base nx',amr%nx)
         call param_read('Domain width / delta_g',W)
         call param_read('Domain half height / delta_g',H)
         amr%ny=nint(2.0_WP*H/W*real(amr%nx,WP)); amr%nz=1
         call param_read('Max level',amr%maxlvl)
         call param_read('AMReX blocking factor',amr%nbloc,default=8)
         call param_read('AMReX max grid size',amr%nmax,default=32)
         if (amr%maxlvl.ne.0) call die('[simulation_init] Single level only (Max level : 0)')
         amr%xlo=0.0_WP; amr%xhi=W*dg
         amr%ylo=-H*dg;  amr%yhi=H*dg
         amr%zlo=-0.5_WP*W*dg/real(amr%nx,WP); amr%zhi=-amr%zlo
         amr%xper=.false.; amr%yper=.false.; amr%zper=.true.
         call amr%initialize()
         call param_read('Interface cell VF',VFI)
         jI=amr%ny/2
         yI=amr%ylo+(real(jI,WP)+VFI)*amr%dy(0)
         allocate(Srow(0:amr%ny-1),Sex(0:amr%ny-1),VFrow(0:amr%ny-1))
      end block create_amrgrid

      ! Initialize time tracker
      initialize_timetracker: block
         time=timetracker(amRoot=amr%amRoot)
         call param_read('Max time',time%tmax)
         call param_read('Max dt',time%dtmax)
         time%dt=time%dtmax
         call param_read('Max CFL',time%cflmax)
         call param_read('Subiterations',time%itmax,default=3)
         if (time%itmax.lt.1) call die('Require at least one sub-iteration')
      end block initialize_timetracker

      ! Initialize staggered compressible multiphase solver
      create_solver: block
         use amrex_amr_module,     only: amrex_bc_reflect_even,amrex_bc_reflect_odd,amrex_bc_foextrap,amrex_bc_ext_dir
         use amrmpcompstag_class,  only: BC_REFLECT,BC_LIQ,BC_GAS,BC_USER
         use relax_igmix_sg_class, only: Prelax
         fs%liq=>liquid; fs%gas=>gas
         call param_read('CTU alpha',fs%alpha_ctu,default=0.5_WP)
         fs%reset_vf=.false.
         call fs%initialize(amr=amr,name=trim(case_name))
         fs%sigma=0.0_WP
         call param_read('Sliver fraction',fs%sliver_frac,default=0.0_WP)
         ! Mechanical relaxation only, every cell whole
         fs%relax_whole_cell=.true.
         call relax_model%initialize(liq=liquid,gas=gas,indV=1,indA=2)
         relax_model%model=Prelax
         relax_model%vol=amr%cell_vol(amr%maxlvl)
         fs%relax=>relax_model
         fs%user_init=>cflow_init
         ! x-low symmetry; x-high outflow: exact velocity, extrapolated Q and VOF; y-low liquid and y-high gas inflow: exact velocity and Q
         fs%lo_bc(1)=BC_REFLECT; fs%hi_bc(1)=BC_USER
         fs%lo_bc(2)=BC_LIQ;     fs%hi_bc(2)=BC_GAS
         fs%Q%lo_bc(1,:)=amrex_bc_reflect_even; fs%Q%hi_bc(1,:)=amrex_bc_foextrap
         fs%Q%lo_bc(2,:)=amrex_bc_ext_dir;      fs%Q%hi_bc(2,:)=amrex_bc_ext_dir
         fs%U%lo_bc(1,:)=amrex_bc_reflect_odd;  fs%U%hi_bc(1,:)=amrex_bc_ext_dir
         fs%U%lo_bc(2,:)=amrex_bc_ext_dir;      fs%U%hi_bc(2,:)=amrex_bc_ext_dir
         fs%V%lo_bc(1,:)=amrex_bc_reflect_even; fs%V%hi_bc(1,:)=amrex_bc_ext_dir
         fs%V%lo_bc(2,:)=amrex_bc_ext_dir;      fs%V%hi_bc(2,:)=amrex_bc_ext_dir
         fs%W%lo_bc(1,:)=amrex_bc_reflect_even; fs%W%hi_bc(1,:)=amrex_bc_foextrap
         fs%W%lo_bc(2,:)=amrex_bc_foextrap;     fs%W%hi_bc(2,:)=amrex_bc_foextrap
         fs%user_bc=>cflow_bc
         fs%user_vofbc=>cflow_vofbc
      end block create_solver

      ! Initialize workspaces
      create_workspace: block
         use amrdata_class, only: interp_none
         call dQdt%initialize   (amr,name='dQdt'   ,ncomp=fs%nQ,ng=0,interp=interp_none); call dQdt%register()
         call drhoUdt%initialize(amr,name='drhoUdt',ncomp=1,ng=0,nodal=[.true. ,.false.,.false.],interp=interp_none); call drhoUdt%register()
         call drhoVdt%initialize(amr,name='drhoVdt',ncomp=1,ng=0,nodal=[.false.,.true. ,.false.],interp=interp_none); call drhoVdt%register()
         call drhoWdt%initialize(amr,name='drhoWdt',ncomp=1,ng=0,nodal=[.false.,.false.,.true. ],interp=interp_none); call drhoWdt%register()
      end block create_workspace

      ! Initialize grid (single level)
      init_grid: block
         integer :: j
         amr%lb_strat=1
         call amr%init_from_scratch(time=time%t)
         call fs%get_total_energy(time=time%t)
         call fs%build_plic(time%t)
         call get_viscosities()
         call fs%get_cell_velocity()
         do j=0,amr%ny-1
            Sex(j)=exact_strain(amr%ylo+(real(j,WP)+0.5_WP)*amr%dy(0))
         end do
      end block init_grid

      ! Initialize visualization
      create_viz: block
         call viz%initialize(amr,trim(case_name),use_hdf5=.false.)
         call viz%add_scalar(fs%VF,1,'VF')
         call viz%add_scalar(fs%P,1,'P')
         call viz%add_scalar(fs%PL,1,'PL')
         call viz%add_scalar(fs%PG,1,'PG')
         call viz%add_scalar(fs%UVW,1,'U')
         call viz%add_scalar(fs%UVW,2,'V')
         viz_evt=event(time=time,name='Visualization output')
         call param_read('Output period',viz_evt%tper)
         call viz%write(time=time%t)
      end block create_viz

      ! Create monitors
      create_monitors: block
         mon_evt=event(time=time,name='Monitor output')
         call param_read('Monitor period',mon_evt%tper)
         call fs%get_info()
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call get_strain()
         call write_profile()
         mfile=monitor(amRoot=amr%amRoot,name='simulation_'//trim(case_name))
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%Vmax,'Vmax')
         call mfile%add_column(fs%PLmin,'PLmin')
         call mfile%add_column(fs%PLmax,'PLmax')
         call mfile%add_column(fs%PGmin,'PGmin')
         call mfile%add_column(fs%PGmax,'PGmax')
         call mfile%add_column(fs%VFint,'VFint')
         call mfile%write()
         sfile=monitor(amRoot=amr%amRoot,name='strain_'//trim(case_name))
         call sfile%add_column(time%n,'Timestep number')
         call sfile%add_column(time%t,'Time')
         call sfile%add_column(rI,'S(jI)/a_s')
         call sfile%add_column(rg1,'S(jI+1)/a_g')
         call sfile%add_column(rg2,'S(jI+2)/a_g')
         call sfile%add_column(rl1,'S(jI-1)/a_l')
         call sfile%add_column(rl2,'S(jI-2)/a_l')
         call sfile%add_column(Uerr,'max|U-Uex|/(a_g W)')
         call sfile%add_column(xUerr,'x of max')
         call sfile%add_column(yUerr,'y of max')
         call sfile%write()
      end block create_monitors

   end subroutine simulation_init

   !> Perform an NGA2 simulation (step sequence of cav_tube_stag)
   subroutine simulation_run
      implicit none

      do while (.not.time%done())

         ! Increment time
         call fs%get_cfl(dt=time%dt,cfl=time%cfl)
         call time%adjust_dt()
         call time%increment()

         ! Remember old state
         call fs%store_old()

         ! Transport coefficients from the start-of-step state
         call get_viscosities()

         ! ======================= Iterative midpoint sub-iterations =======================
         do while (time%it.le.time%itmax)

            ! Midpoint state
            call fs%prepare_midpoint()

            ! RHS at the midpoint: semi-Lagrangian band transport from the old state and bulk fluxes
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

            ! Relaxation (mechanical)
            call fs%apply_relax_splitremix(dt=time%dt,time=time%t)

            ! Primitive variables of the new iterate
            call fs%get_primitive(Q=fs%Q,rhoU=fs%rhoU,rhoV=fs%rhoV,rhoW=fs%rhoW,time=time%t)

            time%it=time%it+1

         end do
         ! =================================================================================

         ! Stop on nonfinite or negative state
         call check_state()

         ! Visualization and profile output
         if (viz_evt%occurs()) then
            call fs%get_cell_velocity()
            call viz%write(time=time%t)
            call get_strain()
            call write_profile()
         end if

         ! Monitoring
         if (mon_evt%occurs().or.time%done()) then
            call fs%get_info()
            call get_strain()
            call mfile%write()
            call sfile%write()
         end if

      end do

      ! Final profile
      call get_strain()
      call write_profile()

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
      call fs%finalize()
      call dQdt%finalize(); call drhoUdt%finalize(); call drhoVdt%finalize(); call drhoWdt%finalize()
      call liquid%finalize()
      call gas%finalize()
      call viz%finalize()
      call viz_evt%finalize()
      call mon_evt%finalize()
      call mfile%finalize()
      call sfile%finalize()
   end subroutine simulation_final

end module simulation
