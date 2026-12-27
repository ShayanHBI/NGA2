!> Local thermal rate R_T of the interfacial cells from the interface distances and an outer-flow fit
module interface_heat_rate
   use precision, only: WP
   implicit none
   private

   public :: get_heat_rate,apply_heat_step,HR_RESOLVED,HR_MODELED
   public :: hr_profile,hr_outer_fit,HR_EXPONENTIAL,HR_LEVEQUE,HR_ERF,HR_LAMINAR

   integer, parameter :: HR_RESOLVED=1   !< Two resistances in series with the plain gas distance
   integer, parameter :: HR_MODELED=2    !< Gas distance replaced by the effective one from the fitted thermal layer

   integer, parameter :: HR_EXPONENTIAL=0,HR_LEVEQUE=1   !< Layer profile of the effective gas distance
   integer, parameter :: HR_ERF=0,HR_LAMINAR=1           !< Outer flow fit that gives 1/ell
   integer :: hr_profile=HR_EXPONENTIAL
   integer :: hr_outer_fit=HR_ERF

   integer, parameter :: stencil=4       !< Cell stencil around the interfacial cell
   integer, parameter :: nghost=5        !< Ghost cells of the local copies
   integer, parameter :: nmax=3*(2*stencil)*(2*stencil+1)**2   !< Largest sample count (3D)

contains

   !> Thermal rate R_T of the finest level and optional diagnostics [Sigma,d_l,d_g,1/ell,d_eff,U_s,a,nfit,fallback,h]
   !> optional rates: conductances of the plane [Upsilon_l,Upsilon_g,rho_g*D_v/d_v] per unit area and Sigma, for the mass step of apply_heat_step
   subroutine get_heat_rate(fs,R_T,model,mu_g,diag,rates,mu_field)
      use amrmpcomp_class, only: amrmpcomp,VFlo,VFhi
      use amrdata_class,       only: amrdata
      use heat_rate_tools,     only: lr_fit,lr_rate,lr_deff,lr_inv_ell,lr_L
      use amrex_amr_module,    only: amrex_multifab,amrex_multifab_destroy,amrex_mfiter,amrex_box,amrex_reflect_even=>amrex_bc_reflect_even,amrex_reflect_odd=>amrex_bc_reflect_odd
      use amrvof_class,        only: BC_REFLECT
      use gas_supply_tools,    only: gs_candidates,gs_ul,gs_fit,gs_G,gs_nsmax,gs_curved,gs_deff
      use messager,            only: die
      implicit none
      class(amrmpcomp), intent(inout) :: fs
      type(amrdata), intent(inout) :: R_T
      integer, intent(in) :: model
      real(WP), intent(in) :: mu_g
      type(amrdata), intent(inout), optional :: diag,rates
      type(amrdata), intent(inout), optional :: mu_field !< Gas viscosity per cell, used in place of mu_g
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pMU
      real(WP) :: mu_c
      integer :: lvl,i,j,k,d,kf,jf,if_,ns,nfit,dim,nsg
      integer, dimension(3) :: dlo,dhi,ic,lo,hi,flo,fhi,fc,fm
      logical, dimension(3) :: per,act
      real(WP) :: dx,dy,dz,nn2,Sigma,dl,dg,kl,kg,kappa,Us,a,nu_g,Pr,cpg,L,inv_ell,deff,h,fval,T0,eps,inv_ellv,rhoD
      real(WP), dimension(3) :: nraw,n,xc,xI,ui,xlo
      real(WP), dimension(:), allocatable :: y
      real(WP), dimension(3,nmax) :: xf
      integer, dimension(nmax) :: ef
      real(WP), dimension(nmax) :: uf
      logical :: ok,fallback
      type(amrex_multifab) :: VFg,Ug,Vg,Wg
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPLIC,pCL,pCG,pCurv,pSD,pDiffL,pDiffG,pRHOG,pPG,pTG,pQ,pRT,pDG,pU,pV,pW,pVFg,pRA,pRhoD
      real(WP), dimension(3) :: sgn_lo,sgn_hi
      real(WP), dimension(3,gs_nsmax) :: xfL
      integer, dimension(gs_nsmax) :: efL
      real(WP), dimension(gs_nsmax) :: ufL
      real(WP), dimension(3) :: ulL,UsL,xIi
      real(WP), dimension(2,2) :: LaL
      real(WP) :: trL,quL
      integer, dimension(3) :: lbg
      ! Finest level only, as the film model
      lvl=fs%amr%maxlvl
      dx=fs%amr%dx(lvl); dy=fs%amr%dy(lvl); dz=fs%amr%dz(lvl)
      dlo=fs%amr%geom(lvl)%domain%lo; dhi=fs%amr%geom(lvl)%domain%hi
      per=[fs%amr%xper,fs%amr%yper,fs%amr%zper]
      act=[fs%amr%nx,fs%amr%ny,fs%amr%nz].gt.1
      dim=count(act)
      xlo=[fs%amr%xlo,fs%amr%ylo,fs%amr%zlo]
      if (dim.lt.2) call die('[get_heat_rate] requires a 2D or 3D grid')
      if ((act(2).and.abs(dy-dx).gt.1.0e-12_WP*dx).or.(act(3).and.abs(dz-dx).gt.1.0e-12_WP*dx)) call die('[get_heat_rate] requires cubic cells')
      if (model.ne.HR_RESOLVED.and.model.ne.HR_MODELED) call die('[get_heat_rate] unknown model')
      if (hr_outer_fit.eq.HR_LAMINAR.and.dim.ne.3) call die('[get_heat_rate] the laminar outer flow fit requires 3D')
      ! Local copies with ghosts deep enough for the stencil: ghosts that no valid cell fills read as liquid, so they never sample
      ghost_copies: block
         call fs%amr%mfab_build(lvl=lvl,mfab=VFg,ncomp=1,nover=nghost)
         call fs%amr%mfab_build(lvl=lvl,mfab=Ug,ncomp=1,nover=nghost,atface=[.true. ,.false.,.false.])
         call fs%amr%mfab_build(lvl=lvl,mfab=Vg,ncomp=1,nover=nghost,atface=[.false.,.true. ,.false.])
         call fs%amr%mfab_build(lvl=lvl,mfab=Wg,ncomp=1,nover=nghost,atface=[.false.,.false.,.true. ])
         call VFg%setval(1.0_WP); call Ug%setval(0.0_WP); call Vg%setval(0.0_WP); call Wg%setval(0.0_WP)
         call VFg%copy(srcmf=fs%VF%mf(lvl),srccomp=1,dstcomp=1,nc=1,ng=0)
         call Ug%copy(srcmf=fs%U%mf(lvl),srccomp=1,dstcomp=1,nc=1,ng=0)
         call Vg%copy(srcmf=fs%V%mf(lvl),srccomp=1,dstcomp=1,nc=1,ng=0)
         call Wg%copy(srcmf=fs%W%mf(lvl),srccomp=1,dstcomp=1,nc=1,ng=0)
         ! Periodic and intra-level ghosts
         call VFg%fill_boundary(fs%amr%geom(lvl))
         call Ug%fill_boundary(fs%amr%geom(lvl)); call Vg%fill_boundary(fs%amr%geom(lvl)); call Wg%fill_boundary(fs%amr%geom(lvl))
         ! Symmetry boundaries are mirrored in the copies; other physical boundaries keep VF=1
         sgn_lo=merge(1.0_WP,0.0_WP,fs%lo_bc.eq.BC_REFLECT); sgn_hi=merge(1.0_WP,0.0_WP,fs%hi_bc.eq.BC_REFLECT)
         call mirror_ghosts(VFg,0,sgn_lo,sgn_hi)
         call mirror_ghosts(Ug,1,bc_sign(fs%U%lo_bc(:,1)),bc_sign(fs%U%hi_bc(:,1)))
         call mirror_ghosts(Vg,2,bc_sign(fs%V%lo_bc(:,1)),bc_sign(fs%V%hi_bc(:,1)))
         call mirror_ghosts(Wg,3,bc_sign(fs%W%lo_bc(:,1)),bc_sign(fs%W%hi_bc(:,1)))
      end block ghost_copies
      ! Loop over the valid cells of the finest level
      call fs%amr%mfiter_build(lvl,mfi)
      do while (mfi%next())
         pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
         pCurv=>fs%curv%dataptr(mfi); pSD=>fs%SD%dataptr(mfi); pDiffL=>fs%diffL%mf(lvl)%dataptr(mfi); pDiffG=>fs%diffG%mf(lvl)%dataptr(mfi)
         pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi)
         pRT=>R_T%mf(lvl)%dataptr(mfi)
         if (present(diag)) pDG=>diag%mf(lvl)%dataptr(mfi)
         if (present(mu_field)) pMU=>mu_field%mf(lvl)%dataptr(mfi)
         if (present(rates)) then; pRA=>rates%mf(lvl)%dataptr(mfi); pRhoD=>fs%rhoDG%mf(lvl)%dataptr(mfi); end if
         pVFg=>VFg%dataptr(mfi); pU=>Ug%dataptr(mfi); pV=>Vg%dataptr(mfi); pW=>Wg%dataptr(mfi)
         bx=mfi%tilebox()
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            pRT(i,j,k,1)=0.0_WP
            if (present(diag)) pDG(i,j,k,:)=0.0_WP
            if (present(rates)) pRA(i,j,k,:)=0.0_WP
            ! Interfacial cells only: a PLIC plane and a positive surface density
            if (abs(pPLIC(i,j,k,4)).ge.1.0e9_WP.or.pSD(i,j,k,1).le.0.0_WP) cycle
            ! Unit normal into the gas, point of the plane closest to the cell centre
            ic=[i,j,k]
            xc=xlo+(real(ic,WP)+0.5_WP)*dx
            nraw=pPLIC(i,j,k,1:3); nn2=dot_product(nraw,nraw)
            n=nraw/sqrt(nn2)
            n=sign(1.0_WP,dot_product(n,pCG(i,j,k,1:3)-pCL(i,j,k,1:3)))*n
            xI=xc-(dot_product(nraw,xc)-pPLIC(i,j,k,4))/nn2*nraw
            Sigma=pSD(i,j,k,1)
            dl=abs(dot_product(n,pCL(i,j,k,1:3)-xI)); dg=abs(dot_product(n,pCG(i,j,k,1:3)-xI))
            kl=pDiffL(i,j,k,1); kg=pDiffG(i,j,k,1)
            ! No rate without a conductivity on either side
            if (kg.le.0.0_WP.or.(kl.le.0.0_WP.and..not.present(rates))) cycle
            kappa=pCurv(i,j,k,1)
            Us=0.0_WP; a=0.0_WP; inv_ell=0.0_WP; nfit=0; fallback=.false.
            inv_ellv=0.0_WP; rhoD=0.0_WP
            if (present(rates)) rhoD=pRhoD(i,j,k,1)
            if (model.eq.HR_MODELED.and.hr_outer_fit.eq.HR_LAMINAR) then
               ! Laminar fit of the gas supply in the frame of the liquid, lengths in dx
               lbg=[lbound(pVFg,1),lbound(pVFg,2),lbound(pVFg,3)]
               xIi=(xI-xlo)/dx
               call gs_ul(ic,lbg,pVFg(:,:,:,1),pU(:,:,:,1),pV(:,:,:,1),pW(:,:,:,1),VFhi,xIi,ulL)
               ok=pRHOG(i,j,k,1).gt.0.0_WP.and.pTG(i,j,k,1).gt.0.0_WP
               if (ok) then
                  mu_c=mu_g; if (present(mu_field)) mu_c=pMU(i,j,k,1)
                  nu_g=mu_c/pRHOG(i,j,k,1)
                  call gs_candidates(ic,lbg,pVFg(:,:,:,1),pU(:,:,:,1),pV(:,:,:,1),pW(:,:,:,1),VFlo,ns,xfL,efL,ufL)
                  call gs_fit(ns,xfL(:,1:ns),efL(1:ns),ufL(1:ns),ulL,n,xIi,kappa*dx,nu_g/dx,UsL,LaL,trL,quL,nfit,ok)
               end if
               if (ok) then
                  nsg=fs%gas%ns
                  if (allocated(y)) deallocate(y)
                  allocate(y(nsg))
                  y(1:nsg-1)=0.0_WP
                  if (pQ(i,j,k,2).gt.0.0_WP) y(1:nsg-1)=max(0.0_WP,min(pQ(i,j,k,fs%Yg_lo:fs%Yg_hi)/pQ(i,j,k,2),1.0_WP))
                  y(nsg)=max(0.0_WP,1.0_WP-sum(y(1:nsg-1)))
                  T0=pTG(i,j,k,1); eps=1.0e-6_WP
                  cpg=(fs%gas%get_h_from_p_T(p=pPG(i,j,k,1),T=T0*(1.0_WP+eps),y=y)-fs%gas%get_h_from_p_T(p=pPG(i,j,k,1),T=T0*(1.0_WP-eps),y=y))/(2.0_WP*eps*T0)
                  Pr=mu_c*cpg/kg
                  L=lr_L(kappa*dx,1.0_WP,dim)
                  Us=sqrt(sum(UsL**2)); a=trL/dx
                  inv_ell=lr_inv_ell(max(trL,0.0_WP),Us,nu_g/dx,Pr,L,dim)/dx
                  if (rhoD.gt.0.0_WP) inv_ellv=lr_inv_ell(max(trL,0.0_WP),Us,nu_g/dx,mu_c/rhoD,L,dim)/dx
               else
                  fallback=.true.; Us=0.0_WP; a=0.0_WP
               end if
            else if (model.eq.HR_MODELED) then
               ! Gas face velocities of the stencil: both adjacent cells pure gas
               ns=0
               lo=ic; hi=ic
               where (act) lo=ic-stencil
               where (act) hi=ic+stencil
               do d=1,3
                  if (.not.act(d)) cycle
                  flo=lo; fhi=hi
                  flo(d)=ic(d)-stencil+1; fhi(d)=ic(d)+stencil
                  fm=0; fm(d)=1
                  do kf=flo(3),fhi(3); do jf=flo(2),fhi(2); do if_=flo(1),fhi(1)
                     fc=[if_,jf,kf]
                     if (pVFg(fc(1),fc(2),fc(3),1).ge.VFlo.or.pVFg(fc(1)-fm(1),fc(2)-fm(2),fc(3)-fm(3),1).ge.VFlo) cycle
                     select case (d)
                     case (1); fval=pU(fc(1),fc(2),fc(3),1)
                     case (2); fval=pV(fc(1),fc(2),fc(3),1)
                     case (3); fval=pW(fc(1),fc(2),fc(3),1)
                     end select
                     ns=ns+1
                     xf(:,ns)=xlo+(real(fc,WP)+0.5_WP)*dx-0.5_WP*dx*real(fm,WP)
                     ef(ns)=d
                     uf(ns)=fval
                  end do; end do; end do
               end do
               ! Cell-centred velocity of the interfacial cell
               ui=0.0_WP
               if (act(1)) ui(1)=0.5_WP*(pU(i,j,k,1)+pU(i+1,j,k,1))
               if (act(2)) ui(2)=0.5_WP*(pV(i,j,k,1)+pV(i,j+1,k,1))
               if (act(3)) ui(3)=0.5_WP*(pW(i,j,k,1)+pW(i,j,k+1,1))
               call lr_fit(dim=dim,ns=ns,xf=xf(:,1:ns),ef=ef(1:ns),uf=uf(1:ns),ui=ui,n=n,xI=xI,kappa=kappa,dx=dx,Us=Us,a=a,nfit=nfit,ok=ok)
               if (ok) then
                  ! Gas composition and isobaric heat capacity as the film model
                  nsg=fs%gas%ns
                  if (allocated(y)) deallocate(y)
                  allocate(y(nsg))
                  y(1:nsg-1)=0.0_WP
                  if (pQ(i,j,k,2).gt.0.0_WP) y(1:nsg-1)=max(0.0_WP,min(pQ(i,j,k,fs%Yg_lo:fs%Yg_hi)/pQ(i,j,k,2),1.0_WP))
                  y(nsg)=max(0.0_WP,1.0_WP-sum(y(1:nsg-1)))
                  T0=pTG(i,j,k,1); eps=1.0e-6_WP
                  cpg=(fs%gas%get_h_from_p_T(p=pPG(i,j,k,1),T=T0*(1.0_WP+eps),y=y)-fs%gas%get_h_from_p_T(p=pPG(i,j,k,1),T=T0*(1.0_WP-eps),y=y))/(2.0_WP*eps*T0)
                  mu_c=mu_g; if (present(mu_field)) mu_c=pMU(i,j,k,1)
                  nu_g=mu_c/pRHOG(i,j,k,1)
                  Pr=mu_c*cpg/kg
                  L=lr_L(kappa,dx,dim)
                  inv_ell=lr_inv_ell(a,Us,nu_g,Pr,L,dim)
                  ! Vapor layer of the same flow with Sc in place of Pr (eq. cr_ellv)
                  if (rhoD.gt.0.0_WP) inv_ellv=lr_inv_ell(a,Us,nu_g,mu_c/rhoD,L,dim)
               else
                  fallback=.true.; Us=0.0_WP; a=0.0_WP
               end if
            end if
            deff=lr_deff(dg,inv_ell)
            if (kl.gt.0.0_WP) pRT(i,j,k,1)=lr_rate(Sigma,dl,dg,kl,kg,inv_ell)
            ! Conductances of the plane (eqs. tr_resolved or tr_modeled, cr_dif_mod); distances floored as in face_H
            if (present(rates)) pRA(i,j,k,:)=[kl/max(dl,1.0e-12_WP*dx),kg/max(deff,1.0e-12_WP*dx),rhoD/max(lr_deff(dg,inv_ellv),1.0e-12_WP*dx),Sigma]
            ! Leveque profile: d_eff=ell*G(2*d_g/ell) in place of the exponential one
            if (hr_profile.eq.HR_LEVEQUE) then
               deff=leveque_deff(dg,inv_ell,kappa)
               if (kl.gt.0.0_WP) pRT(i,j,k,1)=Sigma/(dl/kl+deff/kg)
               if (present(rates)) then
                  pRA(i,j,k,2)=kg/max(deff,1.0e-12_WP*dx)
                  pRA(i,j,k,3)=rhoD/max(leveque_deff(dg,inv_ellv,kappa),1.0e-12_WP*dx)
               end if
            end if
            h=pRT(i,j,k,1)/Sigma
            if (present(diag)) pDG(i,j,k,:)=[Sigma,dl,dg,inv_ell,deff,Us,a,real(nfit,WP),merge(1.0_WP,0.0_WP,fallback),h]
         end do; end do; end do
      end do
      call fs%amr%mfiter_destroy(mfi)
      call amrex_multifab_destroy(VFg); call amrex_multifab_destroy(Ug); call amrex_multifab_destroy(Vg); call amrex_multifab_destroy(Wg)

   contains

      !> Effective distance of the Leveque layer, the plain distance for an unbounded one
      pure real(WP) function leveque_deff(dg,inv_ell,kappa) result(deff)
         real(WP), intent(in) :: dg,inv_ell,kappa
         ! Curved layer: slab mean of Theta, lengths in dx
         if (gs_curved) then
            deff=dx*gs_deff(max(inv_ell,0.0_WP)*dx,dg/dx,0.5_WP*kappa*dx)
            return
         end if
         deff=dg
         if (2.0_WP*dg*inv_ell.gt.1.0e-8_WP) deff=gs_G(2.0_WP*dg*inv_ell)/inv_ell
      end function leveque_deff

      !> Reflection sign of each direction's BC code: +1 reflect_even, -1 reflect_odd, 0 otherwise
      function bc_sign(codes) result(s)
         integer, dimension(3), intent(in) :: codes
         real(WP), dimension(3) :: s
         s=0.0_WP
         where (codes.eq.amrex_reflect_even) s=1.0_WP
         where (codes.eq.amrex_reflect_odd) s=-1.0_WP
      end function bc_sign

      !> Mirror the physical-boundary ghosts of a copy about the boundary (cdir=0 cell data, else the nodal direction)
      subroutine mirror_ghosts(mf,cdir,sgn_l,sgn_h)
         type(amrex_multifab), intent(inout) :: mf
         integer, intent(in) :: cdir
         real(WP), dimension(3), intent(in) :: sgn_l,sgn_h
         type(amrex_mfiter) :: mfi_m
         real(WP), dimension(:,:,:,:), contiguous, pointer :: p
         integer :: ii,jj,kk,dd,fh,off
         integer, dimension(3) :: ind,src
         call fs%amr%mfiter_build(lvl,mfi_m,tiling=.false.)
         do while (mfi_m%next())
            p=>mf%dataptr(mfi_m)
            ! Directions in turn, so that corner ghosts see the mirrored data of the previous direction
            do dd=1,3
               if (.not.act(dd).or.per(dd)) cycle
               fh=dhi(dd); off=1
               if (dd.eq.cdir) then; fh=dhi(dd)+1; off=0; end if
               do kk=lbound(p,3),ubound(p,3); do jj=lbound(p,2),ubound(p,2); do ii=lbound(p,1),ubound(p,1)
                  ind=[ii,jj,kk]
                  src=ind
                  if (ind(dd).lt.dlo(dd)) then
                     if (sgn_l(dd).eq.0.0_WP) cycle
                     src(dd)=2*dlo(dd)-ind(dd)-off
                     p(ii,jj,kk,1)=sgn_l(dd)*p(src(1),src(2),src(3),1)
                  else if (ind(dd).gt.fh) then
                     if (sgn_h(dd).eq.0.0_WP) cycle
                     src(dd)=2*fh+off-ind(dd)
                     p(ii,jj,kk,1)=sgn_h(dd)*p(src(1),src(2),src(3),1)
                  end if
               end do; end do; end do
            end do
         end do
         call fs%amr%mfiter_destroy(mfi_m)
      end subroutine mirror_ghosts

   end subroutine get_heat_rate

   !> Heat step of the finest level: conduction through the faces of the interfacial cells and the interphase exchange at R_T (sec. Heat step of lr_coupling)
   !> optional heat = heat given by the liquid per unit volume; stats = [interfacial cells, sum Q*V, sum (dE_l+dE_g)*V, failed cells]
   !> coupled: the interfacial cells take the coupled step of the finite max-ent class, the face conduction inside the cell (coupled_faces.tex)
   !> rates (of get_heat_rate) with coupled: mass step, the interfacial cells take the coupled step with C on and exchange vapor through their gas faces
   !> (vapor_faces.tex, sec_vf_C); mstats = [evaporated mass, cells evaporated completely, condensed completely, held at m_g,min', residuals of gas+liquid mass and of vapor]
   subroutine apply_heat_step(fs,dt,time,R_T,heat,stats,coupled,rates,mstats,gface)
      use amrmpcomp_class, only: amrmpcomp,VFlo,VFhi
      use amrdata_class,       only: amrdata
      use heat_rate_tools,     only: lr_kface,lr_exchange,lr_face_frac
      use amrex_amr_module,    only: amrex_multifab,amrex_multifab_destroy,amrex_mfiter,amrex_box
      use parallel,            only: MPI_REAL_WP
      use mpi_f08,             only: MPI_ALLREDUCE,MPI_IN_PLACE,MPI_SUM
      use messager,            only: die
      use trace_mod, only: tr_flag,tstep,tit
      use relax_igmix_max_ent_finite_class, only: trc,relax_igmix_max_ent_finite,face_C_input,face_C_output,FACE_C_COND,FACE_C_EVAP
      implicit none
      class(amrmpcomp), intent(inout) :: fs
      real(WP), intent(in) :: dt,time
      !> Profile conductances of the gas faces, (1) heat (2) vapor, per k_f*w_f*A (1/m), negative for two-point
      type(amrex_multifab), dimension(:), intent(in), optional :: gface
      type(amrdata), intent(inout) :: R_T
      type(amrdata), intent(inout), optional :: heat
      real(WP), dimension(4), intent(out), optional :: stats
      logical, intent(in), optional :: coupled
      type(amrdata), intent(inout), optional :: rates
      real(WP), dimension(6), intent(out), optional :: mstats
      integer :: lvl,i,j,k,d,s,kk,kp,dim,nsg,nf,m,ierr,nqc,ierc,kII
      logical :: cpl,chem
      integer :: iV
      type(face_C_input) :: fin
      type(face_C_output) :: fout
      integer, dimension(6) :: rolev
      real(WP), dimension(6) :: Hv,mst
      real(WP) :: sHv,sHvY,sHvh,Srv,UC,M0,mv0,AI0
      real(WP), dimension(:), allocatable :: hk
      integer, dimension(3) :: dlo,dhi,ic,cn
      integer, dimension(3,6) :: nbc
      integer, dimension(2,6) :: role
      logical, dimension(3) :: per,act
      logical, dimension(6) :: nbE
      real(WP) :: dx,Q,vol,Tj,Hh,Gh,HI,x,VFc,Pj,Kc,Tlm,Tgm,dUT,E0
      real(WP), dimension(3) :: xlo
      real(WP), dimension(4) :: st
      real(WP), dimension(2) :: C,T,a,b,sH,sHT,dEI,Tn,Ab,bt,Srec,TB,sI,sIT,Tc,TII
      real(WP), dimension(2,6) :: Hf,Gf
      real(WP) :: bcl
      real(WP), dimension(:), allocatable :: y,qc
      class(relax_igmix_max_ent_finite), pointer :: rlx
      type(amrex_multifab) :: Wk,Tp,dE,CQ,Pr
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPLIC,pCL,pCG,pTL,pTG,pRHOL,pRHOG,pDiffL,pDiffG,pYg,pQ,pRT,pWk,pTp,pdE,pHQ,pCQ,pCurv,pU,pV,pW,pRA,pRhoD,pPG,pPr
      ! Finest level only, as get_heat_rate
      lvl=fs%amr%maxlvl
      dx=fs%amr%dx(lvl)
      dlo=fs%amr%geom(lvl)%domain%lo; dhi=fs%amr%geom(lvl)%domain%hi
      per=[fs%amr%xper,fs%amr%yper,fs%amr%zper]
      act=[fs%amr%nx,fs%amr%ny,fs%amr%nz].gt.1
      dim=count(act)
      xlo=[fs%amr%xlo,fs%amr%ylo,fs%amr%zlo]
      vol=fs%amr%cell_vol(lvl)
      nsg=fs%gas%ns
      if (dim.lt.2) call die('[apply_heat_step] requires a 2D or 3D grid')
      if ((act(2).and.abs(fs%amr%dy(lvl)-dx).gt.1.0e-12_WP*dx).or.(act(3).and.abs(fs%amr%dz(lvl)-dx).gt.1.0e-12_WP*dx)) call die('[apply_heat_step] requires cubic cells')
      if (fs%liq%ns.ne.1) call die('[apply_heat_step] requires a single-species liquid')
      allocate(y(nsg))
      cpl=.false.
      if (present(coupled)) cpl=coupled
      chem=present(rates)
      if (chem.and..not.cpl) call die('[apply_heat_step] the mass step requires coupled')
      if (chem.and.nsg.ne.2) call die('[apply_heat_step] the mass step requires a gas of vapor and air')
      nqc=fs%nQ+3
      nullify(rlx)
      if (cpl) then
         allocate(qc(nqc))
         select type (r=>fs%relax)
         class is (relax_igmix_max_ent_finite)
            rlx=>r
         class default
            call die('[apply_heat_step] coupled requires a relax_igmix_max_ent_finite relaxation model')
         end select
      end if
      ! Vapor partial density in the layout of the solver
      iV=0
      if (chem) then
         if (rlx%indV.ne.1) call die('[apply_heat_step] the mass step requires the vapor as first gas species')
         call rlx%require_unclamped()
         iV=fs%Yg_lo
         allocate(hk(nsg))
      end if
      call fs%amr%mfab_build(lvl=lvl,mfab=Wk,ncomp=merge(14,merge(10,8,cpl),chem),nover=1)
      ! End state of the interfacial cells seen by their neighbours: T_k weighted by the open fraction of the faces, the fractions, and with
      ! the mass step the open fraction of the vapor faces, the weighted Y_v and h^B
      ! Last two columns: T_k that the faces between interfacial cells see (eq. ii_dQ)
      call fs%amr%mfab_build(lvl=lvl,mfab=Tp,ncomp=merge(9,merge(6,4,cpl),chem),nover=1)
      kII=merge(7,4,chem)
      call fs%amr%mfab_build(lvl=lvl,mfab=dE,ncomp=merge(4,3,chem),nover=0)
      call Wk%setval(0.0_WP); call Tp%setval(0.0_WP); call dE%setval(0.0_WP)
      if (cpl) then
         ! Stored end state of the interfacial cells (VF, qc, kinetic energy, updated flag)
         call fs%amr%mfab_build(lvl=lvl,mfab=CQ,ncomp=nqc+3,nover=0)
         call CQ%setval(0.0_WP)
         ! End T_l, T_g (and Y_v) of the interfacial cells with their interfacial-interfacial faces closed, and the receiver factor of the vapor
         call fs%amr%mfab_build(lvl=lvl,mfab=Pr,ncomp=merge(4,2,chem),nover=1)
         call Pr%setval(0.0_WP)
      end if
      st=0.0_WP; mst=0.0_WP
      ! Phase heat capacities, conductivities and temperatures of the valid cells, with ghosts from the neighbouring boxes
      cell_state: block
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi)
            pTL=>fs%TL%mf(lvl)%dataptr(mfi); pTG=>fs%TG%mf(lvl)%dataptr(mfi)
            pRHOL=>fs%RHOL%mf(lvl)%dataptr(mfi); pRHOG=>fs%RHOG%mf(lvl)%dataptr(mfi)
            pDiffL=>fs%diffL%mf(lvl)%dataptr(mfi); pDiffG=>fs%diffG%mf(lvl)%dataptr(mfi)
            if (nsg.gt.1) pYg=>fs%Yg%mf(lvl)%dataptr(mfi)
            pWk=>Wk%dataptr(mfi)
            if (chem) then; pRhoD=>fs%rhoDG%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi); end if
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (pVF(i,j,k,1).gt.0.0_WP.and.pRHOL(i,j,k,1).gt.0.0_WP.and.pTL(i,j,k,1).gt.0.0_WP) then
                  pWk(i,j,k,1)=pVF(i,j,k,1)*pRHOL(i,j,k,1)*fs%liq%get_cv_from_rho_T(rho=pRHOL(i,j,k,1),T=pTL(i,j,k,1),y=[1.0_WP])
               end if
               if (pVF(i,j,k,1).lt.1.0_WP.and.pRHOG(i,j,k,1).gt.0.0_WP.and.pTG(i,j,k,1).gt.0.0_WP) then
                  y(nsg)=1.0_WP
                  if (nsg.gt.1) then
                     y(1:nsg-1)=pYg(i,j,k,1:nsg-1)
                     y(nsg)=max(0.0_WP,1.0_WP-sum(y(1:nsg-1)))
                  end if
                  pWk(i,j,k,2)=(1.0_WP-pVF(i,j,k,1))*pRHOG(i,j,k,1)*fs%gas%get_cv_from_rho_T(rho=pRHOG(i,j,k,1),T=pTG(i,j,k,1),y=y)
               end if
               pWk(i,j,k,3)=pDiffL(i,j,k,1); pWk(i,j,k,4)=pDiffG(i,j,k,1)
               pWk(i,j,k,5)=pTL(i,j,k,1); pWk(i,j,k,6)=pTG(i,j,k,1)
               pWk(i,j,k,7:8)=1.0_WP
               ! Mass step: gas mass diffusivity, gas mass and vapor mass fraction, and the receiver factor of the vapor conductances
               if (chem.and.pWk(i,j,k,2).gt.0.0_WP.and.pQ(i,j,k,2).gt.0.0_WP) then
                  pWk(i,j,k,11)=pRhoD(i,j,k,1)
                  pWk(i,j,k,12)=pQ(i,j,k,2)
                  pWk(i,j,k,13)=max(0.0_WP,min(pQ(i,j,k,iV)/pQ(i,j,k,2),1.0_WP))
               end if
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call Wk%fill_boundary(fs%amr%geom(lvl))
      end block cell_state
      ! Lower bound of the receiver weight of each interfacial cell, from the faces it owns and its exchange
      weights: block
         if (cpl) exit weights
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pWk=>Wk%dataptr(mfi); pRT=>R_T%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (.not.interfacial(i,j,k)) cycle
               ic=[i,j,k]
               C=pWk(i,j,k,1:2)
               if (max(C(1),C(2)).le.0.0_WP) cycle
               call gather_faces(ic,C)
               Ab=C
               do m=1,nf
                  do kk=1,2
                     if (role(kk,m).eq.1.or.role(kk,m).eq.3) Ab(kk)=Ab(kk)+Hf(kk,m)
                  end do
               end do
               HI=pRT(i,j,k,1)*dt
               do kk=1,2
                  kp=3-kk
                  if (C(kk).le.0.0_WP) then
                     bt(kk)=0.0_WP
                  else if (C(kp).le.0.0_WP.or.HI.le.0.0_WP) then
                     bt(kk)=C(kk)/Ab(kk)
                  else
                     x=1.0_WP/HI+1.0_WP/Ab(kp)
                     bt(kk)=C(kk)*x/(Ab(kk)*x+1.0_WP)
                  end if
               end do
               pWk(i,j,k,7:8)=bt
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call Wk%fill_boundary(fs%amr%geom(lvl))
      end block weights
      ! Coupled: receiver weight beta_cl of each interfacial cell (eq. ii_betacl, from its own uncapped faces) and the
      ! sum of the uncapped conductances it receives, columns 7:8 and 9:10
      weights_coupled: block
         if (.not.cpl) exit weights_coupled
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pWk=>Wk%dataptr(mfi); pRT=>R_T%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi); pCurv=>fs%curv%dataptr(mfi)
            pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            if (chem) pRA=>rates%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (.not.interfacial(i,j,k)) cycle
               ic=[i,j,k]
               C=pWk(i,j,k,1:2)
               if (max(C(1),C(2)).le.0.0_WP) cycle
               call gather_faces(ic,C)
               sH=0.0_WP; Srec=0.0_WP; sI=0.0_WP
               do m=1,nf
                  do kk=1,2
                     if (role(kk,m).eq.1) sI(kk)=sI(kk)+Hf(kk,m)
                     if (role(kk,m).eq.3) sH(kk)=sH(kk)+Hf(kk,m)
                     if (role(kk,m).eq.2) Srec(kk)=Srec(kk)+Hf(kk,m)
                  end do
               end do
               call cell_qc(i,j,k,VFc,qc,Pj,Kc)
               call rlx%coupled_face_beta_closed(VF=VFc,Q=qc,Pjump=Pj,rT=pRT(i,j,k,1),rBl=sH(1)/dt,rBg=sH(2)/dt,rI=sI/dt,dt=dt,bcl=bcl,ierr=ierc)
               if (ierc.ne.0) bcl=0.0_WP
               pWk(i,j,k,7:8)=max(bcl,0.0_WP)
               pWk(i,j,k,9:10)=Srec
               ! Receiver factor of the vapor conductances (eqs. vf_Hrec, vfc_reccap), from the uncapped conductances the cell owns
               if (chem) then
                  sHv=0.0_WP; Srv=0.0_WP
                  do m=1,nf
                     if (rolev(m).eq.1.or.rolev(m).eq.3) sHv=sHv+Hv(m)
                     if (rolev(m).eq.2) Srv=Srv+Hv(m)
                  end do
                  if (Srv.gt.0.0_WP) then
                     if (rlx%plane_nonlinear) then
                        ! Nonlinear plane: the force at zero flux is that of the plane solve
                        call rlx%get_plane_A0(VF=VFc,Q=qc,Pjump=Pj,Ul=pRA(i,j,k,1),Ug=pRA(i,j,k,2),ierr=ierc,AI0=AI0)
                        if (ierc.eq.0) call rlx%face_rec_cap_C(VF=VFc,Q=qc,Pjump=Pj,AUl=pRA(i,j,k,4)*pRA(i,j,k,1),AUg=pRA(i,j,k,4)*pRA(i,j,k,2),rBv=sHv/dt,dt=dt,HFrec=Srv,Hrec=UC,ierr=ierc,FCplane=AI0)
                     else
                        call rlx%face_rec_cap_C(VF=VFc,Q=qc,Pjump=Pj,AUl=pRA(i,j,k,4)*pRA(i,j,k,1),AUg=pRA(i,j,k,4)*pRA(i,j,k,2),rBv=sHv/dt,dt=dt,HFrec=Srv,Hrec=UC,ierr=ierc)
                     end if
                     if (ierc.eq.0) pWk(i,j,k,14)=UC/Srv
                  end if
               end if
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call Wk%fill_boundary(fs%amr%geom(lvl))
      end block weights_coupled
      ! Closed step of the interfacial cells (eq. ii_closed): their own step without the faces to interfacial neighbours, on a copy of the state
      closed_II: block
         if (.not.cpl) exit closed_II
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pWk=>Wk%dataptr(mfi); pPr=>Pr%dataptr(mfi); pTp=>Tp%dataptr(mfi); pRT=>R_T%mf(lvl)%dataptr(mfi)
            pQ=>fs%Q%mf(lvl)%dataptr(mfi); pCurv=>fs%curv%dataptr(mfi)
            pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            if (chem) then; pRA=>rates%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi); end if
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               pPr(i,j,k,1:2)=pWk(i,j,k,5:6)
               if (chem) pPr(i,j,k,3:4)=pWk(i,j,k,13:14)
               if (.not.interfacial(i,j,k)) cycle
               ic=[i,j,k]
               C=pWk(i,j,k,1:2); T=pWk(i,j,k,5:6)
               if (max(C(1),C(2)).le.0.0_WP) cycle
               call gather_faces(ic,C)
               ! Without interfacial neighbours nobody reads the closed state
               if (.not.any(nbE(1:nf))) cycle
               sH=0.0_WP; sHT=0.0_WP; TB=T
               do m=1,nf
                  do kk=1,2
                     if (role(kk,m).ne.3) cycle
                     sH(kk)=sH(kk)+Hf(kk,m); sHT(kk)=sHT(kk)+Hf(kk,m)*pWk(nbc(1,m),nbc(2,m),nbc(3,m),4+kk)
                  end do
               end do
               where (sH.gt.0.0_WP) TB=sHT/sH
               call cell_qc(i,j,k,VFc,qc,Pj,Kc)
               if (chem) then
                  call mass_cell_step(i,j,k,closed=.true.)
               else
                  call rlx%coupled_face_closed(VF=VFc,Q=qc,Pjump=Pj,rT=pRT(i,j,k,1),rBl=sH(1)/dt,rBg=sH(2)/dt,TBl=TB(1),TBg=TB(2),dt=dt,Tc=Tc,ierr=ierc)
                  if (ierc.eq.0) pPr(i,j,k,1:2)=Tc
               end if
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call Pr%fill_boundary(fs%amr%geom(lvl))
      end block closed_II
      ! Pass 1: interfacial cells, conduction implicit through the faces to pure cells, then the exchange
      ! Step A: interfacial cells, owned faces implicit (neighbour at its start temperature), then the exchange
      ! Coupled: interfacial neighbours enter with their closed end state, pure ones with their start state
      pass_interfacial: block
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pWk=>Wk%dataptr(mfi); pTp=>Tp%dataptr(mfi); pdE=>dE%dataptr(mfi); pRT=>R_T%mf(lvl)%dataptr(mfi)
            if (present(heat)) pHQ=>heat%mf(lvl)%dataptr(mfi)
            if (cpl) then
               pPr=>Pr%dataptr(mfi)
               pQ=>fs%Q%mf(lvl)%dataptr(mfi); pCurv=>fs%curv%dataptr(mfi); pCQ=>CQ%dataptr(mfi)
               pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            end if
            if (chem) then; pRA=>rates%mf(lvl)%dataptr(mfi); pPG=>fs%PG%mf(lvl)%dataptr(mfi); end if
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (present(heat)) pHQ(i,j,k,1)=0.0_WP
               pTp(i,j,k,1:2)=pWk(i,j,k,5:6)
               pTp(i,j,k,3:4)=1.0_WP
               if (.not.interfacial(i,j,k)) cycle
               st(1)=st(1)+1.0_WP
               ic=[i,j,k]
               C=pWk(i,j,k,1:2); T=pWk(i,j,k,5:6)
               if (max(C(1),C(2)).le.0.0_WP) cycle
               ! Faces of the cell: conductance, and sums for the implicit terms
               ! Owned faces: conductance, and sums for the implicit terms
               call gather_faces(ic,C)
               if (cpl) pTp(i,j,k,kII+1:kII+2)=pPr(i,j,k,1:2)
               sH=0.0_WP; sHT=0.0_WP; sI=0.0_WP; sIT=0.0_WP
               do m=1,nf
                  do kk=1,2
                     if (role(kk,m).ne.1.and.role(kk,m).ne.3) cycle
                     Gh=Hf(kk,m)
                     if (role(kk,m).eq.1) then
                        if (cpl) then
                           Gh=Hf(kk,m)*rec_cap(nbc(:,m),kk)
                        else
                           Gh=min(Hf(kk,m),pWk(nbc(1,m),nbc(2,m),nbc(3,m),6+kk)*pWk(nbc(1,m),nbc(2,m),nbc(3,m),kk)/(2.0_WP*real(dim,WP)))
                        end if
                     end if
                     Gf(kk,m)=Gh
                     Tj=pWk(nbc(1,m),nbc(2,m),nbc(3,m),4+kk)
                     if (cpl.and.role(kk,m).eq.1) then
                        Tj=pPr(nbc(1,m),nbc(2,m),nbc(3,m),kk)
                        if (.not.chem) then
                           sI(kk)=sI(kk)+Gh; sIT(kk)=sIT(kk)+Gh*(Tj-pPr(i,j,k,kk))
                           cycle
                        end if
                     end if
                     sH(kk)=sH(kk)+Gh; sHT(kk)=sHT(kk)+Gh*Tj
                  end do
               end do
               ! Coupled: the exchange and the owned faces inside the cell step; on failure the start state and the explicit face heats
               if (cpl) then
                  TB=T
                  do kk=1,2
                     if (sH(kk).gt.0.0_WP) TB(kk)=sHT(kk)/sH(kk)
                  end do
                  call cell_qc(i,j,k,VFc,qc,Pj,Kc)
                  if (chem) then
                     call mass_cell_step(i,j,k,closed=.false.)
                     TII=[Tlm,Tgm]
                  else
                     where (sI.gt.0.0_WP) sIT=sIT/sI
                     call rlx%coupled_face_step(VF=VFc,Q=qc,Pjump=Pj,rT=pRT(i,j,k,1),rBl=sH(1)/dt,rBg=sH(2)/dt,TBl=TB(1),TBg=TB(2),dt=dt,Tlm=Tlm,Tgm=Tgm,dUT=dUT,ierr=ierc,rI=sI/dt,gI=sIT,TI=TII)
                  end if
                  if (ierc.eq.0) then
                     pTp(i,j,k,1:2)=[Tlm,Tgm]
                     pTp(i,j,k,kII+1:kII+2)=TII
                     pdE(i,j,k,1:2)=0.0_WP
                     pdE(i,j,k,3)=dUT
                     st(2)=st(2)+dUT*vol
                     pCQ(i,j,k,1)=VFc; pCQ(i,j,k,2:nqc+1)=qc; pCQ(i,j,k,nqc+2)=Kc; pCQ(i,j,k,nqc+3)=1.0_WP
                  else
                     dEI=0.0_WP
                     do m=1,nf
                        do kk=1,2
                           if (role(kk,m).eq.3) dEI(kk)=dEI(kk)+Gf(kk,m)*(pWk(nbc(1,m),nbc(2,m),nbc(3,m),4+kk)-T(kk))
                           if (role(kk,m).eq.1) dEI(kk)=dEI(kk)+Gf(kk,m)*(pPr(nbc(1,m),nbc(2,m),nbc(3,m),kk)-pPr(i,j,k,kk))
                        end do
                     end do
                     pdE(i,j,k,1:2)=dEI
                     print '(a,2es13.5,a,2es13.5,a,2es13.5,a,2es13.5,a,2es13.5)','  FALLBACK dEI',dEI,' C',C,' sH',sH,' T start',T,' T explicit',T+dEI/max(C,tiny(1.0_WP))
                     pdE(i,j,k,3)=0.0_WP
                     st(4)=st(4)+1.0_WP
                  end if
                  cycle
               end if
               ! Heat capacities with the implicit face terms and the right-hand sides; exchange in closed form
               Q=0.0_WP; Tn=T
               do kk=1,2
                  a(kk)=C(kk)+sH(kk)
                  b(kk)=C(kk)*T(kk)+sHT(kk)
               end do
               if (C(1).gt.0.0_WP.and.C(2).gt.0.0_WP) Q=lr_exchange(a(1),a(2),b(1)/a(1),b(2)/a(2),pRT(i,j,k,1)*dt)
               if (C(1).gt.0.0_WP) Tn(1)=(b(1)-Q)/a(1)
               if (C(2).gt.0.0_WP) Tn(2)=(b(2)+Q)/a(2)
               pTp(i,j,k,1:2)=Tn
               ! Energy changes: the face to pure cells with the solved temperature, and the exchange
               ! Energy changes: the owned faces with the solved temperature, and the exchange
               dEI=0.0_WP
               do m=1,nf
                  do kk=1,2
                     if (role(kk,m).ne.1.and.role(kk,m).ne.3) cycle
                     dEI(kk)=dEI(kk)+Gf(kk,m)*(pWk(nbc(1,m),nbc(2,m),nbc(3,m),4+kk)-Tn(kk))
                  end do
               end do
               pdE(i,j,k,1)=dEI(1)-Q
               pdE(i,j,k,2)=dEI(2)+Q
               pdE(i,j,k,3)=Q
               st(2)=st(2)+Q*vol
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
         call Tp%fill_boundary(fs%amr%geom(lvl))
      end block pass_interfacial
      ! Step B: receivers of interfacial faces add the heat computed with the owner temperature of step A
      receive_II: block
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pWk=>Wk%dataptr(mfi); pTp=>Tp%dataptr(mfi); pdE=>dE%dataptr(mfi)
            if (cpl) pPr=>Pr%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (.not.interfacial(i,j,k)) cycle
               ic=[i,j,k]
               C=pWk(i,j,k,1:2)
               if (max(C(1),C(2)).le.0.0_WP) cycle
               call gather_faces(ic,C)
               do m=1,nf
                  do kk=1,2
                     if (role(kk,m).ne.2) cycle
                     if (cpl) then
                        Gh=Hf(kk,m)*rec_cap(ic,kk)
                        pdE(i,j,k,kk)=pdE(i,j,k,kk)+Gh*(pTp(nbc(1,m),nbc(2,m),nbc(3,m),kII+kk)-pTp(nbc(1,m),nbc(2,m),nbc(3,m),2+kk)*pPr(i,j,k,kk))
                        cycle
                     else
                        Gh=min(Hf(kk,m),pWk(i,j,k,6+kk)*C(kk)/(2.0_WP*real(dim,WP)))
                     end if
                     pdE(i,j,k,kk)=pdE(i,j,k,kk)+Gh*(pTp(nbc(1,m),nbc(2,m),nbc(3,m),kk)-pTp(nbc(1,m),nbc(2,m),nbc(3,m),2+kk)*pWk(i,j,k,4+kk))
                  end do
                  if (chem) then
                     if (rolev(m).eq.2) call take_vapor(nbc(:,m),ic,Hv(m)*pPr(i,j,k,4),pPr(i,j,k,3))
                  end if
               end do
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end block receive_II
      ! Pass 2: pure cells give the flux to their interfacial neighbours with the identical expression
      pass_pure: block
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pPLIC=>fs%PLIC%dataptr(mfi); pCL=>fs%CL%dataptr(mfi); pCG=>fs%CG%dataptr(mfi)
            pWk=>Wk%dataptr(mfi); pTp=>Tp%dataptr(mfi); pdE=>dE%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (.not.interfacial(i,j,k)) then
                  ic=[i,j,k]
                  do d=1,3
                     if (.not.act(d)) cycle
                     do s=-1,1,2
                        cn=ic; cn(d)=ic(d)+s
                        if (.not.per(d).and.(cn(d).lt.dlo(d).or.cn(d).gt.dhi(d))) cycle
                        if (.not.interfacial(cn(1),cn(2),cn(3))) cycle
                        do kk=1,2
                           Hh=face_H(cn,ic,d,kk,.false.)
                           if (Hh.gt.0.0_WP) pdE(i,j,k,kk)=pdE(i,j,k,kk)-Hh*(pTp(cn(1),cn(2),cn(3),2+kk)*pWk(i,j,k,4+kk)-pTp(cn(1),cn(2),cn(3),kk))
                        end do
                        if (chem) then
                           Hh=face_H(cn,ic,d,3,.false.)
                           if (Hh.gt.0.0_WP) call take_vapor(cn,ic,Hh,pWk(i,j,k,13))
                        end if
                     end do
                  end do
               end if
               ! Coupled interfacial cells are written back after the pass, with the classification of the start state held
               if (cpl.and.interfacial(i,j,k)) cycle
               ! Energy transfers of the phases, and the conservation residual
               pQ(i,j,k,3)=pQ(i,j,k,3)+pdE(i,j,k,1)
               pQ(i,j,k,4)=pQ(i,j,k,4)+pdE(i,j,k,2)
               st(3)=st(3)+(pdE(i,j,k,1)+pdE(i,j,k,2))*vol
               if (chem) then
                  pQ(i,j,k,iV)=pQ(i,j,k,iV)+pdE(i,j,k,4)
                  mst(6)=mst(6)+pdE(i,j,k,4)*vol
               end if
            end do; end do; end do
            if (present(heat)) then
               pHQ=>heat%mf(lvl)%dataptr(mfi)
               do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                  pHQ(i,j,k,1)=pdE(i,j,k,3)
               end do; end do; end do
            end if
         end do
         call fs%amr%mfiter_destroy(mfi)
      end block pass_pure
      ! Coupled: interfacial cells take the stored end state (tex: cf_cl_update) and the heats received through their faces
      write_back: block
         if (.not.cpl) exit write_back
         call fs%amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            pVF=>fs%VF%mf(lvl)%dataptr(mfi); pQ=>fs%Q%mf(lvl)%dataptr(mfi); pdE=>dE%dataptr(mfi); pCQ=>CQ%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               if (.not.interfacial(i,j,k)) cycle
               E0=pQ(i,j,k,3)+pQ(i,j,k,4)
               if (chem) then; M0=pQ(i,j,k,1)+pQ(i,j,k,2); mv0=pQ(i,j,k,iV); end if
               if (pCQ(i,j,k,nqc+3).gt.0.0_WP) then
                  ! The layout of apply_relax_splitremix: masses and species, the kinetic energy to the phases by their new mass shares
                  qc=pCQ(i,j,k,2:nqc+1)
                  pVF(i,j,k,1)=pCQ(i,j,k,1)
                  pQ(i,j,k,1:2)=qc(1:2)
                  pQ(i,j,k,5:fs%nQ)=qc(8:)
                  pQ(i,j,k,3:4)=qc(3:4)+max(qc(1:2),0.0_WP)/max(sum(max(qc(1:2),0.0_WP)),fs%rho_floor)*pCQ(i,j,k,nqc+2)
               end if
               if (chem) then
                  ! The heat received by a phase that vanished in the step goes to the phase left
                  if (pVF(i,j,k,1).le.0.0_WP) pdE(i,j,k,1:2)=[0.0_WP,pdE(i,j,k,1)+pdE(i,j,k,2)]
                  if (pVF(i,j,k,1).ge.1.0_WP) pdE(i,j,k,1:2)=[pdE(i,j,k,1)+pdE(i,j,k,2),0.0_WP]
                  pQ(i,j,k,iV)=pQ(i,j,k,iV)+pdE(i,j,k,4)
                  mst(5)=mst(5)+(pQ(i,j,k,1)+pQ(i,j,k,2)-M0)*vol
                  mst(6)=mst(6)+(pQ(i,j,k,iV)-mv0)*vol
               end if
               pQ(i,j,k,3)=pQ(i,j,k,3)+pdE(i,j,k,1)
               pQ(i,j,k,4)=pQ(i,j,k,4)+pdE(i,j,k,2)
               st(3)=st(3)+(pQ(i,j,k,3)+pQ(i,j,k,4)-E0)*vol
            end do; end do; end do
         end do
         call fs%amr%mfiter_destroy(mfi)
      end block write_back
      call MPI_ALLREDUCE(MPI_IN_PLACE,st,4,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
      if (present(stats)) stats=st
      if (chem) then
         ! Vapor gained by all cells less the liquid evaporated
         mst(6)=mst(6)-mst(1)
         call MPI_ALLREDUCE(MPI_IN_PLACE,mst,6,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
      end if
      if (present(mstats)) mstats=mst
      call amrex_multifab_destroy(Wk); call amrex_multifab_destroy(Tp); call amrex_multifab_destroy(dE)
      ! Restrict and fill, as the relaxation
      if (cpl) then
         call amrex_multifab_destroy(CQ); call amrex_multifab_destroy(Pr)
         call fs%VF%average_down(); call fs%fill(lvl=fs%amr%maxlvl,time=time)
      end if
      call fs%restrict_Q(time)

   contains

      !> Receiver cap of phase kk of the interfacial cell cr (tex: cf_Hrec with beta_cl of eq. ii_betacl): the received conductances scale by min(1,beta_cl*C/sum)
      real(WP) function rec_cap(cr,kk)
         integer, dimension(3), intent(in) :: cr
         integer, intent(in) :: kk
         rec_cap=1.0_WP
         if (pWk(cr(1),cr(2),cr(3),8+kk).gt.0.0_WP) rec_cap=min(1.0_WP,pWk(cr(1),cr(2),cr(3),6+kk)*pWk(cr(1),cr(2),cr(3),kk)/pWk(cr(1),cr(2),cr(3),8+kk))
      end function rec_cap

      !> Coupled step with C on of cell (i,j,k) at (VFc,qc,Pj), its heat faces gathered in sH,TB: sums of the vapor faces (eqs. vf_rate, vf_hB), Upsilon_C at the
      !> start state, and the step; sets ierc,Tlm,Tgm,dUT and what the neighbours need. On failure the vapor faces stay closed
      !> closed: only the faces to pure cells; the end state and the receiver factor of the vapor (eq. ii_reccap) go to Pr
      subroutine mass_cell_step(i,j,k,closed)
         integer, intent(in) :: i,j,k
         logical, intent(in) :: closed
         integer :: m
         real(WP) :: H,Yf,sHh,sHvB,mg0,Hmax,VFsv
         real(WP), dimension(size(qc)) :: qsv
         sHv=0.0_WP; sHvY=0.0_WP; sHvh=0.0_WP; Srv=0.0_WP; sHh=0.0_WP; sHvB=0.0_WP
         do m=1,nf
            select case (rolev(m))
            case (1); H=Hv(m)*pPr(nbc(1,m),nbc(2,m),nbc(3,m),4); Yf=pPr(nbc(1,m),nbc(2,m),nbc(3,m),3)
            case (3); H=Hv(m); Yf=pWk(nbc(1,m),nbc(2,m),nbc(3,m),13)
            case (2); Srv=Srv+Hv(m); cycle
            case default; cycle
            end select
            sHvB=sHvB+Hv(m)
            if (closed.and.rolev(m).eq.1) cycle
            sHv=sHv+H; sHvY=sHvY+H*Yf
            ! h^B from the faces to pure cells if there are any, the same with the interfacial faces open and closed
            if (rolev(m).eq.1.and.any(rolev(1:nf).eq.3)) cycle
            call fs%gas%get_hk_from_p_T(p=pPG(i,j,k,1),T=0.5_WP*(pWk(i,j,k,6)+pWk(nbc(1,m),nbc(2,m),nbc(3,m),6)),y=[Yf,1.0_WP-Yf],hk=hk)
            sHh=sHh+H; sHvh=sHvh+H*(hk(1)-hk(2))
         end do
         fin=face_C_input()
         fin%rBl=sH(1)/dt; fin%rBg=sH(2)/dt; fin%rBv=sHv/dt
         fin%TBl=TB(1); fin%TBg=TB(2)
         if (sHv.gt.0.0_WP) then
            fin%YvB=min(sHvY/sHv,1.0_WP)
            fin%hB=sHvh/sHh
         end if
         if (.not.closed) then
            fin%Hrec=Srv*pPr(i,j,k,4)
            fin%Yrec=pPr(i,j,k,3)
         end if
         pTp(i,j,k,5:7)=0.0_WP
         if (rlx%plane_nonlinear) then
            ! Nonlinear plane at the end state: interface area and vapor conductance of the plane, no rate matrix
            fin%plane=.true.; fin%A=pRA(i,j,k,4); fin%kap=pRA(i,j,k,3)
         else
            call rlx%get_UpsilonC(VF=VFc,Q=qc,Pjump=Pj,Ul=pRA(i,j,k,1),Ug=pRA(i,j,k,2),kap=pRA(i,j,k,3),UC=UC,ierr=ierc)
            if (ierc.ne.0) return
            fin%AUC=pRA(i,j,k,4)*UC
         end if
         fin%AUl=pRA(i,j,k,4)*pRA(i,j,k,1); fin%AUg=pRA(i,j,k,4)*pRA(i,j,k,2)
         VFsv=VFc; qsv=qc
         call rlx%coupled_face_step_C(VF=VFc,Q=qc,Pjump=Pj,in=fin,dt=dt,out=fout,ierr=ierc)
         if (ierc.ne.0) then
            call tr_flag(i,j,k)
            print '(a,2i6,3i5,a,l2,a,i3)','HSFAIL step,it,cell',tstep,tit,i,j,k,' closed',closed,' ierc',ierc
            print '(a,20es24.16)','  VF,Q,Pj,dt',VFsv,qsv(1:4),qsv(8),Pj,dt
            print '(a,20es24.16)','  fin rBl,rBg,rBv,TBl,TBg,YvB,hB,Hrec,Yrec,AUl,AUg,A,kap,AUC',fin%rBl,fin%rBg,fin%rBv,fin%TBl,fin%TBg,fin%YvB,fin%hB,fin%Hrec,fin%Yrec,fin%AUl,fin%AUg,fin%A,fin%kap,fin%AUC
            trc=.true.
            call rlx%coupled_face_step_C(VF=VFsv,Q=qsv,Pjump=Pj,in=fin,dt=dt,out=fout,ierr=ierc)
            trc=.false.
            print '(a,6(3i5,l2,2i2,2es12.4,i3,es12.4,2es12.4))','  faces nb,I?,role l g,H l g,rolev,Hv,T nb',(nbc(:,m),nbE(m),role(:,m),Hf(:,m),rolev(m),Hv(m),pWk(nbc(1,m),nbc(2,m),nbc(3,m),5:6),m=1,nf)
            return
         end if
         if (closed) then
            where (fout%w.gt.0.0_WP) pPr(i,j,k,1:2)=fout%T/fout%w
            if (fout%w(2).gt.0.0_WP) pPr(i,j,k,3)=max(0.0_WP,min(fout%Yv/fout%w(2),1.0_WP))
            ! Eq. ii_reccap: sHv the faces to pure cells, sHvB with the owned faces before the caps of their receivers
            if (Srv.gt.0.0_WP) then
               mg0=pWk(i,j,k,12)
               Hmax=mg0+fout%dm+sHv
               if (fout%dm.gt.0.0_WP) Hmax=Hmax-fout%dm/pPr(i,j,k,3)
               pPr(i,j,k,4)=min(pWk(i,j,k,14),exp(-sHvB/mg0)*max(Hmax,0.0_WP)/Srv)
            end if
            return
         end if
         Tlm=fout%T(1); Tgm=fout%T(2); dUT=fout%dUT
         pTp(i,j,k,3:4)=fout%w
         pTp(i,j,k,5:7)=[fout%w(2),fout%Yv,fin%hB]
         mst(1)=mst(1)+fout%dm*vol
         if (fout%outcome.eq.FACE_C_EVAP) mst(2)=mst(2)+1.0_WP
         if (fout%outcome.eq.FACE_C_COND) mst(3)=mst(3)+1.0_WP
         if (fout%nheld.gt.0) mst(4)=mst(4)+1.0_WP
      end subroutine mass_cell_step

      !> Vapor that cell ci takes from the owner co through a face of conductance H (eq. vf_dm), with the opposite of air and the energy h^B of the owner
      subroutine take_vapor(co,ci,H,Yi)
         integer, dimension(3), intent(in) :: co,ci
         real(WP), intent(in) :: H,Yi
         real(WP) :: dm
         dm=H*(pTp(co(1),co(2),co(3),6)-pTp(co(1),co(2),co(3),5)*Yi)
         pdE(ci(1),ci(2),ci(3),4)=pdE(ci(1),ci(2),ci(3),4)+dm
         pdE(ci(1),ci(2),ci(3),2)=pdE(ci(1),ci(2),ci(3),2)+dm*pTp(co(1),co(2),co(3),7)
      end subroutine take_vapor

      !> State of cell (i,j,k) in the layout of the relaxation: kinetic energy removed from the phase energies, species at 8:, curvature jump
      subroutine cell_qc(i,j,k,VFc_,qc_,Pj_,Kc_)
         integer, intent(in) :: i,j,k
         real(WP), intent(out) :: VFc_,Pj_,Kc_
         real(WP), dimension(:), intent(out) :: qc_
         real(WP), dimension(2) :: mk
         mk=max(pQ(i,j,k,1:2),0.0_WP)
         Kc_=0.25_WP*(max(0.5_WP*sum(pQ(i-1:i,j,k,1:2)),fs%rho_floor)*pU(i,j,k,1)**2+max(0.5_WP*sum(pQ(i:i+1,j,k,1:2)),fs%rho_floor)*pU(i+1,j,k,1)**2 &
         &           +max(0.5_WP*sum(pQ(i,j-1:j,k,1:2)),fs%rho_floor)*pV(i,j,k,1)**2+max(0.5_WP*sum(pQ(i,j:j+1,k,1:2)),fs%rho_floor)*pV(i,j+1,k,1)**2 &
         &           +max(0.5_WP*sum(pQ(i,j,k-1:k,1:2)),fs%rho_floor)*pW(i,j,k,1)**2+max(0.5_WP*sum(pQ(i,j,k:k+1,1:2)),fs%rho_floor)*pW(i,j,k+1,1)**2)
         qc_=0.0_WP
         qc_(1:2)=pQ(i,j,k,1:2)
         qc_(3:4)=pQ(i,j,k,3:4)-mk/max(sum(mk),fs%rho_floor)*Kc_
         qc_(8:)=pQ(i,j,k,5:fs%nQ)
         VFc_=pVF(i,j,k,1)
         Pj_=fs%sigma*pCurv(i,j,k,1)
      end subroutine cell_qc

      !> Interfacial cell: volume fraction inside the VF band
      logical function interfacial(i,j,k)
         integer, intent(in) :: i,j,k
         interfacial=pVF(i,j,k,1).ge.VFlo.and.pVF(i,j,k,1).le.VFhi
      end function interfacial

      !> Faces of cell ic: neighbours, conductances and roles per phase (0 none, 1 owner of an interfacial face, 2 receiver, 3 interfacial-pure)
      subroutine gather_faces(ic,C)
         integer, dimension(3), intent(in) :: ic
         real(WP), dimension(2), intent(in) :: C
         integer :: d,s,kk
         integer, dimension(3) :: cq
         real(WP) :: Cr
         nf=0
         do d=1,3
            if (.not.act(d)) cycle
            do s=-1,1,2
               cq=ic; cq(d)=ic(d)+s
               if (.not.per(d).and.(cq(d).lt.dlo(d).or.cq(d).gt.dhi(d))) cycle
               nf=nf+1
               nbc(:,nf)=cq
               nbE(nf)=interfacial(cq(1),cq(2),cq(3))
               do kk=1,2
                  Hf(kk,nf)=0.0_WP; role(kk,nf)=0
                  if (C(kk).le.0.0_WP) cycle
                  if (nbE(nf)) then
                     if (s.gt.0) then; Hf(kk,nf)=face_H(ic,cq,d,kk,.true.); else; Hf(kk,nf)=face_H(cq,ic,d,kk,.true.); end if
                     if (Hf(kk,nf).le.0.0_WP) cycle
                     Cr=pWk(cq(1),cq(2),cq(3),kk)
                     if (C(kk).lt.Cr.or.(C(kk).eq.Cr.and.s.gt.0)) then; role(kk,nf)=1; else; role(kk,nf)=2; end if
                  else
                     Hf(kk,nf)=face_H(ic,cq,d,kk,.false.)
                     if (Hf(kk,nf).gt.0.0_WP) role(kk,nf)=3
                  end if
               end do
               ! Vapor faces: those of the gas, with the owners of its heat faces
               Hv(nf)=0.0_WP; rolev(nf)=0
               if (.not.chem.or.C(2).le.0.0_WP) cycle
               if (nbE(nf)) then
                  if (s.gt.0) then; Hv(nf)=face_H(ic,cq,d,3,.true.); else; Hv(nf)=face_H(cq,ic,d,3,.true.); end if
                  if (Hv(nf).le.0.0_WP) cycle
                  Cr=pWk(cq(1),cq(2),cq(3),2)
                  rolev(nf)=2
                  if (C(2).lt.Cr.or.(C(2).eq.Cr.and.s.gt.0)) rolev(nf)=1
               else
                  Hv(nf)=face_H(ic,cq,d,3,.false.)
                  if (Hv(nf).gt.0.0_WP) rolev(nf)=3
               end if
            end do
         end do
      end subroutine gather_faces

      !> Liquid fraction of the face of cell c toward direction s*e, from the plane of c
      real(WP) function wet_liq(c,e,s)
         integer, dimension(3), intent(in) :: c
         integer, intent(in) :: e,s
         integer :: t1,t2
         real(WP), dimension(3) :: x0,nrm
         real(WP) :: g1,g2
         nrm=pPLIC(c(1),c(2),c(3),1:3)
         x0=xlo+(real(c,WP)+0.5_WP)*dx
         x0(e)=xlo(e)+(real(c(e),WP)+merge(1.0_WP,0.0_WP,s.gt.0))*dx
         t1=mod(e,3)+1; t2=mod(e+1,3)+1
         x0(t1)=x0(t1)-0.5_WP*dx; x0(t2)=x0(t2)-0.5_WP*dx
         g1=0.0_WP; g2=0.0_WP
         if (act(t1)) g1=nrm(t1)*dx
         if (act(t2)) g2=nrm(t2)*dx
         wet_liq=lr_face_frac(dot_product(nrm,x0)-pPLIC(c(1),c(2),c(3),4),g1,g2)
      end function wet_liq

      !> Face conductance of phase kk between cells ca,cb (cb=ca+-e): both cells interfacial (lower first) or ca interfacial and cb pure
      !> kk=3: vapor through the gas (eq. vf_HF), with rho_g*D_v and the gas mass in place of the conductivity and the heat capacity
      real(WP) function face_H(ca,cb,e,kk,bothI)
         integer, dimension(3), intent(in) :: ca,cb
         integer, intent(in) :: e,kk
         logical, intent(in) :: bothI
         integer :: sg,kc,cc
         real(WP) :: wa,wb,w,dd,kf,Ca_,Cb_
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pG
         integer, dimension(3) :: fm
         sg=cb(e)-ca(e)
         kc=2+kk; cc=kk
         if (kk.eq.3) then; kc=11; cc=12; end if
         wa=wet_liq(ca,e,sg); wb=wet_liq(cb,e,-sg)
         if (kk.eq.1) then
            w=min(wa,wb)
            dd=abs(pCL(cb(1),cb(2),cb(3),e)-pCL(ca(1),ca(2),ca(3),e))
         else
            w=min(1.0_WP-wa,1.0_WP-wb)
            dd=abs(pCG(cb(1),cb(2),cb(3),e)-pCG(ca(1),ca(2),ca(3),e))
         end if
         dd=max(dd,1.0e-12_WP*dx)
         ! Gas faces with a profile conductance replace the inverse barycentre distance
         if (present(gface).and.kk.ge.2) then
            fm=ca; fm(e)=max(ca(e),cb(e))
            pG=>gface(e)%dataptr(mfi)
            if (pG(fm(1),fm(2),fm(3),kk-1).ge.0.0_WP) then
               if (pG(fm(1),fm(2),fm(3),kk-1).gt.0.0_WP) then
                  dd=1.0_WP/pG(fm(1),fm(2),fm(3),kk-1)
               else
                  w=0.0_WP
               end if
            end if
         end if
         kf=lr_kface(pWk(ca(1),ca(2),ca(3),kc),pWk(cb(1),cb(2),cb(3),kc))
         Ca_=pWk(ca(1),ca(2),ca(3),cc); Cb_=pWk(cb(1),cb(2),cb(3),cc)
         if (w.le.0.0_WP.or.Cb_.le.0.0_WP.or.Ca_.le.0.0_WP) then
            face_H=0.0_WP
         else if (bothI) then
            face_H=dt*kf*w/(dd*dx)
         else
            face_H=min(dt*kf*w/(dd*dx),Cb_/(2.0_WP*real(dim,WP)))
         end if
      end function face_H

   end subroutine apply_heat_step

end module interface_heat_rate
