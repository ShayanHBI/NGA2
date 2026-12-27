!> R5c: real interfacial cells of gas_over_liq_drop (cells extracted by extract_cells.py): receiver cap (CAP, eq. cf_Hrec) and no cap (NOCAP) in the coupled step with M.
!> Faces as apply_heat_step (gather_faces, face_H) with w=min(alpha_k,a,alpha_k,b) and dd=dx; step of sec_cf_step. Usage: test_cf_real5 <datadir>
program test_cf_real5
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use thermorelax_class,              only: RELAX_OK
   use cf_tools,                       only: cf_beta2,cf_metzler
   use cf_eos,                         only: liq,gas,rl,cf_setup_case,mkstate,cf_cell_coefs5,cf_cell_step_cl5,cellc,cfres
   implicit none
   integer, parameter :: NSN=7,NV=7,NF=3,DIM=3
   real(WP), parameter :: VFlo=1.0e-12_WP,VFhi=1.0_WP-1.0e-12_WP
   integer, parameter :: facs(NF)=[1,10,100]
   character(len=40), parameter :: tags(NSN)=[character(len=40) :: 'Re0_cpd10_res_000001','Re0_cpd10_res_000010','Re0_cpd10_res_000019','Re0_cpd10_res_000028', &
      'Re1000_cpd25_mod_000001','Re1000_cpd25_mod_000011','Re1000_cpd25_mod_000021']
   character(len=5), parameter :: mname(2)=['CAP  ','NOCAP']
   character(len=256) :: dir
   !> Per interfacial cell: coordinates, start state, M-state coefficients of the cell
   type :: cinfo
      integer  :: i,j,k,ier,orig
      real(WP) :: VF0,Q0(8),Pj,Rt,a,b,c,d,detS,S(3,3),Tf(2),Tstart(2)
      type(cellc) :: cc
   end type cinfo
   integer :: nx,ny,nz,i0,j0,k0,NXg,NYg,NZg,nI
   real(WP) :: hdr(64),dx,tsn,dt0,kk(2)
   real(WP), allocatable :: VF(:,:,:),PL(:,:,:),PG(:,:,:),TL(:,:,:),TG(:,:,:),RHOL(:,:,:),RHOG(:,:,:),RT(:,:,:),Yv(:,:,:),Cc(:,:,:,:)
   integer,  allocatable :: stt(:,:,:),idx(:,:,:)
   type(cinfo), allocatable :: cl(:)
   ! Results kept for the summary at dt factor 1 (snapshot, method)
   integer  :: sum_ev(NSN,2),sum_e5(NSN,2),sum_exn(NSN,2,3),sum_cells(NSN)
   real(WP) :: sum_exm(NSN,2,3)
   integer :: isn,f,m
   logical :: eos_done=.false.
   real(WP) :: eos_par(12)
   ! ierr events of the current run
   integer :: e5vf(NV),e5xl(-12:6),e5xg(-12:6),e5xt(-12:8),ncodes(0:9),norig(7),nevt

   if (command_argument_count().lt.1) stop 'usage: test_cf_real5 <datadir>'
   call get_command_argument(1,dir)
   sum_ev=0; sum_e5=0; sum_exn=0; sum_exm=0.0_WP; sum_cells=0
   print '(a)','##### R5c real interfacial cells of gas_over_liq_drop (finest level), CAP and NOCAP, dt factors 1, 10, 100'
   do isn=1,NSN
      call load(trim(dir)//'/cells_'//trim(tags(isn))//'.bin')
      call prepare(tags(isn))
      do f=1,NF
         do m=1,2
            call run(isn,facs(f),m,f.eq.1)
         end do
      end do
   end do
   call summary()

contains

   integer function vfbin(v)
      real(WP), intent(in) :: v
      if (v.lt.1.0e-9_WP) then; vfbin=1
      else if (v.lt.1.0e-6_WP) then; vfbin=2
      else if (v.lt.1.0e-3_WP) then; vfbin=3
      else if (v.lt.0.5_WP) then; vfbin=4
      else if (1.0_WP-v.ge.1.0e-3_WP) then; vfbin=5
      else if (1.0_WP-v.ge.1.0e-6_WP) then; vfbin=6
      else; vfbin=7
      end if
   end function vfbin

   !> Sparse decade histogram text: "decade:count" for nonzero bins
   function hist(h,lo) result(s)
      integer, intent(in) :: h(:),lo
      character(len=200) :: s
      character(len=24) :: t
      integer :: i
      s=''
      do i=1,size(h)
         if (h(i).eq.0) cycle
         write(t,'(i0,a,i0,a)') lo+i-1,':',h(i),' '
         s=trim(s)//' '//trim(t)
      end do
      if (len_trim(s).eq.0) s=' -'
   end function hist

   integer function dec(x,lo,hi)
      real(WP), intent(in) :: x
      integer,  intent(in) :: lo,hi
      dec=max(lo,min(hi,floor(log10(max(x,1.0e-300_WP)))))
   end function dec

   !> Read one extracted block (layout of extract_cells.py)
   subroutine load(fn)
      character(len=*), intent(in) :: fn
      integer :: u
      open(newunit=u,file=fn,access='stream',form='unformatted',status='old',action='read')
      read(u) nx,ny,nz,i0,j0,k0,NXg,NYg,NZg
      read(u) hdr
      if (allocated(VF)) deallocate(VF,PL,PG,TL,TG,RHOL,RHOG,RT,Yv,stt,idx,Cc)
      allocate(VF(nx,ny,nz),PL(nx,ny,nz),PG(nx,ny,nz),TL(nx,ny,nz),TG(nx,ny,nz),RHOL(nx,ny,nz),RHOG(nx,ny,nz),RT(nx,ny,nz),Yv(nx,ny,nz),stt(nx,ny,nz),idx(nx,ny,nz),Cc(2,nx,ny,nz))
      read(u) VF; read(u) PL; read(u) PG; read(u) TL; read(u) TG; read(u) RHOL; read(u) RHOG; read(u) RT; read(u) Yv; read(u) stt
      close(u)
      dx=hdr(1); tsn=hdr(2); dt0=hdr(3); kk=[hdr(5),hdr(4)]
   end subroutine load

   !> EOS of the case, phase heat capacities per unit volume, interfacial cells and their M-state coefficients
   subroutine prepare(tag)
      character(len=*), intent(in) :: tag
      integer :: i,j,k,n,nunc,da,db,dc,ii,jj,kkk,cnt(NV),nfail
      real(WP) :: Q(8),rl_err,rg_err,cdiff,y(2),KBl(4,4)
      ! The EOS parameters are those of the first snapshot (both cases use the same EOS; checked)
      if (.not.eos_done) then
         call cf_setup_case(gammaV=hdr(6),cvV=hdr(7),qV=hdr(8),qpV=hdr(9),gammaA=hdr(10),cvA=hdr(11),gammaL=hdr(12),pinfL=hdr(13),bL=hdr(14),cvL=hdr(15),qL=hdr(16),qpL=hdr(17))
         eos_par=hdr(6:17); eos_done=.true.
      else if (maxval(abs(hdr(6:17)-eos_par)).gt.0.0_WP) then
         stop 'EOS parameters differ between snapshots'
      end if
      Cc=0.0_WP; idx=0; nI=0
      do k=1,nz; do j=1,ny; do i=1,nx
         if (stt(i,j,k).ne.1) cycle
         if (VF(i,j,k).gt.0.0_WP.and.RHOL(i,j,k).gt.0.0_WP.and.TL(i,j,k).gt.0.0_WP) then
            Cc(1,i,j,k)=VF(i,j,k)*RHOL(i,j,k)*liq%get_cv_from_rho_T(rho=RHOL(i,j,k),T=TL(i,j,k),y=[1.0_WP])
         end if
         if (VF(i,j,k).lt.1.0_WP.and.RHOG(i,j,k).gt.0.0_WP.and.TG(i,j,k).gt.0.0_WP) then
            y=[Yv(i,j,k),1.0_WP-Yv(i,j,k)]
            Cc(2,i,j,k)=(1.0_WP-VF(i,j,k))*RHOG(i,j,k)*gas%get_cv_from_rho_T(rho=RHOG(i,j,k),T=TG(i,j,k),y=y)
         end if
         if (VF(i,j,k).ge.VFlo.and.VF(i,j,k).le.VFhi) then
            nI=nI+1; idx(i,j,k)=nI
         end if
      end do; end do; end do
      if (allocated(cl)) deallocate(cl)
      allocate(cl(nI))
      ! Interfacial cells with an uncovered cell within two faces would be dropped (none expected)
      nunc=0
      do k=1,nz; do j=1,ny; do i=1,nx
         if (idx(i,j,k).eq.0) cycle
         do da=-2,2; do db=-2,2; do dc=-2,2
            if (abs(da)+abs(db)+abs(dc).gt.2) cycle
            ii=i+da; jj=j+db; kkk=k+dc
            if (ii.lt.1.or.ii.gt.nx.or.jj.lt.1.or.jj.gt.ny.or.kkk.lt.1.or.kkk.gt.nz) cycle
            if (stt(ii,jj,kkk).ne.1) nunc=nunc+1
         end do; end do; end do
      end do; end do; end do
      if (nunc.gt.0) stop 'uncovered cells needed: drop logic not implemented (none expected)'
      rl_err=0.0_WP; rg_err=0.0_WP; cdiff=0.0_WP; nfail=0; cnt=0
      do k=1,nz; do j=1,ny; do i=1,nx
         n=idx(i,j,k)
         if (n.eq.0) cycle
         cl(n)%i=i; cl(n)%j=j; cl(n)%k=k
         cl(n)%VF0=VF(i,j,k); cl(n)%Pj=PL(i,j,k)-PG(i,j,k); cl(n)%Rt=RT(i,j,k); cl(n)%Tf=[TL(i,j,k),TG(i,j,k)]
         call mkstate(VF(i,j,k),PL(i,j,k),PG(i,j,k),TL(i,j,k),TG(i,j,k),Yv(i,j,k),Q)
         cl(n)%Q0=Q
         rl_err=max(rl_err,abs(Q(1)/VF(i,j,k)/RHOL(i,j,k)-1.0_WP))
         rg_err=max(rg_err,abs(Q(2)/(1.0_WP-VF(i,j,k))/RHOG(i,j,k)-1.0_WP))
         call cf_cell_coefs5(VF(i,j,k),Q,cl(n)%Pj,cl(n)%cc,KBl,cl(n)%S,cl(n)%a,cl(n)%b,cl(n)%c,cl(n)%d,cl(n)%detS,cl(n)%ier,cl(n)%orig)
         cnt(vfbin(VF(i,j,k)))=cnt(vfbin(VF(i,j,k)))+1
         if (cl(n)%ier.eq.RELAX_OK) then
            cdiff=max(cdiff,abs(cl(n)%cc%Cvl/Cc(1,i,j,k)-1.0_WP),abs(cl(n)%cc%Cvg/Cc(2,i,j,k)-1.0_WP))
            Cc(1,i,j,k)=cl(n)%cc%Cvl; Cc(2,i,j,k)=cl(n)%cc%Cvg
         else
            nfail=nfail+1
         end if
      end do; end do; end do
      print '(/,a,a,a,es10.3,a,es10.3,a,es10.3,a,es10.3)','### ',tag,'  t=',tsn,' s  dt=',dt0,'  dx=',dx,'  k_g=',kk(2)
      print '(a,i0,a,i0,a,es10.3,a,i0,a)','    block ',nx*ny*nz,' cells; interfacial ',nI,'; max clip of Y_v ',hdr(20),'; needed cells not covered by the finest level ',nint(hdr(21)),'; dropped cells 0'
      print '(a,7i6)','    interfacial cells by VF bin [1e-12,1e-9),[1e-9,1e-6),[1e-6,1e-3),[1e-3,.5),[.5,1-1e-3),[1-1e-3,1-1e-6),[1-1e-6,1-1e-12]: ',cnt
      print '(a,es10.3,a,es10.3,a,es10.3,a,i0)','    mkstate density vs plotfile: max |rho_l/RHOL-1| ',rl_err,'  max |rho_g/RHOG-1| ',rg_err,'  max |C_vk(M state)/C_vk(plotfile)-1| ',cdiff,'  cells without start coefficients ',nfail
      sum_cells(isn)=nI
   end subroutine prepare

   !> One run: dt factor fac, method meth (1 CAP, 2 NOCAP)
   subroutine run(is,fac,meth,keep)
      integer, intent(in) :: is,fac,meth
      logical, intent(in) :: keep
      integer, parameter :: nXf=6
      integer, allocatable :: role(:,:,:),nbc(:,:),nbq(:,:,:)
      real(WP), allocatable :: HF(:,:,:),Hc(:,:,:),ownS(:,:),Srec(:,:),blow(:,:),facrec(:,:),Tm(:,:),Tp(:,:),Tst(:,:),VFs(:),Qs(:,:),Qf(:,:),VFf(:),dU(:,:),dE(:)
      logical, allocatable :: stepok(:),hasTp(:)
      integer, allocatable :: orgk(:)
      real(WP) :: dtf,w,al(2),alb,H0,Cb,Hown(2),HT(2),TB(2),beta(2),bfin(2),T0q,Epure,Egf,norm,resid,ex,Tmin,Tmax,Tcell(2),Tnb,Qp(8),VFp,hfrac1,hfrac2,sumHF,sumH,facw
      real(WP) :: maxbv,maxex(3),maxexS(3),VFn,Qn(8)
      integer :: nexcS(3)
      integer :: n,m,mr,d,s,k,q(3),nb,mz,ierr,orig,o,da,db,dc,ii,jj,kkk,nIIp,nrec,nbind,nbv,nbvtot,nexc(3),nexc0(3),ncellz(3),vb
      integer :: cellvf(NV),metzvf(NV)
      type(cfres) :: res
      type(phasic_state) :: st
      real(WP) :: x
      logical :: anyrec,mtz
      dtf=dt0*real(fac,WP)
      allocate(role(2,6,nI),nbc(6,nI),nbq(3,6,nI),HF(2,6,nI),Hc(2,6,nI),ownS(2,nI),Srec(2,nI),blow(2,nI),facrec(2,nI),Tm(2,nI),Tp(2,nI),Tst(2,nI),VFs(nI),Qs(8,nI),Qf(8,nI),VFf(nI),dU(2,nI),dE(nI),stepok(nI),hasTp(nI),orgk(nI))
      role=0; nbc=0; nbq=0; HF=0.0_WP; Hc=0.0_WP
      ! ---- Faces as gather_faces/face_H: HF=dt*k*w/(dd*dx), dd=dx, w=min(alpha_a,alpha_b); a face is used in phase k only if both cells hold the phase
      do n=1,nI
         do m=1,6
            d=(m+1)/2; s=merge(-1,1,mod(m,2).eq.1)
            q=[cl(n)%i,cl(n)%j,cl(n)%k]; q(d)=q(d)+s
            if (q(1).lt.1.or.q(1).gt.nx.or.q(2).lt.1.or.q(2).gt.ny.or.q(3).lt.1.or.q(3).gt.nz) cycle
            nbq(:,m,n)=q; nbc(m,n)=idx(q(1),q(2),q(3))
            do k=1,2
               al(1)=VF(cl(n)%i,cl(n)%j,cl(n)%k); al(2)=1.0_WP-al(1)
               alb=merge(VF(q(1),q(2),q(3)),1.0_WP-VF(q(1),q(2),q(3)),k.eq.1)
               w=min(al(k),alb)
               if (w.le.0.0_WP.or.Cc(k,cl(n)%i,cl(n)%j,cl(n)%k).le.0.0_WP.or.Cc(k,q(1),q(2),q(3)).le.0.0_WP) cycle
               H0=dtf*kk(k)*w/(dx*dx)
               Cb=Cc(k,q(1),q(2),q(3))
               if (nbc(m,n).gt.0) then
                  HF(k,m,n)=H0
                  if (Cc(k,cl(n)%i,cl(n)%j,cl(n)%k).lt.Cb.or.(Cc(k,cl(n)%i,cl(n)%j,cl(n)%k).eq.Cb.and.s.gt.0)) then
                     role(k,m,n)=1
                  else
                     role(k,m,n)=2
                  end if
               else
                  HF(k,m,n)=min(H0,Cb/(2.0_WP*real(DIM,WP)))
                  role(k,m,n)=3
               end if
            end do
         end do
      end do
      ! ---- Step 1: beta_low from the owned faces (uncapped) and the interfacial-pure faces, and the received sums
      ownS=0.0_WP; Srec=0.0_WP; blow=0.0_WP
      do n=1,nI
         do m=1,6
            do k=1,2
               if (role(k,m,n).eq.1.or.role(k,m,n).eq.3) ownS(k,n)=ownS(k,n)+HF(k,m,n)
               if (role(k,m,n).eq.2) Srec(k,n)=Srec(k,n)+HF(k,m,n)
            end do
         end do
         if (cl(n)%ier.eq.RELAX_OK) then
            call cf_beta2(cl(n)%a,cl(n)%b,cl(n)%c,cl(n)%d,cl(n)%detS,cl(n)%S(1,1),cl(n)%Rt,ownS(1,n)/dtf,ownS(2,n)/dtf,dtf,beta)
            blow(:,n)=max(beta,0.0_WP)
         end if
      end do
      ! ---- Step 2: face conductances; II faces scaled by one factor per receiver and phase (CAP) or kept (NOCAP)
      facrec=1.0_WP
      nrec=0; nbind=0
      do n=1,nI
         do k=1,2
            if (Srec(k,n).gt.0.0_WP) then
               nrec=nrec+1
               if (meth.eq.1) facrec(k,n)=min(1.0_WP,blow(k,n)*Cc(k,cl(n)%i,cl(n)%j,cl(n)%k)/Srec(k,n))
               if (facrec(k,n).lt.1.0_WP) nbind=nbind+1
            end if
         end do
      end do
      nIIp=0
      do n=1,nI
         do m=1,6
            do k=1,2
               select case (role(k,m,n))
               case (1)
                  nb=nbc(m,n); mr=merge(m+1,m-1,mod(m,2).eq.1)
                  Hc(k,m,n)=HF(k,m,n)*facrec(k,nb)
                  Hc(k,mr,nb)=Hc(k,m,n)
                  nIIp=nIIp+1
               case (3)
                  Hc(k,m,n)=HF(k,m,n)
               end select
            end do
         end do
      end do
      ! ---- Step 3: every interfacial cell with its own and interfacial-pure faces, neighbours at their start temperatures
      e5vf=0; e5xl=0; e5xg=0; e5xt=0; ncodes=0; norig=0; nevt=0
      do n=1,nI
         Hown=0.0_WP; HT=0.0_WP
         do m=1,6
            do k=1,2
               if (role(k,m,n).eq.1.or.role(k,m,n).eq.3) then
                  Hown(k)=Hown(k)+Hc(k,m,n)
                  q=nbq(:,m,n)
                  Tnb=merge(TL(q(1),q(2),q(3)),TG(q(1),q(2),q(3)),k.eq.1)
                  HT(k)=HT(k)+Hc(k,m,n)*Tnb
               end if
            end do
         end do
         do k=1,2
            TB(k)=cl(n)%Tf(k)
            if (Hown(k).gt.0.0_WP) TB(k)=HT(k)/Hown(k)
         end do
         VFn=cl(n)%VF0; Qn=cl(n)%Q0
         call cf_cell_step_cl5(VFn,Qn,cl(n)%Pj,cl(n)%Rt,Hown(1)/dtf,Hown(2)/dtf,TB(1),TB(2),dtf,res,orig)
         stepok(n)=(res%ierr.eq.RELAX_OK)
         ownS(:,n)=Hown
         if (stepok(n)) then
            Tm(1,n)=res%Tlm; Tm(2,n)=res%Tgm; Tp(1,n)=res%Tl; Tp(2,n)=res%Tg; hasTp(n)=.true.
         else
            Tm(:,n)=cl(n)%Tf; Tp(:,n)=cl(n)%Tf; hasTp(n)=.true.
            call event(res%ierr,orig,n,Hown,dtf)
         end if
         VFs(n)=VFn; Qs(:,n)=Qn
         Tst(:,n)=Tp(:,n)
      end do
      ! ---- Step 4: receivers add the heat from the owner mean; pure neighbours get -dQ; receivers relax M
      dU=0.0_WP; Epure=0.0_WP; Egf=0.0_WP
      do n=1,nI
         do m=1,6
            do k=1,2
               if (Hc(k,m,n).le.0.0_WP) cycle
               q=nbq(:,m,n)
               select case (role(k,m,n))
               case (2)
                  o=nbc(m,n)
                  dU(k,n)=dU(k,n)+Hc(k,m,n)*(Tm(k,o)-cl(n)%Tf(k))
               case (3)
                  T0q=merge(TL(q(1),q(2),q(3)),TG(q(1),q(2),q(3)),k.eq.1)
                  Epure=Epure+Hc(k,m,n)*(Tm(k,n)-T0q)
                  if (.not.stepok(n)) Egf=Egf+Hc(k,m,n)*(Tm(k,n)-T0q)
               case (1)
                  o=nbc(m,n)
                  if (.not.stepok(n)) Egf=Egf+Hc(k,m,n)*(Tm(k,n)-cl(o)%Tf(k))
               end select
            end do
         end do
      end do
      do n=1,nI
         Qf(:,n)=Qs(:,n); VFf(n)=VFs(n)
         anyrec=.false.
         do m=1,6
            do k=1,2
               if (role(k,m,n).eq.2.and.Hc(k,m,n).gt.0.0_WP) anyrec=.true.
            end do
         end do
         if (anyrec) then
            Qf(3,n)=Qf(3,n)+dU(1,n); Qf(4,n)=Qf(4,n)+dU(2,n)
            Qp=Qf(:,n); VFp=VFf(n)
            call rl%relax_M(VFp,Qp,cl(n)%Pj,ierr)
            if (ierr.ne.RELAX_OK) then
               call event(ierr,6,n,ownS(:,n),dtf)
            else
               call rl%get_state(VFp,Qp,cl(n)%Pj,st,ierr)
               if (ierr.ne.RELAX_OK) then
                  call event(ierr,7,n,ownS(:,n),dtf)
               else
                  Qf(:,n)=Qp; VFf(n)=VFp
                  Tp(1,n)=st%Tl; Tp(2,n)=st%Tg
               end if
            end if
         end if
         ! Total energy with the surface-tension term conserved by relax_M: E_l+E_g+Pjump*V_l
         dE(n)=(Qf(3,n)+Qf(4,n)+cl(n)%Pj*VFf(n))-(cl(n)%Q0(3)+cl(n)%Q0(4)+cl(n)%Pj*cl(n)%VF0)
      end do
      ! ---- Statistics
      norm=0.0_WP
      do n=1,nI
         norm=norm+Cc(1,cl(n)%i,cl(n)%j,cl(n)%k)*abs(cl(n)%Tf(1))+Cc(2,cl(n)%i,cl(n)%j,cl(n)%k)*abs(cl(n)%Tf(2))
      end do
      resid=sum(dE)+Epure
      ! beta_low <= beta_final
      nbv=0; nbvtot=0; maxbv=0.0_WP
      cellvf=0; metzvf=0; nexc=0; nexc0=0; maxex=0.0_WP; ncellz=0; nexcS=0; maxexS=0.0_WP
      do n=1,nI
         vb=vfbin(cl(n)%VF0)
         cellvf(vb)=cellvf(vb)+1
         mz=3
         if (cl(n)%ier.eq.RELAX_OK) then
            call cf_beta2(cl(n)%a,cl(n)%b,cl(n)%c,cl(n)%d,cl(n)%detS,cl(n)%S(1,1),cl(n)%Rt,ownS(1,n)/dtf,ownS(2,n)/dtf,dtf,bfin)
            do k=1,2
               nbvtot=nbvtot+1
               if (blow(k,n)-bfin(k).gt.1.0e-12_WP) nbv=nbv+1
               maxbv=max(maxbv,blow(k,n)-bfin(k))
            end do
            mtz=cf_metzler(cl(n)%S,cl(n)%Rt,ownS(1,n)/dtf,ownS(2,n)/dtf)
            mz=merge(1,2,mtz)
            if (mtz) metzvf(vb)=metzvf(vb)+1
         end if
         ncellz(mz)=ncellz(mz)+1
         ! bound: range of the start temperatures of the phases present in the cell and in the cells within two faces
         ex=excess(n,Tp(:,n))
         if (ex.gt.1.0e-3_WP) nexc(mz)=nexc(mz)+1
         if (ex.gt.0.0_WP) nexc0(mz)=nexc0(mz)+1
         maxex(mz)=max(maxex(mz),ex)
         ! the same after the own step only (before the heat of the received faces)
         ex=excess(n,Tst(:,n))
         if (ex.gt.1.0e-3_WP) nexcS(mz)=nexcS(mz)+1
         maxexS(mz)=max(maxexS(mz),ex)
      end do
      ! held-back heat of the II faces (owner mean against the receiver start temperature)
      sumHF=0.0_WP; sumH=0.0_WP; hfrac1=0.0_WP; hfrac2=0.0_WP
      do n=1,nI
         do m=1,6
            do k=1,2
               if (role(k,m,n).ne.1) cycle
               o=nbc(m,n)
               x=abs(Tm(k,n)-cl(o)%Tf(k))
               hfrac1=hfrac1+HF(k,m,n)*x; hfrac2=hfrac2+(HF(k,m,n)-Hc(k,m,n))*x
               sumHF=sumHF+HF(k,m,n); sumH=sumH+Hc(k,m,n)
            end do
         end do
      end do
      write(*,'(/,a,a,a,i0,a,a)') '## ',trim(tags(is)),' dt factor ',fac,'  ',mname(meth)
      write(*,'(a,i0,a,i0,a,i0,a,i0,a)') '   interfacial cells ',nI,' (with start coefficients ',ncellz(1)+ncellz(2),'; metzler true ',ncellz(1),', false ',ncellz(2),')'
      write(*,'(a,i0,a,8(i0,1x),a,i0)') '   ierr events ',nevt,'; by code 1..8: ',ncodes(1:8),'  other ',ncodes(9)
      if (nevt.gt.0) then
         write(*,'(a,7(i0,1x))') '   ierr events by origin 1..7 (start relax_M, cell_coefs, end relax_M, admissible, get_state, receiver relax_M, receiver get_state): ',norig
         write(*,'(a,7(i0,1x),a)') '   ierr=5 by VF bin: ',e5vf,'  decades '//trim(hist(e5xl,-12))//' | '//trim(hist(e5xg,-12))//' | '//trim(hist(e5xt,-12))
      end if
      write(*,'(a,7(i0,1x),a,7(i0,1x))') '   cells by VF bin ',cellvf,' ; cf_metzler true ',metzvf
      write(*,'(a,i0,a,i0,a,i0,a,f8.5,a,es9.2,a,es9.2)') '   II (face,phase) pairs ',nIIp,'; receivers (r,k) ',nrec,' binding ',nbind,' (',real(nbind,WP)/real(max(nrec,1),WP),') held-back heat ',hfrac2/max(hfrac1,1.0e-300_WP),' conductance ',1.0_WP-sumH/max(sumHF,1.0e-300_WP)
      write(*,'(a,i0,a,i0,a,es9.2)') '   beta_low > beta_final+1e-12: ',nbv,' of ',nbvtot,' (cell,phase) pairs, max excess ',maxbv
      write(*,'(a,i0,a,i0,a,es9.2,a,i0,a,i0,a,es9.2,a,i0,a,i0,a,es9.2)') '   bound, T+ outside start range [>1e-3 K / >0 / max K]: metzler true ',nexc(1),'/',nexc0(1),'/',maxex(1),'; false ',nexc(2),'/',nexc0(2),'/',maxex(2), &
         '; no start coef. ',nexc(3),'/',nexc0(3),'/',maxex(3)
      write(*,'(a,i0,a,es9.2,a,i0,a,es9.2)') '   of which after the own step only (before the received heat) [>1e-3 K / max K]: metzler true ',nexcS(1),'/',maxexS(1),'; false ',nexcS(2),'/',maxexS(2)
      write(*,'(a,es10.3,a,es10.3,a,es10.3)') '   energy: sum of all transfers / sum C|T0|: ',resid/norm,'; without the heat sent by failed owners ',(resid-Egf)/norm,' (heat sent by failed owners ',Egf/norm,')'
      if (keep) then
         sum_ev(is,meth)=nevt; sum_e5(is,meth)=sum(e5vf)
         sum_exn(is,meth,:)=nexc; sum_exm(is,meth,:)=maxex
      end if
      deallocate(role,nbc,nbq,HF,Hc,ownS,Srec,blow,facrec,Tm,Tp,Tst,VFs,Qs,Qf,VFf,dU,dE,stepok,hasTp,orgk)
   end subroutine run

   !> Excess [K] of the phase temperatures T of cell n over the range of the start temperatures of the phases present in the cell and in the cells within two faces
   real(WP) function excess(n,T)
      integer,  intent(in) :: n
      real(WP), intent(in) :: T(2)
      integer :: k,da,db,dc,ii,jj,kkk
      real(WP) :: Tmin,Tmax,Tnb
      excess=0.0_WP
      do k=1,2
         Tmin=huge(1.0_WP); Tmax=-huge(1.0_WP)
         do da=-2,2; do db=-2,2; do dc=-2,2
            if (abs(da)+abs(db)+abs(dc).gt.2) cycle
            ii=cl(n)%i+da; jj=cl(n)%j+db; kkk=cl(n)%k+dc
            if (ii.lt.1.or.ii.gt.nx.or.jj.lt.1.or.jj.gt.ny.or.kkk.lt.1.or.kkk.gt.nz) cycle
            if (Cc(k,ii,jj,kkk).le.0.0_WP) cycle
            Tnb=merge(TL(ii,jj,kkk),TG(ii,jj,kkk),k.eq.1)
            Tmin=min(Tmin,Tnb); Tmax=max(Tmax,Tnb)
         end do; end do; end do
         excess=max(excess,Tmin-T(k),T(k)-Tmax)
      end do
      excess=max(excess,0.0_WP)
   end function excess

   !> Count one ierr event (code, origin) of cell n with its owned-face conductance sums Hn(k) at step dtf
   subroutine event(ierr_,orig_,n_,Hn,dtf_)
      integer,  intent(in) :: ierr_,orig_,n_
      real(WP), intent(in) :: Hn(2),dtf_
      integer :: c_
      real(WP) :: xl_,xg_,xt_
      nevt=nevt+1
      c_=min(ierr_,9)
      ncodes(c_)=ncodes(c_)+1
      norig(orig_)=norig(orig_)+1
      if (ierr_.eq.5) then
         e5vf(vfbin(cl(n_)%VF0))=e5vf(vfbin(cl(n_)%VF0))+1
         xl_=Hn(1)/Cc(1,cl(n_)%i,cl(n_)%j,cl(n_)%k); xg_=Hn(2)/Cc(2,cl(n_)%i,cl(n_)%j,cl(n_)%k)
         xt_=cl(n_)%Rt*dtf_*(1.0_WP/Cc(1,cl(n_)%i,cl(n_)%j,cl(n_)%k)+1.0_WP/Cc(2,cl(n_)%i,cl(n_)%j,cl(n_)%k))
         e5xl(dec(xl_,-12,6))=e5xl(dec(xl_,-12,6))+1
         e5xg(dec(xg_,-12,6))=e5xg(dec(xg_,-12,6))+1
         e5xt(dec(xt_,-12,8))=e5xt(dec(xt_,-12,8))+1
      end if
   end subroutine event

   subroutine summary()
      integer :: i,m
      print '(/,a)','== R5c summary at dt factor 1: per snapshot and method: interfacial cells, ierr events, ierr=5 events, bound count>1e-3 K (metzler true / false / no coef.) and max excess [K]'
      do i=1,NSN
         do m=1,2
            print '(3x,a,2x,a,2x,i5,2i6,3x,3i5,3x,3es9.2)',trim(tags(i)),mname(m),sum_cells(i),sum_ev(i,m),sum_e5(i,m),sum_exn(i,m,:),sum_exm(i,m,:)
         end do
      end do
   end subroutine summary

end program test_cf_real5
