!> T4 random networks: temperature bounds and energy conservation of one heat step (b), with the cap (M0) and without (M1)
program test_t4
   use precision, only: WP
   use heat_net,  only: net,net_init,net_heat_b,net_heat_b4
   use heat_step_tools, only: lr_kface
   implicit none
   integer, parameter :: NSEED=20,QP=selected_real_kind(30)
   logical :: ok0,ok1,ok4,ok4b
   integer :: nvif=0,nvc=0

   call seed_rng()
   print '(a)','== T4 random periodic networks (30% pure liquid, 30% pure gas, 40% interfacial with phase fractions down to 1e-6), 20 seeds each'
   print '(a)','   face diffusion number dt*kf*w/(d*Cmin) max = 5e4 (odd seeds) or 1e5 (even seeds); max dt/tau_T^V >= 1e8; one heat step (b), no step (a)'
   call run_all(ok0,ok1,ok4)
   call run_m4_pscale(ok4b)
   ok4=ok4.and.ok4b
   print '(/,a,l1,a,l1)','VERDICT T4 M0 pass=',ok0,'   M1 violations>0 (expected, no cap bounds nothing): ',ok1
   print '(a,l1)','VERDICT T4 pass=',ok0
   print '(a,l1)','VERDICT T4M4 pass=',ok4

contains

   subroutine seed_rng()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=777001
      call random_seed(put=seed)
   end subroutine seed_rng

   real(WP) function unif(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: r
      call random_number(r)
      unif=a+(b-a)*r
   end function unif

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   subroutine run_all(ok0,ok1,ok4)
      logical, intent(out) :: ok0,ok1,ok4
      integer :: idim,is,nside,m
      integer :: ncell(0:5),nviol(0:5),ncheck(0:5),nseedviol(0:5),nif
      real(WP) :: maxex(0:5),maxen(0:5),fdn_max,rmax,me1,me2,ee1,ee2
      type(net) :: n
      real(WP), allocatable :: T(:,:),T1(:,:)
      real(WP) :: dt,target_,fd,r_
      integer :: nv,nc_,ii
      real(WP) :: ex,en
      ok0=.true.; ok1=.true.; ok4=.true.
      do idim=2,3
         nside=merge(64,24,idim.eq.2)
         ncell=0; nviol=0; ncheck=0; nseedviol=0; maxex=0.0_WP; maxen=0.0_WP; me1=0.0_WP; me2=0.0_WP; nif=0; fdn_max=0.0_WP; rmax=1.0e300_WP
         do is=1,NSEED
            target_=merge(5.0e4_WP,1.0e5_WP,mod(is,2).eq.1)
            call build(n,idim,nside,target_,dt,fd,r_)
            nif=nif+count(n%ifc)
            fdn_max=max(fdn_max,fd); rmax=min(rmax,r_)
            allocate(T(2,n%nc),T1(2,n%nc))
            do ii=1,n%nc
               T(1,ii)=unif(0.0_WP,1.0_WP); T(2,ii)=unif(0.0_WP,1.0_WP)
            end do
            do m=0,5
               if (m.ge.2.and.m.le.3) cycle
               T1=T
               call check(n,dt,m,T1,nv,nc_,ex,en,ee1,ee2)
               if (m.eq.4) then
                  me1=max(me1,ee1); me2=max(me2,ee2)
               end if
               nviol(m)=nviol(m)+nv; ncheck(m)=ncheck(m)+nc_; ncell(m)=ncell(m)+1
               if (nv.gt.0) nseedviol(m)=nseedviol(m)+1
               maxex(m)=max(maxex(m),ex); maxen(m)=max(maxen(m),en)
            end do
            deallocate(T,T1)
         end do
         print '(/,a,i0,a,i0,a,i0,a)','   dim=',idim,' grid ',nside,' per side, ',NSEED,' seeds'
         print '(a,i0,a,es9.2,a,es9.2)','   interfacial cells total ',nif,'   max face diffusion number ',fdn_max,'   smallest per-seed max dt/tau_T^V ',rmax
         do m=0,5
            if (m.ge.2.and.m.le.3) cycle
            print '(3x,a,i8,a,i8,a,i0,a,es10.3,a,es10.3)',trim(mlab(m))//' cell-phases checked ',ncheck(m),'  bound violations ',nviol(m),'  seeds with violation ',nseedviol(m),'/20  max excess ',maxex(m),'  max energy err ',maxen(m)
         end do
         if (nviol(0).gt.0.or.maxen(0).gt.1.0e-14_WP) ok0=.false.
         if (nvc.gt.0.or.nviol(4).gt.0.or.maxen(4).gt.1.0e-14_WP.or.maxen(5).gt.1.0e-14_WP) ok4=.false.
         print '(a,i0)','   M4 pure-cell convexity violations (T between own start T and new T of the interfacial neighbours, cumulative): ',nvc
         print '(a,i0,a)','   M4 (1-ring) violations in interfacial cells (cumulative): ',nvif,'  (the rest are pure cells)'
         print '(a,es10.3,a,es10.3)','   M4 max |C(T+-T)-dE|/(C max|T|): ',me1,'   /((C+sum G) max|T|): ',me2
         if (nviol(1).le.0) ok1=.false.
      end do
   end subroutine run_all

   !> M4 only: dt set from the largest I-face number relative to the capacity of the PURE cell, so that the pure-cell cap acts
   subroutine run_m4_pscale(ok)
      logical, intent(out) :: ok
      integer :: idim,nside,is,ii,m,nv,nc_,nvc0,nvt(4:5),nct(4:5)
      real(WP) :: dt,fd,r_,ex,en,q1,q2,mx(4:5),me(4:5)
      type(net) :: n
      real(WP), allocatable :: T(:,:),T1(:,:)
      ok=.true.
      print '(/,a)','   M4 with dt scaled by the pure-cell capacity on I faces (largest I-face number 5e4/1e5 relative to C of the pure cell; E faces as before)'
      do idim=2,3
         nside=merge(64,24,idim.eq.2)
         nvt=0; nct=0; mx=0.0_WP; me=0.0_WP; nvc0=nvc
         do is=1,NSEED
            call build(n,idim,nside,merge(5.0e4_WP,1.0e5_WP,mod(is,2).eq.1),dt,fd,r_,pscale=.true.)
            allocate(T(2,n%nc),T1(2,n%nc))
            do ii=1,n%nc
               T(1,ii)=unif(0.0_WP,1.0_WP); T(2,ii)=unif(0.0_WP,1.0_WP)
            end do
            do m=4,5
               T1=T
               call check(n,dt,m,T1,nv,nc_,ex,en,q1,q2)
               nvt(m)=nvt(m)+nv; nct(m)=nct(m)+nc_; mx(m)=max(mx(m),ex); me(m)=max(me(m),en)
            end do
            deallocate(T,T1)
         end do
         print '(3x,a,i0,a,i8,a,i7,a,es10.3,a,i0,a,es10.3)','dim=',idim,' M4 (2-ring) checked ',nct(4),' violations ',nvt(4),' max excess ',mx(4),'  convexity violations ',nvc-nvc0,'  max energy err ',me(4)
         print '(3x,a,i0,a,i8,a,i7,a,es10.3)','dim=',idim,' M4 (1-ring) checked ',nct(5),' violations ',nvt(5),' max excess ',mx(5)
         if (nvt(4).gt.0.or.nvc.gt.nvc0.or.me(4).gt.1.0e-14_WP) ok=.false.
      end do
   end subroutine run_m4_pscale

   character(len=12) function mlab(m)
      integer, intent(in) :: m
      select case (m)
      case (0); mlab='M0 (cap)    '
      case (1); mlab='M1 (no cap) '
      case (4); mlab='M4 (2-ring) '
      case default; mlab='M4 (1-ring) '
      end select
   end function mlab

   !> Random periodic network of side nside (2D or 3D), faces touching an interfacial cell flagged; dt and R_T set from the targets
   subroutine build(n,idim,nside,target_,dt,fdmax,rmaxo,pscale)
      type(net), intent(out) :: n
      integer,   intent(in)  :: idim,nside
      real(WP),  intent(in)  :: target_
      real(WP),  intent(out) :: dt,fdmax,rmaxo
      logical,   intent(in), optional :: pscale
      logical :: ps
      integer :: nc,id,nbr,dir,f,ph,q,ix(3),iy(3),idx
      real(WP) :: u,VF,rr(nside**idim),wmax,cmin,kf
      real(WP), allocatable :: Sg(:),dl(:),dg(:)
      ps=.false.
      if (present(pscale)) ps=pscale
      nc=nside**idim
      call net_init(n,nc,idim*nc,idim,1.0_WP)
      allocate(Sg(nc),dl(nc),dg(nc))
      do id=1,nc
         u=unif(0.0_WP,1.0_WP)
         n%ifc(id)=(u.ge.0.6_WP)
         n%rhoc(1,id)=lunif(-1.0_WP,1.0_WP)*4855.0_WP
         n%rhoc(2,id)=lunif(-1.0_WP,1.0_WP)
         n%kc(1,id)=lunif(-2.0_WP,2.0_WP); n%kc(2,id)=lunif(-2.0_WP,2.0_WP)
         if (u.lt.0.3_WP) then
            n%alpha(:,id)=[1.0_WP,0.0_WP]
         else if (u.lt.0.6_WP) then
            n%alpha(:,id)=[0.0_WP,1.0_WP]
         else
            VF=lunif(-6.0_WP,0.0_WP)
            if (unif(0.0_WP,1.0_WP).lt.0.5_WP) VF=1.0_WP-VF
            VF=min(max(VF,1.0e-6_WP),1.0_WP-1.0e-6_WP)
            n%alpha(:,id)=[VF,1.0_WP-VF]
         end if
         n%C(:,id)=n%alpha(:,id)*n%rhoc(:,id)
         Sg(id)=unif(0.0_WP,3.0_WP)
         dl(id)=lunif(-6.0_WP,0.0_WP); dg(id)=lunif(-6.0_WP,0.0_WP)
         if (n%ifc(id)) n%RT(id)=Sg(id)/(dl(id)/n%kc(1,id)+dg(id)/n%kc(2,id))
      end do
      ! periodic faces +x,+y,(+z)
      f=0
      do id=1,nc
         idx=id-1
         ix(1)=mod(idx,nside); ix(2)=mod(idx/nside,nside); ix(3)=idx/(nside*nside)
         do dir=1,idim
            iy=ix
            iy(dir)=mod(ix(dir)+1,nside)
            nbr=1+iy(1)+nside*iy(2)+nside*nside*iy(3)
            f=f+1
            n%fi(f)=id; n%fj(f)=nbr
            n%fint(f)=n%ifc(id).or.n%ifc(nbr)
            do ph=1,2
               if (n%C(ph,id).gt.0.0_WP.and.n%C(ph,nbr).gt.0.0_WP) then
                  n%fw(ph,f)=unif(0.0_WP,1.0_WP)
               else
                  n%fw(ph,f)=0.0_WP
               end if
               n%fd(ph,f)=lunif(-3.0_WP,0.0_WP)
            end do
         end do
      end do
      n%nf=f
      ! dt from the largest face diffusion number
      wmax=0.0_WP
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         do ph=1,2
            if (n%fw(ph,f).le.0.0_WP) cycle
            cmin=min(n%C(ph,n%fi(f)),n%C(ph,n%fj(f)))
            if (ps.and.(n%ifc(n%fi(f)).neqv.n%ifc(n%fj(f)))) cmin=merge(n%C(ph,n%fj(f)),n%C(ph,n%fi(f)),n%ifc(n%fi(f)))
            kf=lr_kface(n%kc(ph,n%fi(f)),n%kc(ph,n%fj(f)))
            wmax=max(wmax,kf*n%fw(ph,f)/(n%fd(ph,f)*cmin))
         end do
      end do
      dt=target_/wmax
      fdmax=dt*wmax
      ! scale R_T in the five cells with the largest dt/tau so that the maximum is at least 1e8
      rr=0.0_WP
      do id=1,nc
         if (n%ifc(id)) rr(id)=n%RT(id)*dt*(1.0_WP/n%C(1,id)+1.0_WP/n%C(2,id))
      end do
      if (maxval(rr).lt.1.0e8_WP) then
         do q=1,5
            id=maxloc(rr,1)
            n%RT(id)=n%RT(id)*1.0e8_WP*lunif(0.0_WP,1.0_WP)/rr(id)
            rr(id)=-1.0_WP
         end do
         do id=1,nc
            if (n%ifc(id)) rr(id)=n%RT(id)*dt*(1.0_WP/n%C(1,id)+1.0_WP/n%C(2,id))
         end do
      end if
      rmaxo=maxval(rr)
   end subroutine build

   !> One heat step; count cell-phases outside the range of start temperatures of the cell and its face neighbours; energy error
   subroutine check(n,dt,m,T,nviol,ncheck,maxex,en,q1,q2)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      integer,   intent(in)    :: m
      real(WP),  intent(inout) :: T(2,n%nc)
      integer,   intent(out)   :: nviol,ncheck
      real(WP),  intent(out)   :: maxex,en,q1,q2
      real(WP), parameter :: tol=1.0e-14_WP
      real(WP) :: T0(2,n%nc),lo(n%nc),hi(n%nc),lo2(n%nc),hi2(n%nc),ex,clo(2,n%nc),chi(2,n%nc)
      integer :: kk
      real(QP) :: E0,E1,Ea
      integer :: i,j,f,k
      T0=T
      q1=0.0_WP; q2=0.0_WP
      if (m.ge.4) then
         call net_heat_b4(n,dt,T,e1=q1,e2=q2)
      else
         call net_heat_b(n,dt,m.eq.0,T)
      end if
      lo=huge(1.0_WP); hi=-huge(1.0_WP)
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).gt.0.0_WP) then
               lo(i)=min(lo(i),T0(k,i)); hi(i)=max(hi(i),T0(k,i))
            end if
         end do
      end do
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            if (n%C(k,j).gt.0.0_WP) then
               lo(i)=min(lo(i),T0(k,j)); hi(i)=max(hi(i),T0(k,j))
            end if
            if (n%C(k,i).gt.0.0_WP) then
               lo(j)=min(lo(j),T0(k,i)); hi(j)=max(hi(j),T0(k,i))
            end if
         end do
      end do
      ! M4: a pure cell receives the solved interfacial temperature, so its range is that of the interfacial neighbours' rings (two rings)
      if (m.eq.4) then
         lo2=lo; hi2=hi
         do f=1,n%nf
            if (.not.n%fint(f)) cycle
            i=n%fi(f); j=n%fj(f)
            if (n%ifc(i).and..not.n%ifc(j)) then
               lo2(j)=min(lo2(j),lo(i)); hi2(j)=max(hi2(j),hi(i))
            else if (n%ifc(j).and..not.n%ifc(i)) then
               lo2(i)=min(lo2(i),lo(j)); hi2(i)=max(hi2(i),hi(j))
            end if
         end do
         lo=lo2; hi=hi2
      end if
      ! M4 pure cells: new T between the start T and the new T of the interfacial neighbours (same phase, face with w>0)
      if (m.eq.4) then
         clo=T0; chi=T0
         do f=1,n%nf
            if (.not.n%fint(f)) cycle
            i=n%fi(f); j=n%fj(f)
            if (n%ifc(i).eqv.n%ifc(j)) cycle
            if (n%ifc(i)) then
               kk=i; i=j; j=kk
            end if
            do k=1,2
               if (n%fw(k,f).le.0.0_WP.or.n%C(k,j).le.0.0_WP.or.n%C(k,i).le.0.0_WP) cycle
               clo(k,i)=min(clo(k,i),T(k,j)); chi(k,i)=max(chi(k,i),T(k,j))
            end do
         end do
         do i=1,n%nc
            if (n%ifc(i)) cycle
            do k=1,2
               if (n%C(k,i).le.0.0_WP) cycle
               if (.not.(max(clo(k,i)-T(k,i),T(k,i)-chi(k,i)).le.tol)) nvc=nvc+1
            end do
         end do
      end if
      nviol=0; ncheck=0; maxex=0.0_WP; E0=0.0_QP; E1=0.0_QP; Ea=0.0_QP
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).le.0.0_WP) cycle
            ncheck=ncheck+1
            ex=max(lo(i)-T(k,i),T(k,i)-hi(i))
            if (.not.(ex.le.tol)) then
               nviol=nviol+1
               if (m.eq.5.and.n%ifc(i)) nvif=nvif+1
               if (ex.eq.ex) then
                  maxex=max(maxex,ex)
               else
                  maxex=huge(1.0_WP)
               end if
            end if
            E0=E0+real(n%C(k,i),QP)*real(T0(k,i),QP); E1=E1+real(n%C(k,i),QP)*real(T(k,i),QP); Ea=Ea+real(n%C(k,i),QP)*abs(real(T0(k,i),QP))
         end do
      end do
      en=real(abs(E1-E0)/Ea,WP)
      if (.not.(en.eq.en)) en=huge(1.0_WP)
   end subroutine check

end program test_t4
