!> R4 (network part): receiver caps CFE, CFEU, CF0U (exact exponential weight E_kk, uniform scaling) against M5, CF3, CF03. T2 (tilted slab), T3 (nearly empty phase),
!> T4 (random periodic networks, one step) of test_cf_net3 with the checks (a), (b) of the receiver weight. Usage: test_cf_net4 [fault] [quick]; fault 6 = CFEU with the backward-Euler weight tr_beta
program test_cf_net4
   use precision, only: WP
   use cf_tools,  only: cf_fault
   use cf_net,    only: net,net_init,net_cond_a,net_step,M5,CF3,CF03,CFE,CFEU,CF0U,cfstat,cfchk
   implicit none
   integer,  parameter :: QP=selected_real_kind(30)
   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP
   real(WP), parameter :: rhoc(2)=[4855.0_WP,1.0_WP],kk(2)=[23.08_WP,1.0_WP]
   real(WP), parameter :: eps=1.0e-12_WP
   integer,  parameter :: ML(6)=[5,12,13,14,15,16]
   character(len=4), parameter :: mname(5:16)=['M5  ','    ','    ','    ','    ','    ','    ','CF3 ','CF03','CFE ','CFEU','CF0U']

   type :: runres
      real(WP) :: E=0.0_WP,hi=0.0_WP,lo=0.0_WP,bud2=0.0_WP,tot=0.0_WP,ends=0.0_WP,st(4)=0.0_WP
      logical  :: div=.false.
      real(WP), allocatable :: Tf(:,:)
   end type runres

   character(len=16) :: arg
   real(WP) :: bud_max(5:16),tot_max(5:16),en_max(5:16)
   integer  :: nT5(5:16),nseed_use,nviolT4(2,5:16)
   real(WP) :: chkT4(2,5:16,5)
   logical  :: quick

   cf_fault=0; quick=.false.; nseed_use=20
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   if (command_argument_count().ge.2) quick=.true.
   if (quick) nseed_use=5
   bud_max=0.0_WP; tot_max=0.0_WP; nT5=0; en_max=0.0_WP; nviolT4=0; chkT4=0.0_WP
   print '(a,i0)','##### R4 networks (receiver caps CFE, CFEU, CF0U), planted fault index ',cf_fault
   if (.not.quick) call t2()
   if (.not.quick) call t3()
   call t4()
   call verdicts()

contains

   character(len=11) function fE(r)
      type(runres), intent(in) :: r
      if (r%div) then
         fE='        DIV'
      else
         write(fE,'(f11.3)') 100.0_WP*r%E
      end if
   end function fE

   real(WP) function Qexact(t)
      real(WP), intent(in) :: t
      real(WP) :: el,eg
      el=sqrt(kk(1)*rhoc(1)); eg=sqrt(kk(2)*rhoc(2))
      Qexact=2.0_WP*el*eg/(el+eg)*sqrt(t/pi)
   end function Qexact

   !> Max |T_a-T_b| over the final temperatures of two runs (the start range is 1)
   real(WP) function dTf(ra,rb)
      type(runres), intent(in) :: ra,rb
      dTf=0.0_WP
      if (ra%div.or.rb%div) return
      dTf=maxval(abs(ra%Tf-rb%Tf))
   end function dTf

   !> Time loop N^2/D steps of dt=D from T_l=1,T_g=0; error of the gas energy gain against Q_ex, range violations, budgets
   subroutine run_net(n,N_,D,m,qscale,r)
      type(net), intent(in)  :: n
      integer,   intent(in)  :: N_,m
      real(WP),  intent(in)  :: D,qscale
      type(runres), intent(out) :: r
      real(WP) :: T(2,n%nc),Qs,bigT
      real(QP) :: Qsum,Eg,El0,Etot0,El,Etot
      integer :: s,nsteps,i,k
      T(1,:)=1.0_WP; T(2,:)=0.0_WP
      nsteps=nint(real(N_,WP)**2/D)
      Qsum=0.0_QP; r%hi=0.0_WP; r%lo=0.0_WP
      cfstat=0.0_WP
      El0=0.0_QP
      do i=1,n%nc
         El0=El0+real(n%C(1,i),QP)
      end do
      Etot0=El0
      do s=1,nsteps
         call net_cond_a(n,D,T)
         call net_step(n,D,m,T,Qs)
         Qsum=Qsum+real(Qs,QP)
         bigT=maxval(abs(T))
         if (.not.(bigT.lt.1.0e100_WP)) then
            r%div=.true.
            exit
         end if
         do i=1,n%nc
            do k=1,2
               if (n%C(k,i).le.0.0_WP) cycle
               r%hi=max(r%hi,T(k,i)-1.0_WP)
               r%lo=max(r%lo,-T(k,i))
            end do
         end do
      end do
      r%st=cfstat
      if (r%div) return
      Eg=0.0_QP; El=0.0_QP
      do i=1,n%nc
         Eg=Eg+real(n%C(2,i),QP)*real(T(2,i),QP)
         El=El+real(n%C(1,i),QP)*real(T(1,i),QP)
      end do
      Etot=El+Eg
      r%E=real(Eg,WP)*qscale/Qexact(real(N_,WP)**2)-1.0_WP
      r%bud2=real(abs((El0-El)-Qsum)/El0,WP)
      r%tot=real(abs(Etot-Etot0)/El0,WP)
      r%ends=max(abs(T(1,1)-1.0_WP),abs(T(2,n%nc)))
      allocate(r%Tf(2,n%nc)); r%Tf=T
   end subroutine run_net

   subroutine count_t5(r,m)
      type(runres), intent(in) :: r
      integer,      intent(in) :: m
      if (r%div) return
      tot_max(m)=max(tot_max(m),r%tot); nT5(m)=nT5(m)+1
      en_max(m)=max(en_max(m),r%tot)
   end subroutine count_t5

   !> Aligned 1D chain: nl liquid cells, one interface cell with liquid fraction fl, ng gas cells
   subroutine build_1d(n,nl,ng,fl)
      type(net), intent(out) :: n
      integer,   intent(in)  :: nl,ng
      real(WP),  intent(in)  :: fl
      integer :: nc,i,ic,k
      real(WP) :: b(2,nl+ng+1),dl,dg,wi,wj
      nc=nl+ng+1; ic=nl+1
      call net_init(n,nc,nc-1,1,1.0_WP)
      n%alpha=0.0_WP
      do i=1,nc
         b(:,i)=real(i,WP)
         if (i.lt.ic) n%alpha(1,i)=1.0_WP
         if (i.gt.ic) n%alpha(2,i)=1.0_WP
      end do
      n%alpha(1,ic)=fl; n%alpha(2,ic)=1.0_WP-fl
      b(1,ic)=real(ic,WP)-0.5_WP+0.5_WP*fl
      b(2,ic)=real(ic,WP)+0.5_WP*fl
      do i=1,nc
         n%rhoc(:,i)=rhoc
         n%kc(:,i)=kk
         n%C(:,i)=n%alpha(:,i)*rhoc
         n%ifc(i)=(i.eq.ic)
      end do
      dl=0.5_WP*fl; dg=0.5_WP*(1.0_WP-fl)
      n%RT(ic)=1.0_WP/(dl/kk(1)+dg/kk(2))
      do i=1,nc-1
         n%fi(i)=i; n%fj(i)=i+1
         n%fint(i)=(i.eq.ic.or.i+1.eq.ic)
         do k=1,2
            wi=merge(1.0_WP,0.0_WP,n%alpha(k,i).gt.0.0_WP)
            wj=merge(1.0_WP,0.0_WP,n%alpha(k,i+1).gt.0.0_WP)
            n%fw(k,i)=min(wi,wj)
            n%fd(k,i)=abs(b(k,i+1)-b(k,i))
         end do
      end do
   end subroutine build_1d

   ! ---------------------------------------------------------------- 2D tilted slab
   !> Liquid fraction, phase barycentres, interface length and distances of the unit cell at (ic,jc) cut by the plane 2x-y=2c
   subroutine geom2d(ic,jc,c,al,bl,bg,sig,dl,dg)
      integer,  intent(in)  :: ic,jc
      real(WP), intent(in)  :: c
      real(WP), intent(out) :: al,bl(2),bg(2),sig,dl,dg
      real(WP) :: P(2,8),Pl(2,8),Pg(2,8),cl(2),cg(2),ag
      integer :: nl,ng
      P(:,1)=[ic-0.5_WP,jc-0.5_WP]; P(:,2)=[ic+0.5_WP,jc-0.5_WP]
      P(:,3)=[ic+0.5_WP,jc+0.5_WP]; P(:,4)=[ic-0.5_WP,jc+0.5_WP]
      P(:,5:8)=0.0_WP
      call clip(P,4,-1.0_WP,c,Pl,nl)
      call clip(P,4,+1.0_WP,c,Pg,ng)
      call poly_props(Pl,nl,al,cl)
      call poly_props(Pg,ng,ag,cg)
      bl=cl; bg=cg
      sig=0.0_WP; dl=0.0_WP; dg=0.0_WP
      if (al.gt.eps.and.ag.gt.eps) then
         sig=seglen(Pl,nl,c)
         dl=abs(phi(bl(1),bl(2),c)); dg=abs(phi(bg(1),bg(2),c))
      end if
   end subroutine geom2d

   !> Signed distance to the plane, gas positive
   real(WP) function phi(x,y,c)
      real(WP), intent(in) :: x,y,c
      phi=(2.0_WP*x-y-2.0_WP*c)/sqrt(5.0_WP)
   end function phi

   !> Length of the part of the plane inside the polygon: distance between the two farthest polygon vertices on the plane
   real(WP) function seglen(Pp,np,c)
      real(WP), intent(in) :: Pp(2,8),c
      integer,  intent(in) :: np
      integer :: i,j
      seglen=0.0_WP
      do i=1,np
         do j=i+1,np
            if (abs(phi(Pp(1,i),Pp(2,i),c)).lt.1.0e-12_WP.and.abs(phi(Pp(1,j),Pp(2,j),c)).lt.1.0e-12_WP) then
               seglen=max(seglen,sqrt((Pp(1,i)-Pp(1,j))**2+(Pp(2,i)-Pp(2,j))**2))
            end if
         end do
      end do
   end function seglen

   !> Sutherland-Hodgman clip of a convex polygon to s*phi>=0
   subroutine clip(Pin,nin,s,c,Pout,nout)
      real(WP), intent(in)  :: Pin(2,8),s,c
      integer,  intent(in)  :: nin
      real(WP), intent(out) :: Pout(2,8)
      integer,  intent(out) :: nout
      real(WP) :: fp,fq,Pp(2),Qq(2)
      integer :: e
      nout=0; Pout=0.0_WP
      do e=1,nin
         Pp=Pin(:,e); Qq=Pin(:,mod(e,nin)+1)
         fp=s*phi(Pp(1),Pp(2),c); fq=s*phi(Qq(1),Qq(2),c)
         if (fp.ge.0.0_WP) then
            nout=nout+1; Pout(:,nout)=Pp
         end if
         if ((fp.gt.0.0_WP.and.fq.lt.0.0_WP).or.(fp.lt.0.0_WP.and.fq.gt.0.0_WP)) then
            nout=nout+1; Pout(:,nout)=Pp+(Qq-Pp)*fp/(fp-fq)
         end if
      end do
   end subroutine clip

   !> Area and centroid of a polygon (area 0 and centroid at the vertex mean if degenerate)
   subroutine poly_props(Pp,np,area,cen)
      real(WP), intent(in)  :: Pp(2,8)
      integer,  intent(in)  :: np
      real(WP), intent(out) :: area,cen(2)
      real(WP) :: cr
      integer :: i,j
      area=0.0_WP; cen=0.0_WP
      do i=1,np
         j=mod(i,np)+1
         cr=Pp(1,i)*Pp(2,j)-Pp(1,j)*Pp(2,i)
         area=area+0.5_WP*cr
         cen=cen+(Pp(:,i)+Pp(:,j))*cr
      end do
      if (abs(area).gt.1.0e-300_WP) then
         cen=cen/(6.0_WP*area)
      else if (np.gt.0) then
         cen=[sum(Pp(1,1:np)),sum(Pp(2,1:np))]/real(np,WP)
      end if
   end subroutine poly_props

   !> Fraction of the segment (x0,y0)-(x1,y1) in liquid (k=1, phi<0) or gas (k=2)
   real(WP) function wseg(x0,y0,x1,y1,k,c)
      real(WP), intent(in) :: x0,y0,x1,y1,c
      integer,  intent(in) :: k
      real(WP) :: f0,f1,t,s
      s=merge(-1.0_WP,1.0_WP,k.eq.1)
      f0=s*phi(x0,y0,c); f1=s*phi(x1,y1,c)
      if (f0.ge.0.0_WP.and.f1.ge.0.0_WP) then
         wseg=1.0_WP
      else if (f0.le.0.0_WP.and.f1.le.0.0_WP) then
         wseg=0.0_WP
      else
         t=f0/(f0-f1)
         wseg=merge(1.0_WP-t,t,f0.ge.0.0_WP)
      end if
   end function wseg

   !> Cell data at (ic,jc): phase fractions (pure classes snapped), barycentres, sigma, d_l, d_g
   subroutine cell2d(ic,jc,c,al,bl,bg,sig,dl,dg,isif)
      integer,  intent(in)  :: ic,jc
      real(WP), intent(in)  :: c
      real(WP), intent(out) :: al,bl(2),bg(2),sig,dl,dg
      logical,  intent(out) :: isif
      call geom2d(ic,jc,c,al,bl,bg,sig,dl,dg)
      isif=(al.gt.eps.and.al.lt.1.0_WP-eps)
      if (.not.isif) then
         al=merge(1.0_WP,0.0_WP,al.ge.0.5_WP)
         bl=[real(ic,WP),real(jc,WP)]; bg=bl
         sig=0.0_WP; dl=0.0_WP; dg=0.0_WP
      end if
   end subroutine cell2d

   !> Wetted fraction of phase k on the face segment seen from a cell
   real(WP) function wcell(al,isif,k,x0,y0,x1,y1,c)
      real(WP), intent(in) :: al,x0,y0,x1,y1,c
      logical,  intent(in) :: isif
      integer,  intent(in) :: k
      if (isif) then
         wcell=wseg(x0,y0,x1,y1,k,c)
      else if (k.eq.1) then
         wcell=al
      else
         wcell=1.0_WP-al
      end if
   end function wcell

   !> Tilted slab with sheared periodicity, rows j=1,2, nx columns, offset c
   subroutine build_2d(n,nx,c)
      type(net), intent(out) :: n
      integer,   intent(in)  :: nx
      real(WP),  intent(in)  :: c
      integer :: i,j,id,f,k,idB,iB,jB,dirn,iA,jA
      real(WP) :: al,bl(2),bg(2),sig,dl,dg,bA(2,2),bB(2,2),x0,y0,x1,y1,wA,wB,alB,blB(2),bgB(2),sgB,dlB,dgB
      logical :: isif,isifB
      call net_init(n,2*nx,2*nx-2+nx+nx-1,2,1.0_WP)
      do j=1,2
         do i=1,nx
            id=(j-1)*nx+i
            call cell2d(i,j,c,al,bl,bg,sig,dl,dg,isif)
            n%alpha(1,id)=al; n%alpha(2,id)=1.0_WP-al
            n%rhoc(:,id)=rhoc; n%kc(:,id)=kk
            n%C(:,id)=n%alpha(:,id)*rhoc
            n%ifc(id)=isif
            n%RT(id)=0.0_WP
            if (isif) n%RT(id)=sig/(dl/kk(1)+dg/kk(2))
         end do
      end do
      f=0
      do dirn=1,3
         do j=1,2
            do i=1,nx
               select case (dirn)
               case (1)
                  if (i.eq.nx) cycle
                  iA=i; jA=j; iB=i+1; jB=j; idB=(j-1)*nx+i+1
                  x0=i+0.5_WP; y0=j-0.5_WP; x1=i+0.5_WP; y1=j+0.5_WP
               case (2)
                  if (j.ne.1) cycle
                  iA=i; jA=1; iB=i; jB=2; idB=nx+i
                  x0=i-0.5_WP; y0=1.5_WP; x1=i+0.5_WP; y1=1.5_WP
               case default
                  if (j.ne.2.or.i.eq.1) cycle
                  iA=i; jA=2; iB=i; jB=3; idB=i-1
                  x0=i-0.5_WP; y0=2.5_WP; x1=i+0.5_WP; y1=2.5_WP
               end select
               f=f+1
               n%fi(f)=(jA-1)*nx+iA; n%fj(f)=idB
               call cell2d(iA,jA,c,al,bl,bg,sig,dl,dg,isif)
               call cell2d(iB,jB,c,alB,blB,bgB,sgB,dlB,dgB,isifB)
               n%fint(f)=isif.or.isifB
               bA(:,1)=bl; bA(:,2)=bg; bB(:,1)=blB; bB(:,2)=bgB
               do k=1,2
                  wA=wcell(al,isif,k,x0,y0,x1,y1,c)
                  wB=wcell(alB,isifB,k,x0,y0,x1,y1,c)
                  n%fw(k,f)=min(wA,wB)
                  if (dirn.eq.1) then
                     n%fd(k,f)=abs(bB(1,k)-bA(1,k))
                  else
                     n%fd(k,f)=abs(bB(2,k)-bA(2,k))
                  end if
                  if (n%fd(k,f).le.0.0_WP) n%fd(k,f)=1.0_WP
               end do
            end do
         end do
      end do
      n%nf=f
   end subroutine build_2d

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

   !> Fraction of the interfacial-interfacial face-phases (over all steps) where the cap binds and the held-back heat HB
   subroutine fstr(st,s)
      real(WP),         intent(in)  :: st(4)
      character(len=*), intent(out) :: s
      if (st(1).gt.0.0_WP) then
         write(s,'(f6.3,a,f6.3)') st(2)/st(1),' ',st(3)/max(st(4),1.0e-300_WP)
      else
         s='  n/a'
      end if
   end subroutine fstr

   !> T2: tilted slab; mean E over 8 offsets for M5, CF3, CF03, CFE, CFEU, CF0U; cap-binding fraction and held-back heat HB of the five coupled variants
   subroutine t2()
      real(WP), parameter :: Ds(3)=[1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(4)=[1,2,4,8]
      type(net) :: n
      type(runres) :: r(5:16)
      real(WP) :: c,sm(5:16),hi(5:16),lo(5:16),st(5:16,4)
      integer :: in,id,m,mo,nx,ndiv(5:16),im
      character(len=14) :: s(12:16)
      print '(/,a)','== T2 tilted slab 1:2 (2D): mean over 8 offsets c=c0+m/8 of E [%]; liquid >=12 cells and gas >=8N+12 cells along the normal'
      print '(a)','     N      D       M5      CF3     CF03      CFE     CFEU     CF0U  | cap binds fraction, HB: CF3 | CF03 | CFE | CFEU | CF0U  | max T-1 over offsets: M5 CF3 CF03 CFE CFEU CF0U  | DIV counts'
      do in=1,4
         nx=17+ceiling((8*Ns(in)+12)*sqrt(5.0_WP)/2.0_WP)+2
         do id=1,3
            sm=0.0_WP; ndiv=0; hi=0.0_WP; lo=0.0_WP; st=0.0_WP
            do mo=0,7
               c=15.0_WP+real(mo,WP)/8.0_WP
               call build_2d(n,nx,c)
               do im=1,6
                  m=ML(im)
                  call run_net(n,Ns(in),Ds(id),m,1.0_WP/sqrt(5.0_WP),r(m))
                  call count_t5(r(m),m)
                  if (r(m)%div) then
                     ndiv(m)=ndiv(m)+1
                     cycle
                  end if
                  sm(m)=sm(m)+r(m)%E
                  hi(m)=max(hi(m),r(m)%hi); lo(m)=max(lo(m),r(m)%lo)
                  st(m,:)=st(m,:)+r(m)%st
               end do
            end do
            do m=12,16
               call fstr(st(m,:),s(m))
            end do
            print '(i6,es10.1,6f9.3,a,5(a,a),a,6es9.2,a,6i3)',Ns(in),Ds(id),100.0_WP*sm(ML)/8.0_WP,'  |',('  ',s(m),m=12,16),'  |',hi(ML),'  |',ndiv(ML)
         end do
      end do
   end subroutine t2

   !> T3: nearly empty phase; gas-minor (a = gas fraction) and liquid-minor (liquid fraction); range violations and DIV for the six methods
   subroutine t3()
      real(WP), parameter :: af(3)=[1.0e-3_WP,1.0e-4_WP,1.0e-5_WP],Ds(4)=[1.0e-4_WP,1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(3)=[2,4,8]
      type(net) :: n
      type(runres) :: r(5:16)
      integer :: ia,in,id,m,case_,im,nruns
      real(WP) :: hmax(5:16),lmax(5:16),dmax(5:16)
      integer :: nd(5:16)
      do case_=1,2
         hmax=0.0_WP; lmax=0.0_WP; dmax=0.0_WP; nd=0; nruns=0
         if (case_.eq.1) then
            print '(/,a)','== T3 gas-minor (a = gas fraction of the interface cell), 36 runs per method: summary of range violations max(T-1), max(0-T), DIV, max |E-E_M5| [%]'
         else
            print '(/,a)','== T3 liquid-minor (a = liquid fraction of the interface cell), 36 runs per method: same'
         end if
         do ia=1,3
            do in=1,3
               if (case_.eq.1) then
                  call build_1d(n,12,8*Ns(in)+12,1.0_WP-af(ia))
               else
                  call build_1d(n,12,8*Ns(in)+12,af(ia))
               end if
               do id=1,4
                  nruns=nruns+1
                  do im=1,6
                     m=ML(im)
                     call run_net(n,Ns(in),Ds(id),m,1.0_WP,r(m))
                     call count_t5(r(m),m)
                     if (r(m)%div) then
                        nd(m)=nd(m)+1
                     else
                        hmax(m)=max(hmax(m),r(m)%hi); lmax(m)=max(lmax(m),r(m)%lo)
                     end if
                  end do
                  do im=2,6
                     m=ML(im)
                     if (.not.(r(m)%div.or.r(5)%div)) dmax(m)=max(dmax(m),abs(100.0_WP*(r(m)%E-r(5)%E)))
                  end do
               end do
            end do
         end do
         print '(a,6a)','   method          ',(mname(ML(im)),'      ',im=1,6)
         print '(a,6es10.2)','   hi  max(T-1)    ',hmax(ML)
         print '(a,6es10.2)','   lo  max(0-T)    ',lmax(ML)
         print '(a,6i10)','   DIV runs        ',nd(ML)
         print '(a,6f10.3)','   max |E-E_M5| [%]',dmax(ML)
      end do
   end subroutine t3

   ! ---------------------------------------------------------------- T4
   subroutine t4()
      integer :: idim,is,nside,m,ii,im,k
      integer :: nviol(5:16),ncheck(5:16),nseedviol(5:16),nif,nv,nc_
      real(WP) :: maxex(5:16),maxrel(5:16),maxen(5:16),fdn_max,rmax,ex,en,exr,dt,fd,r_,target_
      real(WP) :: stT(5:16,4),chT(5:16,5)
      type(net) :: n
      real(WP), allocatable :: T(:,:),T1(:,:)
      character(len=14) :: sb
      call seed_rng()
      print '(/,a,i0,a)','== T4 random periodic networks (30% pure liquid, 30% pure gas, 40% interfacial, phase fractions down to 1e-6), ',nseed_use,' seeds each'
      print '(a)','   face diffusion number dt*kf*w/(d*Cmin) max = 5e4 (odd seeds) or 1e5 (even seeds); max dt/tau_T^V >= 1e8; one heat step, no step (a)'
      print '(a)','   bound: new T within the range of the start temperatures of both phases in the cell and in the cells within two faces; excess = absolute and relative to that range'
      print '(a)','   binding = fraction of interfacial-interfacial face-phases with H<HF; HB = sum (HF-H)|T_nb-T_eff| / sum HF|T_nb-T_eff|; (a) = cases beta > E_kk(actual)(1+1e-12), (b) = cases E_kk(actual)-sum H/C < -1e-12'
      do idim=2,3
         nside=merge(64,24,idim.eq.2)
         nviol=0; ncheck=0; nseedviol=0; maxex=0.0_WP; maxrel=0.0_WP; maxen=0.0_WP; nif=0; fdn_max=0.0_WP; rmax=1.0e300_WP
         stT=0.0_WP; chT=0.0_WP; chT(:,5)=huge(1.0_WP)
         do is=1,nseed_use
            target_=merge(5.0e4_WP,1.0e5_WP,mod(is,2).eq.1)
            call build(n,idim,nside,target_,dt,fd,r_)
            nif=nif+count(n%ifc)
            fdn_max=max(fdn_max,fd); rmax=min(rmax,r_)
            allocate(T(2,n%nc),T1(2,n%nc))
            do ii=1,n%nc
               T(1,ii)=unif(0.0_WP,1.0_WP); T(2,ii)=unif(0.0_WP,1.0_WP)
            end do
            do im=1,6
               m=ML(im)
               T1=T
               cfstat=0.0_WP; cfchk=[0.0_WP,0.0_WP,0.0_WP,0.0_WP,huge(1.0_WP)]
               call check(n,dt,m,T1,nv,nc_,ex,exr,en)
               stT(m,:)=stT(m,:)+cfstat
               chT(m,1:4)=chT(m,1:4)+cfchk(1:4); chT(m,5)=min(chT(m,5),cfchk(5))
               nviol(m)=nviol(m)+nv; ncheck(m)=ncheck(m)+nc_
               if (nv.gt.0) nseedviol(m)=nseedviol(m)+1
               maxex(m)=max(maxex(m),ex); maxrel(m)=max(maxrel(m),exr); maxen(m)=max(maxen(m),en)
            end do
            deallocate(T,T1)
         end do
         print '(/,a,i0,a,i0,a,i0,a)','   dim=',idim,' grid ',nside,' per side, ',nseed_use,' seeds'
         print '(a,i0,a,es9.2,a,es9.2)','   interfacial cells total ',nif,'   max face diffusion number ',fdn_max,'   smallest per-seed max dt/tau_T^V ',rmax
         print '(a)','   method  cell-phases   violations  seeds   max excess  max exc/range   binding     HB       energy   (a) tested/viol  (b) tested/viol   min(b) slack'
         do im=1,6
            m=ML(im)
            call fstr(stT(m,:),sb)
            print '(3x,a,i11,i11,a,i3,a,i0,2es13.3,3x,a,es10.2,2(f10.0,f8.0),es13.3)',mname(m),ncheck(m),nviol(m),'   ',nseedviol(m),'/',nseed_use,maxex(m),maxrel(m),trim(sb),maxen(m),chT(m,1),chT(m,2),chT(m,3),chT(m,4),merge(chT(m,5),0.0_WP,chT(m,3).gt.0.0_WP)
            en_max(m)=max(en_max(m),maxen(m))
            chkT4(idim-1,m,:)=chT(m,:)
         end do
         nviolT4(idim-1,:)=nviol
      end do
   end subroutine t4

   !> Random periodic network of side nside (2D or 3D), faces touching an interfacial cell flagged; dt and R_T set from the targets
   subroutine build(n,idim,nside,target_,dt,fdmax,rmaxo)
      type(net), intent(out) :: n
      integer,   intent(in)  :: idim,nside
      real(WP),  intent(in)  :: target_
      real(WP),  intent(out) :: dt,fdmax,rmaxo
      integer :: nc,id,nbr,dir,f,ph,q,ix(3),iy(3),idx
      real(WP) :: u,VF,rr(nside**idim),wmax,cmin,kf
      real(WP), allocatable :: Sg(:),dl(:),dg(:)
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
      wmax=0.0_WP
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         do ph=1,2
            if (n%fw(ph,f).le.0.0_WP) cycle
            cmin=min(n%C(ph,n%fi(f)),n%C(ph,n%fj(f)))
            kf=0.0_WP
            if (n%kc(ph,n%fi(f)).gt.0.0_WP.and.n%kc(ph,n%fj(f)).gt.0.0_WP) kf=2.0_WP*n%kc(ph,n%fi(f))*n%kc(ph,n%fj(f))/(n%kc(ph,n%fi(f))+n%kc(ph,n%fj(f)))
            wmax=max(wmax,kf*n%fw(ph,f)/(n%fd(ph,f)*cmin))
         end do
      end do
      dt=target_/wmax
      fdmax=dt*wmax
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

   !> One heat step; count cell-phases outside the two-face range of start temperatures; energy error
   subroutine check(n,dt,m,T,nviol,ncheck,maxex,maxrel,en)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      integer,   intent(in)    :: m
      real(WP),  intent(inout) :: T(2,n%nc)
      integer,   intent(out)   :: nviol,ncheck
      real(WP),  intent(out)   :: maxex,maxrel,en
      real(WP), parameter :: tol=1.0e-14_WP
      real(WP) :: T0(2,n%nc),lo(n%nc),hi(n%nc),lo2(n%nc),hi2(n%nc),ex
      real(QP) :: E0,E1,Ea
      integer :: i,j,f,k
      T0=T
      call net_step(n,dt,m,T)
      lo=huge(1.0_WP); hi=-huge(1.0_WP)
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).gt.0.0_WP) then
               lo(i)=min(lo(i),T0(k,i)); hi(i)=max(hi(i),T0(k,i))
            end if
         end do
      end do
      lo2=lo; hi2=hi
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            if (n%C(k,j).gt.0.0_WP) then
               lo2(i)=min(lo2(i),T0(k,j)); hi2(i)=max(hi2(i),T0(k,j))
            end if
            if (n%C(k,i).gt.0.0_WP) then
               lo2(j)=min(lo2(j),T0(k,i)); hi2(j)=max(hi2(j),T0(k,i))
            end if
         end do
      end do
      ! second ring: union of the one-ring ranges of the cell and of its neighbours across the faces of the step
      lo=lo2; hi=hi2
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         lo(i)=min(lo(i),lo2(j)); hi(i)=max(hi(i),hi2(j))
         lo(j)=min(lo(j),lo2(i)); hi(j)=max(hi(j),hi2(i))
      end do
      nviol=0; ncheck=0; maxex=0.0_WP; maxrel=0.0_WP; E0=0.0_QP; E1=0.0_QP; Ea=0.0_QP
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).le.0.0_WP) cycle
            ncheck=ncheck+1
            ex=max(lo(i)-T(k,i),T(k,i)-hi(i))
            if (.not.(ex.le.tol)) then
               nviol=nviol+1
               if (ex.eq.ex) then
                  maxex=max(maxex,ex)
                  maxrel=max(maxrel,ex/max(hi(i)-lo(i),1.0e-300_WP))
               else
                  maxex=huge(1.0_WP); maxrel=huge(1.0_WP)
               end if
            end if
            E0=E0+real(n%C(k,i),QP)*real(T0(k,i),QP); E1=E1+real(n%C(k,i),QP)*real(T(k,i),QP); Ea=Ea+real(n%C(k,i),QP)*abs(real(T0(k,i),QP))
         end do
      end do
      en=real(abs(E1-E0)/Ea,WP)
      if (.not.(en.eq.en)) en=huge(1.0_WP)
   end subroutine check

   subroutine verdicts()
      integer :: m
      logical :: ok
      do m=12,16
         print '(a,a,a,es10.3,a,l1)','KEY energy ',mname(m),' max over all runs (T2/T3 total energy, T4 step) ',en_max(m),'  <=1e-12: ',en_max(m).le.1.0e-12_WP
      end do
      print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)','KEY T4 bound violations (dim2/dim3): CF3 ',nviolT4(1,12),'/',nviolT4(2,12),'; CF03 ',nviolT4(1,13),'/',nviolT4(2,13),'; CFE ',nviolT4(1,14),'/',nviolT4(2,14)
      print '(a,i0,a,i0,a,i0,a,i0)','KEY T4 bound violations (dim2/dim3): CFEU ',nviolT4(1,15),'/',nviolT4(2,15),'; CF0U ',nviolT4(1,16),'/',nviolT4(2,16)
      ok=.true.
      do m=14,15
         if (nviolT4(1,m)+nviolT4(2,m).ne.0.or.en_max(m).gt.1.0e-12_WP.or.chkT4(1,m,2)+chkT4(2,m,2)+chkT4(1,m,4)+chkT4(2,m,4).ne.0.0_WP) ok=.false.
      end do
      print '(a,l1)','VERDICT R4 CFE and CFEU: 0 T4 violations, energy <=1e-12, checks (a),(b) 0: pass=',ok
   end subroutine verdicts

end program test_cf_net4
