!> R2b (network part) and R2c: SPEC_S3 T1-T5 with M5, CF (round 1), CF(closed)=CFc and CF-0(closed)=CF0c; held-back heat of the receiver cap on the
!> interfacial-interfacial faces. Grid model, geometry and run structure as test_cf_net (copied from ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/test_grids.f90 and
!> test_t4.f90). Usage: test_cf_net2 [fault 0..14] [quick]
program test_cf_net2
   use precision, only: WP
   use cf_tools,  only: cf_fault,cf_uscale
   use cf_net,    only: net,net_init,net_cond_a,net_step,M5,CF,CF0,CFC,CF0C,cfstat
   implicit none
   integer,  parameter :: QP=selected_real_kind(30)
   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP
   real(WP), parameter :: rhoc(2)=[4855.0_WP,1.0_WP],kk(2)=[23.08_WP,1.0_WP]
   real(WP), parameter :: eps=1.0e-12_WP
   character(len=4), parameter :: mname(5:11)=['M5  ','CF  ','CF-0','CFc ','CF0c','CFcb','CF0b']

   type :: runres
      real(WP) :: E=0.0_WP,hi=0.0_WP,lo=0.0_WP,bud2=0.0_WP,tot=0.0_WP,ends=0.0_WP,st(4)=0.0_WP
      logical  :: div=.false.
      real(WP), allocatable :: Tf(:,:)
   end type runres

   character(len=16) :: arg
   real(WP) :: bud_max(5:11),tot_max(5:11),farmax,d86_T123,en_max(5:11)
   integer  :: nT5(5:11),nseed_use,nviolT4(2,5:11)
   logical  :: quick

   cf_fault=0; quick=.false.; nseed_use=20
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   if (command_argument_count().ge.2) quick=.true.
   if (quick) nseed_use=5
   bud_max=0.0_WP; tot_max=0.0_WP; nT5=0; farmax=0.0_WP; d86_T123=0.0_WP; en_max=0.0_WP; nviolT4=0
   print '(a,i0)','##### R2b/R2c networks (closed form), planted fault index ',cf_fault
   call t1()
   if (.not.quick) call t2()
   if (.not.quick) call t3()
   call t5_report()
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

   subroutine advance(n,dt,m,T,Qs)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      integer,   intent(in)    :: m
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP),  intent(out)   :: Qs
      call net_cond_a(n,dt,T)
      call net_step(n,dt,m,T,Qs)
   end subroutine advance

   !> Max |T_a-T_b| over the final temperatures of two runs (the start range is 1)
   real(WP) function dTf(ra,rb)
      type(runres), intent(in) :: ra,rb
      dTf=0.0_WP
      if (ra%div.or.rb%div) return
      dTf=maxval(abs(ra%Tf-rb%Tf))
   end function dTf

   !> Time loop N^2/D steps of dt=D from T_l=1,T_g=0; error of the gas energy gain against Q_ex, range violations, budgets, face statistics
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
         call advance(n,D,m,T,Qs)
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
      bud_max(m)=max(bud_max(m),r%bud2); tot_max(m)=max(tot_max(m),r%tot); nT5(m)=nT5(m)+1
      en_max(m)=max(en_max(m),r%bud2,r%tot)
   end subroutine count_t5

   subroutine t5_report()
      integer :: m
      print '(/,a)','== T5 heat budget of the runs of T1 and T3 (per unit area, over the initial liquid energy)'
      do m=5,11
         if (nT5(m).eq.0) cycle
         print '(3x,a,a,i4,a,es10.3,a,es10.3)',mname(m),' runs ',nT5(m),'  max |liquid energy loss - sum Q|/El0 ',bud_max(m),'  max |total energy change|/El0 ',tot_max(m)
      end do
   end subroutine t5_report

   !> Fraction of the interfacial-interfacial face-phases (over all steps) where the cap binds and the held-back heat HB
   subroutine fstr(st,s)
      real(WP),         intent(in)  :: st(4)
      character(len=*), intent(out) :: s
      if (st(1).gt.0.0_WP) then
         write(s,'(a,es9.2,a,es9.2,a,es9.2,a)') 'ii ',st(1),' bind ',st(2)/st(1),' HB ',st(3)/max(st(4),1.0e-300_WP),' '
      else
         s='ii 0 (no interfacial-interfacial face)'
      end if
   end subroutine fstr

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

   !> T1: aligned slab, methods M5, CF (round 1), CFc, CF0c
   subroutine t1()
      real(WP), parameter :: af(3)=[0.5_WP,0.1_WP,0.9_WP],Ds(3)=[1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(3)=[2,4,8]
      type(net) :: n
      type(runres) :: r(5:11)
      integer :: ia,in,id,m
      real(WP) :: dmax,d86
      dmax=0.0_WP; d86=0.0_WP
      print '(a)','== T1 aligned slab (1D): E=Q_num/Q_ex-1 [%] of the gas energy gain; a = gas fraction of the interface cell; liquid 12 cells, gas 8N+12 cells'
      print '(a)','     a     N      D        M5      CF(r1)       CFc       CF0c       CFcb       CF0b   CFc-M5 [%]   max|T(CFc)-T(CF r1)| over cells'
      do ia=1,3
         do in=1,3
            call build_1d(n,12,8*Ns(in)+12,1.0_WP-af(ia))
            do id=1,3
               do m=5,11
                  if (m.eq.7) cycle
                  call run_net(n,Ns(in),Ds(id),m,1.0_WP,r(m))
                  call count_t5(r(m),m)
                  farmax=max(farmax,r(m)%ends)
               end do
               print '(f6.2,i6,es10.1,6a,f11.3,es14.2)',af(ia),Ns(in),Ds(id),fE(r(5)),fE(r(6)),fE(r(8)),fE(r(9)),fE(r(10)),fE(r(11)),100.0_WP*(r(8)%E-r(5)%E),dTf(r(8),r(6))
               dmax=max(dmax,abs(100.0_WP*(r(8)%E-r(5)%E)))
               d86=max(d86,dTf(r(8),r(6)))
            end do
         end do
      end do
      d86_T123=max(d86_T123,d86)
      print '(a,f8.3,a,es10.3)','   max |CFc-M5| over T1: ',dmax,' %   max |T(CFc)-T(CF r1)| over T1: ',d86
   end subroutine t1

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

   !> T2: tilted slab; M5, CFc, CF0c mean E over 8 offsets, CFc-CF(r1) on cells, held-back heat of the receiver cap
   subroutine t2()
      real(WP), parameter :: Ds(3)=[1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(4)=[1,2,4,8]
      type(net) :: n
      type(runres) :: r(5:11)
      real(WP) :: c,sm(5:11),endmax,dmax,d86,hi(5:11),lo(5:11),st(5:11,4)
      integer :: in,id,m,mo,nx,ndiv(5:11)
      character(len=70) :: s8,s9
      dmax=0.0_WP; d86=0.0_WP
      print '(/,a)','== T2 tilted slab 1:2 (2D): mean over 8 offsets c=c0+m/8 of E [%]; liquid >=12 cells and gas >=8N+12 cells along the normal'
      print '(a)','     N      D     M5 mean  CFc mean  CF0c mean  CFcb mean CF0b mean  CFc-M5   max|T(CFc)-T(CF r1)|   max T-1 (M5,CFc,CF0c,CFcb,CF0b) | interfacial-interfacial faces: CFc | CF0c'
      do in=1,4
         nx=17+ceiling((8*Ns(in)+12)*sqrt(5.0_WP)/2.0_WP)+2
         do id=1,3
            sm=0.0_WP; ndiv=0; endmax=0.0_WP; hi=0.0_WP; lo=0.0_WP; st=0.0_WP; d86=0.0_WP
            do mo=0,7
               c=15.0_WP+real(mo,WP)/8.0_WP
               call build_2d(n,nx,c)
               do m=5,11
                  if (m.eq.7) cycle
                  call run_net(n,Ns(in),Ds(id),m,1.0_WP/sqrt(5.0_WP),r(m))
                  call count_t5(r(m),m)
                  if (r(m)%div) then
                     ndiv(m)=ndiv(m)+1
                     cycle
                  end if
                  sm(m)=sm(m)+r(m)%E; endmax=max(endmax,r(m)%ends)
                  hi(m)=max(hi(m),r(m)%hi); lo(m)=max(lo(m),r(m)%lo)
                  st(m,:)=st(m,:)+r(m)%st
               end do
               d86=max(d86,dTf(r(8),r(6)))
            end do
            if (any(ndiv.gt.0)) then
               print '(i6,es10.1,a,7i4)',Ns(in),Ds(id),'   DIV (M5,CF,CF-0,CFc,CF0c,CFcb,CF0b counts)',ndiv(5:11)
            else
               call fstr(st(8,:),s8); call fstr(st(9,:),s9)
               print '(i6,es10.1,5f10.3,f10.3,es14.2,5es10.2,2x,a,2x,a)',Ns(in),Ds(id),100.0_WP*sm(5)/8.0_WP,100.0_WP*sm(8)/8.0_WP,100.0_WP*sm(9)/8.0_WP,100.0_WP*sm(10)/8.0_WP,100.0_WP*sm(11)/8.0_WP, &
               &    100.0_WP*(sm(8)-sm(5))/8.0_WP,d86,hi(5),hi(8),hi(9),hi(10),hi(11),trim(s8),trim(s9)
               dmax=max(dmax,abs(100.0_WP*(sm(8)-sm(5))/8.0_WP))
            end if
            d86_T123=max(d86_T123,d86)
         end do
      end do
      print '(a,f8.3,a)','   max |CFc-M5| of the offset means over T2: ',dmax,' %'
   end subroutine t2

   !> T3: nearly empty phase; gas-minor (a = gas fraction) and liquid-minor (liquid fraction); M5, CFc, CF0c; D includes 0.1
   subroutine t3()
      real(WP), parameter :: af(3)=[1.0e-3_WP,1.0e-4_WP,1.0e-5_WP],Ds(4)=[1.0e-4_WP,1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(3)=[2,4,8]
      type(net) :: n
      type(runres) :: r(5:11)
      integer :: ia,in,id,m,case_
      real(WP) :: hmax(5:11,2),lmax(5:11,2),dmax(2),d86
      integer :: nd(5:11,2)
      hmax=0.0_WP; lmax=0.0_WP; dmax=0.0_WP; nd=0; d86=0.0_WP
      do case_=1,2
         if (case_.eq.1) then
            print '(/,a)','== T3 gas-minor: gas fraction a of the interface cell; E [%] of M5, CFc, CF0c, and range violations max(T-1), max(0-T) of each (1D: no interfacial-interfacial face)'
         else
            print '(/,a)','== T3 liquid-minor: liquid fraction a of the interface cell; same columns'
         end if
         print '(a)','     a     N      D     E M5     E CFc    E CF0c   E CFcb   E CF0b  | hi M5    hi CFc   hi CF0c  hi CFcb   hi CF0b  | lo M5    lo CFc   lo CF0c  lo CFcb   lo CF0b  | max|T(CFc)-T(CF r1)|'
         do ia=1,3
            do in=1,3
               if (case_.eq.1) then
                  call build_1d(n,12,8*Ns(in)+12,1.0_WP-af(ia))
               else
                  call build_1d(n,12,8*Ns(in)+12,af(ia))
               end if
               do id=1,4
                  do m=5,11
                     if (m.eq.7) cycle
                     call run_net(n,Ns(in),Ds(id),m,1.0_WP,r(m))
                     call count_t5(r(m),m)
                     if (r(m)%div) then
                        nd(m,case_)=nd(m,case_)+1
                     else
                        hmax(m,case_)=max(hmax(m,case_),r(m)%hi); lmax(m,case_)=max(lmax(m,case_),r(m)%lo)
                     end if
                  end do
                  print '(es8.0,i4,es9.1,5a,a,5es10.2,a,5es10.2,es12.2)',af(ia),Ns(in),Ds(id),fE(r(5)),fE(r(8)),fE(r(9)),fE(r(10)),fE(r(11)),' |',r(5)%hi,r(8)%hi,r(9)%hi,r(10)%hi,r(11)%hi,' |',r(5)%lo,r(8)%lo,r(9)%lo,r(10)%lo,r(11)%lo,dTf(r(8),r(6))
                  dmax(case_)=max(dmax(case_),abs(100.0_WP*(r(8)%E-r(5)%E)))
                  d86=max(d86,dTf(r(8),r(6)))
               end do
            end do
         end do
         print '(a,5es10.2,a,5es10.2,a,7i3)','   max range violation hi (M5,CFc,CF0c,CFcb,CF0b): ',hmax((/5,8,9,10,11/),case_),'   lo: ',lmax((/5,8,9,10,11/),case_),'   DIV runs (M5,CF,CF-0,CFc,CF0c,CFcb,CF0b): ',nd(5:11,case_)
         print '(a,f9.3,a)','   max |CFc-M5| of E: ',dmax(case_),' %'
      end do
      d86_T123=max(d86_T123,d86)
      print '(a,es10.3)','   max |T(CFc)-T(CF r1)| over T3: ',d86
   end subroutine t3

   ! ---------------------------------------------------------------- T4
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

   subroutine t4()
      integer :: idim,is,nside,m,ii
      integer :: nviol(5:11),ncheck(5:11),nseedviol(5:11),nif,nv,nc_
      real(WP) :: maxex(5:11),maxrel(5:11),maxen(5:11),fdn_max,rmax,ex,en,exr,dt,fd,r_,target_,d86,st(5:11,4)
      type(net) :: n
      real(WP), allocatable :: T(:,:),T1(:,:),Tm(:,:,:)
      character(len=70) :: s8,s9
      call seed_rng()
      print '(/,a,i0,a)','== T4 random periodic networks (30% pure liquid, 30% pure gas, 40% interfacial, phase fractions down to 1e-6), ',nseed_use,' seeds each'
      print '(a)','   face diffusion number dt*kf*w/(d*Cmin) max = 5e4 (odd seeds) or 1e5 (even seeds); max dt/tau_T^V >= 1e8; one heat step, no step (a)'
      print '(a)','   bound: new T within the range of the start temperatures of both phases in the cell and in the cells within two faces; excess = absolute and relative to that range'
      do idim=2,3
         nside=merge(64,24,idim.eq.2)
         nviol=0; ncheck=0; nseedviol=0; maxex=0.0_WP; maxrel=0.0_WP; maxen=0.0_WP; nif=0; fdn_max=0.0_WP; rmax=1.0e300_WP; d86=0.0_WP; st=0.0_WP
         do is=1,nseed_use
            target_=merge(5.0e4_WP,1.0e5_WP,mod(is,2).eq.1)
            call build(n,idim,nside,target_,dt,fd,r_)
            nif=nif+count(n%ifc)
            fdn_max=max(fdn_max,fd); rmax=min(rmax,r_)
            allocate(T(2,n%nc),T1(2,n%nc),Tm(2,n%nc,5:11))
            do ii=1,n%nc
               T(1,ii)=unif(0.0_WP,1.0_WP); T(2,ii)=unif(0.0_WP,1.0_WP)
            end do
            do m=5,11
               T1=T
               cfstat=0.0_WP
               call check(n,dt,m,T1,nv,nc_,ex,exr,en)
               st(m,:)=st(m,:)+cfstat
               Tm(:,:,m)=T1
               nviol(m)=nviol(m)+nv; ncheck(m)=ncheck(m)+nc_
               if (nv.gt.0) nseedviol(m)=nseedviol(m)+1
               maxex(m)=max(maxex(m),ex); maxrel(m)=max(maxrel(m),exr); maxen(m)=max(maxen(m),en)
            end do
            d86=max(d86,maxval(abs(Tm(:,:,8)-Tm(:,:,6))))
            deallocate(T,T1,Tm)
         end do
         print '(/,a,i0,a,i0,a,i0,a)','   dim=',idim,' grid ',nside,' per side, ',nseed_use,' seeds'
         print '(a,i0,a,es9.2,a,es9.2)','   interfacial cells total ',nif,'   max face diffusion number ',fdn_max,'   smallest per-seed max dt/tau_T^V ',rmax
         do m=5,11
            print '(3x,a,a,i8,a,i8,a,i0,a,i0,a,es10.3,a,es10.3,a,es10.3)',mname(m),' cell-phases checked ',ncheck(m),'  bound violations ',nviol(m),'  seeds with violation ',nseedviol(m),'/',nseed_use,'  max excess ',maxex(m),'  max excess/range ',maxrel(m),'  max energy err ',maxen(m)
            en_max(m)=max(en_max(m),maxen(m))
            if (m.ge.8) then
               call fstr(st(m,:),s8)
               print '(6x,a,a)','interfacial-interfacial faces (all seeds): ',trim(s8)
            end if
         end do
         print '(a,es10.3)','   max |T(CFc)-T(CF r1)| over all cells after the step (start range 1): ',d86
         if (idim.eq.2) then
            nviolT4(1,:)=nviol
         else
            nviolT4(2,:)=nviol
         end if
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
      logical :: okE,ok86
      integer :: m
      okE=.true.
      do m=5,11
         if (m.eq.7) cycle
         print '(a,a,a,es10.3,a,l1)','KEY energy ',mname(m),' max over all runs (T1-T3 budget, T4 step) ',en_max(m),'  <=1e-12: ',en_max(m).le.1.0e-12_WP
      end do
      okE=en_max(8).le.1.0e-12_WP.and.en_max(9).le.1.0e-12_WP
      ok86=d86_T123.lt.1.0e-9_WP
      print '(a,l1)','VERDICT R2c energy of CFc and CF0c <=1e-12 in every run pass=',okE
      print '(a,es10.3,a,l1)','VERDICT R2b |CFc-CF(r1)| over cells in T1-T3 (',d86_T123,') <1e-9 pass=',ok86
      print '(a,i0,a,i0)','VERDICT R2c T4 CFc bound violations (0 expected for a pass): dim2 ',nviolT4(1,8),' dim3 ',nviolT4(2,8)
      print '(a,i0,a,i0)','KEY T4 CF0c bound violations: dim2 ',nviolT4(1,9),' dim3 ',nviolT4(2,9)
      print '(a,i0,a,i0,a,i0,a,i0)','KEY T4 diagnostic dUT from energy balance: CFcb violations dim2 ',nviolT4(1,10),' dim3 ',nviolT4(2,10),'; CF0b dim2 ',nviolT4(1,11),' dim3 ',nviolT4(2,11)
      print '(a,es10.3)','KEY R2b d86 ',d86_T123
   end subroutine verdicts

end program test_cf_net2
