!> T1 aligned slab, T2 tilted slab 1:2, T3 nearly empty phase, T5 heat budget of the M0 runs. Usage: test_grids [full|t5]
program test_grids
   use precision, only: WP
   use heat_net,  only: net,net_init,net_cond_a,net_heat_b,net_heat_b4,net_step_M23
   implicit none
   integer,  parameter :: QP=selected_real_kind(30)
   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP
   real(WP), parameter :: rhoc(2)=[4855.0_WP,1.0_WP],kk(2)=[23.08_WP,1.0_WP]
   real(WP), parameter :: eps=1.0e-12_WP
   character(len=4), parameter :: mname(0:4)=['M0  ','M1  ','M2  ','M3  ','M4  ']

   type :: runres
      real(WP) :: E=0.0_WP,hi=0.0_WP,lo=0.0_WP,bud=0.0_WP,bud2=0.0_WP,tot=0.0_WP,ends=0.0_WP
      logical  :: div=.false.
   end type runres

   character(len=8) :: mode
   real(WP) :: bud_max(0:4),bud2_max(0:4),tot_max(0:4)
   integer :: nT5(0:4),ms(4),nm,mT5

   mode='full'
   if (command_argument_count().ge.1) call get_command_argument(1,mode)
   bud_max=0.0_WP; bud2_max=0.0_WP; tot_max=0.0_WP; nT5=0
   select case (trim(mode))
   case ('t5')
      call t5_only()
      call t5_report(0)
      call t5_report(4)
   case ('m4')
      ms=[0,4,0,0]; nm=2; mT5=4
      call t1()
      call t2()
      call t3()
      call t5_report(4)
   case default
      ms=[0,1,2,3]; nm=4; mT5=0
      call t1()
      call t2()
      call t3()
      call t5_report(0)
   end select

contains

   !> Format a table entry: percent error or DIV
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

   !> Advance one step with method m (0 M0, 1 M1, 2 M2, 3 M3); Qs = exchange heat of the step (M0/M1)
   subroutine advance(n,dt,m,T,Qs)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      integer,   intent(in)    :: m
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP),  intent(out)   :: Qs
      Qs=0.0_WP
      select case (m)
      case (0)
         call net_cond_a(n,dt,T)
         call net_heat_b(n,dt,.true.,T,Qs)
      case (1)
         call net_cond_a(n,dt,T)
         call net_heat_b(n,dt,.false.,T,Qs)
      case (4)
         call net_cond_a(n,dt,T)
         call net_heat_b4(n,dt,T,Qs)
      case (2)
         call net_step_M23(n,dt,.true.,T)
      case (3)
         call net_step_M23(n,dt,.false.,T)
      end select
   end subroutine advance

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
      if (r%div) return
      Eg=0.0_QP; El=0.0_QP
      do i=1,n%nc
         Eg=Eg+real(n%C(2,i),QP)*real(T(2,i),QP)
         El=El+real(n%C(1,i),QP)*real(T(1,i),QP)
      end do
      Etot=El+Eg
      r%E=real(Eg,WP)*qscale/Qexact(real(N_,WP)**2)-1.0_WP
      if (m.eq.0.or.m.eq.4) then
         r%bud=real(abs((El0-El)-Qsum)/Qsum,WP)
         r%bud2=real(abs((El0-El)-Qsum)/El0,WP)
         r%tot=real(abs(Etot-Etot0)/El0,WP)
         ! far ends: first liquid cell and last gas cell against their initial values
         r%ends=max(abs(T(1,1)-1.0_WP),abs(T(2,n%nc)))
      else
         r%ends=max(abs(T(1,1)-1.0_WP),abs(T(2,n%nc)))
      end if
   end subroutine run_net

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

   !> T1: aligned slab
   subroutine t1()
      real(WP), parameter :: af(3)=[0.5_WP,0.1_WP,0.9_WP],Ds(3)=[1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(3)=[2,4,8]
      type(net) :: n
      type(runres) :: r(0:4)
      integer :: ia,in,id,m,im
      character(len=60) :: line
      print '(a)','== T1 aligned slab (1D): error E=Q_num/Q_ex-1 [%] of the gas energy gain; a = gas fraction of the interface cell; liquid 12 cells, gas 8N+12'
      print '(a,4(a,a,a))','     a     N      D  ',('        ',mname(ms(im)),'   ',im=1,nm)
      do ia=1,3
         do in=1,3
            call build_1d(n,12,8*Ns(in)+12,1.0_WP-af(ia))
            do id=1,3
               do im=1,nm
                  call run_net(n,Ns(in),Ds(id),ms(im),1.0_WP,r(ms(im)))
               end do
               line=''
               do im=1,nm
                  line=trim(line)//fE(r(ms(im)))
               end do
               print '(f6.2,i6,es10.1,a,es12.2)',af(ia),Ns(in),Ds(id),trim(line)//'  ',r(ms(nm))%ends
               call count_t5(r(mT5),mT5)
            end do
         end do
      end do
   end subroutine t1

   subroutine count_t5(r,m)
      type(runres), intent(in) :: r
      integer,      intent(in) :: m
      if (r%div) return
      bud_max(m)=max(bud_max(m),r%bud); bud2_max(m)=max(bud2_max(m),r%bud2); tot_max(m)=max(tot_max(m),r%tot); nT5(m)=nT5(m)+1
   end subroutine count_t5

   subroutine t5_report(m)
      integer, intent(in) :: m
      print '(/,a,i0,a)','== T5 heat budget of the M',m,' runs (T1 and T3, per unit area)'
      print '(a,i0,a,es10.3)','   runs ',nT5(m),'   max |liquid energy loss - sum Q|/sum Q (spec; conditioned by El0/sum Q): ',bud_max(m)
      print '(a,es10.3,a,es10.3)','   max |liquid energy loss - sum Q|/(initial liquid energy): ',bud2_max(m),'   max |total energy change|/(initial liquid energy): ',tot_max(m)
      if (m.eq.0) then
         print '(a,l1)','VERDICT T5 pass=',bud2_max(m).le.1.0e-12_WP.and.tot_max(m).le.1.0e-12_WP
      else
         print '(a,l1)','VERDICT T5M4 pass=',bud2_max(m).le.1.0e-10_WP.and.tot_max(m).le.1.0e-10_WP
      end if
   end subroutine t5_report

   !> T3: nearly empty phase; gas-minor (a = gas fraction) and liquid-minor (liquid fraction)
   subroutine t3()
      real(WP), parameter :: af(3)=[1.0e-3_WP,1.0e-4_WP,1.0e-5_WP],Ds(3)=[1.0e-4_WP,1.0e-3_WP,1.0e-2_WP]
      integer, parameter :: Ns(3)=[2,4,8]
      type(net) :: n
      type(runres) :: r(0:4)
      integer :: ia,in,id,m,case_,im
      do case_=1,2
         if (case_.eq.1) then
            print '(/,a)','== T3 gas-minor: gas fraction a of the interface cell; E [%] and range violations max(T-1), max(0-T) per method'
         else
            print '(/,a)','== T3 liquid-minor (report only): liquid fraction a of the interface cell; E [%] and range violations'
         end if
         print '(a)','     a     N      D   meth        E[%]   max(T-1)   max(0-T)   far-end dev'
         do ia=1,3
            do in=1,3
               if (case_.eq.1) then
                  call build_1d(n,12,8*Ns(in)+12,1.0_WP-af(ia))
               else
                  call build_1d(n,12,8*Ns(in)+12,af(ia))
               end if
               do id=1,3
                  do im=1,nm
                     m=ms(im)
                     call run_net(n,Ns(in),Ds(id),m,1.0_WP,r(m))
                     if (r(m)%div) then
                        print '(es8.0,i6,es10.1,3x,a,a,a)',af(ia),Ns(in),Ds(id),mname(m),'        DIV','   diverged (|T|>1e100)'
                     else
                        print '(es8.0,i6,es10.1,3x,a,f11.3,2es11.2,es12.2)',af(ia),Ns(in),Ds(id),mname(m),100.0_WP*r(m)%E,r(m)%hi,r(m)%lo,r(m)%ends
                     end if
                  end do
                  call count_t5(r(mT5),mT5)
               end do
            end do
         end do
      end do
   end subroutine t3

   !> Reduced set for the fault matrix: M0 budgets only
   subroutine t5_only()
      type(net) :: n
      type(runres) :: r
      integer :: i,m
      real(WP), parameter :: fl(4)=[0.5_WP,0.1_WP,1.0e-3_WP,1.0e-5_WP]
      do m=0,4,4
         do i=1,4
            call build_1d(n,12,8*2+12,1.0_WP-fl(i))
            call run_net(n,2,1.0e-2_WP,m,1.0_WP,r)
            call count_t5(r,m)
            call build_1d(n,12,8*4+12,fl(i))
            call run_net(n,4,1.0e-2_WP,m,1.0_WP,r)
            call count_t5(r,m)
         end do
      end do
   end subroutine t5_only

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
      integer :: i,j,id,nf,f,k,idB,iB,jB,dirn,iA,jA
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

   !> T2: tilted slab
   subroutine t2()
      real(WP), parameter :: Ds(3)=[1.0e-3_WP,1.0e-2_WP,0.1_WP]
      integer, parameter :: Ns(4)=[1,2,4,8]
      type(net) :: n
      type(runres) :: r
      real(WP) :: c,sm(0:4),mn(0:4),mx(0:4),endmax
      integer :: in,id,m,mo,nx,ndiv(0:4),im
      print '(/,a)','== T2 tilted slab 1:2 (2D): E [%] over 8 offsets c=c0+m/8, m=0..7 (mean, min, max); liquid >=12 cells and gas >=8N+12 cells along the normal'
      print '(a)','     N      D  meth        mean         min         max   far-end dev'
      do in=1,4
         nx=17+ceiling((8*Ns(in)+12)*sqrt(5.0_WP)/2.0_WP)+2
         do id=1,3
            sm=0.0_WP; mn=1.0e30_WP; mx=-1.0e30_WP; ndiv=0; endmax=0.0_WP
            do mo=0,7
               c=15.0_WP+real(mo,WP)/8.0_WP
               call build_2d(n,nx,c)
               do im=1,nm
                  m=ms(im)
                  call run_net(n,Ns(in),Ds(id),m,1.0_WP/sqrt(5.0_WP),r)
                  if (r%div) then
                     ndiv(m)=ndiv(m)+1
                     cycle
                  end if
                  sm(m)=sm(m)+r%E; mn(m)=min(mn(m),r%E); mx(m)=max(mx(m),r%E); endmax=max(endmax,r%ends)
               end do
            end do
            do im=1,nm
               m=ms(im)
               if (ndiv(m).gt.0) then
                  print '(i6,es10.1,3x,a,a)',Ns(in),Ds(id),mname(m),'        DIV'
               else
                  print '(i6,es10.1,3x,a,3f12.3,es12.2)',Ns(in),Ds(id),mname(m),100.0_WP*sm(m)/8.0_WP,100.0_WP*mn(m),100.0_WP*mx(m),endmax
               end if
            end do
         end do
      end do
   end subroutine t2

end program test_grids
