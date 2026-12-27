!> Standalone driver of gas_supply_tools: reads data/<name>.in written by compare.py, writes data/<name>.out
module io
   use precision, only: WP
   implicit none
   integer, parameter :: ui=11,uo=12
contains
   subroutine open_case(name)
      character(len=*), intent(in) :: name
      open(ui,file='data/'//name//'.in',access='stream',form='unformatted',status='old')
      open(uo,file='data/'//name//'.out',access='stream',form='unformatted',status='replace')
   end subroutine open_case
   real(WP) function seconds()
      use iso_fortran_env, only: int64
      integer(int64) :: c,r
      call system_clock(c,r)
      seconds=real(c,WP)/real(r,WP)
   end function seconds
end module io

program gs_driver
   use precision, only: WP
   use gas_supply_tools
   use io
   implicit none
   character(len=16) :: what
   call get_command_argument(1,what)
   select case (trim(what))
    case ('prof');    call run_prof()
    case ('fit');     call run_fit()
    case ('strip');   call run_strip()
    case ('edge');    call run_edge()
    case ('ratio');   call run_ratio()
    case ('donor');   call run_donor()
    case ('special'); call run_special()
    case default;     error stop 'unknown case'
   end select

contains

   subroutine run_prof()
      integer :: n,i
      real(WP), dimension(:), allocatable :: x
      call open_case('prof')
      read(ui) n
      allocate(x(n)); read(ui) x
      do i=1,n
         write(uo) gs_psi(x(i)),gs_Ipsi(x(i)),gs_G(x(i))
      end do
   end subroutine run_prof

   subroutine run_fit()
      use heat_rate_tools, only: lr_inv_ell,lr_L
      integer :: nc,i,ns,k,nfit,rep
      integer, dimension(:), allocatable :: ef
      real(WP), dimension(:,:), allocatable :: xf
      real(WP), dimension(:), allocatable :: uf
      real(WP), dimension(3) :: ul,n,xI,Us,t1,t2
      real(WP), dimension(2,2) :: La
      real(WP) :: kappa,nu,Pr,trL,q,iell,t,tot,tmax,nsum
      logical :: ok
      call open_case('fit')
      read(ui) nc
      tot=0.0_WP; tmax=0.0_WP; nsum=0.0_WP; k=0
      do i=1,nc
         read(ui) ns
         allocate(xf(3,ns),ef(ns),uf(ns))
         read(ui) xf,ef,uf,ul,n,xI,kappa,nu,Pr
         call gs_fit(ns,xf,ef,uf,ul,n,xI,kappa,nu,Us,La,trL,q,nfit,ok)
         call gs_tangents(n,t1,t2)
         iell=0.0_WP
         if (ok) iell=lr_inv_ell(max(trL,0.0_WP),sqrt(sum(Us**2)),nu,Pr,lr_L(kappa,1.0_WP,3),3)
         write(uo) dot_product(Us,t1),dot_product(Us,t2),La(1,1),La(1,2),La(2,2),trL,q,iell,dot_product(Us,n),0.0_WP,0.0_WP,0.0_WP,real(nfit,WP),merge(1.0_WP,0.0_WP,ok)
         ! Timing on the drop cells with their own curvature
         if (mod(i-1,4).eq.0.and.ok) then
            t=seconds()
            do rep=1,20
               call gs_fit(ns,xf,ef,uf,ul,n,xI,kappa,nu,Us,La,trL,q,nfit,ok)
            end do
            t=(seconds()-t)/20.0_WP
            tot=tot+t; tmax=max(tmax,t); k=k+1; nsum=nsum+real(nfit,WP)
         end if
         deallocate(xf,ef,uf)
      end do
      print '(a,i3,a,f8.1,a,f8.1,a,f6.1)','time gs_fit (',k,' drop cells): mean ',1.0e6_WP*tot/k,' us, max ',1.0e6_WP*tmax,' us per call; mean nfit ',nsum/k
   end subroutine run_fit

   subroutine run_strip()
      integer :: nset,s,i,ne,im,rep
      integer, dimension(3) :: nc,lo,hi
      real(WP), dimension(:,:,:), allocatable :: fx,fy,fz
      real(WP), dimension(:,:), allocatable :: xa,xb,na,nb
      real(WP), dimension(:), allocatable :: T,A
      integer, dimension(3), parameter :: ms=[4,6,8]
      logical :: inside,allin
      real(WP) :: t0,dum
      call open_case('strip')
      read(ui) nset
      do s=1,nset
         read(ui) nc
         lo=0; hi=nc-1
         allocate(fx(0:nc(1),0:nc(2)-1,0:nc(3)-1),fy(0:nc(1)-1,0:nc(2),0:nc(3)-1),fz(0:nc(1)-1,0:nc(2)-1,0:nc(3)))
         read(ui) fx,fy,fz
         read(ui) ne
         allocate(xa(3,ne),xb(3,ne),na(3,ne),nb(3,ne),T(ne),A(ne))
         read(ui) xa,xb,na,nb,T
         do im=1,3
            do i=1,ne
               call gs_strip(xa(:,i),xb(:,i),na(:,i),nb(:,i),T(i),lo,hi,fx,fy,fz,A(i),inside,m=ms(im))
            end do
            write(uo) A
         end do
         do i=1,ne
            call gs_strip(xa(:,i),xb(:,i),na(:,i),nb(:,i),T(i),lo,hi,fx,fy,fz,A(i),inside)
            write(uo) merge(1.0_WP,0.0_WP,inside)
         end do
         dum=0.0_WP
         t0=seconds()
         do rep=1,100
            do i=1,ne
               call gs_strip(xa(:,i),xb(:,i),na(:,i),nb(:,i),T(i),lo,hi,fx,fy,fz,A(i),inside)
               dum=dum+A(i)
            end do
         end do
         print '(a,i1,a,f7.2,a,f5.1,a,es8.1)','time gs_strip set ',s,' (m=6): ',1.0e6_WP*(seconds()-t0)/(100*ne),' us per call, mean T ',sum(T)/ne,' (checksum',dum
         deallocate(fx,fy,fz,xa,xb,na,nb,T,A)
      end do
   end subroutine run_strip

   subroutine run_edge()
      integer :: nc,i,k,npts,npl,d,j,l,rep
      real(WP), dimension(:,:), allocatable :: xa,xb,n,xI,Us
      real(WP), dimension(:), allocatable :: kap,q,A
      real(WP), dimension(:,:,:), allocatable :: La
      real(WP), dimension(:,:), allocatable :: pt
      real(WP), dimension(2) :: us2,U
      real(WP), dimension(2,2) :: M2
      real(WP), dimension(3) :: x0,nn,xp,u3,ej,ek
      real(WP), dimension(3,4) :: ea,eb
      real(WP) :: kq(2),t0,dum
      call open_case('edge')
      read(ui) nc
      allocate(xa(3,nc),xb(3,nc),n(3,nc),xI(3,nc),Us(3,nc),kap(nc),q(nc),La(2,2,nc),A(nc))
      do i=1,nc
         read(ui) xa(:,i),xb(:,i),n(:,i),xI(:,i),kq,Us(:,i),La(:,:,i)
         kap(i)=kq(1); q(i)=kq(2)
         A(i)=gs_edge_model(xa(:,i),xb(:,i),n(:,i),xI(:,i),kap(i),Us(:,i),La(:,:,i),q(i))
      end do
      write(uo) A
      read(ui) npts
      allocate(pt(5,npts))
      read(ui) pt
      read(ui) us2,M2
      do i=1,npts
         U=gs_Umod(pt(1,i),pt(2,i),pt(3,i),pt(4,i),us2,M2,pt(5,i))
         write(uo) U
      end do
      read(ui) npl
      do l=1,npl
         read(ui) d,x0,nn,xp,kq,u3,M2
         j=mod(d,3)+1; k=mod(d+1,3)+1
         ej=0.0_WP; ek=0.0_WP; ej(j)=1.0_WP; ek(k)=1.0_WP
         ea(:,1)=x0;    eb(:,1)=x0+ej
         ea(:,2)=x0+ej; eb(:,2)=x0+ej+ek
         ea(:,3)=x0+ek; eb(:,3)=x0+ej+ek
         ea(:,4)=x0;    eb(:,4)=x0+ek
         do i=1,4
            write(uo) gs_edge_model(ea(:,i),eb(:,i),nn,xp,0.0_WP,u3,M2,kq(2))
         end do
         write(uo) 0.0_WP
      end do
      dum=0.0_WP
      t0=seconds()
      do rep=1,200
         do i=1,nc
            dum=dum+gs_edge_model(xa(:,i),xb(:,i),n(:,i),xI(:,i),kap(i),Us(:,i),La(:,:,i),q(i))
         end do
      end do
      print '(a,f7.2,a,es8.1)','time gs_edge_model (mixed kappa): ',1.0e6_WP*(seconds()-t0)/(200*nc),' us per call (checksum',dum
      do j=1,2
         dum=0.0_WP
         l=0
         t0=seconds()
         do rep=1,200
            do i=1,nc
               if ((kap(i).gt.0.0_WP).neqv.(j.eq.1)) cycle
               if (j.eq.2.and.abs(kap(i)).gt.0.0_WP) cycle
               dum=dum+gs_edge_model(xa(:,i),xb(:,i),n(:,i),xI(:,i),kap(i),Us(:,i),La(:,:,i),q(i))
               l=l+1
            end do
         end do
         print '(a,a,f7.2,a,es8.1)','     ',merge('kappa>0: ','kappa=0: ',j.eq.1),1.0e6_WP*(seconds()-t0)/max(l,1),' us (checksum',dum
      end do
   end subroutine run_edge

   subroutine run_ratio()
      integer :: nc,i,d,inter,rep
      integer, dimension(:), allocatable :: dd,ii
      real(WP), dimension(:,:), allocatable :: xf,n,xI,par
      real(WP) :: t0,dum
      call open_case('ratio')
      read(ui) nc
      allocate(dd(nc),ii(nc),xf(3,nc),n(3,nc),xI(3,nc),par(3,nc))
      do i=1,nc
         read(ui) dd(i),ii(i),xf(:,i),n(:,i),xI(:,i),par(:,i)
         write(uo) gs_ratio(dd(i),xf(:,i),n(:,i),xI(:,i),ii(i).eq.1,par(1,i),par(2,i),par(3,i))
      end do
      dum=0.0_WP
      t0=seconds()
      do rep=1,100
         do i=1,nc
            dum=dum+gs_ratio(dd(i),xf(:,i),n(:,i),xI(:,i),ii(i).eq.1,par(1,i),par(2,i),par(3,i))
         end do
      end do
      print '(a,f7.2,a,es8.1)','time gs_ratio: ',1.0e6_WP*(seconds()-t0)/(100*nc),' us per call (checksum',dum
   end subroutine run_ratio

   subroutine run_donor()
      integer :: nnet,N,inet,i,j,pass,nf
      real(WP), dimension(:), allocatable :: m0,m1,y0,NE,Yb,Ynew,Y1m,Tb,Tu,Yu,Yn,low
      real(WP), dimension(:,:), allocatable :: M,R,R2,T0m
      real(WP), dimension(:), allocatable :: Mc,rr,rT,YIf,TIf,Yc,Tc
      real(WP), dimension(2), parameter :: e0=[2.0e6_WP,0.0_WP],cv=[1400.0_WP,717.5_WP],cp=[1900.0_WP,1004.5_WP]
      real(WP), dimension(:), allocatable :: T0
      real(WP), parameter :: YI=0.3_WP,TI=350.0_WP,dt=1.0_WP
      real(WP) :: change,val,NY,h,NEu,y,temp
      logical, dimension(:), allocatable :: isl
      logical :: ok
      call open_case('donor')
      read(ui) nnet,N
      allocate(m0(N),m1(N),y0(N),NE(N),Yb(N),Ynew(N),Y1m(N),Tb(N),Tu(N),Yu(N),Yn(N),low(N),isl(N),T0(N))
      allocate(M(N,N),R(N,N),R2(N,N))
      allocate(Mc(2*N),rr(2*N),rT(2*N),YIf(2*N),TIf(2*N),Yc(2*N),Tc(2*N))
      do inet=1,nnet
         ! M(j,i) is the gas mass from cell i to cell j
         read(ui) m0,m1,M,R,R2,y0,NE
         call start_T(N,inet,T0)
         do i=1,N
            call faces(N,i,M,R,R2,y0+YI,T0,YI,TI,nf,Mc,rr,rT,YIf,TIf,Yc,Tc)
            isl(i)=.not.gs_donor_test(nf,dt,m0(i),m1(i),Mc,rr)
         end do
         Yb=y0+YI
         where (isl) Yb=YI
         do pass=1,100000
            Ynew=Yb
            do i=1,N
               if (.not.isl(i)) cycle
               call faces(N,i,M,R,R2,Yb,T0,YI,TI,nf,Mc,rr,rT,YIf,TIf,Yc,Tc)
               call gs_donor_Y(nf,dt,m1(i),m0(i)*(y0(i)+YI),Mc,rr,YIf,Yc,Ynew(i),ok)
            end do
            change=maxval(abs(Ynew-Yb))
            Yb=Ynew
            if (change.le.1.0e-16_WP) exit
         end do
         ! Flux form of the update
         do i=1,N
            val=m0(i)*(y0(i)+YI)
            do j=1,N
               val=val-M(j,i)*(R(j,i)*Yb(i)+(1.0_WP-R(j,i))*YI)+M(i,j)*(R(i,j)*Yb(j)+(1.0_WP-R(i,j))*YI)
            end do
            Y1m(i)=val
         end do
         ! Donor temperature of every cell, inflow from the start values
         do i=1,N
            call faces(N,i,M,R,R2,Yb,T0,YI,TI,nf,Mc,rr,rT,YIf,TIf,Yc,Tc)
            temp=0.0_WP
            call gs_donor_T(nf,dt,m1(i),NE(i),Yb(i),Mc,rr,YIf,rT,TIf,Yc,Tc,e0,cv,e0,cp,temp,ok)
            Tb(i)=temp
         end do
         ! Uniform gas at the plane values, then with Y different from Y_I
         do i=1,N
            call faces(N,i,M,R,R2,spread(0.42_WP,1,N),spread(512.0_WP,1,N),0.42_WP,512.0_WP,nf,Mc,rr,rT,YIf,TIf,Yc,Tc)
            y=0.42_WP
            call gs_donor_Y(nf,dt,m1(i),m0(i)*0.42_WP,Mc,rr,YIf,Yc,y,ok)
            Yu(i)=y
            h=e0(2)+0.42_WP*(e0(1)-e0(2))+(cp(2)+0.42_WP*(cp(1)-cp(2)))*512.0_WP
            NEu=m1(i)*(e0(2)+0.42_WP*(e0(1)-e0(2))+(cv(2)+0.42_WP*(cv(1)-cv(2)))*512.0_WP)+h*(m0(i)-m1(i))
            temp=512.0_WP
            call gs_donor_T(nf,dt,m1(i),NEu,0.42_WP,Mc,rr,YIf,rT,TIf,Yc,Tc,e0,cv,e0,cp,temp,ok)
            Tu(i)=temp
            call faces(N,i,M,R,R2,spread(0.42_WP,1,N),spread(512.0_WP,1,N),YI,TI,nf,Mc,rr,rT,YIf,TIf,Yc,Tc)
            y=0.42_WP
            call gs_donor_Y(nf,dt,m1(i),m0(i)*0.42_WP,Mc,rr,YIf,Yc,y,ok)
            Yn(i)=y
         end do
         low=merge(1.0_WP,0.0_WP,isl)
         write(uo) low,Yb,Y1m,Tb,real(min(pass,100000),WP),Tu,Yu,Yn
      end do
   end subroutine run_donor

   !> Start temperatures of the donor test, same sequence as in compare.py
   subroutine start_T(N,inet,T0)
      integer, intent(in) :: N,inet
      real(WP), dimension(N), intent(out) :: T0
      integer :: unit
      open(newunit=unit,file='data/donor.T0',access='stream',form='unformatted',status='old')
      read(unit,pos=8*N*(inet-1)+1) T0
      close(unit)
   end subroutine start_T

   !> Face list of cell i of a network: outflow faces then inflow faces, Mc positive out
   subroutine faces(N,i,M,R,R2,Y,T,YI,TI,nf,Mc,rr,rT,YIf,TIf,Yc,Tc)
      integer, intent(in) :: N,i
      real(WP), dimension(N,N), intent(in) :: M,R,R2
      real(WP), dimension(N), intent(in) :: Y,T
      real(WP), intent(in) :: YI,TI
      integer, intent(out) :: nf
      real(WP), dimension(2*N), intent(out) :: Mc,rr,rT,YIf,TIf,Yc,Tc
      integer :: j
      nf=0
      YIf=YI
      TIf=TI
      Yc=0.0_WP
      Tc=0.0_WP
      rr=0.0_WP
      rT=0.0_WP
      Mc=0.0_WP
      do j=1,N
         if (M(j,i).gt.0.0_WP) then
            nf=nf+1
            Mc(nf)=M(j,i); rr(nf)=R(j,i); rT(nf)=R2(j,i)
         end if
         if (M(i,j).gt.0.0_WP) then
            nf=nf+1
            Mc(nf)=-M(i,j)
            Yc(nf)=R(i,j)*Y(j)+(1.0_WP-R(i,j))*YI
            Tc(nf)=R2(i,j)*T(j)+(1.0_WP-R2(i,j))*TI
         end if
      end do
   end subroutine faces

   !> Sign, edges on grid planes, kappa=0 and kappa<0, reach of the strips
   subroutine run_special()
      use heat_rate_tools, only: lr_fit
      call special_planes()
      call special_kappa()
      call special_concave()
      call special_reach()
   end subroutine run_special

   !> Uniform tangential flow u above the plane n.(x-x0)=0: exact edge values int_gas (U x n).dl with U=u*eta
   real(WP) function exact_edge(xa,xb,n,x0,u)
      real(WP), dimension(3), intent(in) :: xa,xb,n,x0,u
      real(WP), dimension(3) :: d,c
      real(WP) :: ea,eb
      d=xb-xa
      c=[u(2)*n(3)-u(3)*n(2),u(3)*n(1)-u(1)*n(3),u(1)*n(2)-u(2)*n(1)]
      ea=dot_product(n,xa-x0); eb=dot_product(n,xb-x0)
      if (abs(ea).lt.1.0e-12_WP) ea=0.0_WP
      if (abs(eb).lt.1.0e-12_WP) eb=0.0_WP
      if (ea.le.0.0_WP.and.eb.le.0.0_WP) then
         exact_edge=0.0_WP
      else if (ea.ge.0.0_WP.and.eb.ge.0.0_WP) then
         exact_edge=0.5_WP*(ea+eb)*dot_product(c,d)
      else
         exact_edge=0.5_WP*max(ea,eb)**2/abs(eb-ea)*dot_product(c,d)
      end if
   end function exact_edge

   subroutine special_planes()
      integer, parameter :: nb=20
      integer :: i,j,k,d,c,icase,ij,ik
      integer, dimension(3) :: lo,hi,e1,e2,node,nd
      real(WP), dimension(:,:,:), allocatable :: fx,fy,fz
      real(WP), dimension(3) :: n,x0,u,xa,xb,xj,xk
      real(WP) :: A,Aex,errA,onA,onM,errC,cA,T,err_on
      real(WP), dimension(2,2) :: La
      logical :: inside
      character(len=10), dimension(4) :: lab
      real(WP), dimension(4) :: Ae
      integer, dimension(3) :: ms
      integer :: im,l
      lab=['(0,0,1)   ','(0,1,1)/r2','(1,1,1)/r3','(.3,.5,.8)']
      La=0.0_WP
      lo=0; hi=nb-1
      allocate(fx(0:nb,0:nb-1,0:nb-1),fy(0:nb-1,0:nb,0:nb-1),fz(0:nb-1,0:nb-1,0:nb))
      ! Sign check: w=(1,0,0) above z=8, y edge two cells above
      fx=0.0_WP; fy=0.0_WP; fz=0.0_WP
      fx(:,:,8:)=1.0_WP
      call gs_strip([10.0_WP,9.0_WP,10.0_WP],[10.0_WP,10.0_WP,10.0_WP],[0.0_WP,0.0_WP,1.0_WP],[0.0_WP,0.0_WP,1.0_WP],4.5_WP,lo,hi,fx,fy,fz,A,inside)
      print '(a,f16.12,a)','sign: w=(1,0,0) above z=8, y edge at eta=2: A_e=',A,'  ((U x n).dl=-2)'
      do icase=1,4
         select case (icase)
          case (1); n=[0.0_WP,0.0_WP,1.0_WP]
          case (2); n=[0.0_WP,1.0_WP,1.0_WP]
          case (3); n=[1.0_WP,1.0_WP,1.0_WP]
          case (4); n=[0.3_WP,0.5_WP,0.8_WP]
         end select
         n=n/sqrt(sum(n**2))
         x0=10.0_WP
         u=[1.0_WP,-0.7_WP,0.4_WP]
         u=u-dot_product(u,n)*n
         ! Face fluxes as the circulation of the exact edge values
         do d=1,3
            nd=nb-1; nd(d)=nb
            do k=0,nd(3); do j=0,nd(2); do i=0,nd(1)
               e1=0; e2=0; e1(mod(d,3)+1)=1; e2(mod(d+1,3)+1)=1
               node=[i,j,k]
               xa=real(node,WP); xj=real(node+e1,WP); xk=real(node+e2,WP); xb=real(node+e1+e2,WP)
               cA=exact_edge(xa,xj,n,x0,u)+exact_edge(xj,xb,n,x0,u)-exact_edge(xk,xb,n,x0,u)-exact_edge(xa,xk,n,x0,u)
               select case (d)
                case (1); fx(i,j,k)=cA
                case (2); fy(i,j,k)=cA
                case (3); fz(i,j,k)=cA
               end select
            end do; end do; end do
         end do
         errA=0.0_WP; onA=0.0_WP; onM=0.0_WP
         do d=1,3
            do k=7,13; do j=7,13; do i=7,13
               xa=real([i,j,k],WP); xb=xa; xb(d)=xb(d)+1.0_WP
               if (max(dot_product(n,xa-x0),dot_product(n,xb-x0)).gt.4.0_WP) cycle
               T=max(0.0_WP,max(dot_product(n,xa-x0),dot_product(n,xb-x0))+gs_depth)
               call gs_strip(xa,xb,n,n,T,lo,hi,fx,fy,fz,A,inside)
               Aex=exact_edge(xa,xb,n,x0,u)
               errA=max(errA,abs(A-Aex))
               if (abs(dot_product(n,xa-x0)).lt.1.0e-9_WP.and.abs(dot_product(n,xb-x0)).lt.1.0e-9_WP) then
                  onA=max(onA,abs(A))
                  onM=max(onM,abs(gs_edge_model(xa,xb,n,x0,0.0_WP,u,La,1.0_WP)))
               end if
            end do; end do; end do
         end do
         ! Circulation of the strip values against the face fluxes
         ms=[4,6,16]
         do im=1,3
            errC=0.0_WP
            do d=1,3
               do k=8,11; do j=8,11; do i=8,11
                  e1=0; e2=0; e1(mod(d,3)+1)=1; e2(mod(d+1,3)+1)=1
                  node=[i,j,k]
                  if (dot_product(n,real(node,WP)-x0).gt.2.0_WP) cycle
                  do l=1,4
                     select case (l)
                      case (1); xa=real(node,WP);    xb=real(node+e1,WP)
                      case (2); xa=real(node+e1,WP); xb=real(node+e1+e2,WP)
                      case (3); xa=real(node+e2,WP); xb=real(node+e1+e2,WP)
                      case (4); xa=real(node,WP);    xb=real(node+e2,WP)
                     end select
                     T=max(0.0_WP,max(dot_product(n,xa-x0),dot_product(n,xb-x0))+gs_depth)
                     call gs_strip(xa,xb,n,n,T,lo,hi,fx,fy,fz,Ae(l),inside,m=ms(im))
                  end do
                  select case (d)
                   case (1); cA=fx(i,j,k)
                   case (2); cA=fy(i,j,k)
                   case (3); cA=fz(i,j,k)
                  end select
                  errC=max(errC,abs(Ae(1)+Ae(2)-Ae(3)-Ae(4)-cA))
               end do; end do; end do
            end do
            print '(a,a,a,i2,a,es8.1)','plane n=',lab(icase),': max|curl A_strip - phi| with m=',ms(im),': ',errC
         end do
         print '(a,a,a,es8.1,a,es8.1,a,es8.1)','plane through node, n=',lab(icase),': max|A_strip-A_exact| ',errA,'; edges lying on the plane: max|A_strip| ',onA,', max|A_model| ',onM
      end do
   end subroutine special_planes

   subroutine special_kappa()
      real(WP), dimension(9), parameter :: kap=[0.4_WP,1.0e-8_WP,0.0_WP,-1.0e-8_WP,-0.2_WP,-0.5_WP,-0.79_WP,-0.8_WP,-1.5_WP]
      real(WP), dimension(3) :: n,xI,xa,xb,Us,ul
      real(WP), dimension(2,2) :: La,Lf
      real(WP), dimension(3,800) :: xf
      integer, dimension(800) :: ef
      real(WP), dimension(800) :: uf
      real(WP) :: A,trL,q
      real(WP), dimension(2) :: U2,U6
      integer :: i,ns,nfit,d,a1,a2,a3
      logical :: ok
      n=[0.0_WP,0.0_WP,1.0_WP]; xI=[0.5_WP,0.5_WP,0.5_WP]; ul=0.0_WP
      La=reshape([0.2_WP,0.05_WP,0.05_WP,0.1_WP],[2,2])
      ns=0
      do a3=-1,5; do a2=-3,3; do a1=-3,3
         do d=1,2
            ns=ns+1
            xf(:,ns)=xI+real([a1,a2,a3],WP); ef(ns)=d
            uf(ns)=merge(1.0_WP,0.3_WP,d.eq.1)+0.1_WP*real(merge(a1,a2,d.eq.1),WP)
         end do
      end do; end do; end do
      print '(a)','kappa*dx   Ux(eta=2)   Ux(eta=6)   edge model   fit: ok  nfit    Us1      trL     1/lu   (plane point frame, 1/lu=1 for U and edge)'
      do i=1,size(kap)
         U2=gs_Umod(2.0_WP,0.0_WP,0.0_WP,kap(i),[1.0_WP,0.0_WP],La,1.0_WP)
         U6=gs_Umod(6.0_WP,0.0_WP,0.0_WP,kap(i),[1.0_WP,0.0_WP],La,1.0_WP)
         xa=[1.0_WP,0.0_WP,2.0_WP]; xb=[1.0_WP,1.0_WP,2.0_WP]
         Us=[1.0_WP,0.0_WP,0.0_WP]
         A=gs_edge_model(xa,xb,n,xI,kap(i),Us,La,1.0_WP)
         call gs_fit(ns,xf(:,1:ns),ef(1:ns),uf(1:ns),ul,n,xI,kap(i),0.2_WP,Us,Lf,trL,q,nfit,ok)
         print '(es9.1,3es12.4,7x,l2,i6,3f9.4)',kap(i),U2(1),U6(1),A,ok,nfit,sqrt(sum(Us**2)),trL,q
      end do
   end subroutine special_kappa

   !> Exact planar flow u_t=a*s*erf(eta/2) with continuity, fitted with a nearly flat sphere of either sign
   subroutine special_concave()
      use heat_rate_tools, only: lr_fit
      real(WP), dimension(3,3000) :: xf
      integer, dimension(3000) :: ef
      real(WP), dimension(3000) :: uf
      real(WP), dimension(3) :: n,xI,ul,x,u,Us
      real(WP), dimension(3) :: kap
      real(WP), dimension(2,2) :: La
      real(WP), parameter :: aa=0.1_WP
      real(WP) :: eta,Usl,al,trL_raw,trL,q
      integer :: ic,ns,a1,a2,a3,d,nfit
      logical :: ok,okl
      ! Plane point off the half cell, so that no sample sits on a window limit
      n=[0.0_WP,0.0_WP,1.0_WP]; xI=[0.5_WP,0.5_WP,0.47_WP]; ul=0.0_WP
      ns=0
      do a3=-1,4; do a2=-4,4; do a1=-4,4
         do d=1,3
            x=xI+real([a1,a2,a3],WP)
            x(d)=x(d)-0.5_WP
            eta=x(3)-xI(3)
            if (eta.le.0.0_WP) cycle
            u(1)=aa*(x(1)-xI(1))*erf(0.5_WP*eta)
            u(2)=aa*(x(2)-xI(2))*erf(0.5_WP*eta)
            u(3)=-2.0_WP*aa*(eta*erf(0.5_WP*eta)+2.0_WP/sqrt(acos(-1.0_WP))*(exp(-0.25_WP*eta**2)-1.0_WP))
            ns=ns+1
            xf(:,ns)=x; ef(ns)=d; uf(ns)=u(d)
         end do
      end do; end do; end do
      kap=[1.0e-3_WP,0.0_WP,-1.0e-3_WP]
      print '(a,f5.2,a)','spreading flow above a plane, physical trL=',2.0_WP*aa,' (erf data):'
      do ic=1,3
         call lr_fit(3,ns,xf(:,1:ns),ef(1:ns),uf(1:ns),ul,n,xI,kap(ic),1.0_WP,Usl,al,nfit,okl,trL_raw=trL_raw)
         call gs_fit(ns,xf(:,1:ns),ef(1:ns),uf(1:ns),ul,n,xI,kap(ic),0.2_WP,Us,La,trL,q,nfit,ok)
         print '(a,es9.1,a,f8.4,a,l1,a,f8.4,a,l1)','   kappa*dx=',kap(ic),': lr_fit (existing solver routine) trL ',trL_raw,' ok=',okl,';  gs_fit trL ',trL,' ok=',ok
      end do
   end subroutine special_concave

   !> Furthest cell of a strip from its edge, edges with 0<eta(mid)<4, T=max(eta_a,eta_b)+gs_depth
   subroutine special_reach()
      integer, parameter :: nb=24
      real(WP), dimension(:,:,:), allocatable :: fx,fy,fz,ox,oy,oz
      integer, dimension(3) :: lo,hi,r1,r2,nd,node
      real(WP), dimension(3) :: n,x0,xa,xb,v
      real(WP) :: A,T,ea,eb
      integer :: i,j,k,d,it,c,e1,e2,m1,m2
      logical :: inside,gas
      lo=0; hi=nb-1
      allocate(fx(0:nb,0:nb-1,0:nb-1),fy(0:nb-1,0:nb,0:nb-1),fz(0:nb-1,0:nb-1,0:nb))
      allocate(ox(0:nb,0:nb-1,0:nb-1),oy(0:nb-1,0:nb,0:nb-1),oz(0:nb-1,0:nb-1,0:nb))
      ox=1.0_WP; oy=1.0_WP; oz=1.0_WP
      m1=0; m2=0
      do it=1,40
         if (it.le.3) then
            n=0.0_WP; n(it)=1.0_WP
         else
            v=[sin(12.9898_WP*it),sin(78.233_WP*it),sin(37.719_WP*it)]
            n=v/sqrt(sum(v**2))
         end if
         x0=12.0_WP+[0.01_WP,0.37_WP,0.73_WP]*real(mod(it,3),WP)
         ! A face carries flux if one of its corners is above the plane
         do d=1,3
            nd=nb-1; nd(d)=nb
            do k=0,nd(3); do j=0,nd(2); do i=0,nd(1)
               node=[i,j,k]
               e1=mod(d,3)+1; e2=mod(d+1,3)+1
               xa=real(node,WP)
               gas=dot_product(n,xa-x0)+max(n(e1),0.0_WP)+max(n(e2),0.0_WP).gt.0.0_WP
               select case (d)
                case (1); fx(i,j,k)=merge(1.0_WP,0.0_WP,gas)
                case (2); fy(i,j,k)=merge(1.0_WP,0.0_WP,gas)
                case (3); fz(i,j,k)=merge(1.0_WP,0.0_WP,gas)
               end select
            end do; end do; end do
         end do
         r1=0; r2=0
         do d=1,3
            do k=6,17; do j=6,17; do i=6,17
               xa=real([i,j,k],WP); xb=xa; xb(d)=xb(d)+1.0_WP
               ea=dot_product(n,xa-x0); eb=dot_product(n,xb-x0)
               if (0.5_WP*(ea+eb).ge.4.0_WP.or.max(ea,eb).le.0.0_WP) cycle
               T=max(ea,eb)+gs_depth
               call gs_strip(xa,xb,n,n,T,lo,hi,fx,fy,fz,A,inside,reach=r1)
               call gs_strip(xa,xb,n,n,T,lo,hi,ox,oy,oz,A,inside,reach=r2)
            end do; end do; end do
         end do
         m1=max(m1,maxval(r1)); m2=max(m2,maxval(r2))
      end do
      print '(a,i2,a,i2,a)','reach for eta<4 (40 normals incl. the axes): furthest cell with non-zero flux ',m1,' layers; furthest cell read with T=eta+2.5 ',m2,' layers'
   end subroutine special_reach

end program gs_driver
