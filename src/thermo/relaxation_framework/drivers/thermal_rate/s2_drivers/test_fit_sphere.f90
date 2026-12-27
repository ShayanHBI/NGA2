!> Driver C: velocity fit of lr_fit on a sphere (3D) or circle (2D) in an exact flow, plus caller-side mutations
program test_fit_sphere
   use precision, only: WP
   use heat_rate_tools, only: lr_fit
   implicit none

   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP
   real(WP), dimension(6), parameter :: gl_x=[-0.9324695142031521_WP,-0.6612093864662645_WP,-0.2386191860831969_WP,0.2386191860831969_WP,0.6612093864662645_WP,0.9324695142031521_WP]
   real(WP), dimension(6), parameter :: gl_w=[0.1713244923791704_WP,0.3607615730481386_WP,0.4679139345726910_WP,0.4679139345726910_WP,0.3607615730481386_WP,0.1713244923791704_WP]
   real(WP), dimension(3), parameter :: ctr3=[0.37_WP,0.21_WP,0.13_WP]
   real(WP), dimension(3), parameter :: Vd3=[0.3_WP,-0.2_WP,0.5_WP]
   real(WP), dimension(3), parameter :: Rlist=[3.0_WP,5.0_WP,8.0_WP]
   real(WP), dimension(3), parameter :: acc_eU=[0.21_WP,0.09_WP,0.05_WP]
   real(WP), dimension(3), parameter :: acc_ea=[0.15_WP,0.15_WP,0.12_WP]

   type :: stats_t
      integer :: nint,nskip,nproc,nfb,nfmin,nmis,maxmis
      real(WP) :: nfmean,eU,ea,eUr,ear,eUv,thU,thA
   end type stats_t

   ! Run configuration shared by the internal procedures
   integer :: dimn,variant,sw
   real(WP) :: Rr
   real(WP), dimension(3) :: cc,axis,Vd
   logical :: m6a,m6b,do_c2
   real(WP), dimension(3) :: mdl_n,mdl_xI,mdl_t1,mdl_t2
   real(WP), dimension(5) :: mdl_p
   real(WP) :: mdl_kap
   real(WP), dimension(:), allocatable :: rec_U,rec_tr,rec_Ul,rec_al
   integer :: nrec

   character(len=16) :: mode,label

   m6a=.false.
   m6b=.false.
   do_c2=.false.
   sw=4
   allocate(rec_U(20000),rec_tr(20000),rec_Ul(20000),rec_al(20000))
   mode='full'
   label='clean'
   call get_command_argument(1,mode)
   if (len_trim(mode).eq.0) mode='full'
   call get_command_argument(2,label)
   if (trim(mode).eq.'mut') then
      if (trim(label).eq.'M6a') m6a=.true.
      if (trim(label).eq.'M6b') m6b=.true.
      if (trim(label).eq.'M7a') sw=3
      if (trim(label).eq.'M7b') sw=2
      do_c2=.true.
      call mut_table()
   else
      call full_run()
   end if

contains

   !> Full set of tables: sanity checks of the exact flow, primary, secondary, tilted stream, dimension check
   subroutine full_run()
      integer :: idim,iv,iR,iss
      type(stats_t) :: st,st1
      real(WP), dimension(3) :: ax
      real(WP) :: dU,dT,dUl,dAl
      integer :: i
      call sanity_checks()
      write(*,'(a)') '=== C1: self-consistency, faces sampled from the model flow itself (random U, Lambda per cell); expect round-off'
      do idim=3,2,-1
         do iR=1,3
            call run_case(idim,3,merge([0.0_WP,0.0_WP,1.0_WP],[0.0_WP,1.0_WP,0.0_WP],idim.eq.3),Rlist(iR),1.0_WP,st)
            write(*,'(i2,a,f4.1,a,i0,a,i0,a,es9.2,a,es9.2,a,es9.2)') idim,'D R=',Rlist(iR),'  cells ',st%nproc,'  fallbacks ',st%nfb,'  max |U_s raw err| ',st%eUr,'  max |trLambda raw err|/wind ',st%ear,'  max |Usvec err| ',st%eUv
         end do
      end do
      write(*,'(a)') '=== C: velocity fit on sphere/circle, dx=1, exact flow in the drop frame, lab shift V_d'
      write(*,'(a)') 'cols: nint nskip nfb nfit(min,mean) | final: max e_U, max e_a | raw: max e_U, max e_a | max |Usvec err|'
      do idim=3,2,-1
         do iv=1,3
            if (idim.eq.3) then
               ax=[0.0_WP,0.0_WP,1.0_WP]
               if (iv.eq.3) ax=[1.0_WP,2.0_WP,3.0_WP]/sqrt(14.0_WP)
            else
               ax=[0.0_WP,1.0_WP,0.0_WP]
               if (iv.eq.3) ax=[1.0_WP,2.0_WP,0.0_WP]/sqrt(5.0_WP)
            end if
            select case (iv)
            case (1)
               write(*,'(a,i1,a)') '--- ',idim,'D PRIMARY (slowed layer, divergence-free, stream along axis)'
            case (2)
               write(*,'(a,i1,a)') '--- ',idim,'D SECONDARY (literal psi_potential*P, report only)'
            case (3)
               write(*,'(a,i1,a)') '--- ',idim,'D PRIMARY with tilted stream axis'
            end select
            do iR=1,3
               call run_case(idim,merge(2,1,iv.eq.2),ax,Rlist(iR),1.0_WP,st)
               call print_stats(Rlist(iR),st)
            end do
         end do
      end do

      write(*,'(a)') '=== C acceptance, 3D primary: max e_U <= 0.21,0.09,0.05 ; max e_a <= 0.15,0.15,0.12 ; no fallback except skipped'
      do iR=1,3
         call run_case(3,1,[0.0_WP,0.0_WP,1.0_WP],Rlist(iR),1.0_WP,st)
         write(*,'(a,f4.1,a,es9.2,a,es9.2,a,l2,a,es9.2,a,es9.2,a,l2,a,i0,a,l2)') 'R=',Rlist(iR),'  e_U=',st%eU,' limit ',acc_eU(iR),' pass ',st%eU.le.acc_eU(iR), &
            '   e_a=',st%ea,' limit ',acc_ea(iR),' pass ',st%ea.le.acc_ea(iR),'   nfallback=',st%nfb,' pass ',st%nfb.eq.0
      end do

      ! Dimensional check: dx=1e-4 with positions scaled, velocities unchanged
      write(*,'(a)') '=== C dimensional check, 3D primary R=5: dx=1e-4 (positions x1e-4, velocities unchanged) vs dx=1'
      call run_case(3,1,[0.0_WP,0.0_WP,1.0_WP],5.0_WP,1.0_WP,st1)
      block
         real(WP), dimension(:), allocatable :: U0,T0,Ul0,Al0
         integer :: n0
         n0=nrec
         U0=rec_U(1:n0)
         T0=rec_tr(1:n0)
         Ul0=rec_Ul(1:n0)
         Al0=rec_al(1:n0)
         call run_case(3,1,[0.0_WP,0.0_WP,1.0_WP],5.0_WP,1.0e-4_WP,st)
         dU=0.0_WP
         dT=0.0_WP
         dUl=0.0_WP
         dAl=0.0_WP
         do i=1,n0
            dU=max(dU,abs(rec_U(i)-U0(i)))
            dT=max(dT,abs(rec_tr(i)-T0(i)))
            dUl=max(dUl,abs(rec_Ul(i)-Ul0(i)))
            dAl=max(dAl,abs(rec_al(i)-Al0(i)))
         end do
         write(*,'(a,i0,a,i0,a)') 'cells ',n0,' vs ',nrec,' (must match)'
         write(*,'(a,es10.3,a,es10.3)') 'max |U_s raw diff| = ',dU,'   max |trLambda*dx diff| = ',dT
         write(*,'(a,es10.3,a,es10.3)') 'max |U_s limited diff| = ',dUl,'   max |a*dx limited diff| = ',dAl
         write(*,'(a,l2)') 'pass (all <= 1e-12): ',max(dU,dT,dUl,dAl).le.1.0e-12_WP
      end block
      ! C2: sample set against a brute-force count over all faces of the box, clean stencil and shortened stencils as mutations
      do_c2=.true.
      write(*,'(a)') '=== C2: nfit vs brute-force count over all faces of the box (both cells pure gas, 0<eta<=2.5, |s|<=2.5), surface-coordinate definitions'
      write(*,'(a)') '    stencil  dim  R   cells  #mismatch  max|nfit-nbrute|'
      do iss=1,3
         sw=5-iss
         do idim=3,2,-1
            do iR=1,3
               call run_case(idim,1,merge([0.0_WP,0.0_WP,1.0_WP],[0.0_WP,1.0_WP,0.0_WP],idim.eq.3),Rlist(iR),1.0_WP,st)
               write(*,'(a,i1,a,i3,a,f5.1,i7,i9,i10)') '     +-',sw,merge(' clean',' mutat',iss.eq.1),idim,'D R=',Rlist(iR),st%nproc,st%nmis,st%maxmis
            end do
         end do
      end do
      do_c2=.false.
      sw=4
   end subroutine full_run

   !> Machine-readable mutation lines: primary flow (final values), model-flow consistency C1 and sample-set check C2
   subroutine mut_table()
      integer :: idim,iR
      type(stats_t) :: st,sc
      real(WP), dimension(3) :: ax
      do idim=3,2,-1
         ax=merge([0.0_WP,0.0_WP,1.0_WP],[0.0_WP,1.0_WP,0.0_WP],idim.eq.3)
         do iR=1,3
            call run_case(idim,1,ax,Rlist(iR),1.0_WP,st)
            call run_case(idim,3,ax,Rlist(iR),1.0_WP,sc)
            write(*,'(a,a,i2,f5.1,2i7,4es11.3,i7)') 'MUTDATA ',trim(label),idim,Rlist(iR),st%nproc,st%nfb,st%eU,st%ea,max(sc%eUr,sc%ear),0.0_WP,st%nmis+sc%nmis
         end do
      end do
   end subroutine mut_table

   subroutine print_stats(R,st)
      real(WP), intent(in) :: R
      type(stats_t), intent(in) :: st
      write(*,'(a,f4.1,3i6,i5,f7.1,a,2es9.2,a,2es9.2,a,es9.2,a,2f6.1)') 'R=',R,st%nint,st%nskip,st%nfb,st%nfmin,st%nfmean,' |',st%eU,st%ea,' |',st%eUr,st%ear,' |',st%eUv,'  | theta of worst e_U,e_a (deg): ',st%thU,st%thA
   end subroutine print_stats

   !> Brute-force sample count over all faces of the domain box with the surface-coordinate definitions
   function brute_count(xI,n,kappa) result(nb)
      real(WP), dimension(3), intent(in) :: xI,n
      real(WP), intent(in) :: kappa
      integer :: nb
      integer, dimension(3) :: lo,hi,m,p
      integer :: d,e,m1,m2,m3
      real(WP), dimension(3) :: xf,xc,dv,nf
      real(WP) :: eta,Rc,rho,phi,sg
      do d=1,3
         if (d.le.dimn) then
            lo(d)=floor(cc(d)-Rr)-8
            hi(d)=ceiling(cc(d)+Rr)+8
         else
            lo(d)=0
            hi(d)=0
         end if
      end do
      Rc=real(dimn-1,WP)/kappa
      xc=xI-Rc*n
      sg=sign(1.0_WP,Rc)
      nb=0
      do m3=lo(3),hi(3)
         do m2=lo(2),hi(2)
            do m1=lo(1),hi(1)
               m=[m1,m2,m3]
               do e=1,dimn
                  xf=[real(m1,WP)+0.5_WP,real(m2,WP)+0.5_WP,real(m3,WP)+0.5_WP]
                  if (dimn.eq.2) xf(3)=0.0_WP
                  xf(e)=real(m(e),WP)
                  dv=xf-xc
                  rho=sqrt(dot_product(dv,dv))
                  nf=sg*dv/rho
                  eta=sg*(rho-abs(Rc))
                  phi=acos(max(-1.0_WP,min(1.0_WP,dot_product(n,nf))))
                  if (eta.le.0.0_WP.or.eta.gt.2.5_WP.or.abs(Rc)*phi.gt.2.5_WP) cycle
                  p=m
                  p(e)=p(e)-1
                  if (ctype(m(1),m(2),m(3)).ne.0.or.ctype(p(1),p(2),p(3)).ne.0) cycle
                  nb=nb+1
               end do
            end do
         end do
      end do
   end function brute_count

   !> Cell type from exact geometry: 0 gas, 1 liquid, 2 interfacial
   function ctype(i,j,k) result(t)
      integer, intent(in) :: i,j,k
      integer :: t
      integer, dimension(3) :: lo
      real(WP) :: dmin2,dmax2,dmin,dmax,a,b
      integer :: d
      lo=[i,j,k]
      dmin2=0.0_WP
      dmax2=0.0_WP
      do d=1,dimn
         a=real(lo(d),WP)-cc(d)
         b=real(lo(d)+1,WP)-cc(d)
         dmax=max(abs(a),abs(b))
         if (a.gt.0.0_WP) then
            dmin=a
         else if (b.lt.0.0_WP) then
            dmin=-b
         else
            dmin=0.0_WP
         end if
         dmin2=dmin2+dmin**2
         dmax2=dmax2+dmax**2
      end do
      if (dmax2.lt.Rr**2) then
         t=1
      else if (dmin2.gt.Rr**2) then
         t=0
      else
         t=2
      end if
   end function ctype

   !> Integral of the primary stream function derivative from R to r, composite Gauss-Legendre
   function Gquad(r,hp) result(G)
      real(WP), intent(in) :: r,hp
      real(WP) :: G
      integer :: np,ip,q
      real(WP) :: a,b,s,w
      G=0.0_WP
      np=max(1,ceiling((r-Rr)/hp))
      do ip=1,np
         a=Rr+(r-Rr)*real(ip-1,WP)/real(np,WP)
         b=Rr+(r-Rr)*real(ip,WP)/real(np,WP)
         do q=1,6
            s=0.5_WP*(a+b)+0.5_WP*(b-a)*gl_x(q)
            if (dimn.eq.3) then
               w=2.0_WP*s+Rr**3/s**2
            else
               w=1.0_WP+Rr**2/s**2
            end if
            G=G+0.5_WP*(b-a)*gl_w(q)*erf(0.5_WP*(s-Rr))*w
         end do
      end do
   end function Gquad

   !> Set the model parameters of the current cell: tangent basis and deterministic pseudo-random U, Lambda
   subroutine set_model(n,xI,kappa,seed)
      real(WP), dimension(3), intent(in) :: n,xI
      real(WP), intent(in) :: kappa
      integer, intent(in) :: seed
      real(WP), dimension(3) :: hh
      integer :: q,imin
      mdl_n=n
      mdl_xI=xI
      mdl_kap=kappa
      if (dimn.eq.2) then
         mdl_t1=[-n(2),n(1),0.0_WP]
         mdl_t2=0.0_WP
      else
         hh=0.0_WP
         imin=minloc(abs(n),dim=1)
         hh(mod(imin,3)+1)=1.0_WP
         mdl_t1=hh-dot_product(hh,n)*n
         mdl_t1=mdl_t1/sqrt(dot_product(mdl_t1,mdl_t1))
         mdl_t2=[n(2)*mdl_t1(3)-n(3)*mdl_t1(2),n(3)*mdl_t1(1)-n(1)*mdl_t1(3),n(1)*mdl_t1(2)-n(2)*mdl_t1(1)]
      end if
      do q=1,5
         mdl_p(q)=2.0_WP*frac(0.6180339887_WP*real(seed*5+q,WP)+0.3_WP*real(q,WP))-1.0_WP
      end do
      mdl_p(3)=0.3_WP*mdl_p(3)
      mdl_p(4)=0.3_WP*mdl_p(4)
      mdl_p(5)=0.3_WP*mdl_p(5)
   end subroutine set_model

   !> Model flow of the fit (variant 3) in surface coordinates of the osculating sphere/circle, built from lr_un
   function model_flow(x) result(u)
      use heat_rate_tools, only: lr_un
      real(WP), dimension(3), intent(in) :: x
      real(WP), dimension(3) :: u
      real(WP), dimension(3) :: r,xc,d,nf,cr,kk,dd,tf1,tf2
      real(WP) :: eta,s1,s2,g,un,Rc,rho,sph,cph,phi,sg,cp,sp
      if (mdl_kap.eq.0.0_WP) then
         r=x-mdl_xI
         eta=dot_product(mdl_n,r)
         s1=dot_product(r,mdl_t1)
         s2=dot_product(r,mdl_t2)
         nf=mdl_n
         tf1=mdl_t1
         tf2=mdl_t2
      else
         Rc=real(dimn-1,WP)/mdl_kap
         sg=sign(1.0_WP,Rc)
         xc=mdl_xI-Rc*mdl_n
         d=x-xc
         rho=sqrt(dot_product(d,d))
         nf=sg*d/rho
         eta=sg*(rho-abs(Rc))
         cr=[mdl_n(2)*nf(3)-mdl_n(3)*nf(2),mdl_n(3)*nf(1)-mdl_n(1)*nf(3),mdl_n(1)*nf(2)-mdl_n(2)*nf(1)]
         sph=sqrt(dot_product(cr,cr))
         cph=dot_product(mdl_n,nf)
         phi=atan2(sph,cph)
         tf1=mdl_t1
         tf2=mdl_t2
         s1=0.0_WP
         s2=0.0_WP
         if (sph.gt.1.0e-14_WP) then
            kk=cr/sph
            cp=cos(phi)
            sp=sin(phi)
            tf1=mdl_t1*cp+cross(kk,mdl_t1)*sp+kk*dot_product(kk,mdl_t1)*(1.0_WP-cp)
            tf2=mdl_t2*cp+cross(kk,mdl_t2)*sp+kk*dot_product(kk,mdl_t2)*(1.0_WP-cp)
            dd=(nf-cph*mdl_n)/sph
            s1=abs(Rc)*phi*dot_product(dd,mdl_t1)
            s2=abs(Rc)*phi*dot_product(dd,mdl_t2)
         end if
      end if
      if (dimn.eq.2) then
         g=erf(0.5_WP*eta)/(1.0_WP+mdl_kap*eta)
         u=(mdl_p(1)+mdl_p(2)*s1)*g*tf1
      else
         g=erf(0.5_WP*eta)/(1.0_WP+0.5_WP*mdl_kap*eta)
         u=((mdl_p(1)+mdl_p(3)*s1+mdl_p(4)*s2)*tf1+(mdl_p(2)+mdl_p(4)*s1+mdl_p(5)*s2)*tf2)*g
      end if
      un=lr_un(eta,merge(mdl_p(2),mdl_p(3)+mdl_p(5),dimn.eq.2),mdl_kap,1.0_WP,dimn)
      u=u+un*nf
   end function model_flow

   function cross(a,b) result(c)
      real(WP), dimension(3), intent(in) :: a,b
      real(WP), dimension(3) :: c
      c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
   end function cross

   !> Exact velocity in the drop frame: variant 0 potential, 1 primary (slowed), 2 secondary (literal psi_p*P)
   function exact_flow(x) result(u)
      real(WP), dimension(3), intent(in) :: x
      real(WP), dimension(3) :: u
      real(WP), dimension(3) :: rel,rh
      real(WP) :: r,ct,eta,P,Pp,G0,Gp0,G,Gp
      if (variant.eq.3) then
         u=model_flow(x)
         return
      end if
      rel=x-cc
      r=sqrt(dot_product(rel,rel))
      rh=rel/r
      ct=dot_product(rh,axis)
      eta=r-Rr
      P=1.0_WP
      Pp=0.0_WP
      if (variant.ne.0) then
         P=erf(0.5_WP*eta)
         Pp=exp(-0.25_WP*eta**2)/sqrt(pi)
      end if
      if (dimn.eq.3) then
         G0=r**2-Rr**3/r
         Gp0=2.0_WP*r+Rr**3/r**2
      else
         G0=r-Rr**2/r
         Gp0=1.0_WP+Rr**2/r**2
      end if
      select case (variant)
      case (0)
         G=G0
         Gp=Gp0
      case (1)
         G=Gquad(r,0.5_WP)
         Gp=P*Gp0
      case default
         G=G0*P
         Gp=Gp0*P+G0*Pp
      end select
      if (dimn.eq.3) then
         u=ct*G/r**2*rh-Gp/(2.0_WP*r)*(ct*rh-axis)
      else
         u=ct*G/r*rh-Gp*(ct*rh-axis)
      end if
   end function exact_flow

   !> Process one configuration: all interfacial cells of the sphere/circle
   subroutine run_case(dim_,variant_,axis_,R_,scale,st)
      integer, intent(in) :: dim_,variant_
      real(WP), dimension(3), intent(in) :: axis_
      real(WP), intent(in) :: R_,scale
      type(stats_t), intent(out) :: st
      integer, parameter :: nsub=20
      integer, parameter :: nfmax=3000
      real(WP), dimension(:), allocatable :: sv
      real(WP), dimension(3,nfmax) :: xf
      integer, dimension(nfmax) :: ef
      real(WP), dimension(nfmax) :: uf
      integer :: i,j,k,i0(3),m(3),p(3),m1,m2,m3,nsv,ns,e,d,it,mliq,iv,jv,kv,nk,kmin,kmax
      integer, dimension(3) :: mlo,mhi
      real(WP), dimension(3) :: xcell,n,xI,xs,rh,xs0,xm,u,Us_vec,vec_ex,usv
      real(WP) :: vf,dlo,dhi,dmid,kappa,ct,sth,Us_ex,tr_ex,wind,Us,a,Us_raw,trL_raw,dn
      integer :: nfit,nb
      logical :: ok
      integer(8) :: nfsum
      real(WP) :: eU,ea,eUr,ear,eUv

      dimn=dim_
      variant=variant_
      axis=axis_
      Rr=R_
      if (dimn.eq.2) then
         cc=[ctr3(1),ctr3(2),0.0_WP]
         Vd=[Vd3(1),Vd3(2),0.0_WP]
         nsv=nsub**2
         kmin=0
         kmax=0
      else
         cc=ctr3
         Vd=Vd3
         nsv=nsub**3
         kmin=floor(cc(3)-Rr)-1
         kmax=ceiling(cc(3)+Rr)+1
      end if
      allocate(sv(nsv))
      st%nint=0
      st%nskip=0
      st%nproc=0
      st%nfb=0
      st%nfmin=huge(1)
      st%nmis=0
      st%maxmis=0
      st%thU=0.0_WP
      st%thA=0.0_WP
      nfsum=0
      eU=-1.0_WP
      ea=-1.0_WP
      eUr=-1.0_WP
      ear=-1.0_WP
      eUv=-1.0_WP
      nrec=0
      wind=real(dimn,WP)/Rr
      if (dimn.eq.3) wind=3.0_WP/Rr
      if (dimn.eq.2) wind=2.0_WP/Rr
      nk=merge(2,1,dimn.eq.3)
      do k=kmin,kmax
         do j=floor(cc(2)-Rr)-1,ceiling(cc(2)+Rr)+1
            do i=floor(cc(1)-Rr)-1,ceiling(cc(1)+Rr)+1
               if (ctype(i,j,k).ne.2) cycle
               st%nint=st%nint+1
               i0=[i,j,k]
               xcell=[real(i,WP)+0.5_WP,real(j,WP)+0.5_WP,real(k,WP)+0.5_WP]
               if (dimn.eq.2) xcell(3)=0.0_WP
               n=xcell-cc
               n=n/sqrt(dot_product(n,n))
               ! Volume fraction by midpoint sub-sampling and heights of the samples along n
               mliq=0
               it=0
               do kv=1,merge(nsub,1,dimn.eq.3)
                  do jv=1,nsub
                     do iv=1,nsub
                        xs0=[real(i,WP)+(real(iv,WP)-0.5_WP)/real(nsub,WP),real(j,WP)+(real(jv,WP)-0.5_WP)/real(nsub,WP),0.0_WP]
                        if (dimn.eq.3) xs0(3)=real(k,WP)+(real(kv,WP)-0.5_WP)/real(nsub,WP)
                        it=it+1
                        sv(it)=dot_product(n,xs0-xcell)
                        if (sqrt(dot_product(xs0-cc,xs0-cc)).lt.Rr) mliq=mliq+1
                     end do
                  end do
               end do
               vf=real(mliq,WP)/real(nsv,WP)
               if (vf.lt.1.0e-3_WP.or.vf.gt.1.0_WP-1.0e-3_WP) then
                  st%nskip=st%nskip+1
                  cycle
               end if
               ! PLIC offset by bisection so the sub-sampled fraction below the plane equals the volume fraction
               dlo=-1.0_WP
               dhi=1.0_WP
               do it=1,50
                  dmid=0.5_WP*(dlo+dhi)
                  if (count(sv.lt.dmid).lt.mliq) then
                     dlo=dmid
                  else
                     dhi=dmid
                  end if
               end do
               xI=xcell+dhi*n
               kappa=real(dimn-1,WP)/Rr
               if (variant.eq.3) call set_model(n,xI,kappa,i+7*j+13*k)
               ! Candidate faces: both adjacent cells pure gas, inside the stencil
               ns=0
               do e=1,dimn
                  do d=1,3
                     if (d.le.dimn) then
                        mlo(d)=i0(d)-sw
                        mhi(d)=i0(d)+sw
                     else
                        mlo(d)=0
                        mhi(d)=0
                     end if
                  end do
                  mlo(e)=mlo(e)+1
                  do m3=mlo(3),mhi(3)
                     do m2=mlo(2),mhi(2)
                        do m1=mlo(1),mhi(1)
                           m=[m1,m2,m3]
                           p=m
                           p(e)=p(e)-1
                           if (ctype(m(1),m(2),m(3)).ne.0.or.ctype(p(1),p(2),p(3)).ne.0) cycle
                           xm=[real(m(1),WP)+0.5_WP,real(m(2),WP)+0.5_WP,real(m(3),WP)+0.5_WP]
                           if (dimn.eq.2) xm(3)=0.0_WP
                           xm(e)=real(m(e),WP)
                           u=exact_flow(xm)
                           ns=ns+1
                           ef(ns)=e
                           uf(ns)=u(e)+Vd(e)
                           if (m6a) xm(e)=xm(e)+0.5_WP
                           xf(:,ns)=xm*scale
                        end do
                     end do
                  end do
               end do
               if (m6b) then
                  call lr_fit(dim=dimn,ns=ns,xf=xf(:,1:ns),ef=ef(1:ns),uf=uf(1:ns),ui=Vd,n=n,xI=xcell*scale,kappa=kappa/scale,dx=scale,Us=Us,a=a,nfit=nfit,ok=ok,Usvec=usv,Us_raw=Us_raw,trL_raw=trL_raw)
               else
                  call lr_fit(dim=dimn,ns=ns,xf=xf(:,1:ns),ef=ef(1:ns),uf=uf(1:ns),ui=Vd,n=n,xI=xI*scale,kappa=kappa/scale,dx=scale,Us=Us,a=a,nfit=nfit,ok=ok,Usvec=usv,Us_raw=Us_raw,trL_raw=trL_raw)
               end if
               if (do_c2) then
                  nb=brute_count(xI,n,kappa)
                  st%nmis=st%nmis+merge(1,0,nb.ne.nfit)
                  st%maxmis=max(st%maxmis,abs(nb-nfit))
               end if
               st%nproc=st%nproc+1
               st%nfmin=min(st%nfmin,nfit)
               nfsum=nfsum+nfit
               nrec=nrec+1
               rec_U(nrec)=Us_raw
               rec_tr(nrec)=trL_raw*scale
               rec_Ul(nrec)=Us
               rec_al(nrec)=a*scale
               if (.not.ok) then
                  st%nfb=st%nfb+1
                  cycle
               end if
               ! Exact outer values at the projection of the plane point on the surface
               rh=xI-cc
               rh=rh/sqrt(dot_product(rh,rh))
               ct=dot_product(rh,axis)
               sth=sqrt(max(0.0_WP,1.0_WP-ct**2))
               if (variant.eq.3) then
                  vec_ex=mdl_p(1)*mdl_t1+merge(0.0_WP,mdl_p(2),dimn.eq.2)*mdl_t2
                  Us_ex=sqrt(dot_product(vec_ex,vec_ex))
                  tr_ex=merge(mdl_p(2),mdl_p(3)+mdl_p(5),dimn.eq.2)
               else if (dimn.eq.3) then
                  Us_ex=1.5_WP*sth
                  tr_ex=-3.0_WP*ct/Rr
                  vec_ex=1.5_WP*(axis-ct*rh)
               else
                  Us_ex=2.0_WP*sth
                  tr_ex=-2.0_WP*ct/Rr
                  vec_ex=2.0_WP*(axis-ct*rh)
               end if
               if (abs(Us-Us_ex).gt.eU) then
                  eU=abs(Us-Us_ex)
                  st%thU=acos(max(-1.0_WP,min(1.0_WP,ct)))*180.0_WP/pi
               end if
               if (abs(a*scale-max(0.0_WP,tr_ex))/wind.gt.ea) then
                  ea=abs(a*scale-max(0.0_WP,tr_ex))/wind
                  st%thA=acos(max(-1.0_WP,min(1.0_WP,ct)))*180.0_WP/pi
               end if
               eUr=max(eUr,abs(Us_raw-Us_ex))
               ear=max(ear,abs(trL_raw*scale-tr_ex)/wind)
               dn=sqrt(dot_product(usv-vec_ex,usv-vec_ex))
               eUv=max(eUv,dn)
            end do
         end do
      end do
      st%nfmean=real(nfsum,WP)/real(max(1,st%nproc),WP)
      if (st%nproc.eq.0) st%nfmin=0
      st%eU=eU
      st%ea=ea
      st%eUr=eUr
      st%ear=ear
      st%eUv=eUv
      deallocate(sv)
   end subroutine run_case

   !> Checks of the exact flow: divergence, potential-flow surface values, quadrature of G
   subroutine sanity_checks()
      integer :: idim,iv,ip,d
      real(WP) :: dv,dvmax,r,th,x1,Ge1,Ge2,h,ct,sth,uthet,trd,tr_ex,ut_ex
      real(WP), dimension(3) :: x,e,fp2,fp1,fm1,fm2,rel,rh,tv,xx
      write(*,'(a)') '=== C0: sanity checks of the exact flow (before the fit tests)'
      do idim=3,2,-1
         do iv=0,2
            dimn=idim
            variant=iv
            Rr=5.0_WP
            cc=ctr3
            if (idim.eq.2) cc(3)=0.0_WP
            axis=[0.0_WP,0.0_WP,1.0_WP]
            if (idim.eq.2) axis=[0.0_WP,1.0_WP,0.0_WP]
            dvmax=0.0_WP
            do ip=1,300
               ! Deterministic pseudo-random gas points, 0<eta<4
               r=Rr+4.0_WP*frac(ip*0.6180339887_WP)
               th=pi*frac(ip*0.7548776662_WP)
               if (idim.eq.3) then
                  x=cc+r*[sin(th)*cos(2.0_WP*pi*frac(ip*0.5698402910_WP)),sin(th)*sin(2.0_WP*pi*frac(ip*0.5698402910_WP)),cos(th)]
               else
                  x=cc+r*[cos(2.0_WP*th),sin(2.0_WP*th),0.0_WP]
               end if
               h=1.0e-3_WP
               dv=0.0_WP
               do d=1,idim
                  e=0.0_WP
                  e(d)=h
                  fp2=exact_flow(x+2.0_WP*e)
                  fp1=exact_flow(x+e)
                  fm1=exact_flow(x-e)
                  fm2=exact_flow(x-2.0_WP*e)
                  dv=dv+(-fp2(d)+8.0_WP*fp1(d)-8.0_WP*fm1(d)+fm2(d))/(12.0_WP*h)
               end do
               dvmax=max(dvmax,abs(dv))
            end do
            write(*,'(i2,a,i1,a,es10.3)') idim,'D variant ',iv,' (0 potential,1 primary,2 secondary): max |div u| over 300 points = ',dvmax
         end do
      end do
      ! Potential flow at the surface: tangential speed and -d(u_r)/dr against the stated exact values
      do idim=3,2,-1
         dimn=idim
         variant=0
         Rr=5.0_WP
         cc=ctr3
         if (idim.eq.2) cc(3)=0.0_WP
         axis=[0.0_WP,0.0_WP,1.0_WP]
         if (idim.eq.2) axis=[0.0_WP,1.0_WP,0.0_WP]
         uthet=0.0_WP
         trd=0.0_WP
         do ip=1,5
            th=0.5_WP*real(ip,WP)
            if (idim.eq.3) then
               rh=[sin(th)*cos(0.4_WP),sin(th)*sin(0.4_WP),cos(th)]
            else
               rh=[sin(th),cos(th),0.0_WP]
            end if
            x=cc+Rr*rh
            tv=exact_flow(x)
            ct=dot_product(rh,axis)
            sth=sqrt(1.0_WP-ct**2)
            ut_ex=merge(1.5_WP,2.0_WP,idim.eq.3)*sth
            tr_ex=-merge(3.0_WP,2.0_WP,idim.eq.3)*ct/Rr
            uthet=max(uthet,abs(sqrt(dot_product(tv,tv))-ut_ex),abs(dot_product(tv,rh)))
            h=1.0e-3_WP
            xx=cc+(Rr+2.0_WP*h)*rh
            fp2=exact_flow(xx)
            xx=cc+(Rr+h)*rh
            fp1=exact_flow(xx)
            xx=cc+(Rr-h)*rh
            fm1=exact_flow(xx)
            xx=cc+(Rr-2.0_WP*h)*rh
            fm2=exact_flow(xx)
            trd=max(trd,abs(-(-dot_product(fp2,rh)+8.0_WP*dot_product(fp1,rh)-8.0_WP*dot_product(fm1,rh)+dot_product(fm2,rh))/(12.0_WP*h)-tr_ex))
         end do
         write(*,'(i2,a,es10.3,a,es10.3)') idim,'D potential at r=R: max |U_s - exact|,|u_r| = ',uthet,'   max |-du_r/dr - tr_Lambda_ex| = ',trd
      end do
      ! Quadrature of G: panel 0.5 against panel 0.02
      dimn=3
      Rr=5.0_WP
      Ge1=Gquad(Rr+3.7_WP,0.5_WP)
      Ge2=Gquad(Rr+3.7_WP,0.02_WP)
      write(*,'(a,es10.3,a,es22.14)') '3D G quadrature, panel 0.5 vs 0.02 at eta=3.7: abs diff = ',abs(Ge1-Ge2),'  G = ',Ge2
      dimn=2
      Ge1=Gquad(Rr+3.7_WP,0.5_WP)
      Ge2=Gquad(Rr+3.7_WP,0.02_WP)
      write(*,'(a,es10.3,a,es22.14)') '2D G quadrature, panel 0.5 vs 0.02 at eta=3.7: abs diff = ',abs(Ge1-Ge2),'  G = ',Ge2
   end subroutine sanity_checks

   function frac(x) result(f)
      real(WP), intent(in) :: x
      real(WP) :: f
      f=x-floor(x)
   end function frac

end program test_fit_sphere
