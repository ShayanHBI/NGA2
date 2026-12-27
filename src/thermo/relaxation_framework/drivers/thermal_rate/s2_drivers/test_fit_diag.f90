!> Diagnostic round 2: curvilinear frame and limiter variants of the fit on the sphere/circle, sample-set check
program test_fit_diag
   use precision, only: WP
   use heat_rate_tools, only: lr_fit
   use heat_rate_tools_var, only: lr_fit_var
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
      integer :: nint,nskip,nproc,nfb,nfmin,nlim,nmis,maxmis
      real(WP) :: nfmean,eU,ea,eUr,ear,eUv,thU,thA,dvar
   end type stats_t

   integer :: dimn,variant,sw,icoord,ilim
   real(WP) :: Rr
   real(WP), dimension(3) :: cc,axis,Vd
   logical :: m6a,m6b,do_c2
   real(WP), dimension(:), allocatable :: rec_U,rec_tr,rec_Ul,rec_al
   integer :: nrec
   real(WP), dimension(3) :: mdl_n,mdl_xI,mdl_t1,mdl_t2
   real(WP), dimension(5) :: mdl_p
   real(WP) :: mdl_kap

   m6a=.false.
   m6b=.false.
   do_c2=.false.
   sw=4
   icoord=1
   ilim=2
   allocate(rec_U(20000),rec_tr(20000),rec_Ul(20000),rec_al(20000))
   call diag_run()

contains

   !> Round 3: lr_fit must equal lr_fit_var(icoord=1,ilim=2) on all cells (primary and secondary flow, 3D and 2D)
   subroutine diag_run()
      integer :: idim,iv,iR
      type(stats_t) :: st
      real(WP) :: mx
      real(WP), dimension(3) :: ax
      write(*,'(a)') '=== lr_fit vs lr_fit_var(icoord=1,ilim=2): max over all cells of |dU_s|, |da|, |dtrLambda|, |dnfit|, ok flag, |dUsvec| (sw=+-4)'
      do idim=3,2,-1
         ax=merge([0.0_WP,0.0_WP,1.0_WP],[0.0_WP,1.0_WP,0.0_WP],idim.eq.3)
         mx=0.0_WP
         do iv=1,2
            do iR=1,3
               icoord=1
               ilim=2
               call run_case(idim,iv,ax,Rlist(iR),1.0_WP,st)
               mx=max(mx,st%dvar)
            end do
         end do
         write(*,'(i2,a,es10.2,a)') idim,'D max difference over all cells and both flows = ',mx,'  (0 = identical)'
      end do
   end subroutine diag_run

   !> Brute-force sample count over all faces of the domain box (fixed projection frame definitions)
   function brute_count(xI,n) result(nb)
      real(WP), dimension(3), intent(in) :: xI,n
      integer :: nb
      integer, dimension(3) :: lo,hi,m,p
      integer :: d,e,m1,m2,m3
      real(WP), dimension(3) :: xf,r,rt
      real(WP) :: eta
      do d=1,3
         if (d.le.dimn) then
            lo(d)=floor(cc(d)-Rr)-8
            hi(d)=ceiling(cc(d)+Rr)+8
         else
            lo(d)=0
            hi(d)=0
         end if
      end do
      nb=0
      do m3=lo(3),hi(3)
         do m2=lo(2),hi(2)
            do m1=lo(1),hi(1)
               m=[m1,m2,m3]
               do e=1,dimn
                  xf=[real(m1,WP)+0.5_WP,real(m2,WP)+0.5_WP,real(m3,WP)+0.5_WP]
                  if (dimn.eq.2) xf(3)=0.0_WP
                  xf(e)=real(m(e),WP)
                  r=xf-xI
                  eta=dot_product(n,r)
                  rt=r-eta*n
                  if (eta.le.0.0_WP.or.eta.gt.2.5_WP.or.sqrt(dot_product(rt,rt)).gt.2.5_WP) cycle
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

   !> Model flow of the fit (variant 3) with the parameters of the current cell, built from lr_un
   function model_flow(x) result(u)
      use heat_rate_tools, only: lr_un
      real(WP), dimension(3), intent(in) :: x
      real(WP), dimension(3) :: u
      real(WP), dimension(3) :: r
      real(WP) :: eta,s1,s2,g,un
      r=x-mdl_xI
      eta=dot_product(mdl_n,r)
      s1=dot_product(r,mdl_t1)
      s2=dot_product(r,mdl_t2)
      if (dimn.eq.2) then
         g=erf(0.5_WP*eta)/(1.0_WP+mdl_kap*eta)
         u=(mdl_p(1)+mdl_p(2)*s1)*g*mdl_t1
      else
         g=erf(0.5_WP*eta)/(1.0_WP+0.5_WP*mdl_kap*eta)
         u=((mdl_p(1)+mdl_p(3)*s1+mdl_p(4)*s2)*mdl_t1+(mdl_p(2)+mdl_p(4)*s1+mdl_p(5)*s2)*mdl_t2)*g
      end if
      un=lr_un(eta,merge(mdl_p(2),mdl_p(3)+mdl_p(5),dimn.eq.2),mdl_kap,1.0_WP,dimn)
      u=u+un*mdl_n
   end function model_flow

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
      integer :: nfit,nfit0,nb
      logical :: ok,ok0,limact
      real(WP) :: Us0,a0,Ur0,Tr0
      real(WP), dimension(3) :: usv0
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
      st%nlim=0
      st%nmis=0
      st%maxmis=0
      st%dvar=0.0_WP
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
               call lr_fit_var(dim=dimn,ns=ns,xf=xf(:,1:ns),ef=ef(1:ns),uf=uf(1:ns),ui=Vd,n=n,xI=xI*scale,kappa=kappa/scale,dx=scale,Us=Us,a=a,nfit=nfit,ok=ok,icoord=icoord,ilim=ilim,limact=limact,Usvec=usv,Us_raw=Us_raw,trL_raw=trL_raw)
               if (icoord.eq.1.and.ilim.eq.2) then
                  call lr_fit(dim=dimn,ns=ns,xf=xf(:,1:ns),ef=ef(1:ns),uf=uf(1:ns),ui=Vd,n=n,xI=xI*scale,kappa=kappa/scale,dx=scale,Us=Us0,a=a0,nfit=nfit0,ok=ok0,Usvec=usv0,Us_raw=Ur0,trL_raw=Tr0)
                  st%dvar=max(st%dvar,abs(Us-Us0),abs(a-a0),abs(real(nfit-nfit0,WP)),merge(0.0_WP,1.0_WP,ok.eqv.ok0),sqrt(dot_product(usv-usv0,usv-usv0)),abs(trL_raw-Tr0),abs(Us_raw-Ur0))
               end if
               if (do_c2) then
                  nb=brute_count(xI,n)
                  st%nmis=st%nmis+merge(1,0,nb.ne.nfit)
                  st%maxmis=max(st%maxmis,abs(nb-nfit))
               end if
               if (ok.and.limact) st%nlim=st%nlim+1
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

   function frac(x) result(f)
      real(WP), intent(in) :: x
      real(WP) :: f
      f=x-floor(x)
   end function frac

end program test_fit_diag
