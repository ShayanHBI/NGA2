!> Diagnostic variants of the outer-flow fit: curvilinear sample frame (icoord) and limiter choice (ilim)
module heat_rate_tools_var
   use precision, only: WP
   use heat_rate_tools, only: lr_un
   implicit none
   private

   public :: lr_fit_var

contains

   !> Fit as lr_fit; icoord=0 fixed projection frame, 1 osculating sphere/circle of kappa; ilim=0 u_max, 1 u_max/m at the samples, 2 none
   pure subroutine lr_fit_var(dim,ns,xf,ef,uf,ui,n,xI,kappa,dx,Us,a,nfit,ok,icoord,ilim,limact,Usvec,Us_raw,trL_raw)
      integer, intent(in) :: dim,ns,icoord,ilim
      real(WP), dimension(3,ns), intent(in) :: xf
      integer, dimension(ns), intent(in) :: ef
      real(WP), dimension(ns), intent(in) :: uf
      real(WP), dimension(3), intent(in) :: ui,n,xI
      real(WP), intent(in) :: kappa,dx
      real(WP), intent(out) :: Us,a
      integer, intent(out) :: nfit
      logical, intent(out) :: ok,limact
      real(WP), dimension(3), intent(out), optional :: Usvec
      real(WP), intent(out), optional :: Us_raw,trL_raw
      real(WP), dimension(3) :: nn,t1,t2,hh,r,rt,xc,d,nf,tf1,tf2,cr,kk,dd
      real(WP), dimension(5,5) :: M
      real(WP), dimension(5) :: c,rhs,sol
      real(WP) :: eta,rtn,s1,s2,g,unu,uc,umax,rmax,trL,Usr,Rc,sg,rho,sphi,cphi,phi,mfac,cp,sp
      integer :: i,e,nunk,imin
      logical :: good,curv

      Us=0.0_WP
      a=0.0_WP
      nfit=0
      ok=.false.
      limact=.false.
      if (present(Usvec)) Usvec=0.0_WP
      if (present(Us_raw)) Us_raw=0.0_WP
      if (present(trL_raw)) trL_raw=0.0_WP

      if (dim.eq.2) then
         nunk=2
         if (kappa*dx.le.-0.4_WP) return
      else
         nunk=5
         if (kappa*dx.le.-0.8_WP) return
      end if

      nn(:)=n(:)
      if (dim.eq.2) then
         t1=[-nn(2),nn(1),0.0_WP]
         t2=0.0_WP
      else
         hh=0.0_WP
         imin=minloc(abs(nn),dim=1)
         hh(imin)=1.0_WP
         t1=hh-dot_product(hh,nn)*nn
         t1=t1/sqrt(dot_product(t1,t1))
         t2=[nn(2)*t1(3)-nn(3)*t1(2),nn(3)*t1(1)-nn(1)*t1(3),nn(1)*t1(2)-nn(2)*t1(1)]
      end if

      ! Osculating sphere (3D) or circle (2D) of the cell, signed radius
      curv=icoord.eq.1.and.kappa.ne.0.0_WP
      Rc=0.0_WP
      xc=0.0_WP
      if (curv) then
         Rc=real(dim-1,WP)/kappa
         xc=xI-Rc*nn
      end if
      sg=sign(1.0_WP,Rc)

      M=0.0_WP
      rhs=0.0_WP
      umax=0.0_WP
      rmax=0.0_WP
      mfac=0.0_WP
      do i=1,ns
         e=ef(i)
         uc=uf(i)-ui(e)
         if (curv) then
            d=xf(:,i)-xc
            rho=sqrt(dot_product(d,d))
            nf=sg*d/rho
            eta=sg*(rho-abs(Rc))
            cr=[nn(2)*nf(3)-nn(3)*nf(2),nn(3)*nf(1)-nn(1)*nf(3),nn(1)*nf(2)-nn(2)*nf(1)]
            sphi=sqrt(dot_product(cr,cr))
            cphi=dot_product(nn,nf)
            phi=atan2(sphi,cphi)
            if (sphi.gt.1.0e-14_WP) then
               kk=cr/sphi
               cp=cos(phi)
               sp=sin(phi)
               tf1=t1*cp+[kk(2)*t1(3)-kk(3)*t1(2),kk(3)*t1(1)-kk(1)*t1(3),kk(1)*t1(2)-kk(2)*t1(1)]*sp+kk*dot_product(kk,t1)*(1.0_WP-cp)
               tf2=t2*cp+[kk(2)*t2(3)-kk(3)*t2(2),kk(3)*t2(1)-kk(1)*t2(3),kk(1)*t2(2)-kk(2)*t2(1)]*sp+kk*dot_product(kk,t2)*(1.0_WP-cp)
               dd=(nf-cphi*nn)/sphi
               s1=abs(Rc)*phi*dot_product(dd,t1)/dx
               s2=abs(Rc)*phi*dot_product(dd,t2)/dx
            else
               tf1=t1
               tf2=t2
               s1=0.0_WP
               s2=0.0_WP
            end if
            rtn=abs(Rc)*phi
         else
            r=xf(:,i)-xI
            eta=dot_product(nn,r)
            rt=r-eta*nn
            rtn=sqrt(dot_product(rt,rt))
            nf=nn
            tf1=t1
            tf2=t2
            s1=dot_product(r,t1)/dx
            s2=dot_product(r,t2)/dx
         end if
         if (eta.le.0.0_WP.or.eta.gt.2.5_WP*dx.or.rtn.gt.2.5_WP*dx) cycle
         nfit=nfit+1
         unu=lr_un(eta,1.0_WP/dx,kappa,dx,dim)
         if (dim.eq.2) then
            g=erf(eta/(2.0_WP*dx))/(1.0_WP+kappa*eta)
            c(1)=tf1(e)*g
            c(2)=s1*tf1(e)*g+unu*nf(e)
         else
            g=erf(eta/(2.0_WP*dx))/(1.0_WP+0.5_WP*kappa*eta)
            c(1)=tf1(e)*g
            c(2)=tf2(e)*g
            c(3)=s1*tf1(e)*g+unu*nf(e)
            c(4)=(s2*tf1(e)+s1*tf2(e))*g
            c(5)=s2*tf2(e)*g+unu*nf(e)
         end if
         M=M+spread(c,2,5)*spread(c,1,5)
         rhs=rhs+c*uc
         umax=max(umax,abs(uc))
         rmax=max(rmax,rtn)
         mfac=max(mfac,g)
      end do
      if (nfit.lt.2*nunk) return

      call chol_solve(nunk,M,rhs,sol,good)
      if (.not.good) return
      if (dim.eq.2) then
         trL=sol(2)/dx
         Usr=abs(sol(1))
         if (present(Usvec)) Usvec=sol(1)*t1
      else
         trL=(sol(3)+sol(5))/dx
         Usr=sqrt(sol(1)**2+sol(2)**2)
         if (present(Usvec)) Usvec=sol(1)*t1+sol(2)*t2
      end if
      if (present(Us_raw)) Us_raw=Usr
      if (present(trL_raw)) trL_raw=trL

      ! Limiter variants
      Us=Usr
      a=max(0.0_WP,trL)
      select case (ilim)
      case (0)
         Us=min(Usr,umax)
         if (rmax.gt.0.0_WP) a=min(a,umax/rmax)
      case (1)
         if (mfac.gt.0.0_WP) Us=min(Usr,umax/mfac)
         if (rmax.gt.0.0_WP.and.mfac.gt.0.0_WP) a=min(a,umax/(rmax*mfac))
      case default
      end select
      limact=Us.lt.Usr.or.a.lt.max(0.0_WP,trL)
      ok=.true.
   end subroutine lr_fit_var

   !> Cholesky solve of a symmetric positive definite system, flags a singular matrix
   pure subroutine chol_solve(nu,M,rhs,sol,ok)
      integer, intent(in) :: nu
      real(WP), dimension(5,5), intent(in) :: M
      real(WP), dimension(5), intent(in) :: rhs
      real(WP), dimension(5), intent(out) :: sol
      logical, intent(out) :: ok
      real(WP), dimension(5,5) :: Lc
      real(WP), dimension(5) :: y
      real(WP) :: dmax,piv
      integer :: i,j
      Lc=0.0_WP
      y=0.0_WP
      sol=0.0_WP
      ok=.false.
      dmax=0.0_WP
      do i=1,nu
         dmax=max(dmax,M(i,i))
      end do
      do j=1,nu
         piv=M(j,j)-sum(Lc(j,1:j-1)**2)
         if (piv.le.1.0e-12_WP*dmax) return
         Lc(j,j)=sqrt(piv)
         do i=j+1,nu
            Lc(i,j)=(M(i,j)-sum(Lc(i,1:j-1)*Lc(j,1:j-1)))/Lc(j,j)
         end do
      end do
      do i=1,nu
         y(i)=(rhs(i)-sum(Lc(i,1:i-1)*y(1:i-1)))/Lc(i,i)
      end do
      do i=nu,1,-1
         sol(i)=(y(i)-sum(Lc(i+1:nu,i)*sol(i+1:nu)))/Lc(i,i)
      end do
      ok=.true.
   end subroutine chol_solve

end module heat_rate_tools_var
