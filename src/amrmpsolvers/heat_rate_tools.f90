!> Local thermal rate tools: effective gas distance, thermal layer thickness and outer-flow fit
module heat_rate_tools
   use precision, only: WP
   implicit none
   private

   public :: lr_H,lr_deff,lr_inv_ell,lr_L,lr_rate,lr_un,lr_fit,lr_kface,lr_Hface,lr_exchange,lr_face_frac

   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP
   ! 6-point Gauss-Legendre rule on [-1,1]
   real(WP), dimension(6), parameter :: gl_x=[-0.9324695142031521_WP,-0.6612093864662645_WP,-0.2386191860831969_WP,0.2386191860831969_WP,0.6612093864662645_WP,0.9324695142031521_WP]
   real(WP), dimension(6), parameter :: gl_w=[0.1713244923791704_WP,0.3607615730481386_WP,0.4679139345726910_WP,0.4679139345726910_WP,0.3607615730481386_WP,0.1713244923791704_WP]

contains

   !> H(x)=(x-1+exp(-x))/x**2 with H(0)=1/2, series for small x
   pure function lr_H(x) result(H)
      real(WP), intent(in) :: x
      real(WP) :: H
      real(WP) :: term,sm
      integer :: n
      if (x.le.0.5_WP) then
         term=0.5_WP
         sm=0.5_WP
         do n=0,28
            term=-term*x/real(n+3,WP)
            sm=sm+term
            if (abs(term).lt.epsilon(1.0_WP)*abs(sm)) exit
         end do
         H=sm
      else
         H=(x-1.0_WP+exp(-x))/(x*x)
      end if
   end function lr_H

   !> Effective gas distance d_eff=2*dg*H(2*dg/ell), without forming ell
   pure function lr_deff(dg,inv_ell) result(deff)
      real(WP), intent(in) :: dg,inv_ell
      real(WP) :: deff
      deff=2.0_WP*dg*lr_H(2.0_WP*dg*inv_ell)
   end function lr_deff

   !> Inverse thermal layer thickness, stronger of the stagnation-point and flat-plate layers
   pure function lr_inv_ell(a,Us,nu,Pr,L,dim) result(inv_ell)
      real(WP), intent(in) :: a,Us,nu,Pr,L
      integer, intent(in) :: dim
      real(WP) :: inv_ell
      real(WP) :: cF,nF,i_stag,i_plate
      if (dim.eq.2) then
         cF=0.5707_WP
         nF=0.3945_WP
      else
         cF=0.5392_WP
         nF=0.3825_WP
      end if
      i_stag=cF*Pr**nF*sqrt(max(a,0.0_WP)/nu)
      i_plate=0.332_WP*Pr**(1.0_WP/3.0_WP)*sqrt(max(Us,0.0_WP)/(nu*L))
      inv_ell=max(i_stag,i_plate)
   end function lr_inv_ell

   !> Radius of curvature of the interface, at least one cell
   pure function lr_L(kappa,dx,dim) result(L)
      real(WP), intent(in) :: kappa,dx
      integer, intent(in) :: dim
      real(WP) :: L
      if (kappa.eq.0.0_WP) then
         L=huge(1.0_WP)
      else if (dim.eq.2) then
         L=max(1.0_WP/abs(kappa),dx)
      else
         L=max(2.0_WP/abs(kappa),dx)
      end if
   end function lr_L

   !> Heat rate coefficient per cell volume, two resistances in series
   pure function lr_rate(Sigma,dl,dg,kl,kg,inv_ell) result(RT)
      real(WP), intent(in) :: Sigma,dl,dg,kl,kg,inv_ell
      real(WP) :: RT
      RT=Sigma/(dl/kl+lr_deff(dg,inv_ell)/kg)
   end function lr_rate

   !> Width of the numerical layer function
   pure function lr_width(dx) result(w)
      real(WP), intent(in) :: dx
      real(WP) :: w
      w=2.0_WP*dx
   end function lr_width

   !> Numerical layer function Psi(eta)=erf(eta/(2dx))
   pure function lr_psi(eta,dx) result(psi)
      real(WP), intent(in) :: eta,dx
      real(WP) :: psi
      psi=erf(eta/lr_width(dx))
   end function lr_psi

   !> Normal velocity of the model flow from continuity, vanishing on the plane
   pure function lr_un(eta,trL,kappa,dx,dim) result(un)
      real(WP), intent(in) :: eta,trL,kappa,dx
      integer, intent(in) :: dim
      real(WP) :: un
      real(WP) :: w,integ,xq
      integer :: q
      w=lr_width(dx)
      if (dim.eq.3) then
         un=-trL/(1.0_WP+0.5_WP*kappa*eta)**2*(eta*erf(eta/w)+w/sqrt(pi)*(exp(-eta**2/w**2)-1.0_WP))
      else
         integ=0.0_WP
         do q=1,6
            xq=0.5_WP*eta*(1.0_WP+gl_x(q))
            integ=integ+gl_w(q)*erf(xq/w)/(1.0_WP+kappa*xq)
         end do
         integ=0.5_WP*eta*integ
         un=-trL/(1.0_WP+kappa*eta)*integ
      end if
   end function lr_un

   !> Fit of the outer tangential velocity and its surface gradient to gas face velocities, in surface coordinates
   pure subroutine lr_fit(dim,ns,xf,ef,uf,ui,n,xI,kappa,dx,Us,a,nfit,ok,Usvec,Us_raw,trL_raw)
      integer, intent(in) :: dim,ns
      real(WP), dimension(3,ns), intent(in) :: xf
      integer, dimension(ns), intent(in) :: ef
      real(WP), dimension(ns), intent(in) :: uf
      real(WP), dimension(3), intent(in) :: ui,n,xI
      real(WP), intent(in) :: kappa,dx
      real(WP), intent(out) :: Us,a
      integer, intent(out) :: nfit
      logical, intent(out) :: ok
      real(WP), dimension(3), intent(out), optional :: Usvec
      real(WP), intent(out), optional :: Us_raw,trL_raw
      real(WP), dimension(3) :: nn,t1,t2,hh,r,rt,xc,d,nf,tf1,tf2,cr,kk,dd
      real(WP), dimension(5,5) :: M
      real(WP), dimension(5) :: c,rhs,sol
      real(WP) :: kap,eta,rtn,s1,s2,g,unu,uc,trL,Usr,Rc,sg,rho,sphi,cphi,phi
      integer :: i,e,nunk,imin
      logical :: good,curv

      ! Defaults of the outputs
      Us=0.0_WP
      a=0.0_WP
      nfit=0
      ok=.false.
      if (present(Usvec)) Usvec=0.0_WP
      if (present(Us_raw)) Us_raw=0.0_WP
      if (present(trL_raw)) trL_raw=0.0_WP

      ! Fallback when the model denominator vanishes inside the sample region
      if (dim.eq.2) then
         nunk=2
         if (kappa*dx.le.-0.4_WP) return
      else
         nunk=5
         if (kappa*dx.le.-0.8_WP) return
      end if
      kap=kappa

      ! Local frame at the plane point: normal and tangents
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

      ! Osculating sphere (3D) or circle (2D) of the cell, signed radius; planar frame for zero curvature
      curv=kappa.ne.0.0_WP
      Rc=0.0_WP
      xc=0.0_WP
      if (curv) then
         Rc=real(dim-1,WP)/kappa
         xc=xI-Rc*nn
      end if
      sg=sign(1.0_WP,Rc)

      ! Accumulate the normal equations over the samples
      M=0.0_WP
      rhs=0.0_WP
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
               call lr_rot_pair(t1,t2,kk,phi,tf1,tf2)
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
         unu=lr_un(eta,1.0_WP/dx,kap,dx,dim)
         if (dim.eq.2) then
            g=lr_psi(eta,dx)/(1.0_WP+kap*eta)
            c(1)=tf1(e)*g
            c(2)=s1*tf1(e)*g+unu*nf(e)
         else
            g=lr_psi(eta,dx)/(1.0_WP+0.5_WP*kap*eta)
            c(1)=tf1(e)*g
            c(2)=tf2(e)*g
            c(3)=s1*tf1(e)*g+unu*nf(e)
            c(4)=(s2*tf1(e)+s1*tf2(e))*g
            c(5)=s2*tf2(e)*g+unu*nf(e)
         end if
         M=M+spread(c,2,5)*spread(c,1,5)
         rhs=rhs+c*uc
      end do
      if (nfit.lt.2*nunk) return

      ! Solve and unscale
      call lr_chol_solve(nunk,M,rhs,sol,good)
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
      Us=Usr
      a=max(0.0_WP,trL)
      ok=.true.
   end subroutine lr_fit

   !> Rotate a pair of tangent vectors about the unit axis kk by the angle phi (Rodrigues)
   pure subroutine lr_rot_pair(t1,t2,kk,phi,r1,r2)
      real(WP), dimension(3), intent(in) :: t1,t2,kk
      real(WP), intent(in) :: phi
      real(WP), dimension(3), intent(out) :: r1,r2
      real(WP) :: cp,sp
      cp=cos(phi)
      sp=sin(phi)
      r1=t1*cp+[kk(2)*t1(3)-kk(3)*t1(2),kk(3)*t1(1)-kk(1)*t1(3),kk(1)*t1(2)-kk(2)*t1(1)]*sp+kk*dot_product(kk,t1)*(1.0_WP-cp)
      r2=t2*cp+[kk(2)*t2(3)-kk(3)*t2(2),kk(3)*t2(1)-kk(1)*t2(3),kk(1)*t2(2)-kk(2)*t2(1)]*sp+kk*dot_product(kk,t2)*(1.0_WP-cp)
   end subroutine lr_rot_pair

   !> Cholesky solve of a symmetric positive definite system, flags a singular matrix
   pure subroutine lr_chol_solve(nu,M,rhs,sol,ok)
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
   end subroutine lr_chol_solve

   !> Harmonic mean of the conductivities of two cells; zero if either is not positive
   pure real(WP) function lr_kface(k1,k2) result(kf)
      real(WP), intent(in) :: k1,k2
      if (k1.le.0.0_WP.or.k2.le.0.0_WP) then
         kf=0.0_WP
      else
         kf=2.0_WP*k1*k2/(k1+k2)
      end if
   end function lr_kface

   !> Conductance of a face over the step per unit cell volume (eq. lr_Hf); C1,C2 are the phase heat capacities per unit cell volume
   pure real(WP) function lr_Hface(dt,kf,w,d,dx,C1,C2,dim) result(H)
      real(WP), intent(in) :: dt,kf,w,d,dx,C1,C2
      integer,  intent(in) :: dim
      if (w.le.0.0_WP.or.min(C1,C2).le.0.0_WP) then
         H=0.0_WP
      else
         H=min(dt*kf*w/(d*dx),min(C1,C2)/(2.0_WP*real(dim,WP)))
      end if
   end function lr_Hface

   !> Heat given by the liquid per unit cell volume (eq. lr_heat_sol) from the temperatures after conduction and HI=R_T*dt
   pure real(WP) function lr_exchange(Cl,Cg,Tl,Tg,HI) result(Q)
      real(WP), intent(in) :: Cl,Cg,Tl,Tg,HI
      if (HI.le.0.0_WP.or.Cl.le.0.0_WP.or.Cg.le.0.0_WP) then
         Q=0.0_WP
      else
         Q=(Tl-Tg)/(1.0_WP/HI+1.0_WP/Cl+1.0_WP/Cg)
      end if
   end function lr_exchange

   !> Fraction of the unit square (u,v) in [0,1]^2 where g0+g1*u+g2*v<0
   pure real(WP) function lr_face_frac(g0,g1,g2) result(A)
      real(WP), intent(in) :: g0,g1,g2
      real(WP) :: a0,a1,a2,s,e
      a0=g0; a1=g1; a2=g2
      if (a1.lt.0.0_WP) then; a0=a0+a1; a1=-a1; end if
      if (a2.lt.0.0_WP) then; a0=a0+a2; a2=-a2; end if
      s=a1+a2
      if (s.le.1.0e-12_WP*abs(a0)) then
         A=merge(1.0_WP,0.0_WP,a0.lt.0.0_WP)
         return
      end if
      e=-a0
      ! Fully dry or wetted square: exact, and avoids the cancellation of the area formula
      if (e.le.0.0_WP) then; A=0.0_WP; return; end if
      if (e.ge.s) then; A=1.0_WP; return; end if
      if (min(a1,a2).le.1.0e-6_WP*s) then
         A=max(0.0_WP,min(1.0_WP,(e-0.5_WP*min(a1,a2))/max(a1,a2)))
      else
         A=max(0.0_WP,min(1.0_WP,(ramp2(e)-ramp2(e-a1)-ramp2(e-a2)+ramp2(e-a1-a2))/(2.0_WP*a1*a2)))
      end if
   contains
      pure real(WP) function ramp2(x)
         real(WP), intent(in) :: x
         ramp2=max(x,0.0_WP)**2
      end function ramp2
   end function lr_face_frac

end module heat_rate_tools
