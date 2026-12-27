!> lr_fit on convex (side=1) and concave (side=-1) surfaces: divergence-free flow with uniform surface divergence Dv
program test_fit_concave
   use precision, only: WP
   use heat_rate_tools, only: lr_fit,lr_un
   implicit none
   real(WP), parameter :: Dv=0.2_WP
   real(WP), dimension(3), parameter :: Rlist=[5.0_WP,8.0_WP,12.0_WP]
   real(WP), dimension(3), parameter :: tlist=[0.0_WP,0.2_WP,0.4_WP]
   integer :: dimn,ir,is,it,i,j,k,e,ns,nfit,kmax,ip
   real(WP) :: R,sig,kap,rho,eta,th,un,Us,a,ut,Uex,amin,amax,eU,phi
   real(WP), dimension(3) :: n,xI,x,er,et,pole,ui,off,q
   real(WP), dimension(3,2000) :: xf
   integer, dimension(2000) :: ef
   real(WP), dimension(2000) :: uf
   logical :: ok
   write(*,'(a)') ' dim side  R/dx  theta   a/a_ex min   max   max|Us-Us_ex|/(Dv*R)'
   do dimn=2,3
      ui=[0.3_WP,-0.2_WP,0.5_WP]
      if (dimn.eq.2) ui(3)=0.0_WP
      kmax=merge(0,3,dimn.eq.2)
      do is=1,-1,-2
         sig=real(is,WP)
         do ir=1,3
            R=Rlist(ir)
            kap=sig*real(dimn-1,WP)/R
            do it=1,3
               amin=huge(1.0_WP); amax=-huge(1.0_WP); eU=0.0_WP
               do ip=1,20
                  ! Pole and plane point, 20 orientations; sphere centre at the origin
                  phi=2.0_WP*3.14159265358979_WP*real(ip,WP)*0.6180339887_WP
                  pole=[cos(phi),sin(phi),0.0_WP]
                  if (dimn.eq.3) pole=[cos(phi),sin(phi),0.1_WP*real(ip-10,WP)]
                  pole=pole/sqrt(sum(pole**2))
                  if (dimn.eq.3) then
                     q=[0.3_WP,0.5_WP,-0.7_WP]
                     et=q-dot_product(q,pole)*pole
                  else
                     et=[-pole(2),pole(1),0.0_WP]
                  end if
                  et=et/sqrt(sum(et**2))
                  th=tlist(it)
                  er=cos(th)*pole+sin(th)*et
                  n=sig*er
                  xI=R*er
                  ! Faces of a grid with a shifted origin
                  off=[0.37_WP,0.21_WP,0.13_WP]
                  if (dimn.eq.2) off(3)=0.0_WP
                  ns=0
                  do k=-kmax,kmax; do j=-3,3; do i=-3,3; do e=1,dimn
                     x=real(nint(xI),WP)+real([i,j,k],WP)+off
                     if (dimn.eq.2) x(3)=0.0_WP
                     x(e)=x(e)-0.5_WP
                     rho=sqrt(sum(x**2))
                     eta=sig*(rho-R)
                     if (eta.le.0.1_WP) cycle
                     q=x/rho
                     th=acos(max(-1.0_WP,min(1.0_WP,dot_product(q,pole))))
                     et=dot_product(q,pole)*q-pole
                     if (sqrt(sum(et**2)).gt.1.0e-12_WP) et=et/sqrt(sum(et**2))
                     if (dimn.eq.2) then
                        ut=Dv*R*th*erf(0.5_WP*eta)/(1.0_WP+kap*eta)
                     else
                        ut=Dv*R*tan(0.5_WP*th)*erf(0.5_WP*eta)/(1.0_WP+0.5_WP*kap*eta)
                     end if
                     un=lr_un(eta,Dv,kap,1.0_WP,dimn)
                     ns=ns+1
                     xf(:,ns)=x
                     ef(ns)=e
                     uf(ns)=ut*et(e)+sig*un*q(e)+ui(e)
                  end do; end do; end do; end do
                  call lr_fit(dim=dimn,ns=ns,xf=xf(:,1:ns),ef=ef(1:ns),uf=uf(1:ns),ui=ui,n=n,xI=xI,kappa=kap,dx=1.0_WP,Us=Us,a=a,nfit=nfit,ok=ok)
                  if (.not.ok) then
                     write(*,*) 'fallback',dimn,is,R
                     cycle
                  end if
                  th=tlist(it)
                  Uex=merge(Dv*R*th,Dv*R*tan(0.5_WP*th),dimn.eq.2)
                  amin=min(amin,a/Dv); amax=max(amax,a/Dv); eU=max(eU,abs(Us-Uex)/(Dv*R))
               end do
               write(*,'(2i4,2f7.2,3x,2f8.4,es12.3)') dimn,is,R,tlist(it),amin,amax,eU
            end do
         end do
      end do
   end do
end program test_fit_concave
