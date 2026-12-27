! Array wrappers of the solver's own routines for f2py (dx=1)
subroutine w_fit(ns,xf,ef,uf,ul,n,xI,kappa,nu,Us,La,trL,inv_lu,nfit,iok)
   use gas_supply_tools, only: gs_fit
   implicit none
   integer, intent(in) :: ns
   real(kind=8), dimension(3,ns), intent(in) :: xf
   integer, dimension(ns), intent(in) :: ef
   real(kind=8), dimension(ns), intent(in) :: uf
   real(kind=8), dimension(3), intent(in) :: ul,n,xI
   real(kind=8), intent(in) :: kappa,nu
   real(kind=8), dimension(3), intent(out) :: Us
   real(kind=8), dimension(2,2), intent(out) :: La
   real(kind=8), intent(out) :: trL,inv_lu
   integer, intent(out) :: nfit,iok
   logical :: ok
   call gs_fit(ns,xf,ef,uf,ul,n,xI,kappa,nu,Us,La,trL,inv_lu,nfit,ok)
   iok=0; if (ok) iok=1
end subroutine w_fit

! Surface coordinates of m points about one plane
subroutine w_surf(m,x,n,xI,hk,eta,s1,s2,tf1,tf2,nf,rho_R,arc)
   use gas_supply_tools, only: gs_surf,gs_tangents
   implicit none
   integer, intent(in) :: m
   real(kind=8), dimension(3,m), intent(in) :: x
   real(kind=8), dimension(3), intent(in) :: n,xI
   real(kind=8), intent(in) :: hk
   real(kind=8), dimension(m), intent(out) :: eta,s1,s2,rho_R,arc
   real(kind=8), dimension(3,m), intent(out) :: tf1,tf2,nf
   real(kind=8), dimension(3) :: t1,t2
   integer :: i
   call gs_tangents(n,t1,t2)
   do i=1,m
      call gs_surf(x(:,i),n,xI,hk,t1,t2,eta(i),s1(i),s2(i),tf1(:,i),tf2(:,i),nf(:,i),rho_R(i),arc(i))
   end do
end subroutine w_surf

subroutine w_tangents(n,t1,t2)
   use gas_supply_tools, only: gs_tangents
   implicit none
   real(kind=8), dimension(3), intent(in) :: n
   real(kind=8), dimension(3), intent(out) :: t1,t2
   call gs_tangents(n,t1,t2)
end subroutine w_tangents

subroutine w_umod(m,eta,s1,s2,kappa,us,La,inv_lu,U)
   use gas_supply_tools, only: gs_Umod
   implicit none
   integer, intent(in) :: m
   real(kind=8), dimension(m), intent(in) :: eta,s1,s2
   real(kind=8), intent(in) :: kappa,inv_lu
   real(kind=8), dimension(2), intent(in) :: us
   real(kind=8), dimension(2,2), intent(in) :: La
   real(kind=8), dimension(2,m), intent(out) :: U
   integer :: i
   do i=1,m
      U(:,i)=gs_Umod(eta(i),s1(i),s2(i),kappa,us,La,inv_lu)
   end do
end subroutine w_umod

subroutine w_ramp(m,eta,w)
   use gas_supply_tools, only: gs_ramp
   implicit none
   integer, intent(in) :: m
   real(kind=8), dimension(m), intent(in) :: eta
   real(kind=8), dimension(m), intent(out) :: w
   w=gs_ramp(eta)
end subroutine w_ramp

subroutine w_g(m,x,G)
   use gas_supply_tools, only: gs_G
   implicit none
   integer, intent(in) :: m
   real(kind=8), dimension(m), intent(in) :: x
   real(kind=8), dimension(m), intent(out) :: G
   G=gs_G(x)
end subroutine w_g

subroutine w_two(m,n,hU,inter,es,yU,ys,W,q)
   use gas_supply_tools, only: gs_two_values
   implicit none
   integer, intent(in) :: m
   real(kind=8), dimension(3,m), intent(in) :: n
   real(kind=8), dimension(m), intent(in) :: hU,es,yU,ys
   integer, dimension(m), intent(in) :: inter
   real(kind=8), dimension(m), intent(out) :: W,q
   integer :: i
   do i=1,m
      call gs_two_values(n(:,i),hU(i),inter(i).ne.0,es(i),yU(i),ys(i),W(i),q(i))
   end do
end subroutine w_two

subroutine w_ratio2(m,d,xf,n,xI,inter,hU,W,q,inv_lu,r,hat)
   use gas_supply_tools, only: gs_ratio2
   implicit none
   integer, intent(in) :: m
   integer, dimension(m), intent(in) :: d,inter
   real(kind=8), dimension(3,m), intent(in) :: xf,n,xI
   real(kind=8), dimension(m), intent(in) :: hU,W,q,inv_lu
   real(kind=8), dimension(m), intent(out) :: r,hat
   integer :: i
   do i=1,m
      call gs_ratio2(d(i),xf(:,i),n(:,i),xI(:,i),inter(i).ne.0,hU(i),W(i),q(i),inv_lu(i),r(i),hat(i))
   end do
end subroutine w_ratio2

subroutine w_cond(d,xf,n,xI,q,xa,xb,ina,dga,inb,dgb,num,dT,iok)
   use gas_supply_tools, only: gs_cond
   implicit none
   integer, intent(in) :: d,ina,inb
   real(kind=8), dimension(3), intent(in) :: xf,n,xI,xa,xb
   real(kind=8), intent(in) :: q,dga,dgb
   real(kind=8), intent(out) :: num,dT
   integer, intent(out) :: iok
   logical :: ok
   call gs_cond(d,xf,n,xI,q,xa,xb,ina.ne.0,dga,inb.ne.0,dgb,num,dT,ok)
   iok=0; if (ok) iok=1
end subroutine w_cond

subroutine w_inv_ell(trL,Us,nu,Pr,kappa,q)
   use heat_rate_tools, only: lr_inv_ell,lr_L
   implicit none
   real(kind=8), intent(in) :: trL,Us,nu,Pr,kappa
   real(kind=8), intent(out) :: q
   q=lr_inv_ell(trL,Us,nu,Pr,lr_L(kappa,1.0_8,3),3)
end subroutine w_inv_ell
