!> Driver B: divergence of the model velocity field built from lr_un on a curved surface
program test_un_continuity
   use precision, only: WP
   use heat_rate_tools, only: lr_un
   implicit none
   real(WP), parameter :: dx=1.0_WP
   real(WP), parameter :: D=1.0_WP
   real(WP), parameter :: pi=3.14159265358979323846264338327950288_WP
   real(WP), dimension(3), parameter :: cen=[0.3_WP,-0.2_WP,0.15_WP]
   real(WP), dimension(6), parameter :: etas=[0.1_WP,0.5_WP,1.0_WP,1.5_WP,2.0_WP,2.5_WP]
   real(WP), dimension(5), parameter :: ths=[0.5_WP,1.0_WP,1.5_WP,2.0_WP,2.5_WP]
   real(WP), parameter :: phi0=0.7_WP
   integer :: dim,iR,isg,ie,ith
   real(WP) :: R,sig,kc,eta,th,rho,hstep,dv,dv2d,dundeta,m_ok,m_ctl,m_ctl_rel,m_ctl_D
   real(WP), dimension(3) :: x
   real(WP), dimension(2) :: Rs=[5.0_WP,10.0_WP]

   write(*,'(a)') '=== B: continuity of the model field, max |div u|/|D| (FD 4th order, step 1e-3 dx)'
   write(*,'(a)') ' dim   R   sigma   kappa_c   max|div|/D (model)   control: max|div|/D   control: max|div|/|du_n/deta|'
   do dim=2,3
      do iR=1,2
         R=Rs(iR)
         do isg=1,2
            sig=merge(1.0_WP,-1.0_WP,isg.eq.1)
            kc=sig*real(dim-1,WP)/R
            m_ok=0.0_WP
            m_ctl=0.0_WP
            m_ctl_rel=0.0_WP
            m_ctl_D=0.0_WP
            do ie=1,6
               do ith=1,5
                  eta=etas(ie)*dx
                  th=ths(ith)
                  rho=R+sig*eta
                  if (dim.eq.2) then
                     x=cen+rho*[cos(th),sin(th),0.0_WP]
                  else
                     x=cen+rho*[sin(th)*cos(phi0),sin(th)*sin(phi0),cos(th)]
                  end if
                  hstep=1.0e-3_WP*dx
                  dv=divergence(dim,0,x,R,sig,hstep)
                  m_ok=max(m_ok,abs(dv)/D)
                  if (dim.eq.3) then
                     dv2d=divergence(dim,1,x,R,sig,hstep)
                     dundeta=(-lr_un(eta+2.0_WP*hstep,D,kc,dx,3)+8.0_WP*lr_un(eta+hstep,D,kc,dx,3)-8.0_WP*lr_un(eta-hstep,D,kc,dx,3)+lr_un(eta-2.0_WP*hstep,D,kc,dx,3))/(12.0_WP*hstep)
                     m_ctl_D=max(m_ctl_D,abs(dv2d)/D)
                     m_ctl_rel=max(m_ctl_rel,abs(dv2d)/abs(dundeta))
                  end if
               end do
            end do
            if (dim.eq.3) then
               write(*,'(i4,f6.1,f7.0,f10.4,es18.3,es21.3,es27.3)') dim,R,sig,kc,m_ok,m_ctl_D,m_ctl_rel
            else
               write(*,'(i4,f6.1,f7.0,f10.4,es18.3,a)') dim,R,sig,kc,m_ok,'                  n/a                      n/a'
            end if
         end do
      end do
   end do

   call control_detail()

contains

   !> Control by eta (3D convex): 2D form with kappa_c in place of the mean, error relative to |du_n/deta| and to u_n
   subroutine control_detail()
      real(WP), dimension(3) :: Rc=[5.0_WP,10.0_WP,20.0_WP]
      integer :: i,j,k
      real(WP) :: Rl,kc3,eta3,dvc,dun,mx_rel,mx_un,un3,un2
      write(*,'(a)') '--- control detail, 3D convex: per eta, max over 5 positions of |div|/|du_n/deta| and of |u_n(2D form)-u_n(3D)|/|u_n(3D)|'
      write(*,'(a)') '    R      eta=0.1    0.5      1.0      1.5      2.0      2.5   |  max over eta of |du_n|/|u_n|'
      do i=1,3
         Rl=Rc(i)
         kc3=2.0_WP/Rl
         mx_un=0.0_WP
         write(*,'(f6.1)',advance='no') Rl
         do j=1,6
            eta3=etas(j)*dx
            mx_rel=0.0_WP
            do k=1,5
               x=cen+(Rl+eta3)*[sin(ths(k))*cos(phi0),sin(ths(k))*sin(phi0),cos(ths(k))]
               dvc=divergence(3,1,x,Rl,1.0_WP,1.0e-3_WP*dx)
               dun=(-lr_un(eta3+2.0e-3_WP,D,kc3,dx,3)+8.0_WP*lr_un(eta3+1.0e-3_WP,D,kc3,dx,3)-8.0_WP*lr_un(eta3-1.0e-3_WP,D,kc3,dx,3)+lr_un(eta3-2.0e-3_WP,D,kc3,dx,3))/12.0e-3_WP
               mx_rel=max(mx_rel,abs(dvc)/abs(dun))
            end do
            un3=lr_un(eta3,D,kc3,dx,3)
            un2=lr_un(eta3,D,kc3,dx,2)
            mx_un=max(mx_un,abs(un2-un3)/abs(un3))
            write(*,'(f9.4)',advance='no') mx_rel
         end do
         write(*,'(a,f9.4)') '   |',mx_un
      end do
   end subroutine control_detail

   !> Model velocity at x: tangential part with Psi and curvature factor plus normal part from lr_un
   function field(dim,mode,x,R,sig) result(u)
      integer, intent(in) :: dim,mode
      real(WP), dimension(3), intent(in) :: x
      real(WP), intent(in) :: R,sig
      real(WP), dimension(3) :: u
      real(WP), dimension(3) :: rel,er,eth
      real(WP) :: rho,eta,kc,thp,php,V,un,psi
      rel=x-cen
      if (dim.eq.2) rel(3)=0.0_WP
      rho=sqrt(dot_product(rel,rel))
      er=rel/rho
      eta=sig*(rho-R)
      kc=sig*real(dim-1,WP)/R
      psi=erf(eta/(2.0_WP*dx))
      if (dim.eq.2) then
         thp=atan2(rel(2),rel(1))
         eth=[-er(2),er(1),0.0_WP]
         V=D*R*thp
         u=V*psi/(1.0_WP+kc*eta)*eth
         un=lr_un(eta,D,kc,dx,2)
      else
         thp=acos(rel(3)/rho)
         php=atan2(rel(2),rel(1))
         eth=[cos(thp)*cos(php),cos(thp)*sin(php),-sin(thp)]
         V=D*R*tan(0.5_WP*thp)
         u=V*psi/(1.0_WP+0.5_WP*kc*eta)*eth
         if (mode.eq.0) then
            un=lr_un(eta,D,kc,dx,3)
         else
            un=lr_un(eta,D,kc,dx,2)
         end if
      end if
      u=u+un*sig*er
   end function field

   !> Divergence by 4th-order central differences in Cartesian coordinates
   function divergence(dim,mode,x,R,sig,h) result(dv)
      integer, intent(in) :: dim,mode
      real(WP), dimension(3), intent(in) :: x
      real(WP), intent(in) :: R,sig,h
      real(WP) :: dv
      real(WP), dimension(3) :: e,fp2,fp1,fm1,fm2
      integer :: d
      dv=0.0_WP
      do d=1,dim
         e=0.0_WP
         e(d)=h
         fp2=field(dim,mode,x+2.0_WP*e,R,sig)
         fp1=field(dim,mode,x+e,R,sig)
         fm1=field(dim,mode,x-e,R,sig)
         fm2=field(dim,mode,x-2.0_WP*e,R,sig)
         dv=dv+(-fp2(d)+8.0_WP*fp1(d)-8.0_WP*fm1(d)+fm2(d))/(12.0_WP*h)
      end do
   end function divergence

end program test_un_continuity
