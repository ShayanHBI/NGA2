!> Check of lr_face_frac against a fine quadrature (exact in v, 20000 midpoints in u) on random and degenerate planes
program test_face_frac
   use precision,       only: WP
   use heat_rate_tools, only: lr_face_frac
   implicit none
   integer, parameter :: ncase=10000,nu=20000
   integer :: n,iu,ndeg,imax
   real(WP) :: h1,h2,g0,g1,g2,A,Aq,err,emax,emaxdeg,u,r(3),f,t
   emax=0.0_WP; emaxdeg=0.0_WP; ndeg=0; imax=0
   call random_seed()
   do n=1,ncase
      call random_number(r)
      g0=2.5_WP*(2.0_WP*r(1)-1.0_WP)
      g1=3.0_WP*(2.0_WP*r(2)-1.0_WP)
      g2=3.0_WP*(2.0_WP*r(3)-1.0_WP)
      select case (mod(n,10))
      case (1); g1=0.0_WP
      case (2); g2=0.0_WP
      case (3); g1=0.0_WP; g2=0.0_WP
      case (4); g1=1.0e-9_WP*g1
      case (5); g2=1.0e-8_WP*g2
      case (6); g0=0.0_WP
      case (7); g1=-abs(g1); g2=abs(g2)
      end select
      A=lr_face_frac(g0,g1,g2)
      ! Quadrature over the axis with the smaller slope, exact along the other
      h1=g1; h2=g2
      if (abs(g1).gt.abs(g2)) then; h1=g2; h2=g1; end if
      Aq=0.0_WP
      do iu=1,nu
         u=(real(iu,WP)-0.5_WP)/real(nu,WP)
         t=-(g0+h1*u)
         if (h2.eq.0.0_WP) then
            f=merge(1.0_WP,0.0_WP,t.gt.0.0_WP)
         else if (h2.gt.0.0_WP) then
            f=max(0.0_WP,min(1.0_WP,t/h2))
         else
            f=1.0_WP-max(0.0_WP,min(1.0_WP,t/h2))
         end if
         Aq=Aq+f
      end do
      Aq=Aq/real(nu,WP)
      err=abs(A-Aq)
      if (mod(n,10).ge.1.and.mod(n,10).le.5) then
         emaxdeg=max(emaxdeg,err); ndeg=ndeg+1
      end if
      if (err.gt.emax) then; emax=err; imax=n; if (err.gt.2.0e-6_WP) print *,"bad",n,g0,g1,g2,A,Aq; end if
   end do
   print '(a,i0,a,es10.3,a,i0,a,es10.3,a,i0)','cases=',ncase,' max err=',emax,' (case ',imax,') degenerate-class max err=',emaxdeg,' n=',ndeg
   print '(a,l1)','pass (err<=2e-6): ',emax.le.2.0e-6_WP
end program test_face_frac
