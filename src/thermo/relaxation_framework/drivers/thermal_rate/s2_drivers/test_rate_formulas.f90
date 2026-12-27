!> Driver A: round-off tests of the local rate formulas
program test_rate_formulas
   use precision, only: WP,QP
   use heat_rate_tools, only: lr_H,lr_deff,lr_inv_ell,lr_L,lr_rate
   implicit none
   real(WP), parameter :: eps=epsilon(1.0_WP)
   integer(8) :: rng_state=88172645463325252_8

   call test_A1()
   call test_A2()
   call test_A3()
   call test_A4()

contains

   !> Uniform random number in [0,1), xorshift64
   function urand() result(u)
      real(WP) :: u
      rng_state=ieor(rng_state,ishft(rng_state,13))
      rng_state=ieor(rng_state,ishft(rng_state,-7))
      rng_state=ieor(rng_state,ishft(rng_state,17))
      u=real(ishft(rng_state,-11),WP)/9007199254740992.0_WP
   end function urand

   !> Quad-precision reference of H(x)=(x-1+exp(-x))/x**2
   function H_ref(x) result(H)
      real(QP), intent(in) :: x
      real(QP) :: H,term,sm
      integer :: n
      if (x.lt.1.0e-3_QP) then
         term=0.5_QP
         sm=0.5_QP
         do n=0,40
            term=-term*x/real(n+3,QP)
            sm=sm+term
         end do
         H=sm
      else
         H=(x-1.0_QP+exp(-x))/(x*x)
      end if
   end function H_ref

   subroutine test_A1()
      integer :: i
      real(WP) :: x,err,errmax,xmax
      errmax=0.0_WP
      xmax=0.0_WP
      do i=0,199
         x=10.0_WP**(-12.0_WP+16.0_WP*real(i,WP)/199.0_WP)
         err=abs(lr_H(x)-real(H_ref(real(x,QP)),WP))/real(H_ref(real(x,QP)),WP)
         if (err.gt.errmax) then
            errmax=err
            xmax=x
         end if
      end do
      write(*,'(a)') '=== A1: lr_H vs quad reference, 200 log points x in [1e-12,1e4]'
      write(*,'(a,es10.3,a,es10.3,a,f6.2,a)') 'max rel err = ',errmax,' at x = ',xmax,'  (',errmax/eps,' eps)'
      write(*,'(a,es24.16,a,es24.16)') 'lr_H(0)  = ',lr_H(0.0_WP),'  expected 0.5: err = ',abs(lr_H(0.0_WP)-0.5_WP)
   end subroutine test_A1

   subroutine test_A2()
      real(WP) :: dg,ell,x,deff,ref,err
      real(QP) :: xq
      integer :: i,nv_deff,nv_deff_slack,nv_rate,nv_rate_slack
      real(WP) :: dl,kl,kg,il,Rm,Rr,mn
      write(*,'(a)') '=== A2: limits and bounds'
      ! inv_ell=0 is the resolved flux, bit exact
      dg=0.37_WP
      deff=lr_deff(dg,0.0_WP)
      write(*,'(a,l2,a,es24.16)') 'inv_ell=0: d_eff.eq.dg bit-exact: ',deff.eq.dg,'   d_eff-dg = ',deff-dg
      Rm=lr_rate(1.3_WP,0.21_WP,dg,2.5_WP,0.7_WP,0.0_WP)
      Rr=1.3_WP/(0.21_WP/2.5_WP+dg/0.7_WP)
      write(*,'(a,l2)') 'inv_ell=0: lr_rate bit-exact vs resolved formula: ',Rm.eq.Rr
      ! thin layer
      dg=0.5_WP
      ell=1.0e-8_WP
      x=2.0_WP*dg/ell
      xq=real(x,QP)
      ref=real(real(ell,QP)*(1.0_QP-(1.0_QP-exp(-xq))/xq),WP)
      deff=lr_deff(dg,1.0_WP/ell)
      write(*,'(a,es10.3,a,es24.16,a,es24.16,a,es10.3)') 'thin x=',x,'  d_eff=',deff,'  ref=',ref,'  rel err=',abs(deff-ref)/ref
      ! thick layer: d_eff/dg-1 against -x/3 (and the spec value -x/6)
      ell=1.0_WP/1.0e-8_WP
      x=2.0_WP*dg/ell
      deff=lr_deff(dg,1.0_WP/ell)
      write(*,'(a,es10.3,a,es14.6,a,es14.6,a,es14.6)') 'thick x=',x,'  d_eff/dg-1=',deff/dg-1.0_WP,'  -x/3=',-x/3.0_WP,'  -x/6=',-x/6.0_WP
      write(*,'(a,es10.3,a,es10.3)') '   rel dev from -x/3: ',abs((deff/dg-1.0_WP)+x/3.0_WP)/(x/3.0_WP),'   rel dev from -x/6: ',abs((deff/dg-1.0_WP)+x/6.0_WP)/(x/6.0_WP)
      ! random bounds
      nv_deff=0
      nv_deff_slack=0
      nv_rate=0
      nv_rate_slack=0
      do i=1,100000
         dg=10.0_WP**(-6.0_WP+8.0_WP*urand())
         ell=10.0_WP**(-6.0_WP+8.0_WP*urand())
         dl=10.0_WP**(-6.0_WP+8.0_WP*urand())
         kg=1.0_WP
         kl=10.0_WP**(-3.0_WP+6.0_WP*urand())
         il=1.0_WP/ell
         deff=lr_deff(dg,il)
         mn=min(dg,ell)
         if (deff.gt.mn) nv_deff=nv_deff+1
         if (deff.gt.mn*(1.0_WP+4.0_WP*eps)) nv_deff_slack=nv_deff_slack+1
         Rm=lr_rate(1.0_WP,dl,dg,kl,kg,il)
         Rr=lr_rate(1.0_WP,dl,dg,kl,kg,0.0_WP)
         if (Rm.lt.Rr) nv_rate=nv_rate+1
         if (Rm.lt.Rr*(1.0_WP-4.0_WP*eps)) nv_rate_slack=nv_rate_slack+1
      end do
      write(*,'(a,i0,a,i0)') 'random 1e5: violations of d_eff<=min(dg,ell): strict ',nv_deff,'  with 4eps slack ',nv_deff_slack
      write(*,'(a,i0,a,i0)') 'random 1e5: violations of R_T>=R_T(resolved):  strict ',nv_rate,'  with 4eps slack ',nv_rate_slack
      err=0.0_WP
   end subroutine test_A2

   subroutine test_A3()
      real(WP), dimension(6) :: fl=[1.0e-3_WP,0.01_WP,0.3_WP,0.5_WP,0.9_WP,0.999_WP]
      real(WP), dimension(4) :: kr=[1.0e-2_WP,1.0_WP,25.0_WP,1.0e2_WP]
      integer :: i,j
      real(WP) :: f,dl,dg,kl,kg,Rt,fluxm,err,errmax
      real(QP) :: TI,fluxq,Tl,Tg
      write(*,'(a)') '=== A3: planar slab, modeled R_T (inv_ell=0) vs two linear profiles'
      write(*,'(a)') '     f        kl/kg      R_T*(Tl-Tg)       profile flux      rel err'
      errmax=0.0_WP
      Tl=1.0_QP
      Tg=0.0_QP
      do i=1,6
         do j=1,4
            f=fl(i)
            dl=0.5_WP*f
            dg=0.5_WP*(1.0_WP-f)
            kg=1.0_WP
            kl=kr(j)
            Rt=lr_rate(1.0_WP,dl,dg,kl,kg,0.0_WP)
            fluxm=Rt*1.0_WP
            TI=(real(kl,QP)/real(dl,QP)*Tl+real(kg,QP)/real(dg,QP)*Tg)/(real(kl,QP)/real(dl,QP)+real(kg,QP)/real(dg,QP))
            fluxq=real(kl,QP)*(Tl-TI)/real(dl,QP)
            err=abs(fluxm-real(fluxq,WP))/real(fluxq,WP)
            errmax=max(errmax,err)
            write(*,'(f9.4,f10.2,2es18.9,es11.2)') f,kl/kg,fluxm,real(fluxq,WP),err
         end do
      end do
      write(*,'(a,es10.3)') 'A3 max rel err = ',errmax
      Rt=lr_rate(1.0_WP,0.5_WP,0.0_WP,25.0_WP,1.0_WP,0.0_WP)
      write(*,'(a,es14.6,a,es14.6)') 'dg=0 (f=1): R_T = ',Rt,'  expected kl/dl = ',25.0_WP/0.5_WP
      Rt=lr_rate(1.0_WP,0.0_WP,0.5_WP,25.0_WP,1.0_WP,0.0_WP)
      write(*,'(a,es14.6,a,es14.6)') 'dl=0 (f=0): R_T = ',Rt,'  expected kg/dg = ',1.0_WP/0.5_WP
      Rt=lr_rate(1.0_WP,0.5_WP,0.0_WP,25.0_WP,1.0_WP,1.0e3_WP)
      write(*,'(a,es14.6,a)') 'dg=0 with inv_ell=1e3: R_T = ',Rt,'  (finite)'
      Rt=lr_rate(1.0_WP,0.0_WP,0.5_WP,25.0_WP,1.0_WP,1.0e3_WP)
      write(*,'(a,es14.6,a,es14.6)') 'dl=0 with inv_ell=1e3: R_T = ',Rt,'  expected kg/d_eff = ',1.0_WP/lr_deff(0.5_WP,1.0e3_WP)
   end subroutine test_A3

   subroutine test_A4()
      real(WP) :: Pr,c2,c3,i1,i2,Ust,a,L,nu,v
      integer :: dim,k
      real(WP), dimension(5) :: kap=[0.0_WP,0.1_WP,-0.1_WP,10.0_WP,-10.0_WP]
      write(*,'(a)') '=== A4: lr_inv_ell and lr_L'
      Pr=0.7_WP
      c2=lr_inv_ell(1.0_WP,0.0_WP,1.0_WP,Pr,1.0_WP,2)
      c3=lr_inv_ell(1.0_WP,0.0_WP,1.0_WP,Pr,1.0_WP,3)
      write(*,'(a,f10.6,a,f10.6,a,es9.2)') 'c_F Pr^n_F (2D) = ',c2,'  spec 0.49587  rel dev ',abs(c2-0.49587_WP)/0.49587_WP
      write(*,'(a,f10.6,a,f10.6,a,es9.2)') 'c_F Pr^n_F (3D) = ',c3,'  spec 0.47049  rel dev ',abs(c3-0.47049_WP)/0.47049_WP
      ! branch switch
      a=2.5_WP
      L=7.0_WP
      nu=0.3_WP
      do dim=2,3
         if (dim.eq.2) then
            i1=0.5707_WP*Pr**0.3945_WP
         else
            i1=0.5392_WP*Pr**0.3825_WP
         end if
         Ust=(i1/(0.332_WP*Pr**(1.0_WP/3.0_WP)))**2*a*L
         v=lr_inv_ell(a,Ust*(1.0_WP-1.0e-6_WP),nu,Pr,L,dim)
         i2=i1*sqrt(a/nu)
         write(*,'(a,i1,a,es12.5,a,l2)') 'dim ',dim,': U_s* = ',Ust,'  below: stagnation branch ',abs(v-i2).lt.1.0e-12_WP*i2
         v=lr_inv_ell(a,Ust*(1.0_WP+1.0e-6_WP),nu,Pr,L,dim)
         write(*,'(a,l2)') '        above: plate branch (value exceeds stagnation) ',v.gt.i2*(1.0_WP+1.0e-7_WP)
      end do
      write(*,'(a)') 'lr_L (dx=1):  kappa_c      2D          3D'
      do k=1,5
         write(*,'(f18.2,2es12.4)') kap(k),lr_L(kap(k),1.0_WP,2),lr_L(kap(k),1.0_WP,3)
      end do
   end subroutine test_A4

end program test_rate_formulas
