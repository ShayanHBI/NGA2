!> V1(b): cf_fixedV_step against the exact solution of the 2x2 system eq. cf_fixedV (eigen-decomposition in real(16)); no EOS needed.
!> Usage: test_cf_units [fault]. Errors are binned by the stiffness s=max((r_T+r_Bl)dt/C_l,(r_T+r_Bg)dt/C_g), the 1-norm scale of the exponential.
program test_cf_units
   use precision, only: WP
   use cf_tools,  only: cf_fixedV_step,cf_fault,cf_uscale
   implicit none
   integer, parameter :: QP=selected_real_kind(30),NS=100000,NB=7
   real(WP), parameter :: edge(NB-1)=[1.0e4_WP,1.0e8_WP,1.0e12_WP,1.0e14_WP,1.0e16_WP,1.0e18_WP]
   real(WP) :: Cl,Cg,Tl,Tg,TBl,TBg,rT,rBl,rBg,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg
   real(WP) :: rng,e1,e2,e3,sm,mxT(NB),mxM(NB),mxH(NB),mxAll,mxAll14
   real(QP) :: x0(2),xe(2),xm(2)
   integer :: i,ib,cnt(NB),nbad(NB),nbig(NB),imode
   character(len=16) :: arg
   logical :: ok14
   cf_fault=0
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   do imode=0,1
   cf_uscale=(imode.eq.1)
   call seed_rng()
   mxT=0.0_WP; mxM=0.0_WP; mxH=0.0_WP; cnt=0; nbad=0; nbig=0; mxAll=0.0_WP; mxAll14=0.0_WP
   do i=1,NS
      Cl=lunif(-8.0_WP,4.0_WP); Cg=lunif(-8.0_WP,4.0_WP)
      rT=lunif(-8.0_WP,14.0_WP); rBl=lunif(-8.0_WP,14.0_WP); rBg=lunif(-8.0_WP,14.0_WP)
      Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,400.0_WP); TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
      call cf_fixedV_step(Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg,1.0_WP,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
      call exact(Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg,xe,xm)
      rng=max(Tl,Tg,TBl,TBg)-min(Tl,Tg,TBl,TBg)
      sm=max((rT+rBl)/Cl,(rT+rBg)/Cg)
      ib=1+count(sm.ge.edge)
      cnt(ib)=cnt(ib)+1
      e1=max(abs(Tl1-real(xe(1),WP)),abs(Tg1-real(xe(2),WP)))/rng
      e3=max(abs(Tlm-real(xm(1),WP)),abs(Tgm-real(xm(2),WP)))/rng
      if (.not.(max(e1,e3).lt.1.0e300_WP)) then
         nbad(ib)=nbad(ib)+1
         cycle
      end if
      if (max(e1,e3).gt.1.0e-6_WP) nbig(ib)=nbig(ib)+1
      mxT(ib)=max(mxT(ib),e1); mxM(ib)=max(mxM(ib),e3)
      ! Accuracy of the end temperature relative to the heats that make it: C_k|dT|/(|dU_T|+|dU_Bk|)
      e2=max(Cl*abs(Tl1-real(xe(1),WP))/(abs(dUT)+abs(dUBl)),Cg*abs(Tg1-real(xe(2),WP))/(abs(dUT)+abs(dUBg)))
      if (e2.eq.e2) mxH(ib)=max(mxH(ib),e2)
   end do
   print '(a)','== V1(b) cf_fixedV_step vs exact 2x2 (real(16)); C 10^U(-8,4), rates*dt 10^U(-8,14), T U(280,400), dt=1; 1e5 random cases'
   if (imode.eq.0) then
      print '(a)','   scaling of the augmented matrix: class (|F_k| per row), verbatim'
   else
      print '(a)','   scaling of the augmented matrix: DIAGNOSTIC uniform max|F| (not the class)'
   end if
   print '(a)','   stiffness s=max((r_T+r_Bl)dt/C_l,(r_T+r_Bg)dt/C_g) bin      cases   non-finite   err>1e-6   max |T_k(dt)-exact|/range   max |<T_k>-exact|/range   max C|dT|/(|dU_T|+|dU_B|)'
   do ib=1,NB
      if (ib.eq.1) then
         print '(a,es9.1,a,i10,i12,i11,es27.3,es27.3,es27.3)','                                          s <  ',edge(1),'',cnt(ib),nbad(ib),nbig(ib),mxT(ib),mxM(ib),mxH(ib)
      else if (ib.eq.NB) then
         print '(a,es9.1,a,i10,i12,i11,es27.3,es27.3,es27.3)','                                          s >= ',edge(NB-1),'',cnt(ib),nbad(ib),nbig(ib),mxT(ib),mxM(ib),mxH(ib)
      else
         print '(es9.1,a,es9.1,a,i10,i12,i11,es27.3,es27.3,es27.3)',edge(ib-1),' <= s < ',edge(ib),'                  ',cnt(ib),nbad(ib),nbig(ib),mxT(ib),mxM(ib),mxH(ib)
      end if
   end do
   mxAll=maxval(mxT); mxAll14=maxval(mxT(1:4))
   ok14=(sum(nbad(1:4)).eq.0).and.mxAll14.le.1.0e-10_WP
   print '(a,es10.3,a,i0,a,i0)','   all finite cases: max error ',mxAll,'   non-finite total ',sum(nbad),' of ',NS
   print '(a,l1)','VERDICT V1b (s<1e14: all finite, error <=1e-10 of the range) pass=',ok14
   print '(a,l1)','VERDICT V1b as specified (all 1e5 cases finite, error <=1e-10) pass=',(sum(nbad).eq.0.and.mxAll.le.1.0e-10_WP)
   end do
   cf_uscale=.false.

contains

   subroutine seed_rng()
      integer :: nseed
      integer, allocatable :: seed(:)
      call random_seed(size=nseed)
      allocate(seed(nseed)); seed=20261221
      call random_seed(put=seed)
   end subroutine seed_rng

   real(WP) function unif(a,b)
      real(WP), intent(in) :: a,b
      real(WP) :: r
      call random_number(r)
      unif=a+(b-a)*r
   end function unif

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   !> x'=-A x+b over t=1: x(1)=x0+phi1(-A)(b-A x0) and the mean x0+phi2(-A)(b-A x0), by the 2x2 eigen-decomposition
   subroutine exact(Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg,xe,xm)
      real(WP), intent(in)  :: Cl,Cg,Tl,Tg,rT,rBl,rBg,TBl,TBg
      real(QP), intent(out) :: xe(2),xm(2)
      real(QP) :: A(2,2),b(2),g(2),m,d,lam(2),P(2,2,2),f1,f2,z
      integer :: k
      A(1,1)=(real(rBl,QP)+real(rT,QP))/real(Cl,QP); A(1,2)=-real(rT,QP)/real(Cl,QP)
      A(2,1)=-real(rT,QP)/real(Cg,QP);               A(2,2)=(real(rBg,QP)+real(rT,QP))/real(Cg,QP)
      b=[real(rBl,QP)*real(TBl,QP)/real(Cl,QP),real(rBg,QP)*real(TBg,QP)/real(Cg,QP)]
      x0=[real(Tl,QP),real(Tg,QP)]
      g=b-matmul(A,x0)
      m=0.5_QP*(A(1,1)+A(2,2))
      d=sqrt(0.25_QP*(A(1,1)-A(2,2))**2+A(1,2)*A(2,1))
      lam=[m+d,m-d]
      P(:,:,1)=A; P(1,1,1)=P(1,1,1)-lam(2); P(2,2,1)=P(2,2,1)-lam(2); P(:,:,1)=P(:,:,1)/(lam(1)-lam(2))
      P(:,:,2)=A; P(1,1,2)=P(1,1,2)-lam(1); P(2,2,2)=P(2,2,2)-lam(1); P(:,:,2)=P(:,:,2)/(lam(2)-lam(1))
      xe=x0; xm=x0
      do k=1,2
         z=-lam(k)
         if (abs(z).lt.1.0e-4_QP) then
            f1=1.0_QP+z/2.0_QP+z**2/6.0_QP+z**3/24.0_QP+z**4/120.0_QP+z**5/720.0_QP+z**6/5040.0_QP+z**7/40320.0_QP+z**8/362880.0_QP
            f2=0.5_QP+z/6.0_QP+z**2/24.0_QP+z**3/120.0_QP+z**4/720.0_QP+z**5/5040.0_QP+z**6/40320.0_QP+z**7/362880.0_QP
         else
            f1=(exp(z)-1.0_QP)/z
            f2=(exp(z)-1.0_QP-z)/z**2
         end if
         xe=xe+f1*matmul(P(:,:,k),g)
         xm=xm+f2*matmul(P(:,:,k),g)
      end do
   end subroutine exact

end program test_cf_units
