!> Cell/face network (copied from ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/thermal_rate/s3_drivers/heat_net.f90) and the heat step M5 and its coupled-faces variants CF, CF-0
module cf_net
   use precision, only: WP
   use cf_tools,  only: cf_fault,cf_fixedV_step,cf_m5_partA,cf_closed,cf_closed2
   implicit none
   private

   public :: net,net_init,net_cond_a,net_step,M5,CF,CF0,CFC,CF0C,CFCB,CF0CB,CF3,CF03,CFE,CFEU,CF0U,cfstat,cfchk,cf_ekk

   !> CFC, CF0C: CF and CF-0 with part A by the closed form cf_closed (a=1/C_vl, d=1/C_vg, b=c=0)
   !> CFCB, CF0CB: diagnostic, as CFC and CF0C with the exchange heat from the energy balance of the phase of smaller C_v (not in SPEC_CF2)
   integer, parameter :: M5=5,CF=6,CF0=7,CFC=8,CF0C=9,CFCB=10,CF0CB=11
   !> CF3, CF03: CF and CF-0 with part A by the unified closed form cf_closed2 (a=1/C_vl, d=1/C_vg, b=c=0) and the net-heat update (no exchange heat)
   integer, parameter :: CF3=12,CF03=13
   !> CFE, CFEU, CF0U (round 4): as CF3 with the receiver weight beta = E_kk of exp(-A) (exact weight of T_k^0 in the frozen exponential step, CFE, CFEU)
   !> or exp(-G_k/C_k) (CF0U); CFEU and CF0U scale the heat uniformly over the faces the receiver receives
   integer, parameter :: CFE=14,CFEU=15,CF0U=16
   !> Statistics of the interfacial-interfacial faces (accumulated by net_step, reset by the caller): faces, faces with the cap binding,
   !> sum (H^F-H)|T_nb-<T_k>|, sum H^F|T_nb-<T_k>|
   real(WP), save :: cfstat(4)=0.0_WP
   !> Checks of the receiver weight (reset by the caller): receiver phases tested (a), cases beta > E_kk(actual)(1+1e-12), receiver phases tested (b),
   !> cases E_kk(actual) - sum H/C < -1e-12, smallest E_kk(actual) - sum H/C
   real(WP), save :: cfchk(5)=[0.0_WP,0.0_WP,0.0_WP,0.0_WP,huge(1.0_WP)]

   !> Phase 1 = liquid, 2 = gas; alpha = phase fraction, rhoc = rho*c per phase volume, C = alpha*rhoc (per unit cell volume)
   type :: net
      integer  :: nc=0,nf=0,dim=1
      real(WP) :: dx=1.0_WP
      logical,  allocatable :: ifc(:)
      real(WP), allocatable :: alpha(:,:),rhoc(:,:),C(:,:),kc(:,:),RT(:)
      integer,  allocatable :: fi(:),fj(:)
      logical,  allocatable :: fint(:)
      real(WP), allocatable :: fw(:,:),fd(:,:)
   end type net

contains

   !> Weight E_kk of T_k^0 in T_k(dt) of the frozen exponential step exp(-A), A=[[(HI+G1)/C1,-HI/C1],[-HI/C2,(HI+G2)/C2]] (already times dt)
   real(WP) function cf_ekk(k,HI,G1,G2,C1,C2)
      integer,  intent(in) :: k
      real(WP), intent(in) :: HI,G1,G2,C1,C2
      real(WP) :: A11,A22,A12,A21,m,dk,q,lam1,lam2,Gk,Ck,wpl,wmi,det
      Gk=merge(G1,G2,k.eq.1); Ck=merge(C1,C2,k.eq.1)
      cf_ekk=1.0_WP
      if (Ck.le.0.0_WP) return
      if (HI.le.0.0_WP.or.C1.le.0.0_WP.or.C2.le.0.0_WP) then
         cf_ekk=exp(-Gk/Ck)
         return
      end if
      A11=(HI+G1)/C1; A22=(HI+G2)/C2; A12=-HI/C1; A21=-HI/C2
      m=0.5_WP*(A11+A22)
      dk=m-merge(A11,A22,k.eq.1)
      q=sqrt(max(0.25_WP*(A11-A22)**2+A12*A21,0.0_WP))
      if (q.lt.1.0e-8_WP*max(m,tiny(1.0_WP))) then
         cf_ekk=exp(-m)*(1.0_WP+dk)
      else
         ! Same E_kk with the cancellation-free forms det=A11*A22-A12*A21, q+-dk (q^2-dk^2=A12*A21)
         lam2=m+q
         det=(HI*(G1+G2)+G1*G2)/(C1*C2)
         lam1=det/lam2
         if (dk.lt.0.0_WP) then
            wmi=q-dk; wpl=A12*A21/wmi
         else
            wpl=q+dk; wmi=A12*A21/wpl
         end if
         cf_ekk=0.5_WP*((wpl/q)*exp(-lam1)+(wmi/q)*exp(-lam2))
      end if
   end function cf_ekk

   !> Allocate a network of nc cells and nf faces
   subroutine net_init(n,nc,nf,dim,dx)
      type(net), intent(inout) :: n
      integer,   intent(in)    :: nc,nf,dim
      real(WP),  intent(in)    :: dx
      n%nc=nc; n%nf=nf; n%dim=dim; n%dx=dx
      allocate(n%ifc(nc),n%alpha(2,nc),n%rhoc(2,nc),n%C(2,nc),n%kc(2,nc),n%RT(nc))
      allocate(n%fi(nf),n%fj(nf),n%fint(nf),n%fw(2,nf),n%fd(2,nf))
      n%RT=0.0_WP
   end subroutine net_init

   !> Transport conduction: explicit on faces of two pure cells of the same phase, uniform k (step (a) of the heat step)
   subroutine net_cond_a(n,dt,T)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP) :: dE(2,n%nc),q
      integer :: f,i,j,k
      dE=0.0_WP
      do f=1,n%nf
         if (n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            if (n%C(k,i).le.0.0_WP.or.n%C(k,j).le.0.0_WP) cycle
            q=dt*n%kc(k,i)*(T(k,j)-T(k,i))/n%dx**2
            dE(k,i)=dE(k,i)+q
            dE(k,j)=dE(k,j)-q
         end do
      end do
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).gt.0.0_WP) T(k,i)=T(k,i)+dE(k,i)/n%C(k,i)
         end do
      end do
   end subroutine net_cond_a

   !> Heat step on the faces touching an interfacial cell: M5 (sec_tr_heat, parts A and B), CF (part A by cf_fixedV_step) or CF0 (CF with
   !> the receiver weight exp(-(R_T+r_B)dt/C)); the cell takes its own transfers, the neighbours -dQ on each face; Qsum = exchange heat
   subroutine net_step(n,dt,meth,T,Qsum)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      integer,   intent(in)    :: meth
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP),  intent(out), optional :: Qsum
      real(WP) :: HF(2,n%nf),H(2,n%nf),abar(2,n%nc),beta(2,n%nc),dUc(2,n%nc),Hs(2,n%nc),HT(2,n%nc),Tsum(2,n%nc),cnt(2,n%nc),Srec(2,n%nc),Rsum(2,n%nc),Gu(2,n%nc),Ea,sl
      real(WP) :: Teff(2,n%nc),T1(2,n%nc),dUB(2,n%nc),dUTc(n%nc)
      real(WP) :: kf,HI,X,TB(2),Tm(2),Hc,Qs,dQ,Tnb,Ql,Qg,Qr
      integer  :: own(2,n%nf),rec(2,n%nf)
      integer  :: f,i,j,k,kp,o,r
      logical  :: act,useE,hasrec(2,n%nc)
      dUc=0.0_WP; abar=0.0_WP; Hs=0.0_WP; HT=0.0_WP; Tsum=0.0_WP; cnt=0.0_WP; dUTc=0.0_WP; Gu=0.0_WP; own=0; rec=0; HF=0.0_WP; H=0.0_WP
      ! Faces: uncapped conductance, owner (implicit cell) and receiver per phase
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            act=n%fw(k,f).gt.0.0_WP.and.min(n%C(k,i),n%C(k,j)).gt.0.0_WP
            if (.not.act) cycle
            kf=0.0_WP
            if (n%kc(k,i).gt.0.0_WP.and.n%kc(k,j).gt.0.0_WP) kf=2.0_WP*n%kc(k,i)*n%kc(k,j)/(n%kc(k,i)+n%kc(k,j))
            HF(k,f)=dt*kf*n%fw(k,f)/(n%fd(k,f)*n%dx)
            if (n%ifc(i).and.n%ifc(j)) then
               if (n%C(k,j).lt.n%C(k,i)) then
                  own(k,f)=j; rec(k,f)=i
               else
                  own(k,f)=i; rec(k,f)=j
               end if
               abar(k,own(k,f))=abar(k,own(k,f))+HF(k,f)
               Gu(k,own(k,f))=Gu(k,own(k,f))+HF(k,f)
            else
               o=merge(i,j,n%ifc(i)); r=merge(j,i,n%ifc(i))
               own(k,f)=o; rec(k,f)=r
               H(k,f)=min(HF(k,f),n%C(k,r)/(2.0_WP*real(n%dim,WP)))
               abar(k,o)=abar(k,o)+H(k,f)
               Gu(k,o)=Gu(k,o)+H(k,f)
            end if
         end do
      end do
      ! Receiver weight of eq. tr_beta (CF0: exponential weight of the exponential solution)
      beta=1.0_WP
      do i=1,n%nc
         if (.not.n%ifc(i)) cycle
         HI=n%RT(i)*dt
         do k=1,2
            kp=3-k
            abar(k,i)=abar(k,i)+n%C(k,i)
         end do
         do k=1,2
            kp=3-k
            useE=meth.eq.CFE.or.(meth.eq.CFEU.and.cf_fault.ne.6)
            if (useE) then
               beta(k,i)=cf_ekk(k,HI,Gu(1,i),Gu(2,i),n%C(1,i),n%C(2,i))
            else if (meth.eq.CF0.or.meth.eq.CF0C.or.meth.eq.CF0CB.or.meth.eq.CF03.or.meth.eq.CF0U) then
               beta(k,i)=exp(-(HI+abar(k,i)-n%C(k,i))/n%C(k,i))
            else if (HI.gt.0.0_WP) then
               X=1.0_WP/HI+1.0_WP/abar(kp,i)
               beta(k,i)=n%C(k,i)*X/(abar(k,i)*X+1.0_WP)
            else
               beta(k,i)=n%C(k,i)/abar(k,i)
            end if
         end do
      end do
      ! Uncapped heat each receiver would get over its interfacial-interfacial faces (uniform scaling of CFEU, CF0U)
      Srec=0.0_WP
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         if (.not.(n%ifc(n%fi(f)).and.n%ifc(n%fj(f)))) cycle
         do k=1,2
            if (own(k,f).eq.0) cycle
            Srec(k,rec(k,f))=Srec(k,rec(k,f))+HF(k,f)
         end do
      end do
      ! Interfacial-interfacial faces: capped by the receiver
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         if (.not.(n%ifc(n%fi(f)).and.n%ifc(n%fj(f)))) cycle
         do k=1,2
            if (own(k,f).eq.0) cycle
            r=rec(k,f)
            if (meth.eq.CFEU.or.meth.eq.CF0U) then
               H(k,f)=0.0_WP
               if (HF(k,f).gt.0.0_WP) H(k,f)=HF(k,f)*min(1.0_WP,beta(k,r)*n%C(k,r)/Srec(k,r))
            else
               H(k,f)=min(HF(k,f),beta(k,r)*n%C(k,r)/(2.0_WP*real(n%dim,WP)))
            end if
            cfstat(1)=cfstat(1)+1.0_WP
            if (H(k,f).lt.HF(k,f)) cfstat(2)=cfstat(2)+1.0_WP
         end do
      end do
      ! Implicit sums per interfacial cell and phase
      do f=1,n%nf
         do k=1,2
            if (own(k,f).eq.0) cycle
            o=own(k,f); r=rec(k,f)
            Hs(k,o)=Hs(k,o)+H(k,f)
            HT(k,o)=HT(k,o)+H(k,f)*T(k,r)
            Tsum(k,o)=Tsum(k,o)+T(k,r)
            cnt(k,o)=cnt(k,o)+1.0_WP
         end do
      end do
      ! Checks (a), (b) of the receiver weight with the actual capped owned conductances
      if (meth.ge.CF3) then
         Rsum=0.0_WP; hasrec=.false.
         do f=1,n%nf
            if (.not.n%fint(f)) cycle
            if (.not.(n%ifc(n%fi(f)).and.n%ifc(n%fj(f)))) cycle
            do k=1,2
               if (own(k,f).eq.0) cycle
               r=rec(k,f)
               Rsum(k,r)=Rsum(k,r)+H(k,f)/n%C(k,r)
               hasrec(k,r)=.true.
            end do
         end do
         do i=1,n%nc
            if (.not.n%ifc(i)) cycle
            do k=1,2
               if (.not.hasrec(k,i)) cycle
               Ea=cf_ekk(k,n%RT(i)*dt,Hs(1,i),Hs(2,i),n%C(1,i),n%C(2,i))
               cfchk(1)=cfchk(1)+1.0_WP
               if (beta(k,i).gt.Ea*(1.0_WP+1.0e-12_WP)) cfchk(2)=cfchk(2)+1.0_WP
               sl=Ea-Rsum(k,i)
               cfchk(3)=cfchk(3)+1.0_WP
               if (sl.lt.-1.0e-12_WP) cfchk(4)=cfchk(4)+1.0_WP
               cfchk(5)=min(cfchk(5),sl)
            end do
         end do
      end if
      ! Part A of every interfacial cell
      Qs=0.0_WP
      do i=1,n%nc
         if (.not.n%ifc(i)) cycle
         do k=1,2
            TB(k)=T(k,i)
            if (Hs(k,i).gt.0.0_WP) TB(k)=HT(k,i)/Hs(k,i)
            if (cf_fault.eq.4.and.cnt(k,i).gt.0.0_WP) TB(k)=Tsum(k,i)/cnt(k,i)
         end do
         HI=n%RT(i)*dt
         if (meth.eq.M5) then
            call cf_m5_partA(n%C(1,i),n%C(2,i),T(1,i),T(2,i),HI,Hs(1,i),Hs(2,i),TB(1),TB(2),T1(1,i),T1(2,i),dUTc(i))
            Teff(:,i)=T1(:,i)
            dUB(1,i)=n%C(1,i)*(T1(1,i)-T(1,i))+dUTc(i)
            dUB(2,i)=n%C(2,i)*(T1(2,i)-T(2,i))-dUTc(i)
         else if (meth.ge.CF3) then
            call cf_closed2(1.0_WP/n%C(1,i),0.0_WP,0.0_WP,1.0_WP/n%C(2,i),1.0_WP/(n%C(1,i)*n%C(2,i)),1.0_WP/n%C(1,i)+1.0_WP/n%C(2,i),n%RT(i),Hs(1,i)/dt,Hs(2,i)/dt,TB(1),TB(2),T(1,i),T(2,i),dt,Tm(1),Tm(2),T1(1,i),T1(2,i),Ql,Qg)
            ! Net heats, conservation residual (face heats minus Ql+Qg) to the phase of smaller S_kk (larger C_v); no exchange heat
            dUB(1,i)=Hs(1,i)*(TB(1)-Tm(1)); dUB(2,i)=Hs(2,i)*(TB(2)-Tm(2))
            Qr=dUB(1,i)+dUB(2,i)-(Ql+Qg)
            if (n%C(1,i).ge.n%C(2,i)) then
               Ql=Ql+Qr
            else
               Qg=Qg+Qr
            end if
            dUB(1,i)=Ql; dUB(2,i)=Qg; dUTc(i)=0.0_WP
            Teff(:,i)=Tm
         else if (meth.ge.CFC) then
            call cf_closed(1.0_WP/n%C(1,i),0.0_WP,0.0_WP,1.0_WP/n%C(2,i),1.0_WP/(n%C(1,i)*n%C(2,i)),n%RT(i),Hs(1,i)/dt,Hs(2,i)/dt,TB(1),TB(2),T(1,i),T(2,i),dt,T1(1,i),T1(2,i),Tm(1),Tm(2),dUTc(i),dUB(1,i),dUB(2,i))
            if (meth.ge.CFCB) then
               if (n%C(1,i).le.n%C(2,i)) then
                  dUTc(i)=dUB(1,i)-n%C(1,i)*(T1(1,i)-T(1,i))
               else
                  dUTc(i)=n%C(2,i)*(T1(2,i)-T(2,i))-dUB(2,i)
               end if
            end if
            Teff(:,i)=Tm
            if (cf_fault.eq.3) Teff(:,i)=T1(:,i)
         else
            call cf_fixedV_step(n%C(1,i),n%C(2,i),T(1,i),T(2,i),n%RT(i),Hs(1,i)/dt,Hs(2,i)/dt,TB(1),TB(2),dt,T1(1,i),T1(2,i),Tm(1),Tm(2),dUTc(i),dUB(1,i),dUB(2,i))
            Teff(:,i)=Tm
            if (cf_fault.eq.3) Teff(:,i)=T1(:,i)
         end if
         Qs=Qs+dUTc(i)
         ! The cell takes the heat it received through its faces and gives the exchange
         dUc(1,i)=dUc(1,i)+dUB(1,i)-dUTc(i)
         dUc(2,i)=dUc(2,i)+dUB(2,i)+dUTc(i)
      end do
      ! Face heats to the neighbours (pure cells and receivers)
      do f=1,n%nf
         do k=1,2
            if (own(k,f).eq.0) cycle
            o=own(k,f); r=rec(k,f)
            Tnb=T(k,r)
            if (n%ifc(n%fi(f)).and.n%ifc(n%fj(f))) then
               cfstat(3)=cfstat(3)+(HF(k,f)-H(k,f))*abs(Tnb-Teff(k,o))
               cfstat(4)=cfstat(4)+HF(k,f)*abs(Tnb-Teff(k,o))
            end if
            if (H(k,f).le.0.0_WP) cycle
            dQ=H(k,f)*(Tnb-Teff(k,o))
            if (cf_fault.eq.5) dQ=-dQ
            dUc(k,r)=dUc(k,r)-dQ
         end do
      end do
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).gt.0.0_WP) T(k,i)=T(k,i)+dUc(k,i)/n%C(k,i)
         end do
      end do
      if (present(Qsum)) Qsum=Qs
      Hc=0.0_WP
   end subroutine net_step

end module cf_net
