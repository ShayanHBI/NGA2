!> Cell/face network and the heat-step methods M0 (repo method), M1 (no cap), M2 and M3 (present NGA2 path) of the S3 drivers
module heat_net
   use precision,       only: WP
   use heat_step_tools, only: lr_kface,lr_Hface,lr_exchange
   implicit none
   private

   public :: net,net_init,net_cond_a,net_heat_b,net_heat_b4,net_step_M23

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

   !> Step (a) of M0: explicit conduction on faces of two pure cells of the same phase, uniform k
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

   !> Step (b) of M0 (cap=.true.) or M1 (cap=.false.): face conduction on faces touching an interfacial cell, then exchange
   subroutine net_heat_b(n,dt,cap,T,Qsum)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      logical,   intent(in)    :: cap
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP),  intent(out), optional :: Qsum
      real(WP) :: dE(2,n%nc),Tt(2),H,kf,fl,Q,Qs
      integer :: f,i,j,k
      dE=0.0_WP
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            kf=lr_kface(n%kc(k,i),n%kc(k,j))
            if (cap) then
               H=lr_Hface(dt,kf,n%fw(k,f),n%fd(k,f),n%dx,n%C(k,i),n%C(k,j),n%dim)
            else if (n%fw(k,f).le.0.0_WP.or.min(n%C(k,i),n%C(k,j)).le.0.0_WP) then
               H=0.0_WP
            else
               H=dt*kf*n%fw(k,f)/(n%fd(k,f)*n%dx)
            end if
            fl=H*(T(k,j)-T(k,i))
            dE(k,i)=dE(k,i)+fl
            dE(k,j)=dE(k,j)-fl
         end do
      end do
      Qs=0.0_WP
      do i=1,n%nc
         Tt=T(:,i)
         do k=1,2
            if (n%C(k,i).gt.0.0_WP) Tt(k)=T(k,i)+dE(k,i)/n%C(k,i)
         end do
         if (n%ifc(i)) then
            Q=lr_exchange(n%C(1,i),n%C(2,i),Tt(1),Tt(2),n%RT(i)*dt)
            T(1,i)=Tt(1)-Q/n%C(1,i)
            T(2,i)=Tt(2)+Q/n%C(2,i)
            Qs=Qs+Q
         else
            T(:,i)=Tt
         end if
      end do
      if (present(Qsum)) Qsum=Qs
   end subroutine net_heat_b

   !> Step (b) of M4: E faces (both cells interfacial) as M0; I faces (one pure cell) with the conductance capped by the pure cell
   !> and implicit in the interfacial cell; e1,e2 = max |C(T+-T)-dE| over C*max|T| and over (C+sum G)*max|T|
   subroutine net_heat_b4(n,dt,T,Qsum,e1,e2)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP),  intent(out), optional :: Qsum,e1,e2
      real(WP) :: dEE(2,n%nc),dEI(2,n%nc),dEp(2,n%nc),sG(2,n%nc),sGT(2,n%nc),Tn(2,n%nc),Qc(n%nc),Gf(2,n%nf)
      real(WP) :: Th(2),a(2),b(2),H,G,kf,fl,Fx,Q,Qs,dEt,df,m1,m2,Tm
      integer :: f,i,j,k,ic,pc
      dEE=0.0_WP; dEI=0.0_WP; dEp=0.0_WP; sG=0.0_WP; sGT=0.0_WP; Gf=0.0_WP; Qc=0.0_WP
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            kf=lr_kface(n%kc(k,i),n%kc(k,j))
            if (n%ifc(i).and.n%ifc(j)) then
               H=lr_Hface(dt,kf,n%fw(k,f),n%fd(k,f),n%dx,n%C(k,i),n%C(k,j),n%dim)
               fl=H*(T(k,j)-T(k,i))
               dEE(k,i)=dEE(k,i)+fl
               dEE(k,j)=dEE(k,j)-fl
            else
               ic=merge(i,j,n%ifc(i)); pc=merge(j,i,n%ifc(i))
               if (n%fw(k,f).le.0.0_WP.or.n%C(k,pc).le.0.0_WP.or.n%C(k,ic).le.0.0_WP) then
                  G=0.0_WP
               else
                  G=min(dt*kf*n%fw(k,f)/(n%fd(k,f)*n%dx),n%C(k,pc)/(2.0_WP*real(n%dim,WP)))
               end if
               Gf(k,f)=G
               sG(k,ic)=sG(k,ic)+G
               sGT(k,ic)=sGT(k,ic)+G*T(k,pc)
            end if
         end do
      end do
      ! Interfacial cells: implicit I-face conduction and exchange (closed form on a_k, b_k/a_k)
      Tn=T
      do i=1,n%nc
         if (.not.n%ifc(i)) cycle
         do k=1,2
            Th(k)=T(k,i)
            if (n%C(k,i).gt.0.0_WP) Th(k)=T(k,i)+dEE(k,i)/n%C(k,i)
            a(k)=n%C(k,i)+sG(k,i)
            b(k)=n%C(k,i)*Th(k)+sGT(k,i)
         end do
         Q=0.0_WP
         if (n%C(1,i).gt.0.0_WP.and.n%C(2,i).gt.0.0_WP) Q=lr_exchange(a(1),a(2),b(1)/a(1),b(2)/a(2),n%RT(i)*dt)
         if (n%C(1,i).gt.0.0_WP) Tn(1,i)=(b(1)-Q)/a(1)
         if (n%C(2,i).gt.0.0_WP) Tn(2,i)=(b(2)+Q)/a(2)
         Qc(i)=Q
      end do
      ! I-face fluxes with the solved interfacial temperature: into the interfacial cell F, out of the pure cell
      do f=1,n%nf
         if (.not.n%fint(f)) cycle
         i=n%fi(f); j=n%fj(f)
         if (n%ifc(i).and.n%ifc(j)) cycle
         ic=merge(i,j,n%ifc(i)); pc=merge(j,i,n%ifc(i))
         do k=1,2
            if (Gf(k,f).le.0.0_WP) cycle
            Fx=Gf(k,f)*(T(k,pc)-Tn(k,ic))
            dEI(k,ic)=dEI(k,ic)+Fx
            dEp(k,pc)=dEp(k,pc)-Fx
         end do
      end do
      m1=0.0_WP; m2=0.0_WP; Qs=0.0_WP
      do i=1,n%nc
         if (n%ifc(i)) then
            Qs=Qs+Qc(i)
            do k=1,2
               if (n%C(k,i).le.0.0_WP) cycle
               dEt=dEE(k,i)+dEI(k,i)+merge(-Qc(i),Qc(i),k.eq.1)
               df=abs(n%C(k,i)*(Tn(k,i)-T(k,i))-dEt)
               Tm=max(abs(T(k,i)),abs(Tn(k,i)),tiny(1.0_WP))
               m1=max(m1,df/(n%C(k,i)*Tm))
               m2=max(m2,df/((n%C(k,i)+sG(k,i))*Tm))
            end do
         else
            do k=1,2
               if (n%C(k,i).gt.0.0_WP) Tn(k,i)=T(k,i)+dEp(k,i)/n%C(k,i)
            end do
         end if
      end do
      T=Tn
      if (present(Qsum)) Qsum=Qs
      if (present(e1)) e1=m1
      if (present(e2)) e2=m2
   end subroutine net_heat_b4

   !> M2 (inst=.true., equal temperature) and M3 (framework R_T, gap decay): conduction weighted by min phase fraction, then exchange
   subroutine net_step_M23(n,dt,inst,T)
      type(net), intent(in)    :: n
      real(WP),  intent(in)    :: dt
      logical,   intent(in)    :: inst
      real(WP),  intent(inout) :: T(2,n%nc)
      real(WP), parameter :: VFlo=1.0e-12_WP
      real(WP) :: dE(2,n%nc),q,Tm,gap,Cl,Cg
      integer :: f,i,j,k
      dE=0.0_WP
      do f=1,n%nf
         i=n%fi(f); j=n%fj(f)
         do k=1,2
            if (n%alpha(k,i).lt.VFlo.or.n%alpha(k,j).lt.VFlo) cycle
            q=dt*min(n%alpha(k,i),n%alpha(k,j))*0.5_WP*(n%kc(k,i)+n%kc(k,j))*(T(k,j)-T(k,i))/n%dx**2
            dE(k,i)=dE(k,i)+q
            dE(k,j)=dE(k,j)-q
         end do
      end do
      do i=1,n%nc
         do k=1,2
            if (n%C(k,i).gt.0.0_WP) T(k,i)=T(k,i)+dE(k,i)/n%C(k,i)
         end do
         if (.not.n%ifc(i)) cycle
         Cl=n%C(1,i); Cg=n%C(2,i)
         Tm=(Cl*T(1,i)+Cg*T(2,i))/(Cl+Cg)
         gap=T(1,i)-T(2,i)
         if (.not.inst) gap=gap*exp(-dt*n%RT(i)*(1.0_WP/Cl+1.0_WP/Cg))
         if (inst) gap=0.0_WP
         T(1,i)=Tm+gap*Cg/(Cl+Cg)
         T(2,i)=Tm-gap*Cl/(Cl+Cg)
      end do
   end subroutine net_step_M23

end module heat_net
