!> vfc_eval (SPEC_VFC_EVAL.md): candidates A, A-T, B, B-T, G, FA, FB for the frozen step of sec_vf_C, and real(16) references R1, R2
module vfc_mod
   use precision, only: WP
   use cf_tools,  only: cf_expm
   implicit none
   private
   public :: QP,vdat,dt,ix,cand_AX,cand_A,cand_B,cand_BQ,cand_G,cand_FA,cand_FB,xnorm1,winf,refs,qp_expm,qp_solve,dp_solve,sort_d,cram_scalar

   integer,  parameter :: QP=selected_real_kind(30)
   real(WP), parameter :: dt=1.0_WP
   !> Positions of (Bl,Bg,C,Bv) in the order T,C,Bl,Bg,Bv
   integer,  parameter :: ix(4)=[3,4,2,5]

   !> Data of one draw (section 1); S in the order T,C,Bl,Bg,Bv
   type :: vdat
      real(WP) :: S(5,5)
      real(WP) :: rT,rC,rCT,rTC,detTC,Ah,rBl,rBg,rBv,Ul,Ug,sigma
      real(WP) :: TBl,TBg,YB,Tl0,Tg0,Yv0,FC0,mv0,ma0
   end type vdat

   !> CRAM-16 IPF coefficients (Pusa 2016; OpenMC v0.13.0 openmc/deplete/cram.py, as in the spec)
   complex(WP), parameter :: alp(8)=[ &
      cmplx(5.464930576870210e+3_WP,-3.797983575308356e+4_WP,WP), cmplx(9.045112476907548e+1_WP,-1.115537522430261e+3_WP,WP), &
      cmplx(2.344818070467641e+2_WP,-4.228020157070496e+2_WP,WP), cmplx(9.453304067358312e+1_WP,-2.951294291446048e+2_WP,WP), &
      cmplx(7.283792954673409e+2_WP,-1.205646080220011e+5_WP,WP), cmplx(3.648229059594851e+1_WP,-1.155509621409682e+2_WP,WP), &
      cmplx(2.547321630156819e+1_WP,-2.639500283021502e+1_WP,WP), cmplx(2.394538338734709e+1_WP,-5.650522971778156e+0_WP,WP)]
   complex(WP), parameter :: the(8)=[ &
      cmplx(3.509103608414918_WP,8.436198985884374_WP,WP), cmplx(5.948152268951177_WP,3.587457362018322_WP,WP), &
      cmplx(-5.264971343442647_WP,16.22022147316793_WP,WP), cmplx(1.419375897185666_WP,10.92536348449672_WP,WP), &
      cmplx(6.416177699099435_WP,1.194122393370139_WP,WP), cmplx(4.993174737717997_WP,5.996881713603942_WP,WP), &
      cmplx(-1.413928462488886_WP,13.49772569889275_WP,WP), cmplx(-10.84391707869699_WP,19.27744616718165_WP,WP)]
   real(WP), parameter :: alp0=2.124853710495224e-16_WP

contains

   !> Scalar IPF of the spec on exp(-x), for the sanity check of the coefficients
   function cram_scalar(x) result(r)
      real(WP), intent(in) :: x
      real(WP) :: r
      complex(WP) :: c
      real(WP) :: y
      integer :: j
      y=1.0_WP
      do j=1,8
         c=alp(j)/(x+the(j))
         y=y-2.0_WP*real(c)*y
      end do
      r=alp0*y
   end function cram_scalar

   !> S^B (T,C,Bl,Bg,Bv) of the data, optionally with row and column T replaced by differences of rows/columns Bg and Bl (A-T, B-T)
   subroutine getS(d,tmod,S)
      type(vdat), intent(in)  :: d
      logical,    intent(in)  :: tmod
      real(WP),   intent(out) :: S(5,5)
      integer :: i,j
      S=d%S
      if (.not.tmod) return
      do i=2,5
         S(i,1)=S(i,4)-S(i,3)
      end do
      do j=2,5
         S(1,j)=S(4,j)-S(3,j)
      end do
      S(1,1)=S(1,4)-S(1,3)
   end subroutine getS

   !> X=dt*S*R^B (columns of the spec): rates are never added to each other
   subroutine getX(d,S,X)
      type(vdat), intent(in)  :: d
      real(WP),   intent(in)  :: S(5,5)
      real(WP),   intent(out) :: X(5,5)
      X(:,1)=dt*(S(:,1)*d%rT+S(:,2)*d%rCT)
      X(:,2)=dt*(S(:,1)*d%rTC+S(:,2)*d%rC)
      X(:,3)=dt*S(:,3)*d%rBl
      X(:,4)=dt*S(:,4)*d%rBg
      X(:,5)=dt*S(:,5)*d%rBv
   end subroutine getX

   function xnorm1(d) result(nrm)
      type(vdat), intent(in) :: d
      real(WP) :: nrm,X(5,5)
      call getX(d,d%S,X)
      nrm=maxval(sum(abs(X),dim=1))
   end function xnorm1

   function force0(d) result(F0)
      type(vdat), intent(in) :: d
      real(WP) :: F0(5)
      F0=[d%Tl0-d%Tg0,d%FC0,d%TBl-d%Tl0,d%TBg-d%Tg0,d%YB-d%Yv0]
   end function force0

   !> A (expm1 form in transfer space); fault=.true.: Phi=I-E with E by plain Taylor and squaring (FA)
   subroutine cand_A(d,tmod,fault,dxe,dxm)
      type(vdat), intent(in)  :: d
      logical,    intent(in)  :: tmod,fault
      real(WP),   intent(out) :: dxe(4),dxm(4)
      real(WP) :: S(5,5),X(5,5),Y(5,5),Phi(5,5),Gb(5,5),H(5,5),E(5,5),Tk(5,5),Id(5,5),Po(5,5),a(14),b(14),nrm,F0(5),pf(5),gf(5)
      integer :: ns,k,i
      call getS(d,tmod,S)
      call getX(d,S,X)
      nrm=maxval(sum(abs(X),dim=1))
      ns=0
      if (nrm.gt.0.5_WP) ns=ceiling(log(nrm/0.5_WP)/log(2.0_WP))
      Y=X*2.0_WP**(-ns)
      Id=0.0_WP
      do i=1,5
         Id(i,i)=1.0_WP
      end do
      do k=1,14
         a(k)=(-1.0_WP)**(k+1)/gamma(real(k+1,WP))
         b(k)=(-1.0_WP)**(k+1)/gamma(real(k+2,WP))
      end do
      H=b(14)*Id
      do k=13,1,-1
         H=b(k)*Id+matmul(Y,H)
      end do
      Gb=matmul(Y,H)
      if (.not.fault) then
         H=a(14)*Id
         do k=13,1,-1
            H=a(k)*Id+matmul(Y,H)
         end do
         Phi=matmul(Y,H)
         do i=1,ns
            Po=Phi
            Gb=Gb+0.5_WP*(Po-matmul(Gb,Po))
            Phi=2.0_WP*Po-matmul(Po,Po)
         end do
      else
         E=Id; Tk=Id
         do k=1,16
            Tk=-matmul(Tk,Y)/real(k,WP)
            E=E+Tk
         end do
         do i=1,ns
            Po=Id-E
            Gb=Gb+0.5_WP*(Po-matmul(Gb,Po))
            E=matmul(E,E)
         end do
         Phi=Id-E
      end if
      F0=force0(d)
      pf=matmul(Phi,F0); gf=matmul(Gb,F0)
      dxe=[pf(3),pf(4),pf(2),pf(5)]
      dxm=[gf(3),gf(4),gf(2),gf(5)]
   end subroutine cand_A

   !> Steady state of the frozen system minus the start, w=Xi_inf-Xi_0 (section 3, B)
   function winf(d) result(w)
      type(vdat), intent(in) :: d
      real(WP) :: w(4),detLT,Tli,Tgi,dTi,X3
      detLT=d%rBl*d%rBg+d%Ah*(d%rBl+d%rBg)
      if (detLT.gt.0.0_WP) then
         Tli=((d%rBg+d%Ah)*d%rBl*d%TBl+d%Ah*d%rBg*d%TBg)/detLT
         Tgi=(d%Ah*d%rBl*d%TBl+(d%rBl+d%Ah)*d%rBg*d%TBg)/detLT
         dTi=d%rBl*d%rBg*(d%TBl-d%TBg)/detLT
      else if (d%Ah.gt.0.0_WP) then
         Tli=d%Tl0; Tgi=d%Tl0; dTi=0.0_WP
      else
         Tli=merge(d%TBl,d%Tl0,d%rBl.gt.0.0_WP)
         Tgi=merge(d%TBg,d%Tg0,d%rBg.gt.0.0_WP)
         dTi=Tli-Tgi
      end if
      w(1)=Tli-d%Tl0
      w(2)=Tgi-d%Tg0
      if (d%rC.gt.0.0_WP) then
         X3=(d%Ul*d%sigma/(d%Ul+d%Ug))*dTi
         w(3)=X3+d%FC0
      else
         w(3)=0.0_WP
      end if
      if (d%rBv.gt.0.0_WP) then
         w(4)=d%YB-d%Yv0
      else
         w(4)=0.0_WP
      end if
   end function winf

   !> AX (Xi form, w form): M=dt*S_Xi*L_Xi in double, Phi=I-exp(-M) and Gb=I-phi1(-M) by the expm1/Gb scaling-squaring series of A, Xi(dt)-Xi0=Phi w, <Xi>-Xi0=Gb w
   subroutine cand_AX(d,dxe,dxm)
      type(vdat), intent(in)  :: d
      real(WP),   intent(out) :: dxe(4),dxm(4)
      real(WP) :: Sx(4,4),L(4,4),M(4,4),Y(4,4),Phi(4,4),Gb(4,4),H(4,4),Po(4,4),Id(4,4),a(14),b(14),nrm,w(4)
      integer :: ns,k,i,j
      do j=1,4
         do i=1,4
            Sx(i,j)=d%S(ix(i),ix(j))
         end do
      end do
      L=reshape([d%rBl+d%rT,-d%rT,-d%rCT,0.0_WP, -d%rT,d%rBg+d%rT,d%rCT,0.0_WP, -d%rTC,d%rTC,d%rC,0.0_WP, 0.0_WP,0.0_WP,0.0_WP,d%rBv],[4,4])
      M=dt*matmul(Sx,L)
      nrm=maxval(sum(abs(M),dim=1))
      ns=0
      if (nrm.gt.0.5_WP) ns=ceiling(log(nrm/0.5_WP)/log(2.0_WP))
      Y=M*2.0_WP**(-ns)
      Id=0.0_WP
      do i=1,4
         Id(i,i)=1.0_WP
      end do
      do k=1,14
         a(k)=(-1.0_WP)**(k+1)/gamma(real(k+1,WP))
         b(k)=(-1.0_WP)**(k+1)/gamma(real(k+2,WP))
      end do
      H=b(14)*Id
      do k=13,1,-1
         H=b(k)*Id+matmul(Y,H)
      end do
      Gb=matmul(Y,H)
      H=a(14)*Id
      do k=13,1,-1
         H=a(k)*Id+matmul(Y,H)
      end do
      Phi=matmul(Y,H)
      do i=1,ns
         Po=Phi
         Gb=Gb+0.5_WP*(Po-matmul(Gb,Po))
         Phi=2.0_WP*Po-matmul(Po,Po)
      end do
      w=winf(d)
      dxe=matmul(Phi,w)
      dxm=matmul(Gb,w)
   end subroutine cand_AX

   !> Complex LU with partial pivoting (in place); info>0 singular
   subroutine clu(n,A,piv,info)
      integer,     intent(in)    :: n
      complex(WP), intent(inout) :: A(n,n)
      integer,     intent(out)   :: piv(n),info
      integer :: i,k,p
      complex(WP) :: tmp(n)
      info=0
      do k=1,n
         p=k-1+maxloc(abs(A(k:n,k)),dim=1)
         piv(k)=p
         if (abs(A(p,k)).eq.0.0_WP) then
            info=k; return
         end if
         if (p.ne.k) then
            tmp=A(k,:); A(k,:)=A(p,:); A(p,:)=tmp
         end if
         do i=k+1,n
            A(i,k)=A(i,k)/A(k,k)
            A(i,k+1:n)=A(i,k+1:n)-A(i,k)*A(k,k+1:n)
         end do
      end do
   end subroutine clu

   subroutine clus(n,A,piv,b)
      integer,     intent(in)    :: n,piv(n)
      complex(WP), intent(in)    :: A(n,n)
      complex(WP), intent(inout) :: b(n)
      integer :: i,k
      complex(WP) :: t
      do k=1,n
         if (piv(k).ne.k) then
            t=b(k); b(k)=b(piv(k)); b(piv(k))=t
         end if
         do i=k+1,n
            b(i)=b(i)-A(i,k)*b(k)
         end do
      end do
      do k=n,1,-1
         do i=k+1,n
            b(k)=b(k)-A(k,i)*b(i)
         end do
         b(k)=b(k)/A(k,k)
      end do
   end subroutine clus

   !> B (CRAM-16, IPF, w-form, Woodbury in transfer space); fault=.true. forms M=dt*S_Xi*L_Xi in double and solves 4x4 (FB)
   subroutine cand_B(d,tmod,fault,dxe,dxm)
      type(vdat), intent(in)  :: d
      logical,    intent(in)  :: tmod,fault
      real(WP),   intent(out) :: dxe(4),dxm(4)
      real(WP) :: S(5,5),w(4),y(4),v(4),sr,Rinv(5,5),Sx(4,4),L(4,4),M(4,4),det
      complex(WP) :: LU(5,5,8),z(5),rhs(5),a(4),vc(4),b,th
      integer :: piv(5,8),act(5),nA,j,i,k,info(8),ia,ja
      logical :: on(5)
      call getS(d,tmod,S)
      w=winf(d)
      dxe=0.0_WP; dxm=0.0_WP
      on=[d%rT.gt.0.0_WP,d%rC.gt.0.0_WP,d%rBl.gt.0.0_WP,d%rBg.gt.0.0_WP,d%rBv.gt.0.0_WP]
      nA=0
      do i=1,5
         if (on(i)) then
            nA=nA+1; act(nA)=i
         end if
      end do
      if (nA.eq.0) return
      if (fault) then
         do j=1,4
            do i=1,4
               Sx(i,j)=d%S(ix(i),ix(j))
            end do
         end do
         L=reshape([d%rBl+d%rT,-d%rT,-d%rCT,0.0_WP, -d%rT,d%rBg+d%rT,d%rCT,0.0_WP, -d%rTC,d%rTC,d%rC,0.0_WP, 0.0_WP,0.0_WP,0.0_WP,d%rBv],[4,4])
         M=dt*matmul(Sx,L)
      else
         ! (dt R_Ac)^-1 of the transfers with a nonzero rate; (T,C) block from the closed form det_TC
         Rinv=0.0_WP
         do ia=1,nA
            i=act(ia)
            select case (i)
            case (1)
               if (on(2)) then
                  Rinv(ia,ia)=d%rC/(dt*d%detTC)
               else
                  Rinv(ia,ia)=1.0_WP/(dt*d%rT)
               end if
            case (2)
               Rinv(ia,ia)=d%rT/(dt*d%detTC)
            case (3)
               Rinv(ia,ia)=1.0_WP/(dt*d%rBl)
            case (4)
               Rinv(ia,ia)=1.0_WP/(dt*d%rBg)
            case (5)
               Rinv(ia,ia)=1.0_WP/(dt*d%rBv)
            end select
         end do
         if (on(1).and.on(2)) then
            Rinv(1,2)=-d%rTC/(dt*d%detTC)
            Rinv(2,1)=-d%rCT/(dt*d%detTC)
         end if
      end if
      do j=1,8
         th=the(j)
         if (fault) then
            LU(1:4,1:4,j)=cmplx(M,0.0_WP,WP)
            do i=1,4
               LU(i,i,j)=LU(i,i,j)+th
            end do
            call clu(4,LU(1:4,1:4,j),piv(1:4,j),info(j))
         else
            do ja=1,nA
               do ia=1,nA
                  LU(ia,ja,j)=th*Rinv(ia,ja)+S(act(ia),act(ja))
               end do
            end do
            call clu(nA,LU(1:nA,1:nA,j),piv(1:nA,j),info(j))
         end if
      end do
      y=w
      v=0.0_WP
      sr=1.0_WP
      do j=1,8
         th=the(j)
         ! end sequence
         vc=cmplx(y,0.0_WP,WP)
         call minv(j,vc,a)
         y=y-2.0_WP*real(alp(j)*a)
         ! mean sequence
         b=sr/th
         vc=cmplx(v,0.0_WP,WP)+w*b
         call minv(j,vc,a)
         v=v-2.0_WP*real(alp(j)*a)
         sr=sr-2.0_WP*real(alp(j)*b)
      end do
      dxe=w-alp0*y
      dxm=w-alp0*v

   contains

      !> a=(M+theta_j I)^-1 vin without forming M (Woodbury) or, for the fault, by the direct 4x4 solve
      subroutine minv(jj,vin,aout)
         integer,     intent(in)  :: jj
         complex(WP), intent(in)  :: vin(4)
         complex(WP), intent(out) :: aout(4)
         complex(WP) :: gv(5),zz(5),thj
         integer :: ii,kk
         thj=the(jj)
         if (fault) then
            aout=vin
            call clus(4,LU(1:4,1:4,jj),piv(1:4,jj),aout)
            return
         end if
         gv=[vin(2)-vin(1),vin(3),vin(1),vin(2),vin(4)]
         do kk=1,nA
            zz(kk)=gv(act(kk))
         end do
         call clus(nA,LU(1:nA,1:nA,jj),piv(1:nA,jj),zz(1:nA))
         do ii=1,4
            aout(ii)=vin(ii)
            do kk=1,nA
               aout(ii)=aout(ii)-S(ix(ii),act(kk))*zz(kk)
            end do
            aout(ii)=aout(ii)/thj
         end do
      end subroutine minv

   end subroutine cand_B

   !> Complex LU with partial pivoting (in place); info>0 singular
   subroutine qclu(n,A,piv,info)
      integer,     intent(in)    :: n
      complex(QP), intent(inout) :: A(n,n)
      integer,     intent(out)   :: piv(n),info
      integer :: i,k,p
      complex(QP) :: tmp(n)
      info=0
      do k=1,n
         p=k-1+maxloc(abs(A(k:n,k)),dim=1)
         piv(k)=p
         if (abs(A(p,k)).eq.0.0_QP) then
            info=k; return
         end if
         if (p.ne.k) then
            tmp=A(k,:); A(k,:)=A(p,:); A(p,:)=tmp
         end if
         do i=k+1,n
            A(i,k)=A(i,k)/A(k,k)
            A(i,k+1:n)=A(i,k+1:n)-A(i,k)*A(k,k+1:n)
         end do
      end do
   end subroutine qclu

   subroutine qclus(n,A,piv,b)
      integer,     intent(in)    :: n,piv(n)
      complex(QP), intent(in)    :: A(n,n)
      complex(QP), intent(inout) :: b(n)
      integer :: i,k
      complex(QP) :: t
      do k=1,n
         if (piv(k).ne.k) then
            t=b(k); b(k)=b(piv(k)); b(piv(k))=t
         end if
         do i=k+1,n
            b(i)=b(i)-A(i,k)*b(k)
         end do
      end do
      do k=n,1,-1
         do i=k+1,n
            b(k)=b(k)-A(k,i)*b(i)
         end do
         b(k)=b(k)/A(k,k)
      end do
   end subroutine qclus


   !> B (CRAM-16, IPF, w-form, Woodbury in transfer space); fault=.true. forms M=dt*S_Xi*L_Xi in double and solves 4x4 (FB)
   subroutine cand_BQ(d,tmod,dxe,dxm)
      type(vdat), intent(in)  :: d
      logical,    intent(in)  :: tmod
      real(WP),   intent(out) :: dxe(4),dxm(4)
      real(QP) :: S(5,5),w(4),y(4),v(4),sr,Rinv(5,5)
      real(WP) :: Sd(5,5),wd(4)
      complex(QP) :: LU(5,5,8),z(5),rhs(5),a(4),vc(4),b,th,alq
      integer :: piv(5,8),act(5),nA,j,i,k,info(8),ia,ja
      logical :: on(5)
      call getS(d,tmod,Sd)
      S=real(Sd,QP)
      wd=winf(d)
      w=real(wd,QP)
      dxe=0.0_WP; dxm=0.0_WP
      on=[d%rT.gt.0.0_WP,d%rC.gt.0.0_WP,d%rBl.gt.0.0_WP,d%rBg.gt.0.0_WP,d%rBv.gt.0.0_WP]
      nA=0
      do i=1,5
         if (on(i)) then
            nA=nA+1; act(nA)=i
         end if
      end do
      if (nA.eq.0) return
      block
         ! (dt R_Ac)^-1 of the transfers with a nonzero rate; (T,C) block from the closed form det_TC
         Rinv=0.0_QP
         do ia=1,nA
            i=act(ia)
            select case (i)
            case (1)
               if (on(2)) then
                  Rinv(ia,ia)=real(d%rC,QP)/(real(dt,QP)*real(d%detTC,QP))
               else
                  Rinv(ia,ia)=1.0_QP/(real(dt,QP)*real(d%rT,QP))
               end if
            case (2)
               Rinv(ia,ia)=real(d%rT,QP)/(real(dt,QP)*real(d%detTC,QP))
            case (3)
               Rinv(ia,ia)=1.0_QP/(real(dt,QP)*real(d%rBl,QP))
            case (4)
               Rinv(ia,ia)=1.0_QP/(real(dt,QP)*real(d%rBg,QP))
            case (5)
               Rinv(ia,ia)=1.0_QP/(real(dt,QP)*real(d%rBv,QP))
            end select
         end do
         if (on(1).and.on(2)) then
            Rinv(1,2)=-real(d%rTC,QP)/(real(dt,QP)*real(d%detTC,QP))
            Rinv(2,1)=-real(d%rCT,QP)/(real(dt,QP)*real(d%detTC,QP))
         end if
      end block
      do j=1,8
         th=cmplx(real(the(j)),aimag(the(j)),QP)
         do ja=1,nA
            do ia=1,nA
               LU(ia,ja,j)=th*Rinv(ia,ja)+S(act(ia),act(ja))
            end do
         end do
         call qclu(nA,LU(1:nA,1:nA,j),piv(1:nA,j),info(j))
      end do
      y=w
      v=0.0_QP
      sr=1.0_QP
      do j=1,8
         th=cmplx(real(the(j)),aimag(the(j)),QP)
         ! end sequence
         vc=cmplx(y,0.0_QP,QP)
         call minv(j,vc,a)
         alq=cmplx(real(alp(j)),aimag(alp(j)),QP); y=y-2.0_QP*real(alq*a)
         ! mean sequence
         b=sr/th
         vc=cmplx(v,0.0_QP,QP)+w*b
         call minv(j,vc,a)
         v=v-2.0_QP*real(alq*a)
         sr=sr-2.0_QP*real(alq*b)
      end do
      dxe=real(w-real(alp0,QP)*y,WP)
      dxm=real(w-real(alp0,QP)*v,WP)

   contains

      !> a=(M+theta_j I)^-1 vin without forming M (Woodbury) or, for the fault, by the direct 4x4 solve
      subroutine minv(jj,vin,aout)
         integer,     intent(in)  :: jj
         complex(QP), intent(in)  :: vin(4)
         complex(QP), intent(out) :: aout(4)
         complex(QP) :: gv(5),zz(5),thj,alq
         integer :: ii,kk
         thj=cmplx(real(the(jj)),aimag(the(jj)),QP)
         gv=[vin(2)-vin(1),vin(3),vin(1),vin(2),vin(4)]
         do kk=1,nA
            zz(kk)=gv(act(kk))
         end do
         call qclus(nA,LU(1:nA,1:nA,jj),piv(1:nA,jj),zz(1:nA))
         do ii=1,4
            aout(ii)=vin(ii)
            do kk=1,nA
               aout(ii)=aout(ii)-S(ix(ii),act(kk))*zz(kk)
            end do
            aout(ii)=aout(ii)/thj
         end do
      end subroutine minv

   end subroutine cand_BQ

   !> G (generic step): M=dt*S_Xi*L_Xi in double, augmented double expm (cf_expm) of [[-M,dt*S_Xi*J^B],[0,0]]
   subroutine cand_G(d,dxe,dxm)
      type(vdat), intent(in)  :: d
      real(WP),   intent(out) :: dxe(4),dxm(4)
      real(WP) :: Sx(4,4),L(4,4),M(4,4),JB(4),Xi0(4),B5(5,5),E5(5,5),B6(6,6),E6(6,6),z0(5),ze(5)
      integer :: i,j
      do j=1,4
         do i=1,4
            Sx(i,j)=d%S(ix(i),ix(j))
         end do
      end do
      L=reshape([d%rBl+d%rT,-d%rT,-d%rCT,0.0_WP, -d%rT,d%rBg+d%rT,d%rCT,0.0_WP, -d%rTC,d%rTC,d%rC,0.0_WP, 0.0_WP,0.0_WP,0.0_WP,d%rBv],[4,4])
      JB=[d%rBl*d%TBl,d%rBg*d%TBg,0.0_WP,d%rBv*d%YB]
      M=dt*matmul(Sx,L)
      Xi0=[d%Tl0,d%Tg0,-d%FC0,d%Yv0]
      B5=0.0_WP
      B5(1:4,1:4)=-M
      B5(1:4,5)=dt*matmul(Sx,JB)
      z0=[Xi0,1.0_WP]
      call cf_expm(5,B5,E5)
      ze=matmul(E5,z0)
      dxe=ze(1:4)-Xi0
      B6=0.0_WP
      B6(1:5,1:5)=B5
      B6(1:5,6)=z0
      call cf_expm(6,B6,E6)
      dxm=E6(1:4,6)-Xi0
   end subroutine cand_G

   subroutine cand_FA(d,dxe,dxm)
      type(vdat), intent(in)  :: d
      real(WP),   intent(out) :: dxe(4),dxm(4)
      call cand_A(d,.false.,.true.,dxe,dxm)
   end subroutine cand_FA

   subroutine cand_FB(d,dxe,dxm)
      type(vdat), intent(in)  :: d
      real(WP),   intent(out) :: dxe(4),dxm(4)
      call cand_B(d,.false.,.true.,dxe,dxm)
   end subroutine cand_FB

   !> real(16) matrix exponential: scaling and squaring (1-norm scaled to <=1/2), Taylor order ord, dsh extra halvings
   subroutine qp_expm(n,A,E,dsh,ord)
      integer,  intent(in)  :: n,dsh,ord
      real(QP), intent(in)  :: A(n,n)
      real(QP), intent(out) :: E(n,n)
      real(QP) :: As(n,n),T(n,n),nrm
      integer :: s,k,i
      nrm=maxval(sum(abs(A),dim=1))
      s=0
      do while (nrm/2.0_QP**s.gt.0.5_QP)
         s=s+1
      end do
      s=s+dsh
      As=A/2.0_QP**s
      E=0.0_QP; T=0.0_QP
      do i=1,n
         E(i,i)=1.0_QP; T(i,i)=1.0_QP
      end do
      do k=1,ord
         T=matmul(T,As)/real(k,QP)
         E=E+T
      end do
      do i=1,s
         E=matmul(E,E)
      end do
   end subroutine qp_expm

   !> real(16) Gaussian elimination with partial pivoting, m right-hand sides
   subroutine qp_solve(n,A0,B0,m,X)
      integer,  intent(in)  :: n,m
      real(QP), intent(in)  :: A0(n,n),B0(n,m)
      real(QP), intent(out) :: X(n,m)
      real(QP) :: A(n,n),B(n,m),t(n),f
      integer :: i,k,p
      A=A0; B=B0
      do k=1,n
         p=k-1+maxloc(abs(A(k:n,k)),dim=1)
         if (p.ne.k) then
            t=A(k,:); A(k,:)=A(p,:); A(p,:)=t
            t(1:m)=B(k,:); B(k,:)=B(p,:); B(p,:)=t(1:m)
         end if
         do i=k+1,n
            f=A(i,k)/A(k,k)
            A(i,k:n)=A(i,k:n)-f*A(k,k:n)
            B(i,:)=B(i,:)-f*B(k,:)
         end do
      end do
      do k=n,1,-1
         X(k,:)=B(k,:)
         do i=k+1,n
            X(k,:)=X(k,:)-A(k,i)*X(i,:)
         end do
         X(k,:)=X(k,:)/A(k,k)
      end do
   end subroutine qp_solve

   !> Double Gaussian elimination with partial pivoting (one right-hand side)
   subroutine dp_solve(n,A0,b0,x)
      integer,  intent(in)  :: n
      real(WP), intent(in)  :: A0(n,n),b0(n)
      real(WP), intent(out) :: x(n)
      real(WP) :: A(n,n),b(n),t(n),f
      integer :: i,k,p
      A=A0; b=b0
      do k=1,n
         p=k-1+maxloc(abs(A(k:n,k)),dim=1)
         if (p.ne.k) then
            t=A(k,:); A(k,:)=A(p,:); A(p,:)=t
            f=b(k); b(k)=b(p); b(p)=f
         end if
         do i=k+1,n
            f=A(i,k)/A(k,k)
            A(i,k:n)=A(i,k:n)-f*A(k,k:n)
            b(i)=b(i)-f*b(k)
         end do
      end do
      do k=n,1,-1
         x(k)=b(k)
         do i=k+1,n
            x(k)=x(k)-A(k,i)*x(i)
         end do
         x(k)=x(k)/A(k,k)
      end do
   end subroutine dp_solve

   !> References (real(16)) from the rates of d and the real(16) S^B Sq (order T,C,Bl,Bg,Bv).
   !> dxe2,dxm2: R2 (Xi form) end and mean minus Xi0; dxe1,dxm1: R1 (transfer form); wq: steady state minus start; dsh,ord: expm controls
   subroutine refs(d,Sq,dsh,ord,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnorm)
      type(vdat), intent(in)  :: d
      real(QP),   intent(in)  :: Sq(5,5)
      integer,    intent(in)  :: dsh,ord
      real(QP),   intent(out) :: dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4)
      real(WP),   intent(out) :: gnorm
      real(QP) :: rT,rC,rCT,rTC,rBl,rBg,rBv,Sx(4,4),L(4,4),JB(4),Xi0(4),B5(5,5),E5(5,5),B6(6,6),E6(6,6),z0(5),ze(5)
      real(QP) :: Rb(5,5),X(5,5),F0(5),A6(6,6),Fe(5),Fm(5),rTe,det2,Tli,Tgi,dTi,rhs(2,1),Mm(2,2),sol(2,1),dtq
      integer :: i,j
      dtq=real(dt,QP)
      rT=real(d%rT,QP); rC=real(d%rC,QP); rCT=real(d%rCT,QP); rTC=real(d%rTC,QP)
      rBl=real(d%rBl,QP); rBg=real(d%rBg,QP); rBv=real(d%rBv,QP)
      do j=1,4
         do i=1,4
            Sx(i,j)=Sq(ix(i),ix(j))
         end do
      end do
      L=0.0_QP
      L(1,1)=rBl+rT; L(1,2)=-rT; L(1,3)=-rTC
      L(2,1)=-rT; L(2,2)=rBg+rT; L(2,3)=rTC
      L(3,1)=-rCT; L(3,2)=rCT; L(3,3)=rC
      L(4,4)=rBv
      JB=[rBl*real(d%TBl,QP),rBg*real(d%TBg,QP),0.0_QP,rBv*real(d%YB,QP)]
      Mq=dtq*matmul(Sx,L)
      Xi0=[real(d%Tl0,QP),real(d%Tg0,QP),-real(d%FC0,QP),real(d%Yv0,QP)]
      ! R2
      B5=0.0_QP
      B5(1:4,1:4)=-dtq*matmul(Sx,L)
      B5(1:4,5)=dtq*matmul(Sx,JB)
      z0=[Xi0,1.0_QP]
      call qp_expm(5,B5,E5,dsh,ord)
      ze=matmul(E5,z0)
      dxe2=ze(1:4)-Xi0
      gnorm=real(maxval(sum(abs(E5(1:4,1:4)),dim=1)),WP)
      B6=0.0_QP
      B6(1:5,1:5)=B5
      B6(1:5,6)=z0
      call qp_expm(6,B6,E6,dsh,ord)
      dxm2=E6(1:4,6)-Xi0
      ! R1
      Rb=0.0_QP
      Rb(1,1)=rT; Rb(1,2)=rTC; Rb(2,1)=rCT; Rb(2,2)=rC; Rb(3,3)=rBl; Rb(4,4)=rBg; Rb(5,5)=rBv
      X=dtq*matmul(Sq,Rb)
      F0=[real(d%Tl0,QP)-real(d%Tg0,QP),real(d%FC0,QP),real(d%TBl,QP)-real(d%Tl0,QP),real(d%TBg,QP)-real(d%Tg0,QP),real(d%YB,QP)-real(d%Yv0,QP)]
      call qp_expm(5,-X,E5,dsh,ord)
      Fe=matmul(E5,F0)
      A6=0.0_QP
      A6(1:5,1:5)=-X
      A6(1:5,6)=F0
      call qp_expm(6,A6,E6,dsh,ord)
      Fm=E6(1:5,6)
      do i=1,4
         dxe1(i)=F0(ix(i))-Fe(ix(i))
         dxm1(i)=F0(ix(i))-Fm(ix(i))
      end do
      ! w from the real(16) solve of L_Xi, degenerate rules as the spec
      if (d%rC.gt.0.0_WP) then
         rTe=rT-rTC*rCT/rC
      else
         rTe=rT
      end if
      det2=rBl*rBg+rTe*(rBl+rBg)
      if (det2.gt.0.0_QP) then
         Mm=reshape([rBl+rTe,-rTe,-rTe,rBg+rTe],[2,2])
         rhs(:,1)=[rBl*real(d%TBl,QP),rBg*real(d%TBg,QP)]
         call qp_solve(2,Mm,rhs,1,sol)
         Tli=sol(1,1); Tgi=sol(2,1)
      else if (rTe.gt.0.0_QP) then
         Tli=real(d%Tl0,QP); Tgi=real(d%Tl0,QP)
      else
         Tli=merge(real(d%TBl,QP),real(d%Tl0,QP),d%rBl.gt.0.0_WP)
         Tgi=merge(real(d%TBg,QP),real(d%Tg0,QP),d%rBg.gt.0.0_WP)
      end if
      dTi=Tli-Tgi
      wq(1)=Tli-real(d%Tl0,QP)
      wq(2)=Tgi-real(d%Tg0,QP)
      if (d%rC.gt.0.0_WP) then
         wq(3)=(rCT/rC)*dTi-Xi0(3)
      else
         wq(3)=0.0_QP
      end if
      if (d%rBv.gt.0.0_WP) then
         wq(4)=real(d%YB,QP)-Xi0(4)
      else
         wq(4)=0.0_QP
      end if
   end subroutine refs

   !> Heap sort ascending
   subroutine sort_d(n,a)
      integer,  intent(in)    :: n
      real(WP), intent(inout) :: a(n)
      integer :: i,j,l,r
      real(WP) :: t
      if (n.lt.2) return
      l=n/2+1; r=n
      do
         if (l.gt.1) then
            l=l-1; t=a(l)
         else
            t=a(r); a(r)=a(1); r=r-1
            if (r.eq.1) then
               a(1)=t; return
            end if
         end if
         i=l; j=l+l
         do while (j.le.r)
            if (j.lt.r) then
               if (a(j).lt.a(j+1)) j=j+1
            end if
            if (t.lt.a(j)) then
               a(i)=a(j); i=j; j=j+j
            else
               j=r+1
            end if
         end do
         a(i)=t
      end do
   end subroutine sort_d

end module vfc_mod
