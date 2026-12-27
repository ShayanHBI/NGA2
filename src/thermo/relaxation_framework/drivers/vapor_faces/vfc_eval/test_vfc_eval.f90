!> vfc_eval (SPEC_VFC_EVAL.md): 4x4 frozen step of sec_vf_C, candidates A, A-T, B, B-T, G, FA, FB against real(16) R1/R2.
!> Usage: test_vfc_eval <E|N|D|K|X|P> [ndraw]   (P: pre-checks, CRAM scalar check, timing)
program test_vfc_eval
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   use cf_tools,                              only: cf_closed2
   use vfc_mod
   implicit none

   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP,tinyv=1.0e-300_WP
   integer,  parameter :: NM=8,NMU=21,NCV=19,NUU=13
   real(WP), parameter :: GCUT=huge(1.0_WP)
   character(len=4), parameter :: mname(NM)=['A   ','A-T ','B   ','B-T ','G   ','FA  ','FB  ','BQ  ']
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rl
   type :: auxt
      real(WP) :: pl,pg,Tl,Tg,vl,el,sl,vbar,sbar,epsB,dmu,Yv,mg,mu
   end type auxt
   external :: dgeev

   character(len=8) :: tag
   character(len=16) :: arg
   integer :: nd,nseed
   integer, allocatable :: seed(:)

   call get_command_argument(1,tag)
   nd=10000
   if (command_argument_count().ge.2) then
      call get_command_argument(2,arg); read(arg,*) nd
   end if
   call random_seed(size=nseed)
   allocate(seed(nseed)); seed=20261221
   call random_seed(put=seed)
   ! EOS and relaxation object (setup as drivers/vapor_faces/vf2/test_vf2.f90)
   call gas%initialize(gamma=[1.4963_WP,1.1_WP],cv=[929.06_WP,1623.38_WP],q=[2.1442e6_WP,0.0_WP],qp=[1.9413e4_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.05183_WP,pinf=5.9319e7_WP,b=0.0_WP,cv=3821.2_WP,q=-1.1711e6_WP,qp=0.0_WP,name='liquid')
   liq%brhomax=1.0e10_WP
   call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
   rl%model=Prelax
   rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   rl%relax_near_pure=.true.

   select case (trim(tag))
   case ('P')
      call run_pre()
   case ('X')
      call run_X()
   case default
      call run_set()
   end select

contains

   real(WP) function unif(lo,hi)
      real(WP), intent(in) :: lo,hi
      real(WP) :: r
      call random_number(r)
      unif=lo+(hi-lo)*r
   end function unif

   real(WP) function lunif(lo,hi)
      real(WP), intent(in) :: lo,hi
      lunif=10.0_WP**unif(lo,hi)
   end function lunif

   !> Draw of one mu: 10^U(-6,14), or bimodal 10^U(-6,-2) / 10^U(10,14) in set K
   real(WP) function dmu_draw(tg)
      character(len=*), intent(in) :: tg
      real(WP) :: u
      u=unif(0.0_WP,1.0_WP)
      if (tg.eq.'K') then
         if (u.lt.0.5_WP) then
            dmu_draw=lunif(-6.0_WP,-2.0_WP)
         else
            dmu_draw=lunif(10.0_WP,14.0_WP)
         end if
      else
         dmu_draw=lunif(-6.0_WP,14.0_WP)
      end if
   end function dmu_draw

   !> One draw of the data of section 1; why=1 out of scope/EOS, 2 get_state failure; rec=[mu_T,mu_Bl,mu_Bg,mu_Bv,Con,VF,Yv,Ul/Ug,kappa,Cvl/Cvg,Sdiff,S_TT<=0 flag]
   subroutine make_draw(tgs,d,Sq,rec,ok,why)
      character(len=*), intent(in)  :: tgs
      type(vdat),       intent(out) :: d
      real(QP),         intent(out) :: Sq(5,5)
      real(WP),         intent(out) :: rec(12)
      logical,          intent(out) :: ok
      integer,          intent(out) :: why
      real(WP) :: VF,VFm,pl,pj,pg,Tl,Tg,Yv,YB,dTh,hB,rho,e,y(2),hk(2),x0(7),F0(6),Ka(6,6),Sd(5,5),Sdd(5,5)
      real(WP) :: mT,mBl,mBg,mBv,ratio,kap,UC,Dd,gT,A,Ul,Ug,sig,Tlp,Sdiff,u1,u2,u3,u4,u5
      real(QP) :: Kq(6,6)
      type(auxt) :: ax
      logical :: oka,okf,Cof,Pof
      integer :: ia,ib
      ok=.false.; why=0
      select case (tgs)
      case ('N')
         VFm=lunif(-5.0_WP,-3.0_WP)
         VF=merge(VFm,1.0_WP-VFm,unif(0.0_WP,1.0_WP).lt.0.5_WP)
      case default
         do
            VFm=lunif(-5.0_WP,0.0_WP)
            VF=merge(VFm,1.0_WP-VFm,unif(0.0_WP,1.0_WP).lt.0.5_WP)
            if (VF.ge.1.0e-5_WP.and.1.0_WP-VF.ge.1.0e-5_WP) exit
         end do
      end select
      pl=unif(1.0e5_WP,5.0e6_WP); pj=unif(0.0_WP,1.0e4_WP); pg=pl-pj
      Tl=unif(280.0_WP,450.0_WP); Tg=unif(280.0_WP,450.0_WP)
      if (tgs.eq.'D') then
         Yv=lunif(-4.0_WP,-3.0_WP); YB=lunif(-2.0_WP,log10(0.5_WP))
      else
         Yv=lunif(-4.0_WP,log10(0.95_WP)); YB=lunif(-4.0_WP,log10(0.95_WP))
      end if
      y=[Yv,1.0_WP-Yv]
      dTh=unif(-20.0_WP,20.0_WP)
      call gas%get_hk_from_p_T(p=pg,T=Tg+dTh,y=y,hk=hk); hB=hk(1)-hk(2)
      rho=liq%get_rho_from_p_T(p=pl,T=Tl,y=[1.0_WP]); e=liq%get_e_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      x0(1)=VF; x0(3)=VF*rho; x0(2)=x0(3)*e
      rho=gas%get_rho_from_p_T(p=pg,T=Tg,y=y); e=gas%get_e_from_p_T(p=pg,T=Tg,y=y)
      x0(4)=1.0_WP-VF; x0(5)=(1.0_WP-VF)*rho*e; x0(6)=Yv*(1.0_WP-VF)*rho; x0(7)=(1.0_WP-VF)*rho-x0(6)
      call forces(x0,pj,F0,okf)
      if (.not.okf) then
         why=1; return
      end if
      call kan(x0,pj,pl,hB,Ka,ax,oka)
      if (.not.oka) then
         why=2; return
      end if
      ! Schur complement on M in real(16), rounded to double; side: double Schur in double
      Kq=real(Ka,QP)
      Sdiff=0.0_WP
      do ib=1,5
         do ia=1,5
            Sq(ia,ib)=Kq(ia+1,ib+1)-Kq(ia+1,1)*Kq(1,ib+1)/Kq(1,1)
            Sd(ia,ib)=real(Sq(ia,ib),WP)
            Sdd(ia,ib)=Ka(ia+1,ib+1)-Ka(ia+1,1)*Ka(1,ib+1)/Ka(1,1)
            if (Sd(ia,ib).ne.0.0_WP) Sdiff=max(Sdiff,abs(Sdd(ia,ib)-Sd(ia,ib))/abs(Sd(ia,ib)))
         end do
      end do
      d%S=Sd
      d%Tl0=ax%Tl; d%Tg0=ax%Tg; d%Yv0=Yv; d%FC0=class_FC(x0,pj)
      d%TBl=d%Tl0+unif(-50.0_WP,50.0_WP); d%TBg=d%Tg0+unif(-50.0_WP,50.0_WP); d%YB=YB
      ! Plane rates (eq. cr_block)
      u1=unif(0.0_WP,1.0_WP); u2=unif(0.0_WP,1.0_WP)
      Pof=(u1.lt.0.1_WP); Cof=(u2.lt.0.15_WP)
      if (tgs.eq.'X') Cof=.true.
      mT=dmu_draw(tgs); mBl=dmu_draw(tgs); mBg=dmu_draw(tgs); mBv=dmu_draw(tgs)
      if (tgs.eq.'D') mBv=lunif(0.0_WP,14.0_WP)
      ratio=lunif(-6.0_WP,6.0_WP); kap=lunif(-6.0_WP,6.0_WP)
      u3=unif(0.0_WP,1.0_WP); u4=unif(0.0_WP,1.0_WP); u5=unif(0.0_WP,1.0_WP)
      Ul=ratio; Ug=1.0_WP
      sig=ax%sbar-ax%sl
      Tlp=ax%Tl
      UC=kap*(Ul+Ug)/(Tlp*sig*sig)
      if (Cof) UC=0.0_WP
      Dd=Ul+Ug+Tlp*UC*sig*sig
      gT=Ul*(Ug+Tlp*UC*sig*sig)/Dd
      A=mT/(dt*abs(d%S(1,1))*gT)
      if (Pof) A=0.0_WP
      d%Ul=Ul; d%Ug=Ug; d%sigma=sig
      d%rT=A*gT
      d%rC=A*UC*(Ul+Ug)/Dd
      d%rCT=A*Ul*UC*sig/Dd
      d%rTC=Tlp*d%rCT
      d%detTC=A*A*Ul*Ug*UC/Dd
      d%Ah=A*Ul*Ug/(Ul+Ug)
      d%rBl=mBl/(dt*abs(d%S(3,3))); d%rBg=mBg/(dt*abs(d%S(4,4))); d%rBv=mBv/(dt*abs(d%S(5,5)))
      if (u3.lt.0.15_WP) d%rBl=0.0_WP
      if (u4.lt.0.15_WP) d%rBg=0.0_WP
      if (u5.lt.0.15_WP) d%rBv=0.0_WP
      if (tgs.eq.'X') d%rBv=0.0_WP
      rec(1)=merge(0.0_WP,mT,Pof); rec(2)=merge(0.0_WP,mBl,u3.lt.0.15_WP); rec(3)=merge(0.0_WP,mBg,u4.lt.0.15_WP); rec(4)=merge(0.0_WP,mBv,u5.lt.0.15_WP.or.tgs.eq.'X')
      rec(5)=merge(1.0_WP,0.0_WP,d%rC.gt.0.0_WP)
      rec(6)=VF; rec(7)=Yv; rec(8)=log10(ratio); rec(9)=merge(0.0_WP,kap,Cof)
      rec(10)=cvl_of(x0)/cvg_of(x0); rec(11)=Sdiff
      rec(12)=merge(1.0_WP,0.0_WP,d%S(1,1).le.0.0_WP.or.d%S(3,3).le.0.0_WP.or.d%S(4,4).le.0.0_WP.or.d%S(5,5).le.0.0_WP)
      ok=.true.
   end subroutine make_draw

   !> Run of one set (E,N,D,K)
   subroutine run_set()
      type(vdat) :: dd
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),Sinv(4,4),eye(4,4),Jref(4),Sx(4,4)
      real(QP) :: a2e(4),a2m(4),a1e(4),a1m(4),a2w(4),a2Mq(4,4)
      real(WP) :: rec(12),s(4),dxe(4,NM),dxm(4,NM),e(NM),eJ(NM),r,rj(4),sc(4),Sxd(4,4),Md(4,4),wr(4),wi(4),vdum(1),wk(64),thr
      real(WP) :: fl1,p,gnm,gn2
      real(WP), allocatable :: ea(:,:),fl(:),fls(:),recs(:,:),gn(:),wmn(:)
      real(WP) :: emaxd(NM,NMU),flmaxd(NMU),emaxCv(2,NCV),emaxUu(2,NUU),maxrat(NM),maxe(NM),maxeJ(NM),sdmax,rcmax(4)
      integer :: nused,nscope,nkan,nbad,nnan(NM),nviol(NM),ncd(NMU),nbCv(NCV),nbUu(NUU),i,m,k,b,n,info,ncplx,nself,nneg,nrefbad,nunst,nst,ngrow
      integer :: nnanu(NM),ndbg
      logical :: ok,nan,unst
      integer :: why

      nused=0; nscope=0; nkan=0; nbad=0; nnan=0; nviol=0; ncd=0; nbCv=0; nbUu=0; nnanu=0; ndbg=0
      emaxd=0.0_WP; flmaxd=0.0_WP; emaxCv=0.0_WP; emaxUu=0.0_WP; maxrat=0.0_WP; maxe=0.0_WP; maxeJ=0.0_WP; sdmax=0.0_WP; rcmax=0.0_WP
      ncplx=0; nself=0; nneg=0; nrefbad=0; nunst=0; nst=0; ngrow=0
      allocate(ea(NM,nd),fl(nd),fls(nd),recs(12,nd),gn(nd),wmn(nd))
      eye=0.0_QP
      do i=1,4
         eye(i,i)=1.0_QP
      end do
      do while (nused.lt.nd)
         call make_draw(trim(tag),dd,Sq,rec,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         nused=nused+1
         if (rec(12).gt.0.5_WP) nbad=nbad+1
         sdmax=max(sdmax,rec(11))
         call refs(dd,Sq,0,30,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnm)
         ! Eigenvalues of M (rounded from real(16)): complex pairs, negative real parts (unstable frozen system)
         Md=real(Mq,WP)
         call dgeev('N','N',4,Md,4,wr,wi,vdum,1,vdum,1,wk,64,info)
         if (info.eq.0.and.any(wi.ne.0.0_WP)) ncplx=ncplx+1
         unst=.false.
         if (hurwitz_unstable(Mq)) then
            nneg=nneg+1; unst=.true.
         end if
         if (.not.(qfin(dxe2).and.qfin(dxm2).and.qfin(dxe1).and.qfin(dxm1).and.qfin(wq))) then
            nrefbad=nrefbad+1; unst=.true.
         end if
         if (.not.unst.and.gnm.gt.GCUT) then
            ngrow=ngrow+1; unst=.true.
         end if
         if (unst) nunst=nunst+1
         ! Candidates
         call cand_A(dd,.false.,.false.,dxe(:,1),dxm(:,1))
         call cand_A(dd,.true.,.false.,dxe(:,2),dxm(:,2))
         call cand_B(dd,.false.,.false.,dxe(:,3),dxm(:,3))
         call cand_B(dd,.true.,.false.,dxe(:,4),dxm(:,4))
         call cand_G(dd,dxe(:,5),dxm(:,5))
         call cand_FA(dd,dxe(:,6),dxm(:,6))
         call cand_FB(dd,dxe(:,7),dxm(:,7))
         call cand_BQ(dd,.false.,dxe(:,8),dxm(:,8))
         if (unst) then
            do m=1,NM
               nan=any(.not.(abs(dxe(:,m)).lt.hugeWP)).or.any(.not.(abs(dxm(:,m)).lt.hugeWP))
               if (nan) nnanu(m)=nnanu(m)+1
            end do
            cycle
         end if
         nst=nst+1
         do i=1,4
            s(i)=max(abs(real(dxe2(i),WP)),abs(real(dxm2(i),WP)),abs(real(wq(i),WP)),tinyv)
         end do
         fl1=0.0_WP
         do i=1,4
            fl1=max(fl1,real(abs(dxe1(i)-dxe2(i)),WP)/s(i),real(abs(dxm1(i)-dxm2(i)),WP)/s(i))
         end do
         fl(nst)=fl1; gn(nst)=gnm; wmn(nst)=minval(wr)/max(maxval(abs(wr)),tinyv)
         ! Reference self-check on 1 % of the stable draws: three more halvings, Taylor order 40
         if (mod(nst,100).eq.0) then
            call refs(dd,Sq,3,40,a2e,a2m,a1e,a1m,a2w,a2Mq,gn2)
            nself=nself+1
            do i=1,4
               rcmax(1)=max(rcmax(1),real(abs(a2e(i)-dxe2(i)),WP)/s(i)); rcmax(2)=max(rcmax(2),real(abs(a2m(i)-dxm2(i)),WP)/s(i))
               rcmax(3)=max(rcmax(3),real(abs(a1e(i)-dxe1(i)),WP)/s(i)); rcmax(4)=max(rcmax(4),real(abs(a1m(i)-dxm1(i)),WP)/s(i))
            end do
         end if
         ! S_Xi^-1 in real(16)
         do k=1,4
            do b=1,4
               Sx(b,k)=Sq(ix(b),ix(k))
            end do
         end do
         call qp_solve(4,Sx,eye,4,Sinv)
         Jref=matmul(Sinv,dxe2)
         do i=1,4
            sc(i)=0.0_WP
            do k=1,4
               sc(i)=sc(i)+real(abs(Sinv(i,k)),WP)*s(k)
            end do
         end do
         do k=1,4
            do b=1,4
               Sxd(b,k)=dd%S(ix(b),ix(k))
            end do
         end do
         do m=1,NM
            nan=any(.not.(abs(dxe(:,m)).le.hugeWP)).or.any(.not.(abs(dxm(:,m)).le.hugeWP))
            if (nan) then
               if (nnan(m).lt.1) write(*,'(a,a,a,i0,a,4es11.3)') 'non-finite ',mname(m),' on stable draw ',nused,' dxe=',dxe(:,m)
               nnan(m)=nnan(m)+1; ea(m,nst)=-1.0_WP
               cycle
            end if
            e(m)=0.0_WP
            do i=1,4
               e(m)=max(e(m),real(abs(real(dxe(i,m),QP)-dxe2(i)),WP)/s(i),real(abs(real(dxm(i,m),QP)-dxm2(i)),WP)/s(i))
            end do
            call dp_solve(4,Sxd,dxe(:,m),rj)
            eJ(m)=0.0_WP
            do i=1,4
               eJ(m)=max(eJ(m),real(abs(real(rj(i),QP)-Jref(i)),WP)/sc(i))
            end do
            ea(m,nst)=e(m)
            maxe(m)=max(maxe(m),e(m)); maxeJ(m)=max(maxeJ(m),eJ(m))
            thr=max(1.0e-12_WP,10.0_WP*fl1)
            if (e(m).gt.thr) nviol(m)=nviol(m)+1
            maxrat(m)=max(maxrat(m),e(m)/thr)
         end do
         ! Bins
         r=xnorm1(dd)
         b=1
         if (r.gt.0.0_WP) b=min(NMU,max(1,int(floor(log10(r)))+7))
         ncd(b)=ncd(b)+1
         flmaxd(b)=max(flmaxd(b),fl1)
         do m=1,NM
            if (ea(m,nst).ge.0.0_WP) emaxd(m,b)=max(emaxd(m,b),ea(m,nst))
         end do
         k=min(NCV,max(1,int(floor(log10(rec(10))))+10))
         n=min(NUU,max(1,int(floor(rec(8)))+7))
         nbCv(k)=nbCv(k)+1; nbUu(n)=nbUu(n)+1
         do m=1,2
            if (ea(merge(1,3,m.eq.1),nst).ge.0.0_WP) then
               emaxCv(m,k)=max(emaxCv(m,k),ea(merge(1,3,m.eq.1),nst)); emaxUu(m,n)=max(emaxUu(m,n),ea(merge(1,3,m.eq.1),nst))
            end if
         end do
         recs(:,nst)=rec
      end do
      ! Report
      write(*,'(a,a,a,i0,a,i0,a,i0,a,i0)') 'SET ',trim(tag),' draws used=',nused,' skipped scope=',nscope,' get_state fail=',nkan,' ; S_diag<=0 draws=',nbad
      write(*,'(a,es10.3)') 'side: max rel |S^B(double Schur in double)-S^B| over draws and entries = ',sdmax
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'M eigenvalues (dgeev on M rounded from real(16)): complex draws = ',ncplx,' ; Hurwitz-unstable draws (real(16) characteristic polynomial of -M) = ',nneg,' ; non-finite reference draws = ',nrefbad,' of ',nused
      write(*,'(a,i0,a,i0,a,i0)') 'unstable draws excluded (Hurwitz-unstable or non-finite reference) = ',nunst,' ; stable draws = ',nst
      write(*,'(a,8i6)') 'unstable draws with a non-finite result (A,A-T,B,B-T,G,FA,FB,BQ): ',nnanu
      write(*,'(a,4es10.3,a,i0,a)') 'ref self-check (R2 end,R2 mean,R1 end,R1 mean; 3 more halvings, order 40; max |diff|/scale) = ',rcmax,'  on ',nself,' stable draws'
      if (nst.gt.0) then
         fls=fl(1:nst)
         call sort_d(nst,fls)
         write(*,'(a,es10.3,a,es10.3)') 'floor |R1-R2| scaled (stable): max = ',fls(nst),' ; p99.9 = ',fls(max(1,ceiling(0.999_WP*nst)))
      end if
      write(*,'(a)') 'method   maxe_Xi    p99.9_e_Xi   maxe_J    NaN  nviol  max e/max(1e-12,10floor)  pass'
      do m=1,NM
         call pct(m,nst,ea,p)
         write(*,'(2x,a4,3es12.3,2i7,es14.3,l8)') mname(m),maxe(m),p,maxeJ(m),nnan(m),nviol(m),maxrat(m),(nnan(m).eq.0.and.nviol(m).eq.0)
      end do
      write(*,'(a)') 'max e_Xi per decade of ||X||_1 (columns: decade, n, floor, A, A-T, B, B-T, G, FA, FB, BQ)'
      do b=1,NMU
         if (ncd(b).gt.0) write(*,'(2x,a,i4,i7,9es10.2)') '1e',b-7,ncd(b),flmaxd(b),emaxd(:,b)
      end do
      call worst(1,'A',nst,ea,recs,fl,gn,wmn,tag)
      call worst(3,'B',nst,ea,recs,fl,gn,wmn,tag)
      write(*,'(a)') 'max e_Xi of A and B by decade of C_vl/C_vg (n, A, B) and of Ul/Ug (n, A, B)'
      do k=1,NCV
         if (nbCv(k).gt.0) write(*,'(2x,a,i4,i7,2es10.2)') 'Cv 1e',k-10,nbCv(k),emaxCv(:,k)
      end do
      do n=1,NUU
         if (nbUu(n).gt.0) write(*,'(2x,a,i4,i7,2es10.2)') 'U  1e',n-7,nbUu(n),emaxUu(:,n)
      end do
   end subroutine run_set

   !> .true. if -M has a root with positive real part: Routh-Hurwitz on det(sI+M) in real(16), tolerance 1e-24 of the natural scales
   logical function hurwitz_unstable(M)
      real(QP), intent(in) :: M(4,4)
      real(QP) :: A(4,4),Bk(4,4),c(0:4),Mn,tol,d2,d3,I4(4,4)
      integer :: k,i
      A=-M
      I4=0.0_QP
      do i=1,4
         I4(i,i)=1.0_QP
      end do
      Bk=0.0_QP; c(4)=1.0_QP
      do k=1,4
         Bk=matmul(A,Bk)+c(4-k+1)*I4
         c(4-k)=0.0_QP
         do i=1,4
            c(4-k)=c(4-k)-sum(A(i,:)*Bk(:,i))
         end do
         c(4-k)=c(4-k)/real(k,QP)
      end do
      ! c(3),c(2),c(1),c(0) = a1,a2,a3,a4 of s^4+a1 s^3+a2 s^2+a3 s+a4
      Mn=maxval(sum(abs(M),dim=1))
      tol=1.0e-24_QP
      hurwitz_unstable=.false.
      do k=1,4
         if (c(4-k).lt.-tol*Mn**k) hurwitz_unstable=.true.
      end do
      d2=c(3)*c(2)-c(1)
      d3=c(1)*d2-c(3)**2*c(0)
      if (d2.lt.-tol*abs(c(3)*c(2))-tol*Mn**3) hurwitz_unstable=.true.
      if (d3.lt.-tol*(abs(c(3)*c(2)*c(1))+abs(c(1)**2)+abs(c(3)**2*c(0)))-tol*Mn**6) hurwitz_unstable=.true.
   end function hurwitz_unstable

   logical function qfin(v)
      real(QP), intent(in) :: v(:)
      qfin=all(abs(v).lt.huge(1.0_WP))
   end function qfin

   !> 99.9th percentile of e over valid draws of method m (e>=0)
   subroutine pct(m,n,ea,p)
      integer,  intent(in)  :: m,n
      real(WP), intent(in)  :: ea(NM,n)
      real(WP), intent(out) :: p
      real(WP), allocatable :: v(:)
      integer :: i,c
      allocate(v(n)); c=0
      do i=1,n
         if (ea(m,i).ge.0.0_WP) then
            c=c+1; v(c)=ea(m,i)
         end if
      end do
      p=0.0_WP
      if (c.gt.0) then
         call sort_d(c,v)
         p=v(max(1,ceiling(0.999_WP*c)))
      end if
   end subroutine pct

   !> Three worst draws of method m with their parameters (the floor array fl0 is sorted: floor per draw is not recorded, so it is recomputed as 0 here)
   subroutine worst(m,nm0,n,ea,recs,fl0,gn0,wmn0,tagw)
      integer,          intent(in) :: m,n
      character(len=*), intent(in) :: nm0,tagw
      real(WP),         intent(in) :: ea(NM,n),recs(12,n),fl0(n),gn0(n),wmn0(n)
      integer :: i,j,idx(3)
      real(WP) :: best(3)
      best=-1.0_WP; idx=0
      do i=1,n
         if (ea(m,i).gt.best(3)) then
            best(3)=ea(m,i); idx(3)=i
            do j=3,2,-1
               if (best(j).gt.best(j-1)) then
                  call swap(best(j),best(j-1)); call swapi(idx(j),idx(j-1))
               end if
            end do
         end if
      end do
      write(*,'(a,a,a)') 'worst 3 draws of ',nm0,': e_Xi | mu_T mu_Bl mu_Bg mu_Bv Con VF Yv Ul/Ug kappa floor |exp(-M)|_1 min(Re lam)/max|lam|'
      do j=1,3
         if (idx(j).gt.0) write(*,'(2x,es10.2,a,4es10.2,f4.0,7es10.2)') best(j),' |',recs(1:4,idx(j)),recs(5,idx(j)),recs(6,idx(j)),recs(7,idx(j)),10.0_WP**recs(8,idx(j)),recs(9,idx(j)),fl0(idx(j)),gn0(idx(j)),wmn0(idx(j))
      end do
   end subroutine worst

   subroutine swap(a,b)
      real(WP), intent(inout) :: a,b
      real(WP) :: t
      t=a; a=b; b=t
   end subroutine swap

   subroutine swapi(a,b)
      integer, intent(inout) :: a,b
      integer :: t
      t=a; a=b; b=t
   end subroutine swapi

   !> X-set reduction: C off and r_Bv=0, T rows of A, A-T, B, B-T, G, R2 against cf_closed2
   subroutine run_X()
      type(vdat) :: dd
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),detq
      real(WP) :: gnm,rec(12),dxe(4,5),dxm(4,5),Tlm,Tgm,Tl1,Tg1,Ql,Qg,rng,dmax(6),dif,a,b,c,dd2,detS
      integer :: nused,nscope,nkan,m,nuns
      integer :: why
      logical :: ok
      character(len=4), parameter :: xn(6)=['A   ','A-T ','B   ','B-T ','G   ','R2  ']
      nused=0; nscope=0; nkan=0; dmax=0.0_WP; nuns=0
      do while (nused.lt.nd)
         call make_draw('X',dd,Sq,rec,ok,why)
         if (.not.ok) then
            if (why.eq.1) nscope=nscope+1
            if (why.eq.2) nkan=nkan+1
            cycle
         end if
         nused=nused+1
         call refs(dd,Sq,0,30,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnm)
         if (hurwitz_unstable(Mq).or..not.(qfin(dxe2).and.qfin(dxm2))) then
            nuns=nuns+1; nused=nused-1; cycle
         end if
         call cand_A(dd,.false.,.false.,dxe(:,1),dxm(:,1))
         call cand_A(dd,.true.,.false.,dxe(:,2),dxm(:,2))
         call cand_B(dd,.false.,.false.,dxe(:,3),dxm(:,3))
         call cand_B(dd,.true.,.false.,dxe(:,4),dxm(:,4))
         call cand_G(dd,dxe(:,5),dxm(:,5))
         a=dd%S(3,3); b=dd%S(3,4); c=dd%S(4,3); dd2=dd%S(4,4)
         detq=real(a,QP)*real(dd2,QP)-real(b,QP)*real(c,QP)
         detS=real(detq,WP)
         call cf_closed2(a,b,c,dd2,detS,dd%S(1,1),dd%rT,dd%rBl,dd%rBg,dd%TBl,dd%TBg,dd%Tl0,dd%Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg)
         rng=max(dd%Tl0,dd%Tg0,dd%TBl,dd%TBg)-min(dd%Tl0,dd%Tg0,dd%TBl,dd%TBg)
         do m=1,6
            if (m.le.5) then
               dif=max(abs(dd%Tl0+dxe(1,m)-Tl1),abs(dd%Tg0+dxe(2,m)-Tg1),abs(dd%Tl0+dxm(1,m)-Tlm),abs(dd%Tg0+dxm(2,m)-Tgm))/rng
            else
               dif=max(abs(real(dxe2(1),WP)+dd%Tl0-Tl1),abs(real(dxe2(2),WP)+dd%Tg0-Tg1),abs(real(dxm2(1),WP)+dd%Tl0-Tlm),abs(real(dxm2(2),WP)+dd%Tg0-Tgm))/rng
            end if
            dmax(m)=max(dmax(m),dif)
         end do
      end do
      write(*,'(a,i0,a,i0,a,i0,a,i0)') 'SET X (C off, r_Bv=0) draws used=',nused,' skipped scope=',nscope,' get_state fail=',nkan,' ; unstable/non-finite-reference draws skipped=',nuns
      write(*,'(a)') 'max |T_k-diff| / range(Tl0,Tg0,TBl,TBg) vs cf_closed2, end and mean of both phases: pass <=1e-12'
      do m=1,6
         write(*,'(2x,a4,es12.3,l6)') xn(m),dmax(m),dmax(m).le.1.0e-12_WP
      end do
   end subroutine run_X

   !> Pre-checks: CRAM scalar check, G^T R G vs L_Xi and R1 vs R2 with S^B=G S_Xi G^T (100 draws), timing
   subroutine run_pre()
      type(vdat) :: dd
      real(QP) :: Sq(5,5),dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),G(5,4),Rb(5,5),Lq(4,4),Lg(4,4),Sx(4,4),Se(5,5)
      real(WP) :: gnm,rec(12),x,err,s(4),lmax,rrmax,rr,dxe(4),dxm(4),t0,t1,rate,sink,Tlm,Tgm,Tl1,Tg1,Ql,Qg,a,b,c,dd2,detS
      integer :: i,j,nn,k,why,nrun
      logical :: ok
      integer(8) :: c0,c1,cr
      ! CRAM scalar check
      err=0.0_WP
      do i=0,220
         x=10.0_WP**(-6.0_WP+0.1_WP*real(i,WP))
         err=max(err,abs(cram_scalar(x)-exp(-x)))
      end do
      write(*,'(a,es10.3)') 'CRAM-16 scalar IPF vs exp(-x), x in [1e-6,1.2e16] (log grid 0.1 decade): max abs err = ',err
      ! G^T R G and R1 vs R2 with exact S^B
      G=0.0_QP
      G(1,1)=-1.0_QP; G(1,2)=1.0_QP; G(2,3)=1.0_QP; G(3,1)=1.0_QP; G(4,2)=1.0_QP; G(5,4)=1.0_QP
      lmax=0.0_WP; rrmax=0.0_WP; nn=0
      do while (nn.lt.100)
         call make_draw('E',dd,Sq,rec,ok,why)
         if (.not.ok) cycle
         nn=nn+1
         Rb=0.0_QP
         Rb(1,1)=real(dd%rT,QP); Rb(1,2)=real(dd%rTC,QP); Rb(2,1)=real(dd%rCT,QP); Rb(2,2)=real(dd%rC,QP)
         Rb(3,3)=real(dd%rBl,QP); Rb(4,4)=real(dd%rBg,QP); Rb(5,5)=real(dd%rBv,QP)
         Lg=matmul(transpose(G),matmul(Rb,G))
         Lq=0.0_QP
         Lq(1,1)=real(dd%rBl,QP)+real(dd%rT,QP); Lq(1,2)=-real(dd%rT,QP); Lq(1,3)=-real(dd%rTC,QP)
         Lq(2,1)=-real(dd%rT,QP); Lq(2,2)=real(dd%rBg,QP)+real(dd%rT,QP); Lq(2,3)=real(dd%rTC,QP)
         Lq(3,1)=-real(dd%rCT,QP); Lq(3,2)=real(dd%rCT,QP); Lq(3,3)=real(dd%rC,QP)
         Lq(4,4)=real(dd%rBv,QP)
         lmax=max(lmax,real(maxval(abs(Lg-Lq))/maxval(abs(Lq)),WP))
         do j=1,4
            do i=1,4
               Sx(i,j)=Sq(ix(i),ix(j))
            end do
         end do
         Se=matmul(G,matmul(Sx,transpose(G)))
         call refs(dd,Se,0,30,dxe2,dxm2,dxe1,dxm1,wq,Mq,gnm)
         do i=1,4
            s(i)=max(abs(real(dxe2(i),WP)),abs(real(dxm2(i),WP)),abs(real(wq(i),WP)),tinyv)
            rr=max(real(abs(dxe1(i)-dxe2(i)),WP)/s(i),real(abs(dxm1(i)-dxm2(i)),WP)/s(i))
            rrmax=max(rrmax,rr)
         end do
      end do
      write(*,'(a,es10.3)') 'G^T R G vs L_Xi of vfc_L (real(16), 100 draws): max |diff|/max|L| = ',lmax
      write(*,'(a,es10.3)') 'R1 vs R2 with S^B built as G S_Xi G^T in real(16) (100 draws): max scaled |R1-R2| = ',rrmax
      ! Timing: first draw with the plane, C and all faces on
      do
         call make_draw('E',dd,Sq,rec,ok,why)
         if (ok.and.dd%rC.gt.0.0_WP.and.dd%rBl.gt.0.0_WP.and.dd%rBg.gt.0.0_WP.and.dd%rBv.gt.0.0_WP) exit
      end do
      nrun=100000
      sink=0.0_WP
      call system_clock(c0,cr)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cand_A(dd,.false.,.false.,dxe,dxm); sink=sink+dxe(1)+dxm(2)
      end do
      call system_clock(c1); write(*,'(a,f10.1,a)') 'time per call A  = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns'
      call system_clock(c0)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cand_B(dd,.false.,.false.,dxe,dxm); sink=sink+dxe(1)+dxm(2)
      end do
      call system_clock(c1); write(*,'(a,f10.1,a)') 'time per call B  = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns'
      call system_clock(c0)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cand_G(dd,dxe,dxm); sink=sink+dxe(1)+dxm(2)
      end do
      call system_clock(c1); write(*,'(a,f10.1,a)') 'time per call G  = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns'
      a=dd%S(3,3); b=dd%S(3,4); c=dd%S(4,3); dd2=dd%S(4,4); detS=a*dd2-b*c
      call system_clock(c0)
      do k=1,nrun
         dd%TBl=dd%TBl+1.0e-9_WP*real(mod(k,7),WP)
         call cf_closed2(a,b,c,dd2,detS,dd%S(1,1),dd%rT,dd%rBl,dd%rBg,dd%TBl,dd%TBg,dd%Tl0,dd%Tg0,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg); sink=sink+Tl1+Tgm
      end do
      call system_clock(c1); write(*,'(a,f10.1,a,es10.2)') 'time per call cf_closed2 = ',real(c1-c0,WP)/real(cr,WP)/real(nrun,WP)*1.0e9_WP,' ns ; sink ',sink
   end subroutine run_pre

   !> Vapor chemical potential in the gas at its partial pressure (formulas of relax_igmix_max_ent_inst_class.f90, gas_state)
   real(WP) function mu_v(p,T,Yvv)
      real(WP), intent(in) :: p,T,Yvv
      real(WP) :: Rv,Ra,xv,sv
      Rv=gas%R(1); Ra=gas%R(2)
      xv=Yvv*Rv/(Yvv*Rv+(1.0_WP-Yvv)*Ra)
      sv=gas%cp(1)*log(T)-Rv*log(xv*p)+gas%qp(1)
      mu_v=gas%cp(1)*T+gas%q(1)-T*sv
   end function mu_v

   real(WP) function cvl_of(x)
      real(WP), intent(in) :: x(7)
      cvl_of=x(3)*liq%get_cv_from_rho_e(rho=x(3)/x(1),e=x(2)/x(3),y=[1.0_WP])
   end function cvl_of

   real(WP) function cvg_of(x)
      real(WP), intent(in) :: x(7)
      real(WP) :: mgg
      mgg=x(6)+x(7)
      cvg_of=mgg*gas%get_cv_from_rho_e(rho=mgg/x(4),e=x(5)/mgg,y=[x(6)/mgg,x(7)/mgg])
   end function cvg_of

   !> Forces [F_M,F_T,F_C,F_Bl,F_Bg,F_Bv] from the EOS; ok=.false. outside the scope (T>=Tcrit, p_v>=pcrit) or without an EOS state (vf2)
   subroutine forces(x,pjj,F,okk)
      real(WP), intent(in)  :: x(7),pjj
      real(WP), intent(out) :: F(6)
      logical,  intent(out) :: okk
      real(WP) :: rhol,el,pll,Tll,sll,mgg,yy(2),pgg,Tgg,Rv,Ra,xv
      F=0.0_WP; okk=.false.
      if (x(1).le.0.0_WP.or.x(3).le.0.0_WP.or.x(4).le.0.0_WP.or.x(6).le.0.0_WP.or.x(7).le.0.0_WP) return
      rhol=x(3)/x(1); el=x(2)/x(3)
      pll=liq%get_p_from_rho_e(rho=rhol,e=el,y=[1.0_WP])
      Tll=liq%get_T_from_rho_e(rho=rhol,e=el,y=[1.0_WP])
      if (.not.(Tll.gt.0.0_WP.and.Tll.lt.Tcrit)) return
      sll=liq%get_s_from_p_T(p=pll,T=Tll,y=[1.0_WP])
      mgg=x(6)+x(7); yy=[x(6)/mgg,x(7)/mgg]
      pgg=gas%get_p_from_rho_e(rho=mgg/x(4),e=x(5)/mgg,y=yy)
      Tgg=gas%get_T_from_rho_e(rho=mgg/x(4),e=x(5)/mgg,y=yy)
      if (.not.(Tgg.gt.0.0_WP.and.Tgg.lt.Tcrit.and.pgg.gt.0.0_WP)) return
      Rv=gas%R(1); Ra=gas%R(2)
      xv=yy(1)*Rv/(yy(1)*Rv+yy(2)*Ra)
      if (xv*pgg.ge.pcrit) return
      F(1)=pll-pgg-pjj
      F(2)=Tll-Tgg
      F(3)=el+(pgg+pjj)/rhol-Tgg*sll-mu_v(pgg,Tgg,yy(1))
      F(4)=-Tll
      F(5)=-Tgg
      F(6)=-yy(1)
      okk=.true.
   end subroutine forces

   !> st%glg-st%gv of the class at the state x
   real(WP) function class_FC(x,pjj)
      real(WP), intent(in) :: x(7),pjj
      type(phasic_state) :: st
      real(WP) :: Q(8)
      integer :: ierr
      Q=0.0_WP; Q(1)=x(3); Q(2)=x(6)+x(7); Q(3)=x(2); Q(4)=x(5); Q(8)=x(6)
      call rl%get_state(x(1),Q,pjj,st,ierr)
      class_FC=st%glg-st%gv
   end function class_FC

   !> Analytic K (rows/columns M,T,C,Bl,Bg,Bv) at x with constants p_j,p_I,h^B: block {M,T,C}^2 from the class get_jac, the rest from SPEC_VF2.md (as test_vf2.f90)
   subroutine kan(x,pjj,pII,hBB,K,axx,okk)
      real(WP), intent(in)  :: x(7),pjj,pII,hBB
      real(WP), intent(out) :: K(6,6)
      type(auxt), intent(out) :: axx
      logical,  intent(out) :: okk
      type(phasic_state) :: st
      real(WP) :: Q(8),D(3,3),J(3,3),Vl,Ul,ml,Vg,Ug,mv,ma,mgg,Yvv,Yaa,yy(2),Rv,Ra,Gl,Gg,Cvl,Cvg
      real(WP) :: vls,els,hkk(2),hv,ha,ev,ea,epsB,vbar,sbar,xv,dmu,mu,FT
      integer :: ierr
      K=0.0_WP
      axx%pl=-1.0_WP
      Vl=x(1); Ul=x(2); ml=x(3); Vg=x(4); Ug=x(5); mv=x(6); ma=x(7)
      mgg=mv+ma; Yvv=mv/mgg; Yaa=ma/mgg; yy=[Yvv,Yaa]
      Q=0.0_WP; Q(1)=ml; Q(2)=mgg; Q(3)=Ul; Q(4)=Ug; Q(8)=mv
      call rl%get_state(Vl,Q,pjj,st,ierr)
      okk=(ierr.eq.RELAX_OK)
      if (.not.okk) return
      vls=Vl/ml; els=Ul/ml
      D(:,1)=[1.0_WP,-pII,0.0_WP]
      D(:,2)=[0.0_WP,-1.0_WP,0.0_WP]
      D(:,3)=[-vls,-els,-1.0_WP]
      J=rl%get_jac(st=st,D=D,Pjump=pjj)
      K(1:3,1:3)=-J
      Rv=gas%R(1); Ra=gas%R(2)
      Gl=liq%get_gruneisen_from_rho_e(rho=ml/Vl,e=Ul/ml,y=[1.0_WP])
      Cvl=ml*liq%get_cv_from_rho_e(rho=ml/Vl,e=Ul/ml,y=[1.0_WP])
      Gg=gas%get_gruneisen_from_rho_e(rho=mgg/Vg,e=Ug/mgg,y=yy)
      Cvg=mgg*gas%get_cv_from_rho_e(rho=mgg/Vg,e=Ug/mgg,y=yy)
      call gas%get_hk_from_p_T(p=st%pg,T=st%Tg,y=yy,hk=hkk)
      hv=hkk(1); ha=hkk(2)
      ev=hv-Rv*st%Tg
      ea=ha-Ra*st%Tg
      epsB=hBB-(ev-ea)
      mu=st%gv
      xv=Yvv*Rv/(Yvv*Rv+Yaa*Ra)
      vbar=Rv*st%Tg/st%pg
      sbar=(hv-mu)/st%Tg
      dmu=Rv*st%Tg*(1.0_WP-xv)/(Yvv*Yaa)
      FT=st%Tl-st%Tg
      K(4,1)=(st%pl-pII)/Cvl-Gl*st%Tl/Vl
      K(5,1)=(pII-pjj-st%pg)/Cvg+Gg*st%Tg/Vg
      K(4,2)=-1.0_WP/Cvl
      K(5,2)=1.0_WP/Cvg
      K(5,3)=(els+(st%pg+pjj)*vls-ev)/Cvg-Gg*st%Tg*vls/Vg
      K(6,3)=Yaa/mgg
      K(4,4)=1.0_WP/Cvl
      K(5,5)=1.0_WP/Cvg
      K(5,6)=epsB/Cvg
      K(6,6)=1.0_WP/mgg
      K(1,4)=-Gl/Vl
      K(2,4)=-1.0_WP/Cvl
      K(3,4)=-FT/(ml*st%Tl)
      K(1,5)=Gg/Vg
      K(2,5)=1.0_WP/Cvg
      K(3,5)=(vbar-vls)*Gg/Vg-(sbar-st%sl)/Cvg
      K(1,6)=((Rv-Ra)*st%Tg+Gg*epsB)/Vg
      K(2,6)=epsB/Cvg
      K(3,6)=(vbar-vls)*K(1,6)-(sbar-st%sl)*epsB/Cvg+dmu/mgg
      axx%pl=st%pl; axx%pg=st%pg; axx%Tl=st%Tl; axx%Tg=st%Tg; axx%vl=vls; axx%el=els; axx%sl=st%sl
      axx%vbar=vbar; axx%sbar=sbar; axx%epsB=epsB; axx%dmu=dmu; axx%Yv=Yvv; axx%mg=mgg; axx%mu=mu
   end subroutine kan

end program test_vfc_eval
