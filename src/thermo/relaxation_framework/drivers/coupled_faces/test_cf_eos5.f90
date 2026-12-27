!> R5b: receiver cap with M on synthetic EOS states (V4(b) draws of test_cf_eos3: same seed, same draw sequence, 2.4e5 draws).
!> Steps 1,2: weights of cf_closed2 and monotonicity of beta in r_Bk on the V4(b) states. Step 3: receiver bound (BASE, NOCAP, CAP) on M states at T in [300,350] K.
!> Step 4: origin of every ierr/=0. Usage: test_cf_eos5 [quick]
program test_cf_eos5
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use thermorelax_class,              only: RELAX_OK
   use cf_tools,                       only: cf_closed2,cf_beta2,cf_metzler
   use cf_eos,                         only: liq,gas,rl,cf_setup,unif,mkstate,cell_coefs,cf_cell_coefs5,cf_cell_step_cl5,cellc,cfres,Tcrit
   implicit none
   integer, parameter :: MAXV0=30000,NV=7
   integer(8) :: rs2
   logical :: quick
   integer :: nb

   ! Counters of steps 1,2 (index mz: 1 metzler true, 2 false)
   integer  :: n12(2),nWneg(2),nBneg(2),nBgt1(2),nBgt1e(2),nmv(2,4),nmvtot(2)
   real(WP) :: minW(2),minB(2),maxB(2),maxmv(2,4)
   ! Step 3 (index m: 1 BASE, 2 NOCAP, 3 CAP; mz: 1 true, 2 false, 3 no start coefficients)
   integer  :: n3(3,3),ner3(3,3,0:9),nex3(3,3),nbi,ncap(2)
   real(WP) :: mex3(3,3),maxEn(3,3),capH,capHtot,capC,capCtot
   ! Step 4: origin (1 start relax_M, 2 cell_coefs, 3 end relax_M, 4 admissible, 5 get_state, 6 receiver relax_M, 7 receiver get_state) by code; stage 1..3 methods, 4 steps 1-2
   integer  :: ho(4,7,0:9),h5vf(4,NV),h5xl(4,-2:4),h5xg(4,-2:4),h5xt(4,-3:8),totvf(NV),totxl(-2:4),totxg(-2:4),totxt(-3:8)
   integer  :: nin,noos,nstart_fail

   quick=command_argument_count().ge.1
   nb=merge(24000,240000,quick)
   rs2=88172645463325252_8
   call cf_setup()
   print '(a,i0,a)','##### R5b receiver cap with M on synthetic EOS states: V4(b) draws of test_cf_eos3 (same seed), ',nb,' draws'
   call burn_v0()
   call burn_v4a(20000)
   call v4b(nb)

contains

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   !> Second generator (xorshift64) for the extra draws of step 3, independent of the Fortran stream of the V4(b) draws
   real(WP) function u2()
      rs2=ieor(rs2,ishft(rs2,13)); rs2=ieor(rs2,ishft(rs2,-7)); rs2=ieor(rs2,ishft(rs2,17))
      u2=real(ishft(rs2,-11),WP)/9007199254740992.0_WP
   end function u2

   !> A temperature of [300,350] K: one of the two ends (mode<0.5) or uniform inside
   real(WP) function temp5(mode)
      real(WP), intent(in) :: mode
      if (mode.lt.0.5_WP) then
         temp5=merge(300.0_WP,350.0_WP,u2().lt.0.5_WP)
      else
         temp5=300.0_WP+50.0_WP*u2()
      end if
   end function temp5

   integer function vfbin(vf)
      real(WP), intent(in) :: vf
      if (vf.lt.1.0e-9_WP) then; vfbin=1
      else if (vf.lt.1.0e-6_WP) then; vfbin=2
      else if (vf.lt.1.0e-3_WP) then; vfbin=3
      else if (vf.lt.0.5_WP) then; vfbin=4
      else if (1.0_WP-vf.ge.1.0e-3_WP) then; vfbin=5
      else if (1.0_WP-vf.ge.1.0e-6_WP) then; vfbin=6
      else; vfbin=7
      end if
   end function vfbin

   integer function dec(x,lo,hi)
      real(WP), intent(in) :: x
      integer,  intent(in) :: lo,hi
      dec=max(lo,min(hi,floor(log10(max(x,1.0e-300_WP)))))
   end function dec

   !> Consumes the random numbers of V0 of test_cf_eos (verbatim from test_cf_eos3)
   subroutine burn_v0()
      integer, parameter :: NA=20000,NBB=2000
      real(WP) :: VF,pl,pg,Tl,Tg,Yv,Q(8),r
      type(cellc) :: cc
      integer :: n,ier
      do n=1,NA+2*NBB
         if (n.le.NA) then
            VF=unif(0.05_WP,0.95_WP)
         else if (n.le.NA+NBB) then
            VF=1.0_WP-lunif(-5.0_WP,-1.0_WP)
         else
            VF=lunif(-5.0_WP,-1.0_WP)
         end if
         pl=lunif(log10(3.0e4_WP),log10(3.0e6_WP)); pg=lunif(log10(3.0e4_WP),log10(3.0e6_WP))
         Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,600.0_WP); Yv=unif(0.0_WP,0.2_WP)
         call mkstate(VF,pl,pg,Tl,Tg,Yv,Q)
         call rl%apply(1.0_WP,VF,Q,0.0_WP,ier)
         if (ier.ne.RELAX_OK) cycle
         call cell_coefs(VF,Q,0.0_WP,cc,ier)
         if (ier.ne.RELAX_OK) cycle
         if (max(cc%Tl,cc%Tg).ge.Tcrit) cycle
         r=unif(0.5_WP,1.5_WP)
      end do
   end subroutine burn_v0

   !> Consumes the 7 draws per V4(a) draw of test_cf_eos3 (V1(a) and V3 draw nothing)
   subroutine burn_v4a(n)
      integer, intent(in) :: n
      real(WP) :: x
      integer :: i
      do i=1,n
         x=lunif(-2.0_WP,8.0_WP)
         x=lunif(-2.0_WP,4.0_WP); x=lunif(-2.0_WP,4.0_WP); x=unif(280.0_WP,400.0_WP); x=unif(280.0_WP,400.0_WP)
         x=lunif(-2.0_WP,4.0_WP); x=lunif(-2.0_WP,4.0_WP)
      end do
   end subroutine burn_v4a

   !> Record an ierr/=0 with its origin: stage m (1..3 methods of step 3, 4 steps 1-2), code, and the bins of the draw
   subroutine record(m,ierr,orig,vf,xl,xg,xt)
      integer,  intent(in) :: m,ierr,orig
      real(WP), intent(in) :: vf,xl,xg,xt
      integer :: cd
      cd=min(ierr,9)
      ho(m,orig,cd)=ho(m,orig,cd)+1
      if (ierr.eq.5) then
         h5vf(m,vfbin(vf))=h5vf(m,vfbin(vf))+1
         h5xl(m,dec(xl,-2,4))=h5xl(m,dec(xl,-2,4))+1
         h5xg(m,dec(xg,-2,4))=h5xg(m,dec(xg,-2,4))+1
         h5xt(m,dec(xt,-3,8))=h5xt(m,dec(xt,-3,8))+1
      end if
   end subroutine record

   subroutine v4b(ns)
      integer, intent(in) :: ns
      real(WP), parameter :: dt=1.0_WP,uu(4)=[0.0_WP,0.1_WP,0.5_WP,0.9_WP]
      real(WP) :: VF0,pl,pg,Tl,Tg,Yv,xdt,xl,xg,TBl,TBg,Q0(8),Kt,rT,rBl,rBg,W(2,4),beta(2),bu(2),Tn(2),TBn(2),mode,v
      real(WP) :: KB(4,4),S(3,3),a,b,c,d,detS,Tlm,Tgm,Tl1,Tg1,Ql,Qg
      type(cellc) :: cc,ccm,ccn
      integer :: n,ier,orig,mz,k,iu
      logical :: metz
      integer :: nl,ng,f,m
      real(WP) :: HFl(6),HFg(6),Tol(6),Tog(6),Cv(2),T0(2),dU(2),fac(2),blow(2),Sk,Hk,Tp(2),ex,E0,Eend,expct,nrm,eb
      real(WP) :: VFn,VFs,Qn(8),Qs(8),VFm,Qm(8),TBc(2),Tstart(2)
      real(WP) :: Hrec(2,6),ntf(2)
      type(cfres) :: rs
      type(phasic_state) :: st
      n12=0; nWneg=0; nBneg=0; nBgt1=0; nBgt1e=0; nmv=0; nmvtot=0; minW=1.0e30_WP; minB=1.0e30_WP; maxB=-1.0e30_WP; maxmv=0.0_WP
      n3=0; ner3=0; nex3=0; mex3=0.0_WP; maxEn=0.0_WP; ncap=0; capH=0.0_WP; capHtot=0.0_WP; capC=0.0_WP; capCtot=0.0_WP
      ho=0; h5vf=0; h5xl=0; h5xg=0; h5xt=0; totvf=0; totxl=0; totxg=0; totxt=0
      nin=0; noos=0; nstart_fail=0; nbi=0
      do n=1,ns
         ! V4(b) draw, verbatim order of test_cf_eos3
         VF0=unif(0.05_WP,0.95_WP)
         pl=lunif(log10(3.0e4_WP),log10(3.0e6_WP)); pg=lunif(log10(3.0e4_WP),log10(3.0e6_WP))
         Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,700.0_WP); Yv=unif(0.0_WP,0.2_WP); xdt=lunif(-3.0_WP,8.0_WP)
         xl=lunif(-2.0_WP,4.0_WP); xg=lunif(-2.0_WP,4.0_WP); TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
         call mkstate(VF0,pl,pg,Tl,Tg,Yv,Q0)
         if (max(Tl,Tg).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
         if (ier.ne.RELAX_OK) then
            noos=noos+1
            cycle
         end if
         Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
         rT=xdt/(dt*Kt); rBl=xl*cc%Cvl/dt; rBg=xg*cc%Cvg/dt
         ! ---- Steps 1,2 on the original state
         call cf_cell_coefs5(VF0,Q0,0.0_WP,ccm,KB,S,a,b,c,d,detS,ier,orig)
         if (ier.eq.RELAX_OK.and.max(ccm%Tl,ccm%Tg).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         nin=nin+1
         totvf(vfbin(VF0))=totvf(vfbin(VF0))+1; totxl(dec(xl,-2,4))=totxl(dec(xl,-2,4))+1
         totxg(dec(xg,-2,4))=totxg(dec(xg,-2,4))+1; totxt(dec(xdt,-3,8))=totxt(dec(xdt,-3,8))+1
         if (ier.ne.RELAX_OK) then
            call record(4,ier,orig,VF0,xl,xg,xdt)
         else
            metz=cf_metzler(S,rT,rBl,rBg)
            mz=merge(1,2,metz)
            n12(mz)=n12(mz)+1
            ! weights by unit inputs (T0_l,T0_g,TB_l,TB_g)
            call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,0.0_WP,0.0_WP,1.0_WP,0.0_WP,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg); W(1,1)=Tl1; W(2,1)=Tg1
            call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,0.0_WP,0.0_WP,0.0_WP,1.0_WP,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg); W(1,2)=Tl1; W(2,2)=Tg1
            call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,1.0_WP,0.0_WP,0.0_WP,0.0_WP,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg); W(1,3)=Tl1; W(2,3)=Tg1
            call cf_closed2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,0.0_WP,1.0_WP,0.0_WP,0.0_WP,dt,Tlm,Tgm,Tl1,Tg1,Ql,Qg); W(1,4)=Tl1; W(2,4)=Tg1
            if (minval(W).lt.-1.0e-12_WP) nWneg(mz)=nWneg(mz)+1
            minW(mz)=min(minW(mz),minval(W))
            call cf_beta2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,dt,beta)
            if (minval(beta).lt.0.0_WP) nBneg(mz)=nBneg(mz)+1
            if (maxval(beta).gt.1.0_WP) nBgt1(mz)=nBgt1(mz)+1
            if (maxval(beta).gt.1.0_WP+1.0e-12_WP) nBgt1e(mz)=nBgt1e(mz)+1
            minB(mz)=min(minB(mz),minval(beta)); maxB(mz)=max(maxB(mz),maxval(beta))
            ! monotonicity of beta_k in r_Bk
            do iu=1,4
               call cf_beta2(a,b,c,d,detS,S(1,1),rT,uu(iu)*rBl,rBg,dt,bu)
               v=beta(1)-bu(1)
               call cf_beta2(a,b,c,d,detS,S(1,1),rT,rBl,uu(iu)*rBg,dt,Tn)
               v=max(v,beta(2)-Tn(2))
               if (v.gt.1.0e-12_WP) then
                  nmv(mz,iu)=nmv(mz,iu)+1
               end if
               maxmv(mz,iu)=max(maxmv(mz,iu),v)
            end do
         end if
         ! ---- Step 3: M state at T in [300,350] K (p_g=p_l), half the draws at random ends of the range
         mode=u2()
         Tn(1)=temp5(mode); Tn(2)=temp5(mode)
         TBn(1)=temp5(mode); TBn(2)=temp5(mode)
         nl=1+min(5,floor(6.0_WP*u2())); ng=1+min(5,floor(6.0_WP*u2()))
         do f=1,6
            HFl(f)=10.0_WP**(-3.0_WP+5.0_WP*u2()); HFg(f)=10.0_WP**(-3.0_WP+5.0_WP*u2())
            Tol(f)=temp5(mode); Tog(f)=temp5(mode)
         end do
         call mkstate(VF0,pl,pl,Tn(1),Tn(2),Yv,Qn)
         VFn=VF0
         call cf_cell_coefs5(VFn,Qn,0.0_WP,ccn,KB,S,a,b,c,d,detS,ier,orig)
         if (ier.ne.RELAX_OK) then
            do m=1,3
               n3(m,3)=n3(m,3)+1; ner3(m,3,min(ier,9))=ner3(m,3,min(ier,9))+1
               call record(m,ier,orig,VF0,xl,xg,xdt)
            end do
            cycle
         end if
         Kt=1.0_WP/ccn%Cvl+1.0_WP/ccn%Cvg
         rT=xdt/(dt*Kt); rBl=xl*ccn%Cvl/dt; rBg=xg*ccn%Cvg/dt
         metz=cf_metzler(S,rT,rBl,rBg)
         mz=merge(1,2,metz)
         VFs=VFn; Qs=Qn
         call cf_cell_step_cl5(VFs,Qs,0.0_WP,rT,rBl,rBg,TBn(1),TBn(2),dt,rs,orig)
         if (rs%ierr.ne.RELAX_OK) then
            do m=1,3
               n3(m,mz)=n3(m,mz)+1; ner3(m,mz,min(rs%ierr,9))=ner3(m,mz,min(rs%ierr,9))+1
               call record(m,rs%ierr,orig,VF0,xl,xg,xdt)
            end do
            cycle
         end if
         call cf_beta2(a,b,c,d,detS,S(1,1),rT,rBl,rBg,dt,beta)
         blow=max(beta,0.0_WP)
         Cv=[ccn%Cvl,ccn%Cvg]; T0=[ccn%Tl,ccn%Tg]
         E0=Qn(3)+Qn(4)
         do m=1,3
            VFm=VFs; Qm=Qs
            dU=0.0_WP
            fac=1.0_WP
            if (m.ne.1) then
               ! received heat of the faces: NOCAP H=H^F, CAP H=H^F*min(1,beta_low*C/sum H^F), eq. cf_Hrec
               do k=1,2
                  Sk=merge(sum(HFl(1:nl)),sum(HFg(1:ng)),k.eq.1)
                  if (m.eq.3) fac(k)=min(1.0_WP,blow(k)*Cv(k)/Sk)
                  do f=1,merge(nl,ng,k.eq.1)
                     Hk=merge(HFl(f),HFg(f),k.eq.1)*fac(k)
                     v=merge(Tol(f),Tog(f),k.eq.1)-T0(k)
                     dU(k)=dU(k)+Hk*v
                     if (m.eq.3) then
                        capHtot=capHtot+merge(HFl(f),HFg(f),k.eq.1)*abs(v)
                        capH=capH+0.0_WP
                     end if
                  end do
               end do
               if (m.eq.3) then
                  do k=1,2
                     ncap(2)=ncap(2)+1
                     if (fac(k).lt.1.0_WP) ncap(1)=ncap(1)+1
                     Sk=merge(sum(HFl(1:nl)),sum(HFg(1:ng)),k.eq.1)
                     capCtot=capCtot+Sk; capC=capC+Sk*fac(k)
                     do f=1,merge(nl,ng,k.eq.1)
                        v=merge(Tol(f),Tog(f),k.eq.1)-T0(k)
                        capH=capH+merge(HFl(f),HFg(f),k.eq.1)*(1.0_WP-fac(k))*abs(v)
                     end do
                  end do
               end if
               Qm(3)=Qm(3)+dU(1); Qm(4)=Qm(4)+dU(2)
               call rl%relax_M(VFm,Qm,0.0_WP,ier)
               if (ier.ne.RELAX_OK) then
                  n3(m,mz)=n3(m,mz)+1; ner3(m,mz,min(ier,9))=ner3(m,mz,min(ier,9))+1
                  call record(m,ier,6,VF0,xl,xg,xdt)
                  cycle
               end if
               call rl%get_state(VFm,Qm,0.0_WP,st,ier)
               if (ier.ne.RELAX_OK) then
                  n3(m,mz)=n3(m,mz)+1; ner3(m,mz,min(ier,9))=ner3(m,mz,min(ier,9))+1
                  call record(m,ier,7,VF0,xl,xg,xdt)
                  cycle
               end if
               Tp=[st%Tl,st%Tg]
            else
               Tp=[rs%Tl,rs%Tg]
            end if
            n3(m,mz)=n3(m,mz)+1; ner3(m,mz,0)=ner3(m,mz,0)+1
            ex=0.0_WP
            do k=1,2
               ex=max(ex,300.0_WP-Tp(k),Tp(k)-350.0_WP)
            end do
            mex3(m,mz)=max(mex3(m,mz),ex)
            if (ex.gt.1.0e-3_WP) nex3(m,mz)=nex3(m,mz)+1
            Eend=Qm(3)+Qm(4)
            expct=rs%dUBl+rs%dUBg+dU(1)+dU(2)
            nrm=Cv(1)*abs(T0(1))+Cv(2)*abs(T0(2))
            eb=abs((Eend-E0)-expct)/nrm
            maxEn(m,mz)=max(maxEn(m,mz),eb)
         end do
      end do
      call report(ns)
   end subroutine v4b

   subroutine report(ns)
      integer, intent(in) :: ns
      character(len=5), parameter :: mn(3)=['BASE ','NOCAP','CAP  ']
      character(len=14), parameter :: zn(3)=['metzler true  ','metzler false ','no start coef.']
      integer :: m,mz,k,o
      real(WP) :: fh,fc
      print '(a,i0,a,i0,a,i0)','draws ',ns,'  in scope ',nin,'  out of scope (drawn T >= Tcrit, no start coefficients, or M-state T >= Tcrit) ',noos
      print '(/,a)','== R5b.1 weights of cf_closed2 on the V4(b) states at the restored M state (2x4 matrix by unit inputs) and beta_k of cf_beta2 (raw)'
      print '(a)','   cf_metzler    states   any weight<-1e-12   min weight     beta<0     min beta      beta>1   (>1+1e-12)   max beta'
      do mz=1,2
         print '(3x,a,i10,i14,es16.3,i11,es12.3,i10,i11,es14.6)',merge('true ','false',mz.eq.1),n12(mz),nWneg(mz),minW(mz),nBneg(mz),minB(mz),nBgt1(mz),nBgt1e(mz),maxB(mz)
      end do
      print '(/,a)','== R5b.2 monotonicity: beta_k(u*r_Bk) - beta_k(r_Bk) < -1e-12 counts (other rate fixed); count and max violation per u'
      print '(a)','   cf_metzler    u=0.0         u=0.1         u=0.5         u=0.9      (count, max violation)'
      do mz=1,2
         print '(3x,a,4(i8,es10.2))',merge('true ','false',mz.eq.1),(nmv(mz,k),maxmv(mz,k),k=1,4)
      end do
      print '(/,a)','== R5b.3 receiver bound: M state at T in [300,350] K (p_g=p_l; half the draws at the ends), n_k received faces 1..6, H^F=C_vk*10^U(-3,2); own faces r_Bk dt/C_vk of the draw'
      do m=1,3
         do mz=1,3
            if (sum(ner3(m,mz,0:9)).eq.0) cycle
            print '(3x,a,2x,a,a,i8,a,10i8)',mn(m),zn(mz),' states ',n3(m,mz),'  ierr 0..8,other: ',ner3(m,mz,0:9)
            print '(8x,a,i8,a,es10.3,a,es10.3)','T+ outside [300,350] by >1e-3 K: ',nex3(m,mz),'   max excess [K] ',mex3(m,mz),'   max energy error ',maxEn(m,mz)
         end do
      end do
      print '(a,f9.5,a,i0,a)','   CAP binding fraction (draw,phase pairs with min(1,beta_low*C/sum H^F)<1): ',real(ncap(1),WP)/real(max(ncap(2),1),WP),'  of ',ncap(2),' pairs'
      fh=capH/max(capHtot,1.0e-300_WP)
      fc=1.0_WP-capC/max(capCtot,1.0e-300_WP)
      print '(a,es10.3)','   CAP held-back heat fraction (sum of (H^F-H) abs(dT) over sum of H^F abs(dT)): ',fh
      print '(a,es10.3)','   CAP held-back conductance fraction: ',fc
      print '(/,a)','== R5b.4 origin of ierr/=0 (rows: origin; columns: ierr code 1..8, other): 1 start relax_M, 2 cell_coefs, 3 end relax_M, 4 admissible, 5 get_state, 6 receiver relax_M, 7 receiver get_state'
      do m=4,1,-1
         if (sum(ho(m,:,:)).eq.0) cycle
         if (m.eq.4) then
            print '(3x,a)','steps 1-2 (V4(b) states)'
         else
            print '(3x,a,a)','step 3 ',mn(m)
         end if
         do o=1,7
            if (sum(ho(m,o,:)).eq.0) cycle
            print '(8x,a,i2,a,9i8)','origin ',o,'  codes 1..8,other: ',ho(m,o,1:9)
         end do
         print '(8x,a,7i7)','ierr=5 by VF bin [1e-12,1e-9),[1e-9,1e-6),[1e-6,1e-3),[1e-3,.5),[.5,1-1e-3),[1-1e-3,1-1e-6),[1-1e-6,1-1e-12]: ',h5vf(m,:)
         print '(8x,a,7i7)','ierr=5 by r_Bl dt/C_vl decade -2..4: ',h5xl(m,:)
         print '(8x,a,7i7)','ierr=5 by r_Bg dt/C_vg decade -2..4: ',h5xg(m,:)
         print '(8x,a,12i6)','ierr=5 by dt/tau_T^V decade -3..8: ',h5xt(m,:)
      end do
      print '(a,7i8)','   all in-scope draws by VF bin: ',totvf
      print '(a,7i8)','   all in-scope draws by r_Bl dt/C_vl decade -2..4: ',totxl
      print '(a,7i8)','   all in-scope draws by r_Bg dt/C_vg decade -2..4: ',totxg
      print '(a,12i7)','   all in-scope draws by dt/tau_T^V decade -3..8: ',totxt
   end subroutine report

end program test_cf_eos5
