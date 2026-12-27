!> R2b (EOS part) and R2d: CF with the closed form (cf_cell_step_cl) on V1(a), V3, V4(a),(b) with the draws of test_cf_eos; ierr/=0 states of V4(b)
!> and the V3 cases with cf_metzler false rerun with N_sub sub-steps and with the volume change not applied (CF-nov). Usage: test_cf_eos2 [fault] [quick]
program test_cf_eos2
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use thermorelax_class,              only: RELAX_OK
   use relax_igmix_sg_class,           only: Prelax,PTrelax
   use cf_tools,                       only: cf_fault,cf_uscale,cf_closed
   use cf_eos,                         only: liq,gas,rl,cf_setup,unif,mkstate,cell_coefs,cf_cell_step,m5_cell_step,cf_cell_step_cl,cellc,cfres,Tcrit
   implicit none
   integer, parameter :: MAXF=30000
   character(len=16) :: arg
   logical :: quick
   ! States of V4(b) with ierr/=0 for the closed form: VF,p_l,p_g,T_l,T_g,Y_v,r_T,r_Bl,r_Bg,T^B_l,T^B_g
   real(WP) :: sf(11,MAXF)
   integer  :: nsf
   ! V3 cases with cf_metzler false: a index, x_g, y, reference T_l,T_g
   real(WP) :: v3m(8,64)
   integer  :: nv3m

   cf_fault=0; quick=.false.; nsf=0; nv3m=0
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   if (command_argument_count().ge.2) quick=.true.
   call cf_setup()
   print '(a,i0)','##### R2b/R2d EOS (closed form), planted fault index ',cf_fault
   call burn_v0()
   call v1a()
   call v3()
   call v4run('a',20000)
   call v4run('b',merge(24000,240000,quick))
   call r2d()

contains

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   real(WP) function class_Tl(VF,Q)
      real(WP), intent(in) :: VF,Q(8)
      type(phasic_state) :: st
      integer :: ie
      call rl%get_state(VF,Q,0.0_WP,st,ie)
      class_Tl=st%Tl
   end function class_Tl

   !> Consumes the random numbers of V0 of test_cf_eos (same draws, no output) so that V4 sees the draws of round 1
   subroutine burn_v0()
      integer, parameter :: NA=20000,NB=2000
      real(WP) :: VF,pl,pg,Tl,Tg,Yv,Q(8),r
      type(cellc) :: cc
      integer :: n,ier
      do n=1,NA+2*NB
         if (n.le.NA) then
            VF=unif(0.05_WP,0.95_WP)
         else if (n.le.NA+NB) then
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

   !> V1(a): closed-form CF with r_B=0, I={M}, F={T} against the class apply, T6 state
   subroutine v1a()
      real(WP), parameter :: x(5)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP,1.0e8_WP]
      real(WP), parameter :: VF0=0.5_WP,p0=1.0e5_WP,Tl0=300.0_WP,Tg0=350.0_WP,Yv=0.02_WP
      real(WP) :: Q0(8),Q(8),Qc(8),VF,VFc,rT,Kt,dev,dmax,devlow
      type(cellc) :: cc
      type(cfres) :: res
      integer :: i,k,ier
      devlow=0.0_WP
      call mkstate(VF0,p0,p0,Tl0,Tg0,Yv,Q0)
      call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
      Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
      print '(/,a)','== V1(a) closed-form CF: isolated cell VF=0.5, p=1e5 Pa, T_l=300 K, T_g=350 K, Y_v=0.02, r_B=0, I={M}, F={T}: CF step vs class apply (R_M=huge, R_T=r_T, R_C=0), dt=1'
      print '(a)','   dt/tau_T^V   max rel. state difference (VF,Q1..Q4)   ierr CF   ierr class'
      dmax=0.0_WP
      do i=1,5
         rT=x(i)/Kt
         Q=Q0; VF=VF0
         call cf_cell_step_cl(VF,Q,0.0_WP,rT,0.0_WP,0.0_WP,Tl0,Tg0,1.0_WP,res)
         Qc=Q0; VFc=VF0
         rl%R_T=rT; rl%model=PTrelax
         call rl%apply(1.0_WP,VFc,Qc,0.0_WP,ier)
         rl%R_T=0.0_WP; rl%model=Prelax
         dev=abs(VF-VFc)/abs(VFc)
         do k=1,4
            dev=max(dev,abs(Q(k)-Qc(k))/abs(Qc(k)))
         end do
         dmax=max(dmax,dev)
         if (i.le.3) devlow=max(devlow,dev)
         print '(es12.1,es30.3,i10,i12)',x(i),dev,res%ierr,ier
      end do
      print '(a,es10.3,a,l1)','   max over the five: ',dmax,'   VERDICT V1a closed (<1e-12) pass=',dmax.lt.1.0e-12_WP
      print '(a,es10.3)','KEY V1a max rel diff ',dmax
      print '(a,es10.3)','KEY V1a max rel diff, dt/tau<=1e2 ',devlow
   end subroutine v1a

   !> Explicit-substep reference of the non-frozen system with M held (as test_cf_eos)
   subroutine ref_run(VF,Q,rT,rBl,rBg,TBl,TBg,dt,nsub,Tl,Tg,ok)
      real(WP), intent(in)  :: VF,Q(8),rT,rBl,rBg,TBl,TBg,dt
      integer,  intent(in)  :: nsub
      real(WP), intent(out) :: Tl,Tg
      logical,  intent(out) :: ok
      real(WP) :: Qr(8),VFr,h,qBl,qBg,qT
      type(phasic_state) :: st
      integer :: s,ier
      Qr=Q; VFr=VF; h=dt/real(nsub,WP); ok=.true.
      do s=1,nsub
         call rl%get_state(VFr,Qr,0.0_WP,st,ier)
         qBl=rBl*h*(TBl-st%Tl); qBg=rBg*h*(TBg-st%Tg); qT=rT*h*(st%Tl-st%Tg)
         Qr(3)=Qr(3)+qBl-qT
         Qr(4)=Qr(4)+qBg+qT
         call rl%relax_M(VFr,Qr,0.0_WP,ier)
         if (ier.ne.RELAX_OK) then
            ok=.false.
            exit
         end if
      end do
      call rl%get_state(VFr,Qr,0.0_WP,st,ier)
      Tl=st%Tl; Tg=st%Tg
   end subroutine ref_run

   !> V3: closed-form CF, old class-scaling CF and old uniform-scaling CF against the explicit-substep reference
   subroutine v3()
      real(WP), parameter :: af(5)=[1.0e-1_WP,1.0e-2_WP,1.0e-3_WP,1.0e-4_WP,1.0e-5_WP]
      real(WP), parameter :: xg(4)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP],yT(3)=[1.0e-2_WP,1.0_WP,1.0e4_WP]
      real(WP), parameter :: p0=1.0e5_WP,T0=300.0_WP,Yv=0.02_WP,TBl=300.0_WP,TBg=350.0_WP,dt=1.0_WP
      real(WP) :: Q0(8),Q(8),VF0,VF,rT,rBl,rBg,Kt,Tl4,Tg4,Tl5,Tg5,Tlo,Thi,exC,maxdC,maxexC,maxref,maxEC,maxdp,devo,dev
      type(cellc) :: cc
      type(cfres) :: rc,ro,ru
      integer :: ia,ig,iy,ier,nmetf,ncase,nbadC,nbadO,nbadU
      logical :: ok4,ok5
      nmetf=0; ncase=0; nbadC=0; nbadO=0; nbadU=0; maxdC=0.0_WP; maxexC=0.0_WP; maxref=0.0_WP; maxEC=0.0_WP; maxdp=0.0_WP
      print '(/,a)','== V3 closed-form CF: p=1e5 Pa, T_l=T_g=300 K, Y_v=0.02, T^B_l=300 K, T^B_g=350 K, r_Bl*dt/C_vl=1e-2, dt=1; ref = explicit substeps with M held, ref(1e5); dref=ref(1e4)-ref(1e5)'
      print '(a)','   a_gas  x_g   y     | ref T_l  ref T_g  dref T_l  dref T_g | closed: dT_l     dT_g       ex      metz ierr | old class: ierr  max|dev| | old uniform: ierr  max|dev| (dev from ref(1e5) [K])'
      do ia=1,5
         do ig=1,4
            do iy=1,3
               VF0=1.0_WP-af(ia)
               call mkstate(VF0,p0,p0,T0,T0,Yv,Q0)
               call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
               Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
               rT=yT(iy)/(dt*Kt); rBl=1.0e-2_WP*cc%Cvl/dt; rBg=xg(ig)*cc%Cvg/dt
               VF=VF0; Q=Q0
               call cf_cell_step_cl(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rc)
               VF=VF0; Q=Q0; cf_uscale=.false.
               call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,ro)
               VF=VF0; Q=Q0; cf_uscale=.true.
               call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,ru)
               cf_uscale=.false.
               call ref_run(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,10000,Tl4,Tg4,ok4)
               call ref_run(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,100000,Tl5,Tg5,ok5)
               Tlo=min(T0,TBl,TBg); Thi=max(T0,TBl,TBg)
               exC=max(0.0_WP,Tlo-rc%Tl,rc%Tl-Thi,Tlo-rc%Tg,rc%Tg-Thi)
               ncase=ncase+1
               if (.not.rc%metz) then
                  nmetf=nmetf+1
                  nv3m=nv3m+1
                  v3m(:,nv3m)=[real(ia,WP),xg(ig),yT(iy),Tl5,Tg5,rT,rBl,rBg]
               end if
               if (rc%ierr.ne.0) nbadC=nbadC+1
               if (ro%ierr.ne.0) nbadO=nbadO+1
               if (ru%ierr.ne.0) nbadU=nbadU+1
               dev=max(abs(rc%Tl-Tl5),abs(rc%Tg-Tg5))
               devo=max(abs(ro%Tl-Tl5),abs(ro%Tg-Tg5))
               if (rc%ierr.eq.0) then
                  maxdC=max(maxdC,dev); maxexC=max(maxexC,exC); maxEC=max(maxEC,rc%Eerr); maxdp=max(maxdp,rc%dp)
               end if
               maxref=max(maxref,abs(Tl4-Tl5),abs(Tg4-Tg5))
               print '(es7.0,es7.0,es7.0,a,2f9.3,2es10.2,a,2es11.3,es9.1,l3,i4,a,i4,es10.2,a,i4,es10.2)',af(ia),xg(ig),yT(iy),' |',Tl5,Tg5,Tl4-Tl5,Tg4-Tg5,' |', &
               &   rc%Tl-Tl5,rc%Tg-Tg5,exC,rc%metz,rc%ierr,' |',ro%ierr,merge(devo,0.0_WP,ro%ierr.eq.0),' |',ru%ierr,merge(max(abs(ru%Tl-Tl5),abs(ru%Tg-Tg5)),0.0_WP,ru%ierr.eq.0)
               if (ro%ierr.ne.0) print '(a,i0,a,i0,a,es10.2,a,es10.2,a,es10.2)','      ^ old class-scaling failure ierr=',ro%ierr,' -> closed ierr=',rc%ierr,'  dev from ref [K] ',dev,'  energy err ',rc%Eerr,'  |pl-pg|/p ',rc%dp
            end do
         end do
      end do
      print '(a,i0,a,i0,a,i0,a,i0,a,i0)','   cases ',ncase,'   cf_metzler false in ',nmetf,'   ierr/=0: closed ',nbadC,' old class ',nbadO,' old uniform ',nbadU
      print '(a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,es10.3)','   closed: max|CF-ref| ',maxdC,' K   max excess over [300,350] K ',maxexC,'   max energy error ',maxEC,'   max |p_l-p_g|/p ',maxdp,'   max|ref(1e4)-ref(1e5)| ',maxref
      print '(a,es10.3,a,i0)','KEY V3 closed max dev ',maxdC,' ierr ',nbadC
   end subroutine v3

   !> Fixed-volume temperature changes of the restored state (heats C_v dT, no M restore): cf_closed with a=1/C_vl, d=1/C_vg
   subroutine fv_dT(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,dTl,dTg,ok)
      real(WP), intent(in)  :: VF0,Q0(8),rT,rBl,rBg,TBl,TBg,dt
      real(WP), intent(out) :: dTl,dTg
      logical,  intent(out) :: ok
      real(WP) :: VF,Q(8),Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg
      type(cellc) :: cc
      integer :: ier
      VF=VF0; Q=Q0; ok=.false.
      call rl%relax_M(VF,Q,0.0_WP,ier)
      if (ier.ne.RELAX_OK) return
      call cell_coefs(VF,Q,0.0_WP,cc,ier)
      if (ier.ne.RELAX_OK) return
      call cf_closed(1.0_WP/cc%Cvl,0.0_WP,0.0_WP,1.0_WP/cc%Cvg,1.0_WP/(cc%Cvl*cc%Cvg),rT,rBl,rBg,TBl,TBg,cc%Tl,cc%Tg,dt,Tl1,Tg1,Tlm,Tgm,dUT,dUBl,dUBg)
      dTl=Tl1-cc%Tl; dTg=Tg1-cc%Tg
      ok=.true.
   end subroutine fv_dT

   !> V4: random faces on the V1(a) state (a) and on random states (b), same draws as test_cf_eos; closed, old class, old uniform and M5 on each draw
   subroutine v4run(tag,ns)
      character(len=1), intent(in) :: tag
      integer,          intent(in) :: ns
      real(WP) :: VF,VF0,pl,pg,Tl,Tg,Yv,Q0(8),Q(8),Kt,rT,rBl,rBg,TBl,TBg,xdt,xl,xg,ex,Tlo,Thi
      real(WP), parameter :: dt=1.0_WP
      type(cellc) :: cc
      type(cfres) :: rs(4),rnv
      real(WP) :: VFe(4),maxE(4),maxex(4),dmax(3),dmild,dTfl,dTfg,rnvmax
      real(WP) :: hl,hg,Rcl,Rcg,rmaxl,rmaxg,rminl,rming,dmaxfv(2),dmaxnv(2)
      integer :: n,ier,m,nerr(4,0:21),noos,nin,nex(4),nboth,nmild,nmet,nmetT,nfl,nnv
      logical :: okf
      nerr=0; noos=0; nin=0; nex=0; maxE=0.0_WP; maxex=0.0_WP; dmax=0.0_WP; dmild=0.0_WP; nboth=0; nmild=0; nmet=0; nmetT=0
      rmaxl=0.0_WP; rmaxg=0.0_WP; rminl=1.0e30_WP; rming=1.0e30_WP; dmaxfv=0.0_WP; dmaxnv=0.0_WP; nfl=0; nnv=0; rnvmax=0.0_WP
      do n=1,ns
         if (tag.eq.'a') then
            VF0=0.5_WP; pl=1.0e5_WP; pg=1.0e5_WP; Tl=300.0_WP; Tg=350.0_WP; Yv=0.02_WP; xdt=lunif(-2.0_WP,8.0_WP)
         else
            VF0=unif(0.05_WP,0.95_WP)
            pl=lunif(log10(3.0e4_WP),log10(3.0e6_WP)); pg=lunif(log10(3.0e4_WP),log10(3.0e6_WP))
            Tl=unif(280.0_WP,400.0_WP); Tg=unif(280.0_WP,700.0_WP); Yv=unif(0.0_WP,0.2_WP); xdt=lunif(-3.0_WP,8.0_WP)
         end if
         xl=lunif(-2.0_WP,4.0_WP); xg=lunif(-2.0_WP,4.0_WP); TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
         if (tag.eq.'a') then
            xl=lunif(-2.0_WP,4.0_WP); xg=lunif(-2.0_WP,4.0_WP)
         end if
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
         rT=xdt/(dt*Kt)
         rBl=xl*cc%Cvl/dt; rBg=xg*cc%Cvg/dt
         Q=Q0; VF=VF0
         call cf_cell_step_cl(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(1)); VFe(1)=VF
         Q=Q0; VF=VF0; cf_uscale=.false.
         call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(2)); VFe(2)=VF
         Q=Q0; VF=VF0; cf_uscale=.true.
         call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(3)); VFe(3)=VF
         cf_uscale=.false.
         Q=Q0; VF=VF0
         call m5_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(4)); VFe(4)=VF
         if (rs(1)%ierr.eq.0.and.max(rs(1)%Tl0,rs(1)%Tg0).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         nin=nin+1
         do m=1,4
            nerr(m,min(rs(m)%ierr,21))=nerr(m,min(rs(m)%ierr,21))+1
            if (rs(m)%ierr.ne.0) cycle
            Tlo=min(rs(m)%Tl0,rs(m)%Tg0,TBl,TBg); Thi=max(rs(m)%Tl0,rs(m)%Tg0,TBl,TBg)
            ex=max(0.0_WP,Tlo-rs(m)%Tl,rs(m)%Tl-Thi,Tlo-rs(m)%Tg,rs(m)%Tg-Thi)
            maxE(m)=max(maxE(m),rs(m)%Eerr); maxex(m)=max(maxex(m),ex)
            if (ex.gt.1.0e-3_WP) nex(m)=nex(m)+1
         end do
         if (rs(1)%ierr.eq.0) then
            nmet=nmet+1
            if (rs(1)%metz) nmetT=nmetT+1
         end if
         ! Closed form against the old methods where both are healthy; mild states (x_l,x_g<=1e2, dt/tau<=1e4) separately
         if (rs(1)%ierr.eq.0.and.rs(3)%ierr.eq.0) then
            nboth=nboth+1
            dmax(1)=max(dmax(1),abs(rs(1)%Tl-rs(3)%Tl)); dmax(2)=max(dmax(2),abs(rs(1)%Tg-rs(3)%Tg)); dmax(3)=max(dmax(3),abs(VFe(1)-VFe(3)))
         end if
         if (rs(1)%ierr.eq.0.and.rs(2)%ierr.eq.0.and.xl.le.1.0e2_WP.and.xg.le.1.0e2_WP.and.xdt.le.1.0e4_WP) then
            nmild=nmild+1
            dmild=max(dmild,abs(rs(1)%Tl-rs(2)%Tl),abs(rs(1)%Tg-rs(2)%Tg))
         end if
         if (rs(1)%ierr.ne.0.and.tag.eq.'b'.and.nsf.lt.MAXF) then
            nsf=nsf+1
            sf(:,nsf)=[VF0,pl,pg,Tl,Tg,Yv,rT,rBl,rBg,TBl,TBg]
         end if
         if (tag.eq.'b'.and.rs(1)%ierr.eq.0) then
            ! CF-nov and the fixed-volume temperature changes of the healthy states
            Q=Q0; VF=VF0
            call cf_cell_step_cl(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rnv,novol=.true.)
            call fv_dT(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,dTfl,dTfg,okf)
            if (okf) then
               nfl=nfl+1
               dmaxfv(1)=max(dmaxfv(1),abs(dTfl-(rs(1)%Tl-rs(1)%Tl0))); dmaxfv(2)=max(dmaxfv(2),abs(dTfg-(rs(1)%Tg-rs(1)%Tg0)))
               ! ratio fixed-V change / CF change where the CF change exceeds 1e-3 K
               if (abs(rs(1)%Tl-rs(1)%Tl0).gt.1.0e-3_WP) rmaxl=max(rmaxl,dTfl/(rs(1)%Tl-rs(1)%Tl0))
               if (abs(rs(1)%Tg-rs(1)%Tg0).gt.1.0e-3_WP) rmaxg=max(rmaxg,dTfg/(rs(1)%Tg-rs(1)%Tg0))
               if (rnv%ierr.eq.0) then
                  nnv=nnv+1
                  dmaxnv(1)=max(dmaxnv(1),abs(dTfl-(rnv%Tl-rnv%Tl0))); dmaxnv(2)=max(dmaxnv(2),abs(dTfg-(rnv%Tg-rnv%Tg0)))
               end if
            end if
            ! (T_k(end)-T_k0)*C_vk / heat received by phase k, CF closed: range over the healthy states
            hl=rs(1)%dUBl-rs(1)%dUT; hg=rs(1)%dUBg+rs(1)%dUT
            if (abs(hl).gt.1.0e-6_WP*cc%Cvl) then
               Rcl=(rs(1)%Tl-rs(1)%Tl0)*cc%Cvl/hl; rminl=min(rminl,Rcl); rnvmax=max(rnvmax,Rcl)
            end if
            if (abs(hg).gt.1.0e-6_WP*cc%Cvg) then
               Rcg=(rs(1)%Tg-rs(1)%Tg0)*cc%Cvg/hg; rming=min(rming,Rcg)
            end if
         end if
      end do
      if (tag.eq.'a') then
         print '(/,a,i0,a)','== V4(a) T6 state with random faces: r_Bk*dt/C_vk 10^U(-2,4), T^B_k U(280,400), dt/tau_T^V 10^U(-2,8); ',ns,' draws (draws of round 1)'
      else
         print '(/,a,i0,a)','== V4(b) random states (VF U(0.05,0.95), p_l,p_g log-uniform 3e4..3e6, T_l U(280,400), T_g U(280,700), Y_v U(0,0.2), dt/tau 10^U(-3,8)) with random faces; ',ns,' draws (draws of round 1)'
      end if
      print '(a,i0,a,i0)','   out of scope or no start coefficients: ',noos,'   in scope: ',nin
      print '(a,9i8,a,i0)','   ierr counts closed       codes 0..8: ',nerr(1,0:8),'   other ',sum(nerr(1,9:21))
      print '(a,9i8,a,i0)','   ierr counts old class    codes 0..8: ',nerr(2,0:8),'   other ',sum(nerr(2,9:21))
      print '(a,9i8,a,i0)','   ierr counts old uniform  codes 0..8: ',nerr(3,0:8),'   other ',sum(nerr(3,9:21))
      print '(a,9i8,a,i0)','   ierr counts M5           codes 0..8: ',nerr(4,0:8),'   other ',sum(nerr(4,9:21))
      print '(a,4es10.3)','   max relative energy error (closed, old class, old uniform, M5): ',maxE
      print '(a,4i8,a,4es10.3)','   range excess > 1e-3 K counts (closed, old class, old uniform, M5): ',nex,'   max excess ',maxex
      print '(a,f9.5)','   fraction with cf_metzler true (closed, ierr=0): ',real(nmetT,WP)/real(max(nmet,1),WP)
      print '(a,i0,a,3es10.3)','   closed vs old uniform on ',nboth,' states healthy in both: max |dT_l|,|dT_g| [K],|dVF|: ',dmax
      print '(a,i0,a,es10.3,a)','   closed vs old class on ',nmild,' mild states (x_l,x_g<=1e2, dt/tau<=1e4): max |dT_l|,|dT_g| ',dmild,' K'
      if (tag.eq.'b') then
         print '(a,i0,a,2es10.3)','   |dT_k(fixed V) - dT_k(CF closed)| on ',nfl,' healthy states [K] (l,g): ',dmaxfv
         print '(a,i0,a,2es10.3)','   |dT_k(fixed V) - dT_k(CF-nov)| on ',nnv,' healthy states where CF-nov is healthy [K] (l,g): ',dmaxnv
         print '(a,2es10.3,a)','   max dT_k(fixed V)/dT_k(CF closed) where |dT_k(CF)|>1e-3 K (l,g): ',rmaxl,rmaxg,'   (gamma_l=1.052, gamma_g<=1.5)'
         print '(a,2es10.3,a,2es10.3)','   dT_k(CF)*C_vk/(heat received by phase k, closed): min (l,g) ',rminl,rming,'   max liquid ',rnvmax
         print '(a,i0)','   states with ierr/=0 for the closed form stored for R2d: ',nsf
         print '(a,es10.3,a,i0)','KEY V4b closed energy ',maxE(1),' ierr/=0 ',sum(nerr(1,1:21))
      else
         print '(a,es10.3,a,i0)','KEY V4a closed energy ',maxE(1),' ierr/=0 ',sum(nerr(1,1:21))
         print '(a,es10.3)','KEY V4a closed-vs-class mild ',dmild
      end if
   end subroutine v4run

   !> One variant (N_sub, novol) on the stored V4(b) states with ierr/=0 for the closed form
   subroutine variant(nsub,novol,label)
      integer,          intent(in) :: nsub
      logical,          intent(in) :: novol
      character(len=*), intent(in) :: label
      real(WP) :: VF,Q0(8),Q(8),VF0,pl,pg,Tl,Tg,Yv,rT,rBl,rBg,TBl,TBg,Tlo,Thi,ex,maxex,maxE,maxdp
      type(cfres) :: rc
      integer :: i,nbad
      nbad=0; maxex=0.0_WP; maxE=0.0_WP; maxdp=0.0_WP
      do i=1,nsf
         VF0=sf(1,i); pl=sf(2,i); pg=sf(3,i); Tl=sf(4,i); Tg=sf(5,i); Yv=sf(6,i); rT=sf(7,i); rBl=sf(8,i); rBg=sf(9,i); TBl=sf(10,i); TBg=sf(11,i)
         call mkstate(VF0,pl,pg,Tl,Tg,Yv,Q0)
         Q=Q0; VF=VF0
         call cf_cell_step_cl(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,1.0_WP,rc,nsub=nsub,novol=novol)
         if (rc%ierr.ne.0) then
            nbad=nbad+1
            cycle
         end if
         Tlo=min(rc%Tl0,rc%Tg0,TBl,TBg); Thi=max(rc%Tl0,rc%Tg0,TBl,TBg)
         ex=max(0.0_WP,Tlo-rc%Tl,rc%Tl-Thi,Tlo-rc%Tg,rc%Tg-Thi)
         maxex=max(maxex,ex); maxE=max(maxE,rc%Eerr); maxdp=max(maxdp,rc%dp)
      end do
      print '(3x,a,i0,a,i0,a,es10.3,a,es10.3,a,es10.3)',label,nbad,' of ',nsf,' still ierr/=0   max excess [K] ',maxex,'   max energy error ',maxE,'   max |p_l-p_g|/p ',maxdp
   end subroutine variant

   !> Same variants on the V3 cases with cf_metzler false, against the reference
   subroutine variant_v3(nsub,novol,label)
      integer,          intent(in) :: nsub
      logical,          intent(in) :: novol
      character(len=*), intent(in) :: label
      real(WP), parameter :: af(5)=[1.0e-1_WP,1.0e-2_WP,1.0e-3_WP,1.0e-4_WP,1.0e-5_WP]
      real(WP), parameter :: p0=1.0e5_WP,T0=300.0_WP,Yv=0.02_WP,TBl=300.0_WP,TBg=350.0_WP
      real(WP) :: VF0,VF,Q0(8),Q(8),maxdev,maxex,maxE,maxdp,Tlo,Thi,ex
      type(cfres) :: rc
      integer :: i,nbad
      nbad=0; maxdev=0.0_WP; maxex=0.0_WP; maxE=0.0_WP; maxdp=0.0_WP
      do i=1,nv3m
         VF0=1.0_WP-af(nint(v3m(1,i)))
         call mkstate(VF0,p0,p0,T0,T0,Yv,Q0)
         Q=Q0; VF=VF0
         call cf_cell_step_cl(VF,Q,0.0_WP,v3m(6,i),v3m(7,i),v3m(8,i),TBl,TBg,1.0_WP,rc,nsub=nsub,novol=novol)
         if (rc%ierr.ne.0) then
            nbad=nbad+1
            cycle
         end if
         Tlo=min(T0,TBl,TBg); Thi=max(T0,TBl,TBg)
         ex=max(0.0_WP,Tlo-rc%Tl,rc%Tl-Thi,Tlo-rc%Tg,rc%Tg-Thi)
         maxdev=max(maxdev,abs(rc%Tl-v3m(4,i)),abs(rc%Tg-v3m(5,i))); maxex=max(maxex,ex); maxE=max(maxE,rc%Eerr); maxdp=max(maxdp,rc%dp)
      end do
      print '(3x,a,i0,a,i0,a,es10.3,a,es10.3,a,es10.3,a,es10.3)',label,nbad,' of ',nv3m,' ierr/=0   max|dev from ref| [K] ',maxdev,'   max excess [K] ',maxex,'   max energy error ',maxE,'   max |p_l-p_g|/p ',maxdp
   end subroutine variant_v3

   !> R2d
   subroutine r2d()
      integer, parameter :: nl(6)=[1,2,4,8,16,32]
      character(len=40) :: lab
      integer :: i
      print '(/,a,i0,a)','== R2d: the ',nsf,' states of V4(b) with ierr/=0 for the closed form (N_sub=1); variants, same inputs'
      do i=1,6
         write(lab,'(a,i0,a)') '(a) CF N_sub=',nl(i),':        '
         call variant(nl(i),.false.,trim(lab))
      end do
      call variant(1,.true.,'(b) CF-nov N_sub=1:        ')
      call variant(1,.true.,'(c) CF-nov N_sub=1:        ')
      call variant(4,.true.,'(c) CF-nov N_sub=4:        ')
      print '(/,a,i0,a)','== R2d on the ',nv3m,' V3 cases with cf_metzler false (deviation from the explicit-substep reference ref(1e5))'
      do i=1,6
         write(lab,'(a,i0,a)') '(a) CF N_sub=',nl(i),':        '
         call variant_v3(nl(i),.false.,trim(lab))
      end do
      call variant_v3(1,.true.,'(b) CF-nov N_sub=1:        ')
      call variant_v3(4,.true.,'(c) CF-nov N_sub=4:        ')
   end subroutine r2d

end program test_cf_eos2
