!> R3b (EOS part): CF with the unified closed form and the net-heat update (cf_cell_step_cl3) on V1(a), V3, V4(a),(b) with the draws of test_cf_eos,
!> and the d2 sign on the V0 states with the V4(a) random rates. Round-2 closed form (cf_cell_step_cl), old class scaling (cf_cell_step) and M5 on the same draws.
!> Usage: test_cf_eos3 [fault] [quick]
program test_cf_eos3
   use precision,                      only: WP
   use relax_igmix_max_ent_inst_class, only: phasic_state
   use thermorelax_class,              only: RELAX_OK
   use relax_igmix_sg_class,           only: Prelax,PTrelax
   use cf_tools,                       only: cf_fault,cf_uscale
   use cf_eos,                         only: liq,gas,rl,cf_setup,unif,mkstate,cell_coefs,cf_cell_step,m5_cell_step,cf_cell_step_cl,cf_cell_step_cl3,cellc,cfres,Tcrit
   implicit none
   integer, parameter :: MAXV0=30000
   character(len=16) :: arg
   logical :: quick
   ! States of V0 (round 1 draws) in scope: VF,p_l,p_g,T_l,T_g,Y_v
   real(WP) :: s0(6,MAXV0)
   integer  :: ns0

   cf_fault=0; quick=.false.; ns0=0
   if (command_argument_count().ge.1) then
      call get_command_argument(1,arg)
      read(arg,*) cf_fault
   end if
   if (command_argument_count().ge.2) quick=.true.
   call cf_setup()
   print '(a,i0)','##### R3b EOS (unified closed form, net-heat update), planted fault index ',cf_fault
   call burn_v0()
   call v1a()
   call v3()
   call v4run('a',20000)
   call v4run('b',merge(24000,240000,quick))
   call v0d2()

contains

   real(WP) function lunif(a,b)
      real(WP), intent(in) :: a,b
      lunif=10.0_WP**unif(a,b)
   end function lunif

   !> Consumes the random numbers of V0 of test_cf_eos (same draws) so that V4 sees the draws of round 1; keeps the states in scope
   subroutine burn_v0()
      integer, parameter :: NA=20000,NB=2000
      real(WP) :: VF,VFs,pl,pg,Tl,Tg,Yv,Q(8),r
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
         VFs=VF
         call rl%apply(1.0_WP,VF,Q,0.0_WP,ier)
         if (ier.ne.RELAX_OK) cycle
         call cell_coefs(VF,Q,0.0_WP,cc,ier)
         if (ier.ne.RELAX_OK) cycle
         if (max(cc%Tl,cc%Tg).ge.Tcrit) cycle
         r=unif(0.5_WP,1.5_WP)
         if (ns0.lt.MAXV0) then
            ns0=ns0+1
            s0(:,ns0)=[VFs,pl,pg,Tl,Tg,Yv]
         end if
      end do
   end subroutine burn_v0

   !> V1(a): CF with r_B=0, I={M}, F={T} against the class apply, T6 state
   subroutine v1a()
      real(WP), parameter :: x(5)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP,1.0e8_WP]
      real(WP), parameter :: VF0=0.5_WP,p0=1.0e5_WP,Tl0=300.0_WP,Tg0=350.0_WP,Yv=0.02_WP
      real(WP) :: Q0(8),Q(8),Qc(8),VF,VFc,rT,Kt,dev,dmax,d2
      type(cellc) :: cc
      type(cfres) :: res
      integer :: i,k,ier
      call mkstate(VF0,p0,p0,Tl0,Tg0,Yv,Q0)
      call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
      Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
      print '(/,a)','== V1(a) unified CF: isolated cell VF=0.5, p=1e5 Pa, T_l=300 K, T_g=350 K, Y_v=0.02, r_B=0, I={M}, F={T}: CF step vs class apply (R_M=huge, R_T=r_T, R_C=0), dt=1'
      print '(a)','   dt/tau_T^V   max rel. state difference (VF,Q1..Q4)   ierr CF   ierr class      d2'
      dmax=0.0_WP
      do i=1,5
         rT=x(i)/Kt
         Q=Q0; VF=VF0
         call cf_cell_step_cl3(VF,Q,0.0_WP,rT,0.0_WP,0.0_WP,Tl0,Tg0,1.0_WP,res,d2)
         Qc=Q0; VFc=VF0
         rl%R_T=rT; rl%model=PTrelax
         call rl%apply(1.0_WP,VFc,Qc,0.0_WP,ier)
         rl%R_T=0.0_WP; rl%model=Prelax
         dev=abs(VF-VFc)/abs(VFc)
         do k=1,4
            dev=max(dev,abs(Q(k)-Qc(k))/abs(Qc(k)))
         end do
         dmax=max(dmax,dev)
         print '(es12.1,es30.3,i10,i12,es12.2)',x(i),dev,res%ierr,ier,d2
      end do
      print '(a,es10.3,a,l1)','   max over the five: ',dmax,'   VERDICT V1a unified (<1e-12) pass=',dmax.lt.1.0e-12_WP
      print '(a,es10.3)','KEY V1a max rel diff ',dmax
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

   !> V3: unified CF, round-2 closed form and old class-scaling CF against the explicit-substep reference ref(1e5)
   subroutine v3()
      real(WP), parameter :: af(5)=[1.0e-1_WP,1.0e-2_WP,1.0e-3_WP,1.0e-4_WP,1.0e-5_WP]
      real(WP), parameter :: xg(4)=[1.0e-2_WP,1.0_WP,1.0e2_WP,1.0e4_WP],yT(3)=[1.0e-2_WP,1.0_WP,1.0e4_WP]
      real(WP), parameter :: p0=1.0e5_WP,T0=300.0_WP,Yv=0.02_WP,TBl=300.0_WP,TBg=350.0_WP,dt=1.0_WP
      real(WP) :: Q0(8),Q(8),VF0,VF,rT,rBl,rBg,Kt,Tl4,Tg4,Tl5,Tg5,Tlo,Thi,ex,exo,d2,dev,devo,devr
      real(WP) :: maxd3,maxdr,maxdo,maxex3,maxexr,maxE3,maxref
      type(cellc) :: cc
      type(cfres) :: r3,rr,ro
      integer :: ia,ig,iy,ier,ncase,nb3,nbr,nbo,nmetf,nd2neg,nmetf_d2neg
      logical :: ok4,ok5
      ncase=0; nb3=0; nbr=0; nbo=0; nmetf=0; nd2neg=0; nmetf_d2neg=0
      maxd3=0.0_WP; maxdr=0.0_WP; maxdo=0.0_WP; maxex3=0.0_WP; maxexr=0.0_WP; maxE3=0.0_WP; maxref=0.0_WP
      print '(/,a)','== V3 unified CF: p=1e5 Pa, T_l=T_g=300 K, Y_v=0.02, T^B_l=300 K, T^B_g=350 K, r_Bl*dt/C_vl=1e-2, dt=1; ref = explicit substeps with M held, ref(1e5)'
      print '(a)','   a_gas  x_g   y     | ref T_l  ref T_g | unified: dT_l     dT_g       ex      metz  d2<0 ierr | round-2 closed: ierr max|dev| | old class: ierr max|dev|'
      do ia=1,5
         do ig=1,4
            do iy=1,3
               VF0=1.0_WP-af(ia)
               call mkstate(VF0,p0,p0,T0,T0,Yv,Q0)
               call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
               Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
               rT=yT(iy)/(dt*Kt); rBl=1.0e-2_WP*cc%Cvl/dt; rBg=xg(ig)*cc%Cvg/dt
               VF=VF0; Q=Q0
               call cf_cell_step_cl3(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,r3,d2)
               VF=VF0; Q=Q0
               call cf_cell_step_cl(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rr)
               VF=VF0; Q=Q0; cf_uscale=.false.
               call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,ro)
               call ref_run(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,10000,Tl4,Tg4,ok4)
               call ref_run(VF0,Q0,rT,rBl,rBg,TBl,TBg,dt,100000,Tl5,Tg5,ok5)
               Tlo=min(T0,TBl,TBg); Thi=max(T0,TBl,TBg)
               ex=max(0.0_WP,Tlo-r3%Tl,r3%Tl-Thi,Tlo-r3%Tg,r3%Tg-Thi)
               exo=max(0.0_WP,Tlo-rr%Tl,rr%Tl-Thi,Tlo-rr%Tg,rr%Tg-Thi)
               ncase=ncase+1
               if (.not.r3%metz) nmetf=nmetf+1
               if (d2.lt.0.0_WP) nd2neg=nd2neg+1
               if (d2.lt.0.0_WP.and..not.r3%metz) nmetf_d2neg=nmetf_d2neg+1
               if (r3%ierr.ne.0) nb3=nb3+1
               if (rr%ierr.ne.0) nbr=nbr+1
               if (ro%ierr.ne.0) nbo=nbo+1
               dev=max(abs(r3%Tl-Tl5),abs(r3%Tg-Tg5))
               devr=max(abs(rr%Tl-Tl5),abs(rr%Tg-Tg5))
               devo=max(abs(ro%Tl-Tl5),abs(ro%Tg-Tg5))
               if (r3%ierr.eq.0) then
                  maxd3=max(maxd3,dev); maxex3=max(maxex3,ex); maxE3=max(maxE3,r3%Eerr)
               end if
               if (rr%ierr.eq.0) then
                  maxdr=max(maxdr,devr); maxexr=max(maxexr,exo)
               end if
               if (ro%ierr.eq.0) maxdo=max(maxdo,devo)
               maxref=max(maxref,abs(Tl4-Tl5),abs(Tg4-Tg5))
               print '(es7.0,es7.0,es7.0,a,2f9.3,a,2es11.3,es9.1,l3,l5,i4,a,i4,es10.2,a,i4,es10.2)',af(ia),xg(ig),yT(iy),' |',Tl5,Tg5,' |', &
               &   r3%Tl-Tl5,r3%Tg-Tg5,ex,r3%metz,d2.lt.0.0_WP,r3%ierr,' |',rr%ierr,merge(devr,0.0_WP,rr%ierr.eq.0),' |',ro%ierr,merge(devo,0.0_WP,ro%ierr.eq.0)
            end do
         end do
      end do
      print '(a,i0,a,i0,a,i0,a,i0,a,i0)','   cases ',ncase,'   cf_metzler false in ',nmetf,'   d2<0 in ',nd2neg,' (of which metzler false ',nmetf_d2neg,')'
      print '(a,i0,a,i0,a,i0)','   ierr/=0: unified ',nb3,' round-2 closed ',nbr,' old class ',nbo
      print '(a,es10.3,a,es10.3,a,es10.3)','   unified: max|CF-ref| ',maxd3,' K   max excess over [300,350] K ',maxex3,'   max energy error ',maxE3
      print '(a,es10.3,a,es10.3,a,es10.3,a,es10.3)','   round-2 closed: max|CF-ref| ',maxdr,' K, max excess ',maxexr,'   old class: max|CF-ref| ',maxdo,'   max|ref(1e4)-ref(1e5)| ',maxref
      print '(a,es10.3,a,i0)','KEY V3 unified max dev ',maxd3,' ierr ',nb3
   end subroutine v3

   !> V4: random faces on the V1(a) state (a) and on random states (b), same draws as test_cf_eos; unified, round-2 closed, old class, M5 on each draw
   subroutine v4run(tag,ns)
      character(len=1), intent(in) :: tag
      integer,          intent(in) :: ns
      real(WP) :: VF,VF0,pl,pg,Tl,Tg,Yv,Q0(8),Q(8),Kt,rT,rBl,rBg,TBl,TBg,xdt,xl,xg,ex,Tlo,Thi,d2,dmax
      real(WP), parameter :: dt=1.0_WP,capx=1.0_WP/6.0_WP
      type(cellc) :: cc
      type(cfres) :: rs(4)
      real(WP) :: maxE(4),maxex(4),maxexs(4),dd(2)
      integer :: n,ier,m,nerr(4,0:21),noos,nin,nex(4),nexs(4),nsub,nmet,nmetT,nd2,nd2m,nerrs(4,0:21)
      nerr=0; nerrs=0; noos=0; nin=0; nex=0; nexs=0; maxE=0.0_WP; maxex=0.0_WP; maxexs=0.0_WP; nsub=0; nmet=0; nmetT=0; nd2=0; nd2m=0; dmax=0.0_WP; dd=0.0_WP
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
         call cf_cell_step_cl3(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(1),d2)
         Q=Q0; VF=VF0
         call cf_cell_step_cl(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(2))
         Q=Q0; VF=VF0; cf_uscale=.false.
         call cf_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(3))
         Q=Q0; VF=VF0
         call m5_cell_step(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs(4))
         if (rs(1)%ierr.eq.0.and.max(rs(1)%Tl0,rs(1)%Tg0).ge.Tcrit) then
            noos=noos+1
            cycle
         end if
         nin=nin+1
         if (d2.lt.0.0_WP) nd2=nd2+1
         if (d2.lt.0.0_WP.and.rs(1)%ierr.ne.0) nd2m=nd2m+1
         do m=1,4
            nerr(m,min(rs(m)%ierr,21))=nerr(m,min(rs(m)%ierr,21))+1
            if (xl.le.capx.and.xg.le.capx) then
               nerrs(m,min(rs(m)%ierr,21))=nerrs(m,min(rs(m)%ierr,21))+1
            end if
            if (rs(m)%ierr.ne.0) cycle
            Tlo=min(rs(m)%Tl0,rs(m)%Tg0,TBl,TBg); Thi=max(rs(m)%Tl0,rs(m)%Tg0,TBl,TBg)
            ex=max(0.0_WP,Tlo-rs(m)%Tl,rs(m)%Tl-Thi,Tlo-rs(m)%Tg,rs(m)%Tg-Thi)
            maxE(m)=max(maxE(m),rs(m)%Eerr); maxex(m)=max(maxex(m),ex)
            if (ex.gt.1.0e-3_WP) nex(m)=nex(m)+1
            if (xl.le.capx.and.xg.le.capx) then
               maxexs(m)=max(maxexs(m),ex)
               if (ex.gt.1.0e-3_WP) nexs(m)=nexs(m)+1
            end if
         end do
         if (xl.le.capx.and.xg.le.capx) nsub=nsub+1
         if (rs(1)%ierr.eq.0) then
            nmet=nmet+1
            if (rs(1)%metz) nmetT=nmetT+1
         end if
         if (rs(1)%ierr.eq.0.and.rs(2)%ierr.eq.0) then
            dd(1)=max(dd(1),abs(rs(1)%Tl-rs(2)%Tl)); dd(2)=max(dd(2),abs(rs(1)%Tg-rs(2)%Tg))
         end if
      end do
      if (tag.eq.'a') then
         print '(/,a,i0,a)','== V4(a) T6 state with random faces: r_Bk*dt/C_vk 10^U(-2,4), T^B_k U(280,400), dt/tau_T^V 10^U(-2,8); ',ns,' draws (draws of round 1)'
      else
         print '(/,a,i0,a)','== V4(b) random states (VF U(0.05,0.95), p_l,p_g log-uniform 3e4..3e6, T_l U(280,400), T_g U(280,700), Y_v U(0,0.2), dt/tau 10^U(-3,8)) with random faces; ',ns,' draws (draws of round 1)'
      end if
      print '(a,i0,a,i0)','   out of scope or no start coefficients: ',noos,'   in scope: ',nin
      print '(a,9i8,a,i0)','   ierr counts unified      codes 0..8: ',nerr(1,0:8),'   other ',sum(nerr(1,9:21))
      print '(a,9i8,a,i0)','   ierr counts round-2 cl   codes 0..8: ',nerr(2,0:8),'   other ',sum(nerr(2,9:21))
      print '(a,9i8,a,i0)','   ierr counts old class    codes 0..8: ',nerr(3,0:8),'   other ',sum(nerr(3,9:21))
      print '(a,9i8,a,i0)','   ierr counts M5           codes 0..8: ',nerr(4,0:8),'   other ',sum(nerr(4,9:21))
      print '(a,4es10.3)','   max relative energy error (unified, round-2 closed, old class, M5): ',maxE
      print '(a,4i8,a,4es10.3)','   range excess > 1e-3 K counts (unified, round-2 closed, old class, M5): ',nex,'   max excess ',maxex
      print '(a,i0,a)','   cap-consistent subset (r_Bk dt/C_vk <= 1/6 both phases, the 3D receiver cap), ',nsub,' states:'
      print '(a,9i8,a,i0)','      ierr counts unified      codes 0..8: ',nerrs(1,0:8),'   other ',sum(nerrs(1,9:21))
      print '(a,9i8,a,i0)','      ierr counts round-2 cl   codes 0..8: ',nerrs(2,0:8),'   other ',sum(nerrs(2,9:21))
      print '(a,4i8,a,4es10.3)','      excess > 1e-3 K counts (unified, round-2 closed, old class, M5): ',nexs,'   max excess ',maxexs
      print '(a,f9.5,a,i0,a,i0,a)','   fraction with cf_metzler true (unified, ierr=0): ',real(nmetT,WP)/real(max(nmet,1),WP),'   d2<0 in ',nd2,' states (',nd2m,' of them with ierr/=0)'
      print '(a,2es10.3)','   unified vs round-2 closed where both healthy: max |dT_l|,|dT_g| [K] ',dd
      print '(a,es10.3,a,i0,a,i0)','KEY V4'//tag//' unified energy ',maxE(1),' ierr/=0 ',sum(nerr(1,1:21)),' d2<0 ',nd2
   end subroutine v4run

   !> V0 states of round 1 (in scope, T < Tcrit after the class apply) with the V4(a) random rates and faces: sign of d2 of the unified step
   subroutine v0d2()
      real(WP), parameter :: dt=1.0_WP
      real(WP) :: VF0,Q0(8),Q(8),VF,Kt,rT,rBl,rBg,TBl,TBg,d2
      type(cellc) :: cc
      type(cfres) :: rs
      integer :: i,ier,nd2,nok,nerr
      nd2=0; nok=0; nerr=0
      do i=1,ns0
         VF0=s0(1,i)
         call mkstate(VF0,s0(2,i),s0(3,i),s0(4,i),s0(5,i),s0(6,i),Q0)
         call cell_coefs(VF0,Q0,0.0_WP,cc,ier)
         if (ier.ne.RELAX_OK) cycle
         if (max(cc%Tl,cc%Tg).ge.Tcrit) cycle
         Kt=1.0_WP/cc%Cvl+1.0_WP/cc%Cvg
         rT=lunif(-2.0_WP,8.0_WP)/(dt*Kt)
         rBl=lunif(-2.0_WP,4.0_WP)*cc%Cvl/dt; rBg=lunif(-2.0_WP,4.0_WP)*cc%Cvg/dt
         TBl=unif(280.0_WP,400.0_WP); TBg=unif(280.0_WP,400.0_WP)
         Q=Q0; VF=VF0
         call cf_cell_step_cl3(VF,Q,0.0_WP,rT,rBl,rBg,TBl,TBg,dt,rs,d2)
         nok=nok+1
         if (rs%ierr.ne.0) nerr=nerr+1
         if (d2.lt.0.0_WP) nd2=nd2+1
      end do
      print '(/,a)','== V0 states (round-1 draws, in scope, as restored M state) with the V4(a) random rates and faces'
      print '(a,i0,a,i0,a,i0,a)','   states ',nok,'   d2<0 in ',nd2,' (',nerr,' with ierr/=0)'
      print '(a,i0)','KEY V0 d2<0 count ',nd2
   end subroutine v0d2

end program test_cf_eos3
