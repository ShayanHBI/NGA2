!> vf2: analytic stiffness entries (rows/columns M,T,C,Bl,Bg,Bv) against central finite differences of NGA2's own EOS (SPEC_VF2.md)
program test_vf2
   use precision,                             only: WP
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_inst_class,        only: phasic_state
   use relax_igmix_sg_class,                  only: Prelax
   use thermorelax_class,                     only: RELAX_OK
   implicit none

   real(WP), parameter :: hugeWP=huge(1.0_WP),Tcrit=647.096_WP,pcrit=22.064e6_WP,tinyv=1.0e-300_WP
   integer,  parameter :: N=10000
   character(len=2), parameter :: nm(6)=['M ','T ','C ','Bl','Bg','Bv']
   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite), target :: rl

   type :: auxt
      real(WP) :: pl,pg,Tl,Tg,vl,el,sl,vbar,sbar,epsB,dmu,Yv,mg,mu
   end type auxt

   ! Statistics of check 1 per entry
   real(WP) :: fac(9)=[100.0_WP,30.0_WP,10.0_WP,3.0_WP,1.0_WP,0.3_WP,0.1_WP,0.03_WP,0.01_WP],best(6,6)=0.0_WP,bst(6),eb,ts(6),rat(6,6)=0.0_WP
   real(WP) :: wk(6,6,8)=0.0_WP,maxrel(6,6),maxabs(6,6),maxabsn(6,6),maxflag(6,6)
   integer  :: nnon(6,6),ntiny(6,6),nflag(6,6)
   ! Statistics of checks 2-4
   real(WP) :: c2(4),c2s(4),c2bv,c3cc,c3bv,c4,cfc
   real(WP) :: VF,pl,pg,Tl,Tg,Yv,pj,dp,w,pI,hB,dT,mg,rho,e,y(2),hk(2),x0(7),epsv(6),Dd(7,6)
   real(WP) :: Ka(6,6),Kl(6,6),S(6,6),K1(6),K2(6),Kfd1(6,6),Kfd2(6,6),rowmax(6),ec,ea,er1,er2
   real(WP) :: F0(6),Fp(6),Fm(6),xp(7),xm(7),h,mup,mum,mufd,muan,Fclass
   type(auxt) :: ax,axl
   logical :: ok,ok1,ok2,okl,oka,oks
   integer :: kf,i,a,b,nscope,nfd,nbad,nused,nseed
   integer, allocatable :: seed(:)

   ! EOS and relaxation object of examples/gas_over_liq_drop (setup as ~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/coupled_faces/cf_eos.f90, cf_setup)
   call random_seed(size=nseed)
   allocate(seed(nseed)); seed=424242
   call random_seed(put=seed)
   call gas%initialize(gamma=[1.4963_WP,1.1_WP],cv=[929.06_WP,1623.38_WP],q=[2.1442e6_WP,0.0_WP],qp=[1.9413e4_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call liq%initialize(gamma=1.05183_WP,pinf=5.9319e7_WP,b=0.0_WP,cv=3821.2_WP,q=-1.1711e6_WP,qp=0.0_WP,name='liquid')
   liq%brhomax=1.0e10_WP
   call rl%initialize(liq=liq,gas=gas,indV=1,indA=2)
   rl%model=Prelax
   rl%R_M=hugeWP; rl%R_T=0.0_WP; rl%R_C=0.0_WP; rl%tau_T=-1.0_WP; rl%tauC=-1.0_WP
   rl%relax_near_pure=.true.

   maxrel=0.0_WP; maxabs=0.0_WP; maxabsn=0.0_WP; maxflag=0.0_WP; nnon=0; ntiny=0; nflag=0
   c2=0.0_WP; c2s=0.0_WP; c2bv=0.0_WP; c3cc=0.0_WP; c3bv=0.0_WP; c4=0.0_WP; cfc=0.0_WP
   nscope=0; nfd=0; nbad=0; nused=0

   do i=1,N
      ! Random state, cell volume 1
      VF=exp(unif(log(1.0e-4_WP),log(1.0_WP-1.0e-4_WP)))
      pl=unif(1.0e5_WP,5.0e6_WP); pj=unif(0.0_WP,1.0e4_WP)
      dp=unif(-0.05_WP,0.05_WP)*pl
      pg=pl-pj+dp
      Tl=unif(280.0_WP,450.0_WP); Tg=unif(280.0_WP,450.0_WP)
      Yv=exp(unif(log(1.0e-4_WP),log(0.95_WP)))
      y=[Yv,1.0_WP-Yv]
      w=unif(0.0_WP,1.0_WP)
      pI=w*pl+(1.0_WP-w)*(pg+pj)
      dT=unif(-20.0_WP,20.0_WP)
      call gas%get_hk_from_p_T(p=pg,T=Tg+dT,y=y,hk=hk); hB=hk(1)-hk(2)
      ! Extensive state x=[V_l,U_l,m_l,V_g,U_g,m_v,m_a]
      rho=liq%get_rho_from_p_T(p=pl,T=Tl,y=[1.0_WP]); e=liq%get_e_from_p_T(p=pl,T=Tl,y=[1.0_WP])
      x0(1)=VF; x0(3)=VF*rho; x0(2)=x0(3)*e
      rho=gas%get_rho_from_p_T(p=pg,T=Tg,y=y); e=gas%get_e_from_p_T(p=pg,T=Tg,y=y)
      mg=(1.0_WP-VF)*rho
      x0(4)=1.0_WP-VF; x0(5)=mg*e; x0(6)=Yv*mg; x0(7)=mg-x0(6)
      call forces(x0,pj,F0,ok)
      if (.not.ok) then; nscope=nscope+1; cycle; end if
      call kan(x0,pj,pI,hB,Ka,ax,oka)
      if (.not.oka) then; nbad=nbad+1; cycle; end if
      ! F_C against st%glg-st%gv of the class
      Fclass=class_FC(x0,pj)
      cfc=max(cfc,abs(F0(3)-Fclass)/max(abs(F0(3)),abs(Fclass),tinyv))
      ! Finite differences with eps and eps/10
      call dirs(x0,pI,pj,hB,Dd)
      epsv=[1.0e-5_WP*min(x0(1),x0(4)), &
      &     1.0e-5_WP*min(cvl_of(x0)*ax%Tl,cvg_of(x0)*ax%Tg), &
      &     1.0e-5_WP*min(x0(3),x0(6)), &
      &     1.0e-5_WP*cvl_of(x0)*ax%Tl, &
      &     1.0e-5_WP*cvg_of(x0)*ax%Tg, &
      &     1.0e-5_WP*min(x0(6),x0(7))]
      ok=.true.
      do b=1,6
         call fdcol(x0,pj,Dd(:,b),epsv(b),K1,ok1)
         call fdcol(x0,pj,Dd(:,b),0.1_WP*epsv(b),K2,ok2)
         if (.not.(ok1.and.ok2)) ok=.false.
         Kfd1(:,b)=K1; Kfd2(:,b)=K2
      end do
      if (.not.ok) then; nfd=nfd+1; cycle; end if
      nused=nused+1
      do a=1,6
         rowmax(a)=maxval(abs(Ka(a,:)))
      end do
      ! Magnitude of the terms summed in each force (for the round-off estimate of check 1c)
      ts=[ax%pl+ax%pg+pj,ax%Tl+ax%Tg,abs(ax%el)+(ax%pg+pj)*ax%vl+ax%Tg*abs(ax%sl)+abs(ax%mu),ax%Tl,ax%Tg,ax%Yv]
      do a=1,6
         do b=1,6
            ea=min(abs(Ka(a,b)-Kfd1(a,b)),abs(Ka(a,b)-Kfd2(a,b)))
            if (abs(Ka(a,b)).lt.1.0e-12_WP*rowmax(a)) then
               ntiny(a,b)=ntiny(a,b)+1
               maxabs(a,b)=max(maxabs(a,b),ea)
               maxabsn(a,b)=max(maxabsn(a,b),ea/rowmax(a))
            else
               er1=abs(Ka(a,b)-Kfd1(a,b))/max(abs(Ka(a,b)),abs(Kfd1(a,b)),tinyv)
               er2=abs(Ka(a,b)-Kfd2(a,b))/max(abs(Ka(a,b)),abs(Kfd2(a,b)),tinyv)
               if (abs(Kfd1(a,b)-Kfd2(a,b))/max(abs(Kfd1(a,b)),abs(Kfd2(a,b)),tinyv).le.1.0e-4_WP) then
                  nnon(a,b)=nnon(a,b)+1
                  rat(a,b)=max(rat(a,b),min(er1/(1.1e-16_WP*ts(a)/(2.0_WP*epsv(b)*abs(Ka(a,b)))),er2/(1.1e-16_WP*ts(a)/(0.2_WP*epsv(b)*abs(Ka(a,b))))))
                  if (min(er1,er2).gt.maxrel(a,b)) wk(a,b,:)=[VF,Yv,Ka(a,b),Kfd1(a,b),Kfd2(a,b),er1,er2,rowmax(a)]
                  maxrel(a,b)=max(maxrel(a,b),min(er1,er2))
               else
                  nflag(a,b)=nflag(a,b)+1
                  maxflag(a,b)=max(maxflag(a,b),min(er1,er2))
               end if
            end if
         end do
      end do
      ! Check 1b (supplement): per state the smallest relative error over nine FD steps eps*fac (roundoff/truncation trade-off), max over states
      do b=1,6
         eb=1.0_WP
         do kf=1,9
            call fdcol(x0,pj,Dd(:,b),fac(kf)*epsv(b),K1,ok1)
            do a=1,6
               if (abs(Ka(a,b)).lt.1.0e-12_WP*rowmax(a)) cycle
               er1=abs(Ka(a,b)-K1(a))/max(abs(Ka(a,b)),abs(K1(a)))
               if (kf.eq.1) bst(a)=er1
               bst(a)=min(bst(a),er1)
            end do
         end do
         do a=1,6
            if (abs(Ka(a,b)).ge.1.0e-12_WP*rowmax(a)) best(a,b)=max(best(a,b),bst(a))
         end do
      end do
      ! Check 2: exact relations of K at the sampled p_I, and of the Schur complement at p_I=p_l
      call rel2(Ka,[1,2,3,4,5,6],c2)
      call kan(x0,pj,ax%pl,hB,Kl,axl,okl)
      do a=2,6
         do b=2,6
            S(a,b)=Kl(a,b)-Kl(a,1)*Kl(1,b)/Kl(1,1)
         end do
      end do
      call rel2(S,[2,3,4,5,6],c2s)
      do b=2,6
         c2bv=max(c2bv,abs(S(6,b)-Kl(6,b))/maxval(abs(Kl(6,:))))
      end do
      ! Check 3: composition block of row C, brackets from the gas p_g,T_g responses along d_C and d_Bv
      ec=ax%dmu*Ka(6,3)
      c3cc=max(c3cc,abs(Ka(3,3)-((ax%vbar-ax%vl)*Ka(1,3)-(ax%sbar-ax%sl)*Ka(5,3))-ec)/max(abs(ec),tinyv))
      ec=ax%dmu*Ka(6,6)
      c3bv=max(c3bv,abs(Ka(3,6)-((ax%vbar-ax%vl)*Ka(1,6)-(ax%sbar-ax%sl)*Ka(5,6))-ec)/max(abs(ec),tinyv))
      ! Check 4: dmu/dY against central FD of mu_v at fixed p_g,T_g (steps 1e-5 and 1e-6 of min(Y_v,1-Y_v))
      mufd=1.0e30_WP
      do b=1,2
         h=10.0_WP**(-4.0_WP-real(b,WP))*min(Yv,1.0_WP-Yv)
         mup=mu_v(ax%pg,ax%Tg,Yv+h); mum=mu_v(ax%pg,ax%Tg,Yv-h)
         mufd=min(mufd,abs((mup-mum)/(2.0_WP*h)-ax%dmu)/abs(ax%dmu))
      end do
      c4=max(c4,mufd)
   end do

   write(*,'(a)') 'vf2 verification: analytic stiffness entries vs central FD of NGA2 EOS, fixed RNG seed 424242'
   write(*,'(a,i0,a,i0,a,i0,a,i0)') 'states drawn = ',N,' ; used = ',nused,' ; skipped out of scope/EOS fail at x0 = ',nscope,' ; skipped get_state fail = ',nbad
   write(*,'(a,i0)') 'skipped, a perturbed FD state out of scope/EOS fail = ',nfd
   write(*,'(a,es10.3)') 'F_C vs st%glg-st%gv of class (get_state), max rel diff = ',cfc
   write(*,'(a)') 'FD: eps = 1e-5 x (M: min(V_l,V_g); T: min(Cvl*Tl,Cvg*Tg); C: min(m_l,m_v); Bl: Cvl*Tl; Bg: Cvg*Tg; Bv: min(m_v,m_a)), and eps/10'
   write(*,'(a)') 'CHECK 1 per entry: max rel err over non-tiny states (FD eps and eps/10 agree to 1e-4; smaller error taken); tiny = |K|<1e-12 row max: max abs err and abs/rowmax'
   write(*,'(a)') ' row col  maxrel     n_non  n_tiny  maxabs(tiny)  maxabs/rowmax(tiny)  n_FDdisagree  maxrel(disagree)  pass'
   block
      logical :: all1,p1
      all1=.true.
      do a=1,6
         do b=1,6
            p1=(maxrel(a,b).le.1.0e-6_WP.and.maxabsn(a,b).le.1.0e-6_WP)
            if (.not.p1) all1=.false.
            write(*,'(2x,a2,2x,a2,2x,es10.3,2i8,2x,es12.3,2x,es14.3,6x,i8,2x,es14.3,6x,l1)') nm(a),nm(b),maxrel(a,b),nnon(a,b),ntiny(a,b),maxabs(a,b),maxabsn(a,b),nflag(a,b),maxflag(a,b),p1
         end do
      end do
      write(*,'(a,l1,a,es10.3)') 'CHECK 1 PASS (all entries <=1e-6) = ',all1,' ; worst non-tiny rel err = ',maxval(maxrel)
      write(*,'(a)') 'Worst state of each entry above 1e-6: VF, Y_v, K_an, K_FD(eps), K_FD(eps/10), rel err eps, rel err eps/10, row max |K_an|'
      do a=1,6
         do b=1,6
            if (maxrel(a,b).gt.1.0e-6_WP) write(*,'(2x,a2,2x,a2,8es12.4)') nm(a),nm(b),wk(a,b,:)
         end do
      end do
      write(*,'(a,i0)') 'CHECK 1 total FD-disagreement flags = ',sum(nflag)
      write(*,'(a)') 'CHECK 1c (supplement): max over states of (rel err)/(nominal round-off floor 1.1e-16*sum|terms of F_a|/(2*eps*|K|)), smaller of eps, eps/10; ~1-10 means round-off limited'
      do a=1,6
         write(*,'(2x,a2,6es11.3)') nm(a),rat(a,:)
      end do
      write(*,'(a)') 'CHECK 1b (supplement, not the spec test): per state smallest rel err over FD steps eps*[100,30,10,3,1,0.3,0.1,0.03,0.01], max over states, non-tiny entries'
      do a=1,6
         write(*,'(2x,a2,6es11.3)') nm(a),best(a,:)
      end do
   end block
   write(*,'(a)') 'CHECK 2 (K at sampled p_I): column T = column Bg - column Bl, row T = row Bg - row Bl; max abs err / row scale (max over the 6 columns) and / local 3-term scale'
   write(*,'(a,2es11.3,a,2es11.3,a,l1)') '   column relation: ',c2(1),c2(2),' ; row relation: ',c2(3),c2(4),' ; PASS (<=1e-10) = ',maxval(c2).le.1.0e-10_WP
   write(*,'(a)') 'CHECK 2 (Schur complement S_ab=K_ab-K_aM*K_Mb/K_MM, a,b in {T,C,Bl,Bg,Bv}, p_I=p_l): same relations, scales over the 5 columns'
   write(*,'(a,2es11.3,a,2es11.3,a,l1)') '   column relation: ',c2s(1),c2s(2),' ; row relation: ',c2s(3),c2s(4),' ; PASS (<=1e-10) = ',maxval(c2s).le.1.0e-10_WP
   write(*,'(a,es11.3,a,l1)') '   S_{Bv,b}=K_{Bv,b} max abs err / row scale = ',c2bv,' ; PASS (<=1e-10) = ',c2bv.le.1.0e-10_WP
   write(*,'(a,es11.3,a,es11.3,a,l1)') 'CHECK 3 composition block of row C: max rel err for K_CC (vs dmu_dY*K_BvC) = ',c3cc,' ; K_CBv (vs dmu_dY*K_BvBv) = ',c3bv,' ; PASS (<=1e-8) = ',max(c3cc,c3bv).le.1.0e-8_WP
   write(*,'(a,es11.3,a,l1)') 'CHECK 4 dmu_dY vs central FD of mu_v in Y_v at fixed p_g,T_g: max rel err = ',c4,' ; PASS (<=1e-6) = ',c4.le.1.0e-6_WP

contains

   real(WP) function unif(lo,hi)
      real(WP), intent(in) :: lo,hi
      real(WP) :: r
      call random_number(r)
      unif=lo+(hi-lo)*r
   end function unif

   !> Vapor chemical potential in the gas at its partial pressure (formulas of relax_igmix_max_ent_inst_class.f90, gas_state, lines 337-338)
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

   !> Forces [F_M,F_T,F_C,F_Bl,F_Bg,F_Bv] from the EOS; ok=.false. outside the scope (T>=Tcrit, p_v>=pcrit) or without an EOS state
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

   !> Directions of the six transfers per unit transfer, columns M,T,C,Bl,Bg,Bv on x=[V_l,U_l,m_l,V_g,U_g,m_v,m_a]; v_l,e_l,p_I,h^B frozen
   subroutine dirs(x,pII,pjj,hBB,Dd)
      real(WP), intent(in)  :: x(7),pII,pjj,hBB
      real(WP), intent(out) :: Dd(7,6)
      real(WP) :: vl,el
      vl=x(1)/x(3); el=x(2)/x(3)
      Dd=0.0_WP
      Dd(:,1)=[1.0_WP,-pII,0.0_WP,-1.0_WP,pII-pjj,0.0_WP,0.0_WP]
      Dd(:,2)=[0.0_WP,-1.0_WP,0.0_WP,0.0_WP,1.0_WP,0.0_WP,0.0_WP]
      Dd(:,3)=[-vl,-el,-1.0_WP,vl,el+pjj*vl,1.0_WP,0.0_WP]
      Dd(2,4)=1.0_WP
      Dd(5,5)=1.0_WP
      Dd(:,6)=[0.0_WP,0.0_WP,0.0_WP,0.0_WP,hBB,1.0_WP,-1.0_WP]
   end subroutine dirs

   !> One column of K^FD: -(F(x+eps*d)-F(x-eps*d))/(2*eps)
   subroutine fdcol(x,pjj,d,epss,Kc,okk)
      real(WP), intent(in)  :: x(7),pjj,d(7),epss
      real(WP), intent(out) :: Kc(6)
      logical,  intent(out) :: okk
      real(WP) :: xp(7),xm(7),Fp(6),Fm(6)
      logical :: o1,o2
      xp=x+epss*d; xm=x-epss*d
      call forces(xp,pjj,Fp,o1)
      call forces(xm,pjj,Fm,o2)
      okk=o1.and.o2
      Kc=-(Fp-Fm)/(2.0_WP*epss)
   end subroutine fdcol

   !> Exact relations column T = column Bg - column Bl and row T = row Bg - row Bl over the index set idx; out=[col/rowscale,col/local,row/rowscale,row/local] (running max)
   subroutine rel2(A,idx,out)
      real(WP), intent(in)    :: A(6,6)
      integer,  intent(in)    :: idx(:)
      real(WP), intent(inout) :: out(4)
      integer :: ia,ib,aa,bb
      real(WP) :: d,sr,sl
      do ia=1,size(idx)
         aa=idx(ia)
         d=abs(A(aa,2)-(A(aa,5)-A(aa,4)))
         sr=0.0_WP
         do ib=1,size(idx); sr=max(sr,abs(A(aa,idx(ib)))); end do
         sl=max(abs(A(aa,2)),abs(A(aa,5)),abs(A(aa,4)),tinyv)
         out(1)=max(out(1),d/max(sr,tinyv)); out(2)=max(out(2),d/sl)
      end do
      sr=0.0_WP
      do ib=1,size(idx)
         bb=idx(ib)
         sr=max(sr,abs(A(2,bb)),abs(A(5,bb)),abs(A(4,bb)))
      end do
      do ib=1,size(idx)
         bb=idx(ib)
         d=abs(A(2,bb)-(A(5,bb)-A(4,bb)))
         sl=max(abs(A(2,bb)),abs(A(5,bb)),abs(A(4,bb)),tinyv)
         out(3)=max(out(3),d/max(sr,tinyv)); out(4)=max(out(4),d/sl)
      end do
   end subroutine rel2

   !> Analytic K (rows/columns M,T,C,Bl,Bg,Bv) at x with constants p_j,p_I,h^B: block {M,T,C}^2 from the class get_jac, the rest from SPEC_VF2.md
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
      ! Rows Bl,Bg,Bv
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
      ! Columns Bl,Bg,Bv of rows M,T,C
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

end program test_vf2
