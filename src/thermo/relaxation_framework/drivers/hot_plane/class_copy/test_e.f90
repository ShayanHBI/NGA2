!> Pass rule of SPEC_endstate.md on the matrix of test_f.f90: present block (1) and plane at the end state (2). Arguments: group, N_sub
program test_e
   use precision, only: WP
   use relax_igmix_max_ent_finite_class, only: face_C_input,face_C_output,FACE_C_BOTH,FACE_C_COND,FACE_C_EVAP
   use eos_mod
   implicit none
   real(WP), parameter :: kl=0.65_WP,dxv(2)=[1.0e-6_WP,1.0e-5_WP],pv(2)=[1.0e5_WP,2.0e6_WP]
   real(WP), parameter :: Yv2(2)=[0.01_WP,0.5_WP],al3(3)=[0.05_WP,0.5_WP,0.95_WP]
   integer  :: group,Nrun,iTl,iTg,ip,iy,ia,ix,id,iv,kN,ipj,ncase=0
   integer  :: n(2)=0,nfail(2)=0,nbal(2)=0,nsig(2)=0,nrest(2)=0,nheat(2)=0,nevap(2)=0,ncond(2)=0,only_new=0,only_old=0
   real(WP) :: pres=0.0_WP,eE(2)=0.0_WP,eM(2)=0.0_WP,sigmin(2)=huge(1.0_WP),restmin(2)=huge(1.0_WP),heatmin(2)=huge(1.0_WP),Tlo(2)=huge(1.0_WP),worst(2)=0.0_WP
   character(len=16) :: arg
   call get_command_argument(1,arg); read(arg,*) group
   Nrun=1
   if (command_argument_count().gt.1) then
      call get_command_argument(2,arg); read(arg,*) Nrun
   end if
   call eos_init()
   write(arg,'(i0,a,i0)') group,'_',Nrun
   open(21,file='sig_'//trim(arg)//'.txt'); open(22,file='fail_'//trim(arg)//'.txt'); open(23,file='bal_'//trim(arg)//'.txt'); open(24,file='cmp_'//trim(arg)//'.txt')
   select case (group)
   case (1)
      g1: block
         real(WP), parameter :: Tls(3)=[300.0_WP,340.0_WP,370.0_WP],Tgs(4)=[340.0_WP,600.0_WP,900.0_WP,1800.0_WP],dts(4)=[1.0e-10_WP,1.0e-9_WP,1.0e-8_WP,1.0e-7_WP]
         do iTl=1,3; do iTg=1,4; do ip=1,2; do iy=1,2; do ia=1,3; do ix=1,2; do id=1,4; do iv=1,6
            call run(Tls(iTl),Tgs(iTg),pv(ip),Yv2(iy),al3(ia),dxv(ix),dts(id),iv,1,0.0_WP)
         end do; end do; end do; end do; end do; end do; end do; end do
      end block g1
   case (2,3)
      g23: block
         real(WP), parameter :: Tls(2)=[300.0_WP,370.0_WP],Tgs(2)=[340.0_WP,1800.0_WP],dts(2)=[1.0e-9_WP,1.0e-7_WP]
         integer,  parameter :: Ns(3)=[1,4,16]
         ipj=group-2
         do kN=1,3; do iTl=1,2; do iTg=1,2; do ip=1,2; do iy=1,2; do ia=1,3; do ix=1,2; do id=1,2; do iv=1,6
            call run(Tls(iTl),Tgs(iTg),pv(ip),Yv2(iy),al3(ia),dxv(ix),dts(id),iv,Ns(kN),real(ipj,WP)*2.0_WP*0.072_WP/(10.0_WP*dxv(ix)))
         end do; end do; end do; end do; end do; end do; end do; end do; end do
      end block g23
   case (4)
      g4: block
         real(WP), parameter :: ale(3)=[0.001_WP,0.01_WP,0.05_WP],Tle(2)=[340.0_WP,370.0_WP],Tge(2)=[900.0_WP,1800.0_WP]
         real(WP), parameter :: dts(4)=[1.0e-8_WP,1.0e-7_WP,1.0e-6_WP,1.0e-5_WP]
         do iTl=1,2; do iTg=1,2; do ip=1,2; do iy=1,2; do ia=1,3; do ix=1,2; do id=1,4; do iv=1,6
            call run(Tle(iTl),Tge(iTg),pv(ip),Yv2(iy),ale(ia),dxv(ix),dts(id),iv,Nrun,0.0_WP)
         end do; end do; end do; end do; end do; end do; end do; end do
      end block g4
   case (5)
      g5: block
         real(WP), parameter :: alc(3)=[0.999_WP,0.99_WP,0.95_WP],Yc(3)=[0.5_WP,0.9_WP,1.0_WP],Tgc(2)=[340.0_WP,600.0_WP]
         real(WP), parameter :: dts(4)=[1.0e-8_WP,1.0e-7_WP,1.0e-6_WP,1.0e-5_WP]
         do iTg=1,2; do ip=1,2; do iy=1,3; do ia=1,3; do ix=1,2; do id=1,4; do iv=1,6
            call run(300.0_WP,Tgc(iTg),pv(ip),Yc(iy),alc(ia),dxv(ix),dts(id),iv,1,0.0_WP)
         end do; end do; end do; end do; end do; end do; end do
      end block g5
   end select
   write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') 'group ',group,' N_sub ',Nrun,' | steps per model ',n(1),' | plane-only fails ',only_new,' present-only ',only_old
   do kN=1,2
      write(*,'(a8,a,i4,a,2i5,a,2es8.1,a,i4,a,es10.2,a,i5,a,es10.2,a,i5,a,es10.2,a,i5,a,f7.1)') merge('present ','plane   ',kN.eq.1),' fail',nfail(kN),' evap/cond',nevap(kN),ncond(kN), &
      &  ' eE,eM',eE(kN),eM(kN),' bal>1e-12',nbal(kN),' | sigma min',sigmin(kN),' n<-1e-10',nsig(kN),' | no vapor term',restmin(kN),' n',nrest(kN),' | faces off',heatmin(kN),' n',nheat(kN),' | T_l min',Tlo(kN)
   end do
contains
   !> One state and face set; iv: odd heating / even cooling neighbours; 1,2 receiver (Hrec>0), 3,4 Hrec=0, 5,6 no vapor faces
   subroutine run(Tl,Tg,p,Y,al,dx,dt,iv,Nsub,pj)
      real(WP), intent(in) :: Tl,Tg,p,Y,al,dx,dt,pj
      integer,  intent(in) :: iv,Nsub
      type(face_C_input)  :: in(2)
      type(face_C_output) :: o(2),o64
      real(WP) :: Q0(8),Q(8,2),VF(2),Q6(8),VF6,ag,kg,rhoD,Ul,Ug,kap,A,dl,dg,UC,mdot,TI,Ql,AI0
      real(WP) :: Tln,Tgn,YB,rgn,rln,Cln,Cgn,Hl,Hg,Hv,Hl_,Hg_,Hv_,Srv,Hrec,Tf,sig,rest
      real(WP) :: dm64(2),Tle(2),T64(2),Ttr(2),strmin(2),Te,Tts(2)
      integer  :: ierr(2),ie,ie2,m,k,i64,f64(2),one64(2)
      logical  :: okr(2)
      type(face_C_output) :: ok1
      ncase=ncase+1
      ag=1.0_WP-al
      A=1.0_WP/dx; dl=0.5_WP*al*dx; dg=0.5_WP*ag*dx
      kg=0.03_WP*(Tg/300.0_WP)**0.7_WP; rhoD=3.0e-5_WP*(Tg/300.0_WP)**0.7_WP
      Ul=kl/dl; Ug=kg/dg; kap=rhoD/dg
      call state(Tl,Tg,Y,p,al,pj,Q0)
      if (mod(iv,2).eq.1) then
         Tln=Tl+3.0_WP; Tgn=Tg+0.1_WP*(Tg-Tl); YB=0.5_WP*Y
      else
         Tln=Tl-10.0_WP; Tgn=Tg-0.3_WP*(Tg-Tl); YB=min(1.5_WP*Y,1.0_WP)
      end if
      rln=1.0_WP/((Gl-1.0_WP)*CvL*Tln/(p+pj+Pinf)+Bl)
      rgn=p/((YB*gas%R(1)+(1.0_WP-YB)*gas%R(2))*Tgn)
      Cln=rln*CvL; Cgn=rgn*(YB*gas%cv(1)+(1.0_WP-YB)*gas%cv(2))
      Hl=min(dt*kl/(0.5_WP*(1.0_WP+al)*dx*dx),Cln/6.0_WP)/dt
      Hg=min(dt*kg/(0.5_WP*(1.0_WP+ag)*dx*dx),Cgn/6.0_WP)/dt
      Hv=min(dt*rhoD/(0.5_WP*(1.0_WP+ag)*dx*dx),rgn/6.0_WP)/dt
      Hl_=2.0_WP*kl*al/(dx*dx); Hg_=2.0_WP*kg*ag/(dx*dx); Hv_=2.0_WP*rhoD*ag/(dx*dx)
      in(1)=face_C_input()
      in(1)%rBl=Hl+Hl_; in(1)%rBg=Hg+Hg_; in(1)%rBv=Hv+Hv_
      in(1)%TBl=(Hl*Tln+Hl_*Tl)/in(1)%rBl; in(1)%TBg=(Hg*Tgn+Hg_*Tg)/in(1)%rBg
      in(1)%YvB=min((Hv*YB+Hv_*Y)/in(1)%rBv,1.0_WP)
      Tf=0.5_WP*(Tg+Tgn)
      in(1)%hB=(gas%cp(1)*Tf+gas%q(1))-(gas%cp(2)*Tf+gas%q(2))
      if (iv.ge.5) then
         in(1)%rBv=0.0_WP; in(1)%YvB=0.0_WP; in(1)%hB=0.0_WP
      end if
      Srv=dt*Hv_
      in(2)=in(1)
      call r%get_UpsilonC(al,Q0,pj,Ul,Ug,kap,UC,ie,mdot,TI)
      in(1)%AUl=A*Ul; in(1)%AUg=A*Ug; in(1)%AUC=A*UC
      call r%get_plane(al,Q0,pj,Ul,Ug,kap,ie2,mdot,TI,Ql,AI0=AI0)
      in(2)%plane=.true.; in(2)%AUl=A*Ul; in(2)%AUg=A*Ug; in(2)%A=A; in(2)%kap=kap
      if (iv.le.2) then
         call r%face_rec_cap_C(al,Q0,pj,in(1)%AUl,in(1)%AUg,in(1)%rBv,dt,Srv,Hrec,k)
         if (k.eq.0) then; in(1)%Hrec=Hrec; in(1)%Yrec=Y; end if
         call r%face_rec_cap_C(al,Q0,pj,in(2)%AUl,in(2)%AUg,in(2)%rBv,dt,Srv,Hrec,k,FCplane=AI0)
         if (k.eq.0) then; in(2)%Hrec=Hrec; in(2)%Yrec=Y; end if
      end if
      r%N_sub=Nsub
      do m=1,2
         VF(m)=al; Q(:,m)=Q0
         call r%coupled_face_step_C(VF(m),Q(:,m),pj,in(m),dt,o(m),ierr(m))
         if (m.eq.1.and.ie.ne.0) ierr(m)=ie
         if (m.eq.2.and.ie2.ne.0.and.iv.le.2) ierr(m)=ie2
         okr(m)=ierr(m).eq.0
         n(m)=n(m)+1
         if (.not.okr(m)) then
            nfail(m)=nfail(m)+1
            call dump(22,m,al,Tl,Tg,p,Y,dx,dt,pj,Nsub,iv,Q0,in(m),0.0_WP)
            cycle
         end if
         if (o(m)%outcome.eq.FACE_C_EVAP) nevap(m)=nevap(m)+1
         if (o(m)%outcome.eq.FACE_C_COND) ncond(m)=ncond(m)+1
         call balance(al,Q0,VF(m),Q(:,m),in(m),o(m),pj,dt,m,sig,rest)
         if (sig.lt.sigmin(m)) sigmin(m)=sig
         if (rest.lt.restmin(m)) restmin(m)=rest
         if (sig.lt.-1.0e-10_WP) then
            nsig(m)=nsig(m)+1
            call dump(21,m,al,Tl,Tg,p,Y,dx,dt,pj,Nsub,iv,Q0,in(m),sig)
         end if
         if (rest.lt.-1.0e-10_WP) nrest(m)=nrest(m)+1
         if (in(m)%rBv.eq.0.0_WP) then
            heatmin(m)=min(heatmin(m),sig)
            if (sig.lt.-1.0e-10_WP) nheat(m)=nheat(m)+1
         end if
         if (VF(m).gt.0.0_WP) Tlo(m)=min(Tlo(m),Tliq(VF(m),Q(:,m)))
      end do
      if (okr(1).and..not.okr(2)) only_new=only_new+1
      if (okr(2).and..not.okr(1)) only_old=only_old+1
      ! One step against 64 sub-steps: the class with N_sub=64, and 64 single steps for the lowest T_l and each sub-step's entropy
      if (Nsub.ne.1.or.group.eq.2) return
      dm64=0.0_WP; Tle=-1.0_WP; T64=-1.0_WP; Ttr=huge(1.0_WP); strmin=huge(1.0_WP); Tts=huge(1.0_WP); f64=0; one64=0
      do m=1,2
         if (VF(m).gt.0.0_WP.and.okr(m)) Tle(m)=Tliq(VF(m),Q(:,m))
         r%N_sub=64
         VF6=al; Q6=Q0
         call r%coupled_face_step_C(VF6,Q6,pj,in(m),dt,o64,i64)
         if (i64.ne.0) f64(m)=1
         dm64(m)=o64%dm
         if (i64.eq.0.and.VF6.gt.0.0_WP) T64(m)=Tliq(VF6,Q6)
         r%N_sub=1
         VF6=al; Q6=Q0; Ttr(m)=Tl
         do k=1,64
            block
               real(WP) :: VFs,Qs(8),s1,s2
               VFs=VF6; Qs=Q6
               call r%coupled_face_step_C(VF6,Q6,pj,in(m),dt/64.0_WP,o64,i64)
               if (i64.ne.0) then
                  one64(m)=-k
                  exit
               end if
               call balance(VFs,Qs,VF6,Q6,in(m),o64,pj,dt/64.0_WP,0,s1,s2)
               strmin(m)=min(strmin(m),s1)
               if (VF6.gt.0.0_WP) then
                  Te=Tliq(VF6,Q6)
                  Ttr(m)=min(Ttr(m),Te)
                  Tts(m)=min(Tts(m),Te)
               end if
               if (o64%outcome.ne.FACE_C_BOTH) then
                  one64(m)=k
                  exit
               end if
            end block
         end do
      end do
      write(24,'(i9,2(1x,l1),2i2,2i5,22es17.8e3)') ncase,okr,f64,one64,o%dm,dm64,Tle,T64,Ttr,strmin,Tl,dt,al,Tg,Tts
   end subroutine run
   real(WP) function Tliq(VF,Q) result(T)
      real(WP), intent(in) :: VF,Q(8)
      T=liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
   end function Tliq
   !> Balances (counted for model m>0) and entropy production of cell plus neighbour reservoirs, over |S|
   subroutine balance(al,Q0,VF,Q,in,o,pj,dt,m,sig,rest)
      real(WP), intent(in)  :: al,Q0(8),VF,Q(8),pj,dt
      type(face_C_input),  intent(in) :: in
      type(face_C_output), intent(in) :: o
      integer,  intent(in)  :: m
      real(WP), intent(out) :: sig,rest
      real(WP) :: E0,E1,hl,hg,hv,sc,e1r,m1r,S0,S1,Pv,YB,mg1,Y1,muB,mug,Tg1,p0
      if (m.gt.0) then
         E0=Q0(3)+Q0(4)+pj*al; E1=Q(3)+Q(4)+pj*VF
         hl=dt*in%rBl*(o%w(1)*in%TBl-o%T(1)); hg=dt*in%rBg*(o%w(2)*in%TBg-o%T(2)); hv=in%hB*o%dmBv
         sc=max(abs(Q0(3)),abs(Q0(4)),abs(Q(3)),abs(Q(4)),abs(hl),abs(hg),abs(hv))
         e1r=abs(E1-E0-(hl+hg+hv))/sc
         m1r=max(abs(Q(1)+Q(2)-Q0(1)-Q0(2)),abs(Q(1)+Q(8)-Q0(1)-Q0(8)-o%dmBv),abs(o%dmBv-dt*in%rBv*(o%w(2)*in%YvB-o%Yv)))/(Q0(1)+Q0(2))
         eE(m)=max(eE(m),e1r); eM(m)=max(eM(m),m1r)
         if (e1r.gt.1.0e-12_WP.or.m1r.gt.1.0e-12_WP) then
            nbal(m)=nbal(m)+1
            if (e1r.gt.worst(m).or.m1r.gt.worst(m)) then
               worst(m)=max(e1r,m1r)
               rewind(23)
               write(23,'(a,i0,a,i0,a,2es10.2)') 'model ',m,' case ',ncase,' eE,eM=',e1r,m1r
               flush(23)
            end if
         end if
      else
         hl=dt*in%rBl*(o%w(1)*in%TBl-o%T(1)); hg=dt*in%rBg*(o%w(2)*in%TBg-o%T(2))
      end if
      ! Gas pressure of the neighbour reservoir: that of the start state of the whole step
      S0=entropy(al,Q0); S1=entropy(VF,Q)
      sig=S1-S0
      if (in%rBl.gt.0.0_WP) sig=sig-hl/in%TBl
      if (in%rBg.gt.0.0_WP) sig=sig-hg/in%TBg
      Pv=0.0_WP
      if (o%dmBv.ne.0.0_WP) then
         p0=pres
         YB=min(max(in%YvB,1.0e-12_WP),1.0_WP-1.0e-12_WP)
         muB=mud(in%TBg,p0,YB)
         sig=sig+o%dmBv*(muB-in%hB/in%TBg)
         mg1=Q(2)
         if (mg1.gt.0.0_WP.and.VF.lt.1.0_WP) then
            Tg1=(Q(4)-Q(8)*gas%q(1)-(Q(2)-Q(8))*gas%q(2))/(Q(8)*gas%cv(1)+(Q(2)-Q(8))*gas%cv(2))
            Y1=min(max(Q(8)/mg1,1.0e-12_WP),1.0_WP-1.0e-12_WP)
            mug=mud(Tg1,(Q(8)*gas%R(1)+(Q(2)-Q(8))*gas%R(2))*Tg1/(1.0_WP-VF),Y1)
            Pv=o%dmBv*(muB-in%hB/in%TBg-(mug-in%hB/Tg1))
         end if
      end if
      rest=(sig-Pv)/abs(S0)
      sig=sig/abs(S0)
   end subroutine balance
   !> Both phases at the gas pressure p, the liquid at p+pj
   subroutine state(Tl,Tg,Y,p,al,pj,Q)
      real(WP), intent(in)  :: Tl,Tg,Y,p,al,pj
      real(WP), intent(out) :: Q(8)
      real(WP) :: Qa(8)
      pres=p
      call make_state(Tl,Tg,Y,p,al,Q)
      if (pj.eq.0.0_WP) return
      call make_state(Tl,Tg,Y,p+pj,al,Qa)
      Q(1)=Qa(1); Q(3)=Qa(3)
   end subroutine state
   subroutine dump(u,m,al,Tl,Tg,p,Y,dx,dt,pj,N,iv,Q0,in,sig)
      integer, intent(in) :: u,m,N,iv
      real(WP), intent(in) :: al,Tl,Tg,p,Y,dx,dt,pj,Q0(8),sig
      type(face_C_input), intent(in) :: in
      write(u,'(a,i0,a,i0,a,f6.3,a,f6.1,a,f7.1,a,es8.1,a,f4.2,a,es8.1,a,es8.1,a,es9.2,a,i0,a,i0,a,es10.2,a,5es16.8,a,3es13.5,a,2f10.3,a,f8.5,a,es13.5,a,es12.4,a,f8.4,a,4es16.8)') &
      &  'model ',m,' case ',ncase,' al=',al,' Tl=',Tl,' Tg=',Tg,' p=',p,' Yv=',Y,' dx=',dx,' dt=',dt,' pj=',pj,' N=',N,' iv=',iv,' sig=',sig,' Q=',Q0(1:4),Q0(8),' rB=',in%rBl,in%rBg,in%rBv, &
      &  ' TB=',in%TBl,in%TBg,' YvB=',in%YvB,' hB=',in%hB,' Hrec=',in%Hrec,' Yrec=',in%Yrec,' AUl,AUg,AUC|A,kap=',in%AUl,in%AUg,merge(in%A,in%AUC,in%plane),merge(in%kap,0.0_WP,in%plane)
      flush(u)
   end subroutine dump
   real(WP) function mud(T,p,Y) result(mu)
      real(WP), intent(in) :: T,p,Y
      real(WP) :: x
      x=Y*gas%R(1)/(Y*gas%R(1)+(1.0_WP-Y)*gas%R(2))
      mu=(gas%cp(1)*T+gas%q(1))/T-(gas%cp(1)*log(T)-gas%R(1)*log(x*p)+gas%qp(1))-(gas%cp(2)*T+gas%q(2))/T+(gas%cp(2)*log(T)-gas%R(2)*log((1.0_WP-x)*p)+gas%qp(2))
   end function mud
   real(WP) function entropy(VF,Q) result(S)
      real(WP), intent(in) :: VF,Q(8)
      real(WP) :: Tl,Tg,p,mk(2)
      integer :: j
      S=0.0_WP
      if (VF.gt.0.0_WP.and.Q(1).gt.0.0_WP) then
         Tl=liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
         p=liq%get_p_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
         S=Q(1)*liq%get_s_from_p_T(p=p,T=Tl,y=[1.0_WP])
      end if
      if (VF.lt.1.0_WP.and.Q(2).gt.0.0_WP) then
         Tg=(Q(4)-Q(8)*gas%q(1)-(Q(2)-Q(8))*gas%q(2))/(Q(8)*gas%cv(1)+(Q(2)-Q(8))*gas%cv(2))
         mk=[Q(8),Q(2)-Q(8)]
         do j=1,2
            if (mk(j).gt.0.0_WP) S=S+mk(j)*(gas%cp(j)*log(Tg)-gas%R(j)*log(mk(j)/(1.0_WP-VF)*gas%R(j)*Tg)+gas%qp(j))
         end do
      end if
   end function entropy
end program test_e
