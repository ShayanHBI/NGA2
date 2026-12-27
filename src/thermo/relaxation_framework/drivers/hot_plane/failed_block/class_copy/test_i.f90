!> coupled_face_step_C with face inputs of the solver's kind: present block (1), get_plane block (2), P0 put in by hand (3)
program test_i
   use precision, only: WP
   use relax_igmix_max_ent_finite_class, only: face_C_input,face_C_output,FACE_C_BOTH,FACE_C_COND,FACE_C_EVAP
   use eos_mod
   implicit none
   real(WP), parameter :: kl=0.65_WP
   type :: tally
      integer  :: n=0,nfail=0,nout(3)=0,nheld=0,ndbl=0,nsig=0,nrest=0,nheat=0,nsigh=0,nbal=0
      real(WP) :: eE=0.0_WP,eM=0.0_WP,sig=huge(1.0_WP),rest=huge(1.0_WP),sigh=huge(1.0_WP)
      character(len=200) :: wE='',wM='',wS='',wR='',wH=''
   end type tally
   type(tally) :: t(5,3)
   integer  :: nf4=0,rn=0,rfail=0,rneg=0
   real(WP) :: rTmin
   integer  :: only_new(5)=0,only_old(5)=0,nP0(5)=0,npr(5)=0,group
   real(WP) :: dP0(5,3)=0.0_WP
   character(len=200) :: wP0(5,3)='',tag
   integer  :: iTl,iTg,ip,iy,ia,ix,id,iv,kN,ipj,kd
   real(WP) :: dxv(2),pv(2),Yv2(2),al3(3)
   ! Plane negatives by N_sub and by decade of dt, liquid temperature range, sub-step emulation
   integer  :: negN(5,3)=0,negd(5,-10:-5)=0,totd(5,-10:-5)=0,nbothneg=0,nTlo(5,2)=0,nem=0
   real(WP) :: Tlmin(5,2)=huge(1.0_WP),Tlmax(5,2)=-huge(1.0_WP),emd=0.0_WP,sigv(3)=0.0_WP,dSw(5)=0.0_WP
   call eos_init()
   open(31,file='fail_g4N.txt')
   open(21,file='fail_g1.txt'); open(24,file='fail_g4.txt'); open(30,file='fail_g5.txt')
   dxv=[1.0e-6_WP,1.0e-5_WP]; pv=[1.0e5_WP,2.0e6_WP]; Yv2=[0.01_WP,0.5_WP]; al3=[0.05_WP,0.5_WP,0.95_WP]
   item4: block
      real(WP), parameter :: ale(3)=[0.001_WP,0.01_WP,0.05_WP],Tle(2)=[340.0_WP,370.0_WP],Tge(2)=[900.0_WP,1800.0_WP]
      real(WP), parameter :: alc(3)=[0.999_WP,0.99_WP,0.95_WP],Yc(3)=[0.5_WP,0.9_WP,1.0_WP],Tgc(2)=[340.0_WP,600.0_WP]
      real(WP), parameter :: dts(4)=[1.0e-8_WP,1.0e-7_WP,1.0e-6_WP,1.0e-5_WP]
      group=4
      do kN=1,4
         negN=0; Tlmin=huge(1.0_WP); nTlo=0; t=tally(); nf4=0; rn=0; rfail=0; rneg=0; rTmin=huge(1.0_WP)
         do iTl=1,2; do iTg=1,2; do ip=1,2; do iy=1,2; do ia=1,3; do ix=1,2; do id=1,4; do iv=1,6
            call run(Tle(iTl),Tge(iTg),pv(ip),Yv2(iy),ale(ia),dxv(ix),dts(id),iv,4**kN,0.0_WP)
         end do; end do; end do; end do; end do; end do; end do; end do
         write(*,'(a,i4,a,2i5,a,2f8.1,a,2es10.2,a,2i5,a,2i5,a,2i5)') 'G4 N_sub',4**kN,' neg present/plane',t(4,1)%nsig,t(4,2)%nsig,' | T_l min',Tlmin(4,:),' | sigma min',t(4,1)%sig,t(4,2)%sig, &
         &  ' | fail',t(4,1:2)%nfail,' | evap',t(4,1)%nout(3),t(4,2)%nout(3),' | N doubled',t(4,1:2)%ndbl
         write(*,'(a,i4,a,i6,a,i5,a,i5,a,f7.1)') 'RN N_sub',4**kN,' block renewed each sub-step: states',rn,' fail',rfail,' heat-only step with sigma<0',rneg,' T_l min',rTmin
      end do
      group=5
      do iTg=1,2; do ip=1,2; do iy=1,3; do ia=1,3; do ix=1,2; do id=1,4; do iv=1,6
         call run(300.0_WP,Tgc(iTg),pv(ip),Yc(iy),alc(ia),dxv(ix),dts(id),iv,1,0.0_WP)
      end do; end do; end do; end do; end do; end do; end do
   end block item4
contains
   !> One state and face set; iv: odd heating / even cooling neighbours; 1,2 receiver (Hrec>0), 3,4 Hrec=0, 5,6 no vapor faces
   subroutine run(Tl,Tg,p,Y,al,dx,dt,iv,Nsub,pj)
      real(WP), intent(in) :: Tl,Tg,p,Y,al,dx,dt,pj
      integer,  intent(in) :: iv,Nsub
      type(face_C_input)  :: in(3)
      type(face_C_output) :: o(3)
      real(WP) :: Q0(8),Q(8,3),VF(3),ag,kg,rhoD,Ul,Ug,kap,A,dl,dg,UC,mdot,TI,Ql,Ah,f,invrC,AI0
      real(WP) :: Tln,Tgn,YB,rgn,rln,Cln,Cgn,Hl,Hg,Hv,Hl_,Hg_,Hv_,Srv,Hrec,Tf,ds,xv,sl,d
      integer  :: ierr(3),ie,ie2,m,kd
      logical  :: okr(3)
      ag=1.0_WP-al
      A=1.0_WP/dx; dl=0.5_WP*al*dx; dg=0.5_WP*ag*dx
      kg=0.03_WP*(Tg/300.0_WP)**0.7_WP; rhoD=3.0e-5_WP*(Tg/300.0_WP)**0.7_WP
      Ul=kl/dl; Ug=kg/dg; kap=rhoD/dg
      call state(Tl,Tg,Y,p,al,pj,Q0)
      ! Neighbours: pure cells across the two normal faces, two owned lateral faces at the cell's temperatures
      if (mod(iv,2).eq.1) then
         Tln=Tl+3.0_WP; Tgn=Tg+0.1_WP*(Tg-Tl); YB=0.5_WP*Y
      else
         Tln=Tl-10.0_WP; Tgn=Tg-0.3_WP*(Tg-Tl); YB=min(1.5_WP*Y,1.0_WP)
      end if
      rln=1.0_WP/((Gl-1.0_WP)*CvL*Tln/(p+pj+Pinf)+Bl)
      rgn=p/((YB*gas%R(1)+(1.0_WP-YB)*gas%R(2))*Tgn)
      Cln=rln*CvL; Cgn=rgn*(YB*gas%cv(1)+(1.0_WP-YB)*gas%cv(2))
      ! Face conductances as face_H, per unit time: pure faces capped by the neighbour's capacity/6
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
      ! Present block
      call r%get_UpsilonC(al,Q0,pj,Ul,Ug,kap,UC,ie,mdot,TI)
      in(1)%AUl=A*Ul; in(1)%AUg=A*Ug; in(1)%AUC=A*UC
      ! Plane block
      r%plane_nonlinear=.true.
      call r%get_plane(al,Q0,pj,Ul,Ug,kap,ie2,mdot,TI,Ql,Ah,f,invrC,AI0=AI0)
      in(2)%block=.true.; in(2)%Ah=A*Ah; in(2)%f=f; in(2)%invrC=invrC/A
      in(2)%AUl=A*Ul; in(2)%AUg=A*Ug
      if (iv.le.2) then
         call r%face_rec_cap_C(al,Q0,pj,in(1)%AUl,in(1)%AUg,in(1)%rBv,dt,Srv,Hrec,ierr(1))
         if (ierr(1).eq.0) then; in(1)%Hrec=Hrec; in(1)%Yrec=Y; end if
         call r%face_rec_cap_C(al,Q0,pj,in(2)%AUl,in(2)%AUg,in(2)%rBv,dt,Srv,Hrec,ierr(2),FCplane=AI0)
         if (ierr(2).eq.0) then; in(2)%Hrec=Hrec; in(2)%Yrec=Y; end if
      end if
      ! P0 by hand with the present block's inputs
      in(3)=in(1)
      xv=Y*gas%R(1)/(Y*gas%R(1)+(1.0_WP-Y)*gas%R(2))
      sl=liq%get_s_from_p_T(p=p+pj,T=Tl,y=[1.0_WP])
      ds=gas%cp(1)*log(Tg)-gas%R(1)*log(xv*p)+gas%qp(1)-sl
      in(3)%block=.true.
      in(3)%Ah=in(1)%AUl*in(1)%AUg/(in(1)%AUl+in(1)%AUg)
      in(3)%f=in(1)%AUl*ds/(in(1)%AUl+in(1)%AUg)
      in(3)%invrC=0.0_WP
      if (in(1)%AUC.gt.0.0_WP) in(3)%invrC=1.0_WP/in(1)%AUC+Tl*ds**2/(in(1)%AUl+in(1)%AUg)
      r%N_sub=Nsub
      write(tag,'(a,i0,a,f6.1,a,f7.1,a,es8.1,a,f4.2,a,f6.3,a,es8.1,a,es8.1,a,i0,a,i0,a,es9.2)') 'g',group,' Tl=',Tl,' Tg=',Tg,' p=',p,' Y=',Y,' al=',al, &
      &  ' dx=',dx,' dt=',dt,' iv=',iv,' Nsub=',Nsub,' pj=',pj
      do m=1,3
         VF(m)=al; Q(:,m)=Q0
         call r%coupled_face_step_C(VF(m),Q(:,m),pj,in(m),dt,o(m),ierr(m))
         if (m.eq.1.and.ie.ne.0) ierr(m)=ie
         if (m.eq.2.and.ie2.ne.0) ierr(m)=ie2
         okr(m)=ierr(m).eq.0
         call check(m,al,Q0,VF(m),Q(:,m),in(m),o(m),okr(m),p,pj,dt)
      end do
      if (group.eq.4.and.iv.ge.3) then
         if (.not.okr(2)) then
            nf4=nf4+1
            if (nf4.eq.1) call dump(31,al,Tl,Tg,p,Y,dx,dt,pj,Nsub,iv,Q0,in(2),0.0_WP)
         end if
         call renew(al,Q0,in(2),pj,dt,Nsub,Ul,Ug,kap,A,Tl)
      end if
      stats: block
         real(WP) :: Te,sc1
         integer :: kd10,kd
         kd=1; if (Nsub.eq.4) kd=2; if (Nsub.eq.16) kd=3
         kd10=nint(log10(dt))
         do m=1,2
            if (.not.okr(m).or.VF(m).le.0.0_WP) cycle
            Te=liq%get_T_from_rho_e(rho=Q(1,m)/VF(m),e=Q(3,m)/Q(1,m),y=[1.0_WP])
            Tlmin(group,m)=min(Tlmin(group,m),Te); Tlmax(group,m)=max(Tlmax(group,m),Te)
            if (Te.lt.min(Tl,in(m)%TBl)-20.0_WP) nTlo(group,m)=nTlo(group,m)+1
         end do
         if (okr(2)) totd(group,kd10)=totd(group,kd10)+1
         if (okr(2).and.sigv(2).lt.-1.0e-12_WP) then
            negN(group,kd)=negN(group,kd)+1
            negd(group,kd10)=negd(group,kd10)+1
            if (sigv(1).lt.-1.0e-12_WP) nbothneg=nbothneg+1
            if (sigv(2).lt.dSw(group)) then
               dSw(group)=sigv(2)
               if (group.eq.1.or.group.eq.4) call dump(20+group,al,Tl,Tg,p,Y,dx,dt,pj,Nsub,iv,Q0,in(2),sigv(2))
            end if
         end if
         if (group.eq.5.and..not.okr(1)) call dump(30,al,Tl,Tg,p,Y,dx,dt,pj,Nsub,iv,Q0,in(1),0.0_WP)
         ! Present block with N_sub>1 against N_sub single steps with P0 put in by hand at each new state (no Hrec)
         if (group.eq.2.or.group.eq.3) then
            if (Nsub.gt.1.and.iv.ge.3.and.okr(1)) then
               if (o(1)%nsub.eq.Nsub) call emulate(al,Q0,in(1),pj,dt,Nsub,VF(1),Q(:,1),Tg)
            end if
         end if
      end block stats
      if (.not.okr(2).and.okr(1)) then
         only_new(group)=only_new(group)+1
         if (only_new(group).le.3) write(*,'(a,a)') 'PLANE-ONLY FAIL ',trim(tag)
      end if
      if (.not.okr(1).and.okr(2)) only_old(group)=only_old(group)+1
      ! Difference of the P0 run from the present run
      if (okr(1).neqv.okr(3)) then
         nP0(group)=nP0(group)+1
      else if (okr(1)) then
         if (o(1)%outcome.ne.o(3)%outcome) nP0(group)=nP0(group)+1
         d=max(abs(VF(3)-VF(1)),abs(Q(1,3)-Q(1,1))/(Q0(1)+Q0(2)),abs(Q(2,3)-Q(2,1))/(Q0(1)+Q0(2)),abs(Q(8,3)-Q(8,1))/(Q0(1)+Q0(2)), &
         &     maxval(abs(Q(3:4,3)-Q(3:4,1)))/max(abs(Q0(3)),abs(Q0(4))),maxval(abs(o(3)%T-o(1)%T))/Tg,maxval(abs(o(3)%w-o(1)%w)))
         kd=1; if (Nsub.eq.4.or.o(1)%nsub.gt.1) kd=2; if (Nsub.eq.16) kd=3
         if (d.gt.dP0(group,kd)) then; dP0(group,kd)=d; wP0(group,kd)=tag; end if
         if (kd.eq.1.and.d.gt.1.0e-9_WP) npr(group)=npr(group)+1
      end if
   end subroutine run
   subroutine renew(al,Q0,in,pj,dt,N,Ul,Ug,kap,A,Tl0)
      real(WP), intent(in) :: al,Q0(8),pj,dt,Ul,Ug,kap,A,Tl0
      type(face_C_input), intent(in) :: in
      integer, intent(in) :: N
      type(face_C_input)  :: ih
      type(face_C_output) :: oh
      real(WP) :: VF,Q(8),mdot,TI,Ql,Ah,f,invrC,S0,S,sig,Te,Vs,Qs(8)
      integer :: k,ie,Ns
      logical :: neg
      VF=al; Q=Q0; neg=.false.
      Ns=r%N_sub; r%N_sub=1
      rn=rn+1
      do k=1,N
         call r%get_plane(VF,Q,pj,Ul,Ug,kap,ie,mdot,TI,Ql,Ah,f,invrC)
         if (ie.ne.0) exit
         ih=in; ih%Ah=A*Ah; ih%f=f; ih%invrC=invrC/A
         if (ih%Yrec.lt.0.0_WP) ih%Yrec=Q0(8)/Q0(2)
         Vs=VF; Qs=Q
         S0=entropy(VF,Q)
         call r%coupled_face_step_C(VF,Q,pj,ih,dt/real(N,WP),oh,ie)
         if (ie.ne.0) exit
         sig=entropy(VF,Q)-S0-dt/real(N,WP)*(ih%rBl*(oh%w(1)*ih%TBl-oh%T(1))/ih%TBl+ih%rBg*(oh%w(2)*ih%TBg-oh%T(2))/ih%TBg)
         if (ih%rBv.eq.0.0_WP.and.sig.lt.-1.0e-12_WP*abs(S0)) neg=.true.
         if (VF.gt.0.0_WP) then
            Te=liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
            rTmin=min(rTmin,Te)
         end if
         if (oh%outcome.ne.FACE_C_BOTH) exit
      end do
      r%N_sub=Ns
      if (ie.ne.0) rfail=rfail+1
      if (neg) rneg=rneg+1
   end subroutine renew
   subroutine emulate(al,Q0,in,pj,dt,N,VF1,Q1,Tg)
      real(WP), intent(in) :: al,Q0(8),pj,dt,VF1,Q1(8),Tg
      type(face_C_input), intent(in) :: in
      integer, intent(in) :: N
      type(face_C_input)  :: ih
      type(face_C_output) :: oh
      real(WP) :: VF,Q(8),Tl,pl,Tgs,pg,sl,ds,xv,d
      integer :: k,ie,Ns
      VF=al; Q=Q0
      Ns=r%N_sub; r%N_sub=1
      do k=1,N
         Tl=liq%get_T_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP]); pl=liq%get_p_from_rho_e(rho=Q(1)/VF,e=Q(3)/Q(1),y=[1.0_WP])
         sl=liq%get_s_from_p_T(p=pl,T=Tl,y=[1.0_WP])
         Tgs=(Q(4)-Q(8)*gas%q(1)-(Q(2)-Q(8))*gas%q(2))/(Q(8)*gas%cv(1)+(Q(2)-Q(8))*gas%cv(2))
         pg=(Q(8)*gas%R(1)+(Q(2)-Q(8))*gas%R(2))*Tgs/(1.0_WP-VF)
         xv=Q(8)*gas%R(1)/(Q(8)*gas%R(1)+(Q(2)-Q(8))*gas%R(2))
         ds=gas%cp(1)*log(Tgs)-gas%R(1)*log(xv*pg)+gas%qp(1)-sl
         ih=in; ih%block=.true.
         ih%Ah=in%AUl*in%AUg/(in%AUl+in%AUg)
         ih%f=in%AUl*ds/(in%AUl+in%AUg)
         ih%invrC=0.0_WP
         if (in%AUC.gt.0.0_WP) ih%invrC=1.0_WP/in%AUC+Tl*ds**2/(in%AUl+in%AUg)
         ! Yrec unset: the start Y_v of the whole step
         if (ih%Yrec.lt.0.0_WP) ih%Yrec=Q0(8)/Q0(2)
         call r%coupled_face_step_C(VF,Q,pj,ih,dt/real(N,WP),oh,ie)
         if (ie.ne.0.or.oh%outcome.ne.FACE_C_BOTH) exit
      end do
      r%N_sub=Ns
      if (ie.ne.0.or.oh%outcome.ne.FACE_C_BOTH) return
      nem=nem+1
      d=max(abs(VF-VF1),abs(Q(1)-Q1(1))/(Q0(1)+Q0(2)),abs(Q(8)-Q1(8))/(Q0(1)+Q0(2)),maxval(abs(Q(3:4)-Q1(3:4)))/max(abs(Q0(3)),abs(Q0(4))))
      emd=max(emd,d)
   end subroutine emulate
   subroutine dump(u,al,Tl,Tg,p,Y,dx,dt,pj,N,iv,Q0,in,sig)
      integer, intent(in) :: u,N,iv
      real(WP), intent(in) :: al,Tl,Tg,p,Y,dx,dt,pj,Q0(8),sig
      type(face_C_input), intent(in) :: in
      rewind(u)
      write(u,'(a,f6.3,a,f6.1,a,f7.1,a,es8.1,a,f4.2,a,es8.1,a,es8.1,a,es9.2,a,i0,a,i0,a,es10.2)') 'al=',al,' Tl=',Tl,' Tg=',Tg,' p=',p,' Yv=',Y,' dx=',dx,' dt=',dt,' pj=',pj,' Nsub=',N,' iv=',iv,' sigma/|S|=',sig
      write(u,'(a,5es16.8)') 'Q(1,2,3,4,8)=',Q0(1:4),Q0(8)
      write(u,'(a,3es13.5,a,2f10.3,a,f8.5,a,es13.5,a,es12.4,a,f8.4)') 'rBl,rBg,rBv=',in%rBl,in%rBg,in%rBv,' TBl,TBg=',in%TBl,in%TBg,' YvB=',in%YvB,' hB=',in%hB,' Hrec=',in%Hrec,' Yrec=',in%Yrec
      if (in%block) write(u,'(a,3es16.8)') 'block: Ah,f,invrC=',in%Ah,in%f,in%invrC
      if (.not.in%block) write(u,'(a,3es16.8)') 'present: AUl,AUg,AUC=',in%AUl,in%AUg,in%AUC
      flush(u)
   end subroutine dump
   !> Both phases at the gas pressure p, the liquid at p+pj
   subroutine state(Tl,Tg,Y,p,al,pj,Q)
      real(WP), intent(in)  :: Tl,Tg,Y,p,al,pj
      real(WP), intent(out) :: Q(8)
      real(WP) :: Qa(8),Qb(8)
      call make_state(Tl,Tg,Y,p,al,Q)
      if (pj.eq.0.0_WP) return
      call make_state(Tl,Tg,Y,p+pj,al,Qa)
      Q(1)=Qa(1); Q(3)=Qa(3)
   end subroutine state
   !> Balances and entropy production of cell plus neighbour reservoirs
   subroutine check(m,al,Q0,VF,Q,in,o,ok,p,pj,dt)
      integer,  intent(in) :: m
      real(WP), intent(in) :: al,Q0(8),VF,Q(8),p,pj,dt
      type(face_C_input),  intent(in) :: in
      type(face_C_output), intent(in) :: o
      logical,  intent(in) :: ok
      real(WP) :: E0,E1,hl,hg,hv,sc,eE,eM,S0,S1,sig,rest,Pv,dh,dsB,pkv,pka,Tg1,YB,mg1,Y1,muB,mug
      sigv(m)=0.0_WP
      t(group,m)%n=t(group,m)%n+1
      if (.not.ok) then
         t(group,m)%nfail=t(group,m)%nfail+1
         if (m.eq.1.and.group.eq.5) write(*,'(a,i0,1x,a)') 'FAIL model ',m,trim(tag)
         return
      end if
      t(group,m)%nout(o%outcome+1)=t(group,m)%nout(o%outcome+1)+1
      if (o%nheld.gt.0) t(group,m)%nheld=t(group,m)%nheld+1
      if (o%nsub.gt.r%N_sub) t(group,m)%ndbl=t(group,m)%ndbl+1
      E0=Q0(3)+Q0(4)+pj*al; E1=Q(3)+Q(4)+pj*VF
      hl=dt*in%rBl*(o%w(1)*in%TBl-o%T(1)); hg=dt*in%rBg*(o%w(2)*in%TBg-o%T(2)); hv=in%hB*o%dmBv
      sc=max(abs(Q0(3)),abs(Q0(4)),abs(Q(3)),abs(Q(4)),abs(hl),abs(hg),abs(hv))
      eE=abs(E1-E0-(hl+hg+hv))/sc
      ! total, liquid+vapor against dm_Bv, dm_Bv against the weighted Y_v
      eM=max(abs(Q(1)+Q(2)-Q0(1)-Q0(2)),abs(Q(1)+Q(8)-Q0(1)-Q0(8)-o%dmBv),abs(o%dmBv-dt*in%rBv*(o%w(2)*in%YvB-o%Yv)))/(Q0(1)+Q0(2))
      if (eE.gt.t(group,m)%eE) then; t(group,m)%eE=eE; t(group,m)%wE=tag; end if
      if (eM.gt.t(group,m)%eM) then; t(group,m)%eM=eM; t(group,m)%wM=tag; end if
      if (eE.gt.1.0e-12_WP.or.eM.gt.1.0e-12_WP) t(group,m)%nbal=t(group,m)%nbal+1
      ! Reservoirs at TBl, TBg, YvB and p: heat at their temperature, vapor against air with h^B (eq. vf_dS)
      S0=entropy(al,Q0); S1=entropy(VF,Q)
      sig=S1-S0
      if (in%rBl.gt.0.0_WP) sig=sig-hl/in%TBl
      if (in%rBg.gt.0.0_WP) sig=sig-hg/in%TBg
      Pv=0.0_WP
      if (o%dmBv.ne.0.0_WP) then
         YB=min(max(in%YvB,1.0e-12_WP),1.0_WP-1.0e-12_WP)
         muB=mud(in%TBg,p,YB)
         ! Reservoir: -h^B/T+(mu_v-mu_a)/T per unit vapor given to the cell
         sig=sig+o%dmBv*(muB-in%hB/in%TBg)
         ! The same term of the cell at its end gas state, for the split sigma=rest+Pv
         mg1=Q(2)
         if (mg1.gt.0.0_WP.and.VF.lt.1.0_WP) then
            Tg1=(Q(4)-Q(8)*gas%q(1)-(Q(2)-Q(8))*gas%q(2))/(Q(8)*gas%cv(1)+(Q(2)-Q(8))*gas%cv(2))
            Y1=min(max(Q(8)/mg1,1.0e-12_WP),1.0_WP-1.0e-12_WP)
            mug=mud(Tg1,(Q(8)*gas%R(1)+(Q(2)-Q(8))*gas%R(2))*Tg1/(1.0_WP-VF),Y1)
            Pv=o%dmBv*(muB-in%hB/in%TBg-(mug-in%hB/Tg1))
         end if
      end if
      rest=sig-Pv
      sig=sig/abs(S0); rest=rest/abs(S0)
      sigv(m)=sig
      if (sig.lt.t(group,m)%sig) then; t(group,m)%sig=sig; t(group,m)%wS=tag; end if
      if (rest.lt.t(group,m)%rest) then; t(group,m)%rest=rest; t(group,m)%wR=tag; end if
      if (sig.lt.-1.0e-12_WP) t(group,m)%nsig=t(group,m)%nsig+1
      if (rest.lt.-1.0e-12_WP) t(group,m)%nrest=t(group,m)%nrest+1
      if (in%rBv.eq.0.0_WP) then
         t(group,m)%nheat=t(group,m)%nheat+1
         if (sig.lt.t(group,m)%sigh) then; t(group,m)%sigh=sig; t(group,m)%wH=tag; end if
         if (sig.lt.-1.0e-12_WP) t(group,m)%nsigh=t(group,m)%nsigh+1
      end if
   end subroutine check
   !> (mu_v-mu_a)/T of the gas at (T,p,Y)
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
   subroutine report()
      integer :: g,m
      character(len=8), parameter :: nm(3)=['present ','plane   ','P0hand  ']
      do g=1,5
         write(*,'(a,i0,a,i0,a,i0,a,i0,a,3es9.1,a,i0)') '== group ',g,' plane-only fails ',only_new(g),' present-only fails ',only_old(g), &
         &  ' | P0 vs present: outcome mismatch ',nP0(g),', max diff N=1,4,16:',dP0(g,:),' ; N=1 diff>1e-9: ',npr(g)
         do m=1,3
            write(*,'(a8,a,i6,a,i4,a,3i6,a,i5,a,i4,a,es8.1,a,es8.1,a,i4)') nm(m),' n=',t(g,m)%n,' fail=',t(g,m)%nfail,' both/cond/evap=',t(g,m)%nout,' held=',t(g,m)%nheld,' Ndbl=',t(g,m)%ndbl, &
            &  ' eE=',t(g,m)%eE,' eM=',t(g,m)%eM,' bal>1e-12:',t(g,m)%nbal
            write(*,'(a,es10.2,a,i5,a,es10.2,a,i5,a,es10.2,a,i5,a,i5)') '        sigma/|S| min',t(g,m)%sig,' n<-1e-12',t(g,m)%nsig,' | without vapor-face term',t(g,m)%rest,' n',t(g,m)%nrest, &
            &  ' | vapor faces off',t(g,m)%sigh,' n',t(g,m)%nsigh,' of',t(g,m)%nheat
            if (t(g,m)%eE.gt.1.0e-12_WP) write(*,'(a,a)') '        worst E: ',trim(t(g,m)%wE)
            if (t(g,m)%eM.gt.1.0e-12_WP) write(*,'(a,a)') '        worst M: ',trim(t(g,m)%wM)
            if (t(g,m)%nsig.gt.0) write(*,'(a,a)') '        worst sigma: ',trim(t(g,m)%wS)
            if (t(g,m)%nrest.gt.0) write(*,'(a,a)') '        worst rest: ',trim(t(g,m)%wR)
            if (t(g,m)%nsigh.gt.0) write(*,'(a,a)') '        worst faces-off: ',trim(t(g,m)%wH)
         end do
         do m=1,3
            if (dP0(g,m).gt.1.0e-9_WP) write(*,'(a,i0,a,a)') '        worst P0 diff kN=',m,': ',trim(wP0(g,m))
         end do
      end do
   end subroutine report
end program test_i
