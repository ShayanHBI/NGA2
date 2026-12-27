!> NGA2's class routines coupled_face_step_C, face_rec_cap_C, get_UpsilonC against vfc_step_mod; argument: folder of the ref files
program test_class_C
   use precision,                             only: WP
   use, intrinsic :: iso_fortran_env,         only: int64
   use nasg_class,                            only: nasg
   use igmix_class,                           only: igmix
   use relax_igmix_nasg_max_ent_finite_class, only: relax_igmix_nasg_max_ent_finite
   use relax_igmix_max_ent_finite_class,      only: face_C_input,face_C_output,FACE_C_BOTH,FACE_C_COND,FACE_C_EVAP,FACE_C_FAIL
   use thermorelax_class,                     only: RELAX_OK
   use, intrinsic :: ieee_exceptions
   use vfc_step_mod
   implicit none

   type(nasg),  target :: liq
   type(igmix), target :: gas
   type(relax_igmix_nasg_max_ent_finite) :: r

   !> Largest difference of one quantity of one group; limit<0: information only
   type :: stat
      character(len=30) :: group='',q=''
      character(len=40) :: state=''
      integer  :: n=0
      real(WP) :: worst=0.0_WP,limit=-1.0_WP
   end type stat
   type(stat) :: st(300)
   integer    :: ns=0,nmismatch=0
   character(len=512) :: dir
   integer(int64) :: seed=20261222_int64

   !> One class run: start and end per unit volume, output and weighted-output errors
   type :: crun
      type(face_C_output) :: o
      integer  :: ierr=0
      real(WP) :: VF=0.0_WP,Q(8)=0.0_WP,y(7)=0.0_WP,V=1.0_WP
      real(WP) :: eE=0.0_WP,eM=0.0_WP,eA=0.0_WP,eB=0.0_WP,ew=0.0_WP
   end type crun

   call get_command_argument(1,dir)
   if (len_trim(dir).eq.0) dir='.'

   ! EOS of chk_rowC.py
   call liq%initialize(gamma=1.19_WP,pinf=6.217e8_WP,b=6.7212e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='liquid')
   liq%brhomax=1.0e10_WP
   call gas%initialize(gamma=[1.47_WP,1.4_WP],cv=[955.0_WP,717.5_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call vfc_init(liq,gas)
   call r%initialize(liq=liq,gas=gas,indV=1,indA=2)

   call test_dbl()
   call test_evap()
   call test_evaprest()
   call test_seed()
   call test_capC()
   call test_film()
   call test_random()
   call summary()

contains

   !> Non-finite test on the bits, valid under -ffast-math
   logical function bad(x)
      real(WP), intent(in) :: x
      integer(int64), parameter :: mask=int(z'7FF0000000000000',int64)
      bad=iand(transfer(x,0_int64),mask).eq.mask
   end function bad

   !> Record a difference
   subroutine add(group,q,limit,diff,state)
      character(len=*), intent(in) :: group,q,state
      real(WP),         intent(in) :: limit,diff
      integer  :: i,k
      real(WP) :: d
      d=diff
      if (bad(d)) d=huge(1.0_WP)
      k=0
      do i=1,ns
         if (st(i)%group.eq.group.and.st(i)%q.eq.q) k=i
      end do
      if (k.eq.0) then
         ns=ns+1
         k=ns
         st(k)%group=group
         st(k)%q=q
         st(k)%limit=limit
         st(k)%state=state
      end if
      st(k)%n=st(k)%n+1
      if (d.gt.st(k)%worst) then
         st(k)%worst=d
         st(k)%state=state
      end if
   end subroutine add

   real(WP) function rel(a,b)
      real(WP), intent(in) :: a,b
      rel=abs(a-b)
      if (b.ne.0.0_WP) rel=rel/abs(b)
   end function rel

   subroutine open_ref(file,u,n)
      character(len=*), intent(in)  :: file
      integer,          intent(out) :: u,n
      open(newunit=u,file=trim(dir)//'/'//file,status='old',action='read')
      read(u,*) n
   end subroutine open_ref

   type(vfc_input) function make_input(inp,Hrec) result(in)
      real(WP), intent(in) :: inp(11),Hrec
      in%AUl=inp(1); in%AUg=inp(2); in%AUC=inp(3)
      in%rBl=inp(4); in%rBg=inp(5); in%rBv=inp(6)
      in%TBl=inp(7); in%TBg=inp(8); in%YvB=inp(9)
      in%hB=inp(10); in%pj=inp(11); in%Hrec=Hrec
   end function make_input

   !> Extensive state to the class layout per unit volume
   subroutine pack_state(x,V,VF,Q)
      real(WP), intent(in)  :: x(7)
      real(WP), intent(out) :: V,VF,Q(8)
      V=x(1)+x(4)
      VF=x(1)/V
      Q=0.0_WP
      Q(1)=x(3)/V
      Q(2)=(x(6)+x(7))/V
      Q(3)=x(2)/V
      Q(4)=x(5)/V
      Q(8)=x(6)/V
   end subroutine pack_state

   !> Reference input to the class input per unit volume
   type(face_C_input) function face_input(in,V) result(f)
      type(vfc_input), intent(in) :: in
      real(WP),        intent(in) :: V
      f%AUl=in%AUl/V; f%AUg=in%AUg/V; f%AUC=in%AUC/V
      f%rBl=in%rBl/V; f%rBg=in%rBg/V; f%rBv=in%rBv/V
      f%TBl=in%TBl; f%TBg=in%TBg; f%YvB=in%YvB
      f%hB=in%hB; f%Hrec=in%Hrec/V
   end function face_input

   !> One class step from (VF,Q) with the errors of the weighted outputs
   subroutine class_step(VF0,Q0,f,pj,dt,Nsub,c)
      real(WP),           intent(in)  :: VF0,Q0(8),pj,dt
      type(face_C_input), intent(in)  :: f
      integer,            intent(in)  :: Nsub
      type(crun),         intent(out) :: c
      real(WP) :: E0,E1,hl,hg,hv,sc,w(2),dB
      c%VF=VF0; c%Q=Q0
      r%N_sub=Nsub
      call r%coupled_face_step_C(c%VF,c%Q,pj,f,dt,c%o,c%ierr)
      if (c%o%outcome.eq.FACE_C_FAIL) return
      E0=Q0(3)+Q0(4)+pj*VF0
      E1=c%Q(3)+c%Q(4)+pj*c%VF
      hl=dt*f%rBl*(c%o%w(1)*f%TBl-c%o%T(1))
      hg=dt*f%rBg*(c%o%w(2)*f%TBg-c%o%T(2))
      hv=f%hB*c%o%dmBv
      sc=max(abs(Q0(3)),abs(Q0(4)),abs(c%Q(3)),abs(c%Q(4)),abs(hl),abs(hg),abs(hv))
      c%eE=abs(E1-E0-(hl+hg+hv))/sc
      ! m_l+m_v against dm_Bv, m_a against -dm_Bv, dm_Bv against the weighted Y_v
      c%eM=abs((c%Q(1)+c%Q(8))-(Q0(1)+Q0(8))-c%o%dmBv)/(Q0(1)+Q0(2))
      c%eA=abs((c%Q(2)-c%Q(8))-(Q0(2)-Q0(8))+c%o%dmBv)/max(Q0(2),c%Q(2))
      dB=dt*f%rBv*(c%o%w(2)*f%YvB-c%o%Yv)
      c%eB=abs(c%o%dmBv-dB)/(Q0(2)+dt*f%rBv)
      w=[1.0_WP,1.0_WP]
      if (c%o%outcome.eq.FACE_C_COND) w(2)=c%o%dtp/dt
      if (c%o%outcome.eq.FACE_C_EVAP) w(1)=c%o%dtp/dt
      c%ew=max(abs(c%o%w(1)-w(1)),abs(c%o%w(2)-w(2)),-minval(c%o%w),maxval(c%o%w)-1.0_WP)
   end subroutine class_step

   !> Reference (restore on) against the class for one state
   subroutine compare(group,name,x,in,dt,Nsub)
      character(len=*), intent(in) :: group,name
      real(WP),         intent(in) :: x(7),dt
      type(vfc_input),  intent(in) :: in
      integer,          intent(in) :: Nsub
      type(vfc_output) :: o
      type(crun) :: c
      real(WP) :: V,VF,Q(8),Um,mt,y(7),d(7),own(3),Vg
      integer  :: k
      character(len=40) :: tag
      call vfc_step(x,in,dt,Nsub,.true.,o)
      call pack_state(x,V,VF,Q)
      call class_step(VF,Q,face_input(in,V),in%pj,dt,Nsub,c)
      y=[c%VF*V,c%Q(3)*V,c%Q(1)*V,(1.0_WP-c%VF)*V,c%Q(4)*V,c%Q(8)*V,(c%Q(2)-c%Q(8))*V]
      write(tag,'(a,a,i0)') trim(name),' N=',Nsub
      if (c%o%outcome.ne.o%outcome.or.c%o%nheld.ne.o%nheld.or.c%o%nsub.ne.o%nsub) then
         nmismatch=nmismatch+1
         call add(group,'outcome/held/nsub',1.0e-12_WP,1.0_WP,tag)
         write(*,'(a40,a,6i4)') tag,' MISMATCH outcome,nheld,nsub class | ref',c%o%outcome,c%o%nheld,c%o%nsub,o%outcome,o%nheld,o%nsub
         return
      end if
      call add(group,'outcome/held/nsub',1.0e-12_WP,0.0_WP,tag)
      if (o%outcome.eq.VFC_FAIL) then
         ! Both failed: the class must return its start state
         call add(group,'start returned',1.0e-12_WP,merge(0.0_WP,1.0_WP,c%VF.eq.VF.and.all(c%Q.eq.Q)),tag)
         write(*,'(a40,a,i2,a,i3)') tag,' out',o%outcome,' (both fail) nsub',o%nsub
         return
      end if
      call conserv('conserv. refs',c,tag)
      Um=max(abs(o%x(2)),abs(o%x(5)))
      mt=x(3)+x(6)+x(7)
      d=0.0_WP
      d(1)=abs(y(1)-o%x(1))/V
      if (o%outcome.ne.VFC_EVAP) then
         d(2)=abs(y(2)-o%x(2))/Um
         d(3)=abs(y(3)-o%x(3))/mt
      end if
      if (o%outcome.ne.VFC_COND) then
         d(4)=abs(y(5)-o%x(5))/Um
         d(5)=abs(y(6)-o%x(6))/mt
         d(6)=abs(y(7)-o%x(7))/mt
      end if
      d(7)=rel(c%o%dtp,o%dtp)
      call add(group,'V_l',1.0e-12_WP,d(1),tag)
      call add(group,'U_l',1.0e-12_WP,d(2),tag)
      call add(group,'m_l',1.0e-12_WP,d(3),tag)
      call add(group,'U_g',1.0e-12_WP,d(4),tag)
      call add(group,'m_v',1.0e-12_WP,d(5),tag)
      call add(group,'m_a',1.0e-12_WP,d(6),tag)
      call add(group,'dtp',1.0e-12_WP,d(7),tag)
      ! Gas quantities against their own values (information)
      own=0.0_WP
      if (o%outcome.ne.VFC_COND) then
         do k=1,3
            if (o%x(4+k).ne.0.0_WP) own(k)=rel(y(4+k),o%x(4+k))
         end do
         call add('own-value '//group,'U_g',-1.0_WP,own(1),tag)
         call add('own-value '//group,'m_v',-1.0_WP,own(2),tag)
         call add('own-value '//group,'m_a',-1.0_WP,own(3),tag)
      end if
      Vg=(x(4))/V
      if (maxval(d).gt.1.0e-12_WP) call explain(tag,x,in,dt,Nsub,o,c,y,d)
      write(*,'(a40,a,i2,a,i2,a,i3,a,es9.2,a,7es9.1,a,3es8.1)') tag,' out',o%outcome,' held',o%nheld,' nsub',o%nsub,' ag',Vg,&
      &  ' d',d,' | own Ug mv ma',own
   end subroutine compare

   !> Numbers of a state beyond the limit: the reference's own change under one-ulp changes of x, and the face-heat round-off
   subroutine explain(tag,x,in,dt,Nsub,o,c,y,d)
      character(len=*), intent(in) :: tag
      real(WP),         intent(in) :: x(7),dt,y(7),d(7)
      type(vfc_input),  intent(in) :: in
      integer,          intent(in) :: Nsub
      type(vfc_output), intent(in) :: o
      type(crun),       intent(in) :: c
      type(vfc_output) :: p
      real(WP) :: xp(7),s(7),Um,mt,V,noise
      integer  :: k,dirk
      V=x(1)+x(4)
      Um=max(abs(o%x(2)),abs(o%x(5)))
      mt=x(3)+x(6)+x(7)
      s=0.0_WP
      do k=1,7
         do dirk=-1,1,2
            xp=x
            xp(k)=x(k)*(1.0_WP+real(dirk,WP)*epsilon(1.0_WP))
            call vfc_step(xp,in,dt,Nsub,.true.,p)
            if (p%outcome.ne.o%outcome) cycle
            s=max(s,[abs(p%x(1)-o%x(1))/V,abs(p%x(2)-o%x(2))/Um,abs(p%x(3)-o%x(3))/mt,abs(p%x(5)-o%x(5))/Um,&
            &        abs(p%x(6)-o%x(6))/mt,abs(p%x(7)-o%x(7))/mt,rel(p%dtp,o%dtp)])
         end do
      end do
      noise=epsilon(1.0_WP)*dt*(in%rBl*in%TBl+in%rBg*in%TBg)/Um
      write(*,'(4x,a,7es9.1)') 'class-ref d         ',d
      write(*,'(4x,a,7es9.1)') 'ref under 1-ulp x   ',s
      write(*,'(4x,a,es10.3,a,es10.3,a,es10.3,a,es10.3)') 'eps*dt*(rBl*TBl+rBg*TBg)/U ',noise,&
      &  '  (1-VF)/(Vg/V)-1 ',(1.0_WP-x(1)/V)/(x(4)/V)-1.0_WP,'  Tl diff ',c%o%T(1)-o%Tl,' Tg diff ',c%o%T(2)-o%Tg
      write(*,'(4x,a,es24.16,a,es24.16,a,es24.16,a,es24.16)') 'U_g class ',y(5),' ref ',o%x(5),' dtp/dt class ',c%o%dtp/dt,' ref ',o%dtp/dt
   end subroutine explain

   !> Errors of the weighted outputs of one successful class run
   subroutine conserv(group,c,tag)
      character(len=*), intent(in) :: group,tag
      type(crun),       intent(in) :: c
      call add(group,'energy',1.0e-12_WP,c%eE,tag)
      call add(group,'m_l+m_v=dmBv',1.0e-12_WP,c%eM,tag)
      call add(group,'m_a=-dmBv',1.0e-12_WP,c%eA,tag)
      call add(group,'dmBv=weighted Yv',1.0e-12_WP,c%eB,tag)
      call add(group,'w',1.0e-12_WP,c%ew,tag)
   end subroutine conserv

   subroutine test_dbl()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt
      call open_ref('ref_dbl.txt',u,n)
      write(*,'(a)') '=== dbl: d = V_l U_l m_l U_g m_v m_a dtp'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub
         call compare('dbl',name,x,make_input(inp,Hrec),dt,1)
      end do
      close(u)
   end subroutine test_dbl

   subroutine test_evap()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt
      call open_ref('ref_evap.txt',u,n)
      write(*,'(a)') '=== evap'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub
         call compare('evap',name,x,make_input(inp,Hrec),dt,1)
      end do
      close(u)
   end subroutine test_evap

   subroutine test_evaprest()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt
      call open_ref('ref_evaprest.txt',u,n)
      write(*,'(a)') '=== evaprest'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub
         call compare('evaprest',name,x,make_input(inp,Hrec),dt,1)
      end do
      close(u)
   end subroutine test_evaprest

   subroutine test_seed()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt
      call open_ref('ref_seed.txt',u,n)
      write(*,'(a)') '=== seed'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub
         call compare('seed',name,x,make_input(inp,Hrec),dt,1)
      end do
      close(u)
   end subroutine test_seed

   !> Cap (check 3) and the capped and uncapped steps with N_sub=1 and 8
   subroutine test_capC()
      integer :: u,n,i,k,Nsub,noRule,ierr
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt,HF,V,VF,Q(8),h,hc,mg0
      type(vfc_input) :: in,in0
      logical :: flag
      call open_ref('ref_capC.txt',u,n)
      write(*,'(a)') '=== capC: cap h_ref/mg0 (rule on, off), rel. diff of the class cap'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub,HF,noRule
         in=make_input(inp,0.0_WP)
         mg0=x(6)+x(7)
         call pack_state(x,V,VF,Q)
         do k=0,1
            flag=k.eq.1
            h=rec_cap(x,in,dt,HF,no_condlim=flag)
            call r%face_rec_cap_C(VF,Q,in%pj,in%AUl/V,in%AUg/V,in%rBv/V,dt,HF/V,hc,ierr,no_condlim=flag)
            if (ierr.ne.RELAX_OK) write(*,'(a40,a,i3)') name,' face_rec_cap_C ierr',ierr
            call add('rec cap',merge('rule off','rule on ',flag),1.0e-12_WP,abs(hc*V-h)/mg0,name)
            call add('rec cap',merge('rel off ','rel on  ',flag),1.0e-12_WP,rel(hc*V,h),name)
            write(*,'(a40,a,l2,a,es14.6,a,es9.2)') name,' no_condlim',flag,' h/mg0',h/mg0,' d',abs(hc*V-h)/mg0
         end do
         ! With the cap of the file state (the condlim rule left out where the file says so)
         in=make_input(inp,rec_cap(x,in,dt,HF,no_condlim=noRule.eq.1))
         in0=make_input(inp,0.0_WP)
         call compare('capC n=1',name,x,in,dt,1)
         call compare('capC n=8',name,x,in,dt,8)
         call compare('capC Hrec=0 n=1',name,x,in0,dt,1)
         call compare('capC Hrec=0 n=8',name,x,in0,dt,8)
      end do
      close(u)
   end subroutine test_capC

   !> Cell with VF=0.5 and p_l=p_g=p
   subroutine film_cell(Tl,Tg,Y,p,VF,Q)
      real(WP), intent(in)  :: Tl,Tg,Y,p
      real(WP), intent(out) :: VF,Q(8)
      VF=0.5_WP
      Q=0.0_WP
      Q(1)=VF*liq%get_rho_from_p_T(p=p,T=Tl,y=[1.0_WP])
      Q(2)=(1.0_WP-VF)*gas%get_rho_from_p_T(p=p,T=Tg,y=[Y,1.0_WP-Y])
      Q(3)=Q(1)*liq%get_e_from_p_T(p=p,T=Tl,y=[1.0_WP])
      Q(4)=Q(2)*gas%get_e_from_p_T(p=p,T=Tg,y=[Y,1.0_WP-Y])
      Q(8)=Q(2)*Y
   end subroutine film_cell

   subroutine test_film()
      integer :: u,n,i,ierr,ierr2,k
      character(len=40) :: name
      real(WP) :: Tl,Tg,Y,eps,p,kap,AUl,AUg,m,UC,TI,mdot,Ups,Tpl,cm,cU,cT,VF,Q(8),F0,d(3),df(3),lo,hi,mid
      real(WP), parameter :: Tls(3)=[340.0_WP,330.0_WP,350.0_WP],Tgs(3)=[360.0_WP,400.0_WP,900.0_WP]
      call open_ref('ref_film.txt',u,n)
      write(*,'(a)') '=== film: class mdot, UC, TI; rel. diff to get_UC; to the file; |F_C,I(0)|/(R_v T_g)'
      do i=1,n
         read(u,*) name,Tl,Tg,Y,eps,p,kap,AUl,AUg,m,UC,TI
         call get_UC(Tl,Tg,Y,p,AUl,AUg,kap,eps,mdot,Ups,Tpl,ierr)
         call film_cell(Tl,Tg,Y,p,VF,Q)
         r%accom=eps
         call r%get_UpsilonC(VF,Q,0.0_WP,AUl,AUg,kap,cU,ierr2,mdot=cm,TI=cT)
         if (ierr.ne.0.or.ierr2.ne.RELAX_OK) write(*,'(a40,a,2i3)') name,' ierr ref, class',ierr,ierr2
         d=[rel(cm,mdot),rel(cU,Ups),rel(cT,Tpl)]
         df=[rel(cm,m),rel(cU,UC),rel(cT,TI)]
         F0=plane_force(Tl,Tg,Y,p,AUl,AUg)
         call add('film','mdot_I',1.0e-10_WP,d(1),name)
         call add('film','Upsilon_C',1.0e-10_WP,d(2),name)
         call add('film','T_I',1.0e-10_WP,d(3),name)
         write(*,'(a40,3es14.6,3es9.1,a,3es9.1,es10.2)') name,cm,cU,cT,d,' |file',df,abs(F0)/(gas%R(1)*Tg)
      end do
      close(u)
      ! Small-force (series) branch, Y_v at F_C,I(0)=0 (information)
      do i=1,3
         lo=1.0e-9_WP
         hi=1.0_WP-1.0e-9_WP
         do k=1,200
            mid=0.5_WP*(lo+hi)
            if ((plane_force(Tls(i),Tgs(i),mid,1.0e5_WP,6500.0_WP,300.0_WP).gt.0.0_WP).eqv.&
            &   (plane_force(Tls(i),Tgs(i),lo,1.0e5_WP,6500.0_WP,300.0_WP).gt.0.0_WP)) then
               lo=mid
            else
               hi=mid
            end if
         end do
         Y=0.5_WP*(lo+hi)
         call get_UC(Tls(i),Tgs(i),Y,1.0e5_WP,6500.0_WP,300.0_WP,0.3_WP,1.0_WP,mdot,Ups,Tpl,ierr)
         call film_cell(Tls(i),Tgs(i),Y,1.0e5_WP,VF,Q)
         r%accom=1.0_WP
         call r%get_UpsilonC(VF,Q,0.0_WP,6500.0_WP,300.0_WP,0.3_WP,cU,ierr2,mdot=cm,TI=cT)
         write(name,'(a,f4.0,a,f4.0)') 'F0=0 ',Tls(i),'/',Tgs(i)
         call add('film small force','Upsilon_C',-1.0_WP,rel(cU,Ups),name)
         call add('film small force','T_I',-1.0_WP,rel(cT,Tpl),name)
         write(*,'(a40,a,2es14.6,a,2es14.6,a,2es9.1)') name,' UC class,ref',cU,Ups,' mdot',cm,mdot,' d UC TI',rel(cU,Ups),rel(cT,Tpl)
      end do
      r%accom=1.0_WP
   end subroutine test_film

   !> Park-Miller generator, uniform in (0,1)
   real(WP) function rnd()
      seed=mod(seed*48271_int64,2147483647_int64)
      rnd=real(seed,WP)/2147483647.0_WP
   end function rnd

   real(WP) function uni(a,b)
      real(WP), intent(in) :: a,b
      uni=a+(b-a)*rnd()
   end function uni

   !> Log-uniform over 8 decades around base, zero in 5 percent of the draws
   real(WP) function rate(base)
      real(WP), intent(in) :: base
      real(WP) :: u
      u=rnd()
      rate=base*10.0_WP**uni(-4.0_WP,4.0_WP)
      if (u.lt.0.05_WP) rate=0.0_WP
   end function rate

   !> Y_v: 0, 1 or uniform
   real(WP) function rndY()
      real(WP) :: u
      u=rnd()
      rndY=rnd()
      if (u.lt.1.0_WP/3.0_WP) then
         rndY=0.0_WP
      else if (u.lt.2.0_WP/3.0_WP) then
         rndY=1.0_WP
      end if
   end function rndY

   !> Random states without reference: failures, conservation, masses, receiver cap
   subroutine test_random()
      integer, parameter :: Nr=20000,nw=3
      integer  :: i,k,j,Nsub,ierr,ncap,noc(0:3),nof(0:3),nscope,nstart,nM,nref,nrefok,nfl(8),nbad,nneg,nsb,nsub16
      integer  :: nE(2),nMa(2),nAi(2),nB(2),nOp(2),nHr,nHv(2),nHa(2),nHe,nHc,nHheld,nHY0,iout,nstiff,ncapfail
      real(WP) :: ag,Tl,Tg,p,Yv,VF,Q(8),dt,HF,emax,mneg,defv,defa,dv,da,score,wsc(nw),winp(24,nw),Y0,mg0,HFr,V,x(7)
      real(WP) :: cl,cg,stiff,emaxc,bl,bg
      integer  :: nnfo,nnf(2),nskip,nodd,nshow,only(0:2),onlyf(6),kk,nflag(3,2),iflag(3,2),nflagok
      logical  :: raised(3)
      type(face_C_input) :: f
      type(vfc_input) :: in
      type(vfc_output) :: o
      type(crun) :: c
      character(len=40) :: tag
      nskip=0; nodd=0; nshow=0; only=0; onlyf=0
      ! Exceptions are counted here instead of halting, so the trap build runs all states
      call ieee_set_halting_mode(ieee_usual,.false.)
      nflag=0; iflag=0; nflagok=0; nnf=0; nnfo=0
      noc=0; nof=0; nscope=0; nstart=0; nM=0; nref=0; nrefok=0; nfl=0; nbad=0; nneg=0; nsb=0; nsub16=0
      nE=0; nMa=0; nAi=0; nB=0; nOp=0; nHr=0; nHv=0; nHa=0; nHe=0; nHc=0; nHheld=0; nHY0=0; ncap=0; nstiff=0; ncapfail=0
      emax=0.0_WP; mneg=0.0_WP; defv=0.0_WP; defa=0.0_WP; wsc=-1.0_WP; winp=0.0_WP; emaxc=0.0_WP
      do i=1,Nr
         ag=10.0_WP**uni(-9.0_WP,log10(0.5_WP))
         if (rnd().lt.0.5_WP) ag=1.0_WP-ag
         Tl=uni(280.0_WP,450.0_WP)
         Tg=uni(280.0_WP,900.0_WP)
         p=uni(5.0e4_WP,5.0e5_WP)
         Yv=rndY()
         VF=1.0_WP-ag
         Q=0.0_WP
         Q(1)=VF*liq%get_rho_from_p_T(p=p,T=Tl,y=[1.0_WP])
         Q(2)=(1.0_WP-VF)*gas%get_rho_from_p_T(p=p,T=Tg,y=[Yv,1.0_WP-Yv])
         Q(3)=Q(1)*liq%get_e_from_p_T(p=p,T=Tl,y=[1.0_WP])
         Q(4)=Q(2)*gas%get_e_from_p_T(p=p,T=Tg,y=[Yv,1.0_WP-Yv])
         Q(8)=Q(2)*Yv
         dt=1.0_WP
         f=face_C_input()
         f%AUl=rate(6.585e3_WP); f%AUg=rate(6.585e2_WP); f%AUC=rate(5.02e-5_WP)
         f%rBl=rate(3.563e5_WP); f%rBg=rate(65.85_WP);   f%rBv=rate(3.83e-2_WP)
         f%TBl=uni(280.0_WP,450.0_WP); f%TBg=uni(280.0_WP,900.0_WP); f%YvB=rndY()
         f%hB=(gas%gamma(1)*gas%cv(1)-gas%gamma(2)*gas%cv(2))*f%TBg+gas%q(1)-gas%q(2)
         HF=uni(0.0_WP,5.0_WP)*Q(2)
         if (rnd().lt.0.5_WP) then
            call r%face_rec_cap_C(VF,Q,0.0_WP,f%AUl,f%AUg,f%rBv,dt,HF,f%Hrec,ierr)
            if (ierr.ne.RELAX_OK) ncapfail=ncapfail+1
         end if
         Nsub=1
         if (rnd().lt.0.5_WP) Nsub=4
         if (f%rBg.eq.0.0_WP.and.f%AUl*f%AUg.eq.0.0_WP.and.f%AUC.gt.0.0_WP) then
            nskip=nskip+1
         end if
         call ieee_set_flag(ieee_usual,.false.)
         call class_step(VF,Q,f,0.0_WP,dt,Nsub,c)
         ! Exceptions raised by the class call and its error sums
         call ieee_get_flag(ieee_usual,raised)
         kk=1
         if (Tg.ge.647.096_WP.or.f%TBg.ge.647.096_WP) kk=2
         do j=1,3
            if (.not.raised(j)) cycle
            nflag(j,kk)=nflag(j,kk)+1
            if (nflag(j,kk).eq.1) iflag(j,kk)=i
         end do
         if (any(raised)) then
            if (c%o%outcome.ne.FACE_C_FAIL) nflagok=nflagok+1
         end if
         iout=c%o%outcome
         k=1
         if (Tg.ge.647.096_WP.or.f%TBg.ge.647.096_WP) k=2
         if (k.eq.2) nscope=nscope+1
         noc(iout)=noc(iout)+1
         if (k.eq.1) nof(iout)=nof(iout)+1
         Y0=Q(8)/Q(2)
         mg0=Q(2)
         if (iout.eq.FACE_C_FAIL) then
            ! Where did it fail: start state, M restore of the start, refused condensation or the solve
            call r%admissible(VF,Q,0.0_WP,ierr)
            block
               real(WP) :: VFc,Qc(8)
               integer  :: ie
               VFc=VF; Qc=Q
               call r%relax_M(VFc,Qc,0.0_WP,ie)
               if (ierr.ne.RELAX_OK) then
                  nstart=nstart+1
               else if (ie.ne.RELAX_OK) then
                  nM=nM+1
               else if (c%o%nsub.gt.Nsub) then
                  nsub16=nsub16+1
               end if
            end block
            if (c%VF.ne.VF.or.any(c%Q.ne.Q)) nbad=nbad+1
            if (ag.lt.1.0e-5_WP) nfl(1)=nfl(1)+1
            if (ag.gt.1.0_WP-1.0e-5_WP) nfl(2)=nfl(2)+1
            if (Yv.eq.0.0_WP) nfl(3)=nfl(3)+1
            if (f%AUC.eq.0.0_WP.or.f%AUl+f%AUg.eq.0.0_WP) nfl(4)=nfl(4)+1
            if (f%Hrec.gt.0.0_WP) nfl(5)=nfl(5)+1
            if (Nsub.eq.4) nfl(6)=nfl(6)+1
            if (k.eq.2) nfl(7)=nfl(7)+1
            if (f%rBv.eq.0.0_WP) nfl(8)=nfl(8)+1
            ! Does the reference fail on the same state (only where it is defined: chem on, vapor and air present)
            if (f%AUC.gt.0.0_WP.and.f%AUl+f%AUg.gt.0.0_WP.and.Yv.gt.0.0_WP) then
               x=[VF,Q(3),Q(1),1.0_WP-VF,Q(4),Q(8),Q(2)-Q(8)]
               in=vfc_input(f%AUl,f%AUg,f%AUC,f%rBl,f%rBg,f%rBv,f%TBl,f%TBg,f%YvB,f%hB,0.0_WP,f%Hrec)
               call vfc_step(x,in,dt,Nsub,.true.,o)
               nref=nref+1
               if (o%outcome.ne.VFC_FAIL) then
                  ! Class fails, reference succeeds: by reference outcome and feature
                  nrefok=nrefok+1
                  only(o%outcome)=only(o%outcome)+1
                  if (f%Hrec.gt.0.0_WP) onlyf(1)=onlyf(1)+1
                  if (ag.lt.1.0e-5_WP) onlyf(2)=onlyf(2)+1
                  if (ag.gt.1.0_WP-1.0e-5_WP) onlyf(3)=onlyf(3)+1
                  if (c%o%nsub.gt.Nsub) onlyf(4)=onlyf(4)+1
                  if (Tg.lt.647.096_WP.and.f%TBg.lt.647.096_WP) onlyf(5)=onlyf(5)+1
                  if (f%Hrec.eq.0.0_WP.and.ag.ge.1.0e-5_WP.and.ag.le.1.0_WP-1.0e-5_WP) then
                     onlyf(6)=onlyf(6)+1
                     if (onlyf(6).le.3) write(*,'(a,i0,a,i0,a,i0,a,es23.15,a,3es23.15,a,11es23.15,a,es23.15)') 'class-only fail ',i,&
                     &  ' N_sub ',Nsub,' ref outcome ',o%outcome,' ag ',ag,' Tl Tg p/Yv',Tl,Tg,p,' rates',f%AUl,f%AUg,f%AUC,f%rBl,f%rBg,f%rBv,&
                     &  f%TBl,f%TBg,f%YvB,f%hB,Yv
                  end if
               end if
            end if
            cycle
         end if
         write(tag,'(a,i0)') 'random ',i
         if (k.eq.1) call conserv('random T<647 K',c,tag)
         if (c%eE.gt.1.0e-12_WP) nE(k)=nE(k)+1
         if (c%eM.gt.1.0e-12_WP) nMa(k)=nMa(k)+1
         if (c%eA.gt.1.0e-12_WP) nAi(k)=nAi(k)+1
         if (c%eB.gt.1.0e-12_WP) nB(k)=nB(k)+1
         if (c%ew.gt.1.0e-12_WP) nOp(k)=nOp(k)+1
         ! A step reported successful with a non-finite result
         block
            logical  :: nf
            integer  :: m
            nf=bad(c%VF).or.bad(c%o%dtp).or.bad(c%o%Yv).or.bad(c%o%dm).or.bad(c%o%dmBv)
            do m=1,8
               nf=nf.or.bad(c%Q(m))
            end do
            nf=nf.or.bad(c%o%T(1)).or.bad(c%o%T(2)).or.bad(c%o%w(1)).or.bad(c%o%w(2))
            if (nf) then
               nnf(k)=nnf(k)+1
               if (.not.(f%rBg.eq.0.0_WP.and.f%AUl*f%AUg.eq.0.0_WP)) nnfo=nnfo+1
               if (nnf(k).le.2) then
                  write(*,'(a,i0,a,i0,a,i0,a,es12.5,a,2f9.3,a,es12.5,a,es12.5)') 'non-finite success ',i,' N_sub ',Nsub,' outcome ',iout,' ag ',ag,&
                  &  ' Tl Tg',Tl,Tg,' p ',p,' Yv ',Yv
                  write(*,'(a,11es11.3)') '   AUl AUg AUC rBl rBg rBv TBl TBg YvB hB Hrec',f%AUl,f%AUg,f%AUC,f%rBl,f%rBg,f%rBv,f%TBl,f%TBg,f%YvB,f%hB,f%Hrec
                  write(*,'(a,es11.3,a,6es11.3,a,2es11.3,a,2es11.3,a,es11.3)') '   VF',c%VF,' Q1-4,Q8',c%Q(1),c%Q(2),c%Q(3),c%Q(4),c%Q(8),0.0_WP,&
                  &  ' T',c%o%T,' w',c%o%w,' dtp',c%o%dtp
               end if
            end if
         end block
         ! Energy error against the stiffness dt*rB/C of the face heats (roundoff amplification)
         bl=dt*f%rBl/(Q(1)*liq%cv)
         bg=dt*f%rBg/(Q(2)*(Yv*gas%cv(1)+(1.0_WP-Yv)*gas%cv(2)))
         stiff=max(bl,bg)
         if (c%eE.gt.1.0e-12_WP) then
            if (stiff.gt.1.0e3_WP) nstiff=nstiff+1
         end if
         if (k.eq.1) emaxc=max(emaxc,c%eE/(1.0_WP+stiff))
         ! Nonnegative masses
         if (c%Q(1).lt.0.0_WP.or.c%Q(8).lt.0.0_WP.or.c%Q(2)-c%Q(8).lt.0.0_WP.or.bad(sum(c%Q))) then
            nneg=nneg+1
            mneg=min(mneg,min(c%Q(1),c%Q(8),c%Q(2)-c%Q(8))/mg0)
         end if
         ! Receiver cap
         if (f%Hrec.gt.0.0_WP) then
            nHr=nHr+1
            dv=(c%Q(8)-Y0*f%Hrec)/mg0
            da=(c%Q(2)-c%Q(8)-(1.0_WP-Y0)*f%Hrec)/mg0
            if (dv.lt.-1.0e-12_WP) nHv(k)=nHv(k)+1
            if (da.lt.-1.0e-12_WP) nHa(k)=nHa(k)+1
            if (dv.lt.-1.0e-12_WP.or.da.lt.-1.0e-12_WP) then
               if (c%o%dm.gt.0.0_WP) then
                  nHe=nHe+1
               else
                  nHc=nHc+1
               end if
               if (c%o%nheld.gt.0) nHheld=nHheld+1
               if (Nsub.eq.4) nHY0=nHY0+1
               if (min(dv,da).lt.min(defv,defa)) then
                  write(tag,'(a,i0)') 'worst cap ',i
               end if
               defv=min(defv,dv)
               defa=min(defa,da)
            end if
         end if
         ! States beyond the limit that the face-heat round-off does not cover
         if (c%eM.gt.1.0e-12_WP.or.c%eA.gt.1.0e-12_WP.or.(c%eE.gt.1.0e-12_WP.and.stiff.le.1.0e3_WP).or.min(c%Q(8),c%Q(2)-c%Q(8)).lt.0.0_WP) then
            nodd=nodd+1
            if (nodd.le.5) then
               write(*,'(a,i0,a,i0,a,i0,a,es10.3,a,es10.3,a,i0,a,es10.3)') 'odd state ',i,' N_sub ',Nsub,' outcome ',iout,' ag ',ag,' Yv ',Yv,&
               &  ' T>=647 ',k-1,' stiff ',stiff
               write(*,'(a,3es10.2,a,4es11.3,a,es11.3)') '   errors energy mlv ma',c%eE,c%eM,c%eA,' m_g0 m_g'' m_v'' m_a''',mg0,c%Q(2),c%Q(8),&
               &  c%Q(2)-c%Q(8),' dm',c%o%dm
            end if
         end if
         ! Three worst states by the largest error of the weighted outputs
         score=max(c%eE,c%eM,c%eA,c%eB,c%ew)
         j=minloc(wsc,dim=1)
         if (score.gt.wsc(j)) then
            wsc(j)=score
            winp(:,j)=[real(i,WP),ag,Tl,Tg,p,Yv,f%AUl,f%AUg,f%AUC,f%rBl,f%rBg,f%rBv,f%TBl,f%TBg,f%YvB,f%Hrec,real(Nsub,WP),&
            &          real(iout,WP),c%eE,c%eM,c%eA,c%eB,c%ew,stiff]
         end if
      end do
      write(*,'(a,i0,a,i0,a)') '=== random: ',Nr,' states (',nscope,' with T_g or T_g^B >= 647 K counted apart)'
      write(*,'(a,4i7)') 'outcome BOTH COND EVAP FAIL, all      ',noc
      write(*,'(a,4i7)') 'outcome BOTH COND EVAP FAIL, T<647 K  ',nof
      write(*,'(a,4i7)') 'FAIL by: start not admissible, start M restore, refused cond (N doubled), solve',nstart,nM,nsub16,noc(3)-nstart-nM-nsub16
      write(*,'(a,8i7)') 'FAIL with: ag<1e-5, al<1e-5, Yv=0, chem off, Hrec>0, N_sub=4, T>=647, rBv=0   ',nfl
      write(*,'(a,2i7)') 'FAIL also run with the reference (chem on, Yv>0): number, of which the reference succeeds',nref,nrefok
      write(*,'(a,2i7)') 'FAIL with a changed state; face_rec_cap_C ierr',nbad,ncapfail
      write(*,'(a,2i6,a,2i6,a,2i6,a,2i6,a,2i6)') '> 1e-12 (T<647, T>=647): energy',nE,' mlv',nMa,' ma',nAi,' dmBv',nB,' w',nOp
      write(*,'(a,i0,a,es9.2)') 'energy > 1e-12 with dt*rB/C > 1e3: ',nstiff,'; largest energy error/(1+dt*rB/C), T<647: ',emaxc
      write(*,'(a,i0,a,es10.2)') 'states with a negative or non-finite mass: ',nneg,', most negative/m_g0 ',mneg
      write(*,'(a,i0,a,2i5,a,2i5,a,es10.2,a,es10.2)') 'Hrec>0 successes ',nHr,'; m_v cap violated (T<647, >=647)',nHv,', m_a',nHa,&
      &  '; worst deficit/m_g0 m_v',defv,' m_a',defa
      write(*,'(a,4i6)') 'cap violations: evaporating, condensing, with held sub-steps, with N_sub=4',nHe,nHc,nHheld,nHY0
      write(*,'(a,3i6)') 'class fails, reference succeeds: reference outcome BOTH COND EVAP',only
      write(*,'(a,6i6)') '   of these Hrec>0, ag<1e-5, al<1e-5, refused (N doubled), T<647, none of Hrec>0/extreme ag',onlyf
      write(*,'(a,i0)') 'states beyond 1e-12 or with negative air/vapor not covered by face-heat round-off: ',nodd
      write(*,'(a,2i6,a,i0)') 'successful steps with a non-finite result (T<647, >=647): ',nnf,'; of them outside rBg=0, AUl*AUg=0: ',nnfo
      write(*,'(a,i0)') 'states with rBg=0, AUl*AUg=0, AUC>0 (0/0 at m_g''=0): ',nskip
      ! ieee_usual is [overflow, divide by zero, invalid]
      write(*,'(a,3(2i6,a))') 'states raising (T<647, >=647): overflow',nflag(1,:),', divide by zero',nflag(2,:),', invalid',nflag(3,:),''
      write(*,'(a,3(2i7,a),i0)') 'first such state: overflow',iflag(1,:),', divide by zero',iflag(2,:),', invalid',iflag(3,:),'; raising and successful: ',nflagok
      do j=1,nw
         write(*,'(a,i0,a,i0,a,i0,a,es11.4,a,2f8.2,a,es11.4,a,es11.4)') 'worst state ',nint(winp(1,j)),' N_sub ',nint(winp(17,j)),&
         &  ' outcome ',nint(winp(18,j)),' ag ',winp(2,j),' Tl Tg',winp(3:4,j),' p ',winp(5,j),' Yv ',winp(6,j)
         write(*,'(a,3es11.3,a,3es11.3,a,3f8.3,a,es11.3)') '   AUl AUg AUC',winp(7:9,j),' rBl rBg rBv',winp(10:12,j),&
         &  ' TBl TBg YvB',winp(13:15,j),' Hrec',winp(16,j)
         write(*,'(a,5es10.2,a,es10.2)') '   errors energy mlv ma dmBv w',winp(19:23,j),'  max dt*rB/C',winp(24,j)
      end do
   end subroutine test_random

   subroutine summary()
      integer :: i,j,k
      logical :: done(300),pass
      character(len=4) :: verdict
      write(*,'(a)') '=== detail: group, quantity, number of values, largest difference, limit, state'
      do i=1,ns
         write(*,'(a30,1x,a18,i6,es10.2,es10.1,2x,a)') st(i)%group,st(i)%q,st(i)%n,st(i)%worst,st(i)%limit,trim(st(i)%state)
      end do
      write(*,'(a)') '=== table: group, largest difference, quantity, verdict, state'
      done=.false.
      do i=1,ns
         if (done(i)) cycle
         k=i
         pass=.true.
         do j=i,ns
            if (st(j)%group.ne.st(i)%group) cycle
            done(j)=.true.
            if (st(j)%worst.gt.st(k)%worst) k=j
            if (st(j)%limit.ge.0.0_WP.and.st(j)%worst.gt.st(j)%limit) pass=.false.
         end do
         verdict='PASS'
         if (.not.pass) verdict='FAIL'
         if (st(i)%limit.lt.0.0_WP) verdict='info'
         write(*,'(a30,es10.2,1x,a18,a4,2x,a)') st(k)%group,st(k)%worst,st(k)%q,verdict,trim(st(k)%state)
      end do
      write(*,'(a,i0)') 'outcome/nheld/nsub mismatches: ',nmismatch
   end subroutine summary

end program test_class_C
