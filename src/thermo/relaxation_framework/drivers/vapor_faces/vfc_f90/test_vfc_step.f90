!> Comparison of vfc_step_mod with the Python references ref_*.txt (SPEC_VFC_F90.md); argument: folder of the ref files
program test_vfc_step
   use precision,    only: WP
   use nasg_class,   only: nasg
   use igmix_class,  only: igmix
   use vfc_step_mod
   implicit none

   type(nasg),  target :: liq
   type(igmix), target :: gas

   !> Largest difference of one quantity of one group; limit<0: information only
   type :: stat
      character(len=20) :: group='',q=''
      character(len=40) :: state=''
      integer  :: n=0
      real(WP) :: worst=0.0_WP,limit=-1.0_WP
   end type stat
   type(stat) :: st(100)
   integer    :: ns=0,nmismatch=0
   character(len=512) :: dir

   call get_command_argument(1,dir)
   if (len_trim(dir).eq.0) dir='.'

   ! EOS of chk_rowC.py
   call liq%initialize(gamma=1.19_WP,pinf=6.217e8_WP,b=6.7212e-4_WP,cv=3610.0_WP,q=-1177788.0_WP,qp=0.0_WP,name='liquid')
   liq%brhomax=1.0e10_WP
   call gas%initialize(gamma=[1.47_WP,1.4_WP],cv=[955.0_WP,717.5_WP],q=[2077616.0_WP,0.0_WP],qp=[14317.0_WP,0.0_WP],species_names=['vapor','air  '],name='gas')
   call vfc_init(liq,gas)

   call test_dbl()
   call test_evap()
   call test_evaprest()
   call test_capC()
   call test_seed()
   call test_film()
   call test_small_force()
   call summary()

contains

   !> Record a difference
   subroutine add(group,q,limit,diff,state)
      character(len=*), intent(in) :: group,q,state
      real(WP),         intent(in) :: limit,diff
      integer :: i,k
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
      ! A NaN difference stays as the worst one
      if (diff.gt.st(k)%worst.or.diff.ne.diff) then
         st(k)%worst=diff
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

   !> One call with its conservation checks
   subroutine run(name,x,in,dt,N_sub,restore_M,out)
      character(len=*), intent(in)  :: name
      real(WP),         intent(in)  :: x(7),dt
      type(vfc_input),  intent(in)  :: in
      integer,          intent(in)  :: N_sub
      logical,          intent(in)  :: restore_M
      type(vfc_output), intent(out) :: out
      character(len=20) :: group
      real(WP) :: E0,E1,m0,m1
      call vfc_step(x,in,dt,N_sub,restore_M,out)
      group='conserv. restore off'
      if (restore_M) group='conserv. restore on'
      ! m_l+m_v against dm_Bv, m_a against -dm_Bv (relative to m_g0), U_l+U_g+pj*V_l against the face energies
      m0=x(3)+x(6)
      m1=out%x(3)+out%x(6)
      call add(group,'m_l+m_v',1.0e-13_WP,abs(m1-m0-out%dmBv)/m0,name)
      call add(group,'m_a (/m_g0)',1.0e-13_WP,abs(out%x(7)-x(7)+out%dmBv)/(x(6)+x(7)),name)
      E0=x(2)+x(5)+in%pj*x(1)
      E1=out%x(2)+out%x(5)+in%pj*out%x(1)
      call add(group,'energy',1.0e-13_WP,abs(E1-E0-(out%dUBl+out%dUBg+in%hB*out%dmBv))/abs(E0),name)
      call add(group,'V_l+V_g',1.0e-13_WP,abs(out%x(1)+out%x(4)-x(1)-x(4))/(x(1)+x(4)),name)
   end subroutine run

   !> Primitives of a state, zero for an absent phase
   subroutine prims(x,Tl,pl,Tg,pg,Yv)
      real(WP), intent(in)  :: x(7)
      real(WP), intent(out) :: Tl,pl,Tg,pg,Yv
      real(WP) :: rho,e,mg
      Tl=0.0_WP; pl=0.0_WP; Tg=0.0_WP; pg=0.0_WP; Yv=0.0_WP
      if (x(3).gt.0.0_WP) then
         rho=x(3)/x(1); e=x(2)/x(3)
         Tl=liq%get_T_from_rho_e(rho=rho,e=e,y=[1.0_WP])
         pl=liq%get_p_from_rho_e(rho=rho,e=e,y=[1.0_WP])
      end if
      mg=x(6)+x(7)
      if (mg.gt.0.0_WP) then
         Yv=x(6)/mg
         rho=mg/x(4); e=x(5)/mg
         Tg=gas%get_T_from_rho_e(rho=rho,e=e,y=[Yv,1.0_WP-Yv])
         pg=gas%get_p_from_rho_T(rho=rho,T=Tg,y=[Yv,1.0_WP-Yv])
      end if
   end subroutine prims

   !> 10 states of cmp.py
   subroutine test_dbl()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt,z,Y,Tl,Tg,pg,dm,dB,mg0,d(7)
      type(vfc_input) :: in
      type(vfc_output) :: o,o2
      call open_ref('ref_dbl.txt',u,n)
      write(*,'(a)') '=== dbl (restore off, N_sub=1): rel. diff m_g'' Y'' T_l'' T_g'' p_g'' | dm, dB over m_g0'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub,z,Y,Tl,Tg,pg,dm,dB
         in=make_input(inp,Hrec)
         mg0=x(6)+x(7)
         call run(name,x,in,dt,Nsub,.false.,o)
         call run(name,x,in,dt,Nsub,.true.,o2)
         call check_outcome(name,o%outcome,VFC_BOTH)
         if (o2%outcome.ne.o%outcome) write(*,'(a40,a,2i2)') name,' outcome differs with restore (off, on)',o%outcome,o2%outcome
         d=[abs(o%mg-z)/mg0,rel(o%Yv,Y),rel(o%Tl,Tl),rel(o%Tg,Tg),rel(o%pg,pg),abs(o%dm-dm)/mg0,abs(o%dB-dB)/mg0]
         call add('dbl','m_g''',1.0e-10_WP,d(1),name)
         call add('dbl','Y''',1.0e-12_WP,d(2),name)
         call add('dbl','T_l''',1.0e-12_WP,d(3),name)
         call add('dbl','T_g''',1.0e-12_WP,d(4),name)
         call add('dbl','p_g''',1.0e-10_WP,d(5),name)
         call add('dbl','dm',1.0e-10_WP,d(6),name)
         call add('dbl','dm_Bv',1.0e-10_WP,d(7),name)
         write(*,'(a40,i2,7es9.1)') name,o%outcome,d
      end do
      close(u)
   end subroutine test_dbl

   !> 7 states of evap.py
   subroutine test_evap()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt,dtp,Tl,Tg,p,Y,dB,mg0,d(6)
      type(vfc_input) :: in
      type(vfc_output) :: o,o2
      call open_ref('ref_evap.txt',u,n)
      write(*,'(a)') '=== evap (restore off, N_sub=1): outcome, dt''/dt, rel. diff dt'' T_l'' T_g'' p'' Y'' | dm_Bv over m_g0'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub,dtp,Tl,Tg,p,Y,dB
         in=make_input(inp,Hrec)
         mg0=x(6)+x(7)
         call run(name,x,in,dt,Nsub,.false.,o)
         call run(name,x,in,dt,Nsub,.true.,o2)
         call check_outcome(name,o%outcome,VFC_EVAP)
         if (o2%outcome.ne.o%outcome) write(*,'(a40,a,2i2)') name,' outcome differs with restore (off, on)',o%outcome,o2%outcome
         d=[rel(o%dtp,dtp),rel(o%Tl,Tl),rel(o%Tg,Tg),rel(o%pg,p),rel(o%Yv,Y),abs(o%dB-dB)/mg0]
         call add('evap','dt''',1.0e-10_WP,d(1),name)
         call add('evap','T_l''',1.0e-10_WP,d(2),name)
         call add('evap','T_g''',1.0e-10_WP,d(3),name)
         call add('evap','p''',1.0e-10_WP,d(4),name)
         call add('evap','Y''',1.0e-10_WP,d(5),name)
         call add('evap','dm_Bv',1.0e-10_WP,d(6),name)
         write(*,'(a40,i2,es13.5,6es9.1)') name,o%outcome,o%dtp/dt,d
      end do
      close(u)
   end subroutine test_evap

   !> Part E of evap3.py: rest of the step
   subroutine test_evaprest()
      integer :: u,n,i,Nsub
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt,T1,Y,p1,Tl,pl,Tg,pg,Yv,d(3)
      type(vfc_input) :: in
      type(vfc_output) :: o
      call open_ref('ref_evaprest.txt',u,n)
      write(*,'(a)') '=== evap rest of step: T_g, Y_v, p at the end of dt; rel. diff'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub,T1,Y,p1
         in=make_input(inp,Hrec)
         call run(name,x,in,dt,Nsub,.false.,o)
         call prims(o%x,Tl,pl,Tg,pg,Yv)
         d=[rel(Tg,T1),rel(Yv,Y),rel(pg,p1)]
         call add('evap rest','T_g',1.0e-10_WP,d(1),name)
         call add('evap rest','Y_v',1.0e-10_WP,d(2),name)
         call add('evap rest','p',1.0e-10_WP,d(3),name)
         write(*,'(a40,3es12.4,3es9.1)') name,Tg,Yv,pg,d
      end do
      close(u)
   end subroutine test_evaprest

   !> Line states of capC.py
   subroutine test_capC()
      integer :: u,n,i,Nsub,noRule,van,nh,van0
      character(len=40) :: name
      character(len=20) :: grp
      real(WP) :: x(7),inp(11),Hrec,dt,HF,chi,beta,Xe(7),Xe0(7),mg0,h,ch,bt,h_rule,d(3),d0(3),dother
      type(vfc_input) :: in,in0
      type(vfc_output) :: o,o0,or,or0
      call open_ref('ref_capC.txt',u,n)
      write(*,'(a)') '=== capC: cap (hn over m_g0, chi, beta); rel. diff of m_l m_v m_a over m_g0; outcome/nheld against ref'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub,HF,noRule,chi,beta,van,nh,Xe,van0,Xe0
         in=make_input(inp,Hrec)
         in0=make_input(inp,0.0_WP)
         mg0=x(6)+x(7)
         grp='capC n=1'
         if (Nsub.eq.8) grp='capC n=8'
         ! Cap: the sharp condlim rule is left out only for the state whose gas would vanish
         h=rec_cap(x,in,dt,HF,no_condlim=noRule.eq.1,chi=ch,beta=bt)
         h_rule=rec_cap(x,in,dt,HF)
         call add(grp,'hn (/m_g0)',1.0e-10_WP,abs(h-Hrec)/mg0,name)
         call add(grp,'chi',1.0e-10_WP,rel(ch,chi),name)
         call add(grp,'beta',1.0e-10_WP,rel(bt,beta),name)
         if (noRule.eq.1) write(*,'(a40,a,es10.3,a,es10.3)') name,' Hrec/m_g0 without condlim rule',h/mg0,', with the rule',h_rule/mg0
         if (noRule.eq.0.and.h_rule.ne.h) write(*,'(a40,a)') name,' condlim rule triggers'
         ! With the cap
         call run(name,x,in,dt,Nsub,.false.,o)
         d=0.0_WP
         dother=0.0_WP
         if (van.eq.0) then
            call check_outcome(name,o%outcome,VFC_BOTH)
            d=[abs(o%x(3)-Xe(3)),abs(o%x(6)-Xe(6)),abs(o%x(7)-Xe(7))]/mg0
            call add(grp,'m_l (/m_g0)',1.0e-10_WP,d(1),name)
            call add(grp,'m_v (/m_g0)',1.0e-10_WP,d(2),name)
            call add(grp,'m_a (/m_g0)',1.0e-10_WP,d(3),name)
            dother=max(rel(o%x(1),Xe(1)),rel(o%x(2),Xe(2)),rel(o%x(4),Xe(4)),rel(o%x(5),Xe(5)))
            call add(grp,'V,U (info)',-1.0_WP,dother,name)
         else
            call check_outcome(name,o%outcome,VFC_COND)
         end if
         if (o%nheld.ne.nh) then
            nmismatch=nmismatch+1
            write(*,'(a40,a,2i3)') name,' MISMATCH nheld (got, ref)',o%nheld,nh
         end if
         ! Without the cap
         call run(name,x,in0,dt,Nsub,.false.,o0)
         d0=0.0_WP
         if (van0.eq.0) then
            call check_outcome(name,o0%outcome,VFC_BOTH)
            d0=[abs(o0%x(3)-Xe0(3)),abs(o0%x(6)-Xe0(6)),abs(o0%x(7)-Xe0(7))]/mg0
            call add(grp,'Hrec=0 m_l',1.0e-10_WP,d0(1),name)
            call add(grp,'Hrec=0 m_v',1.0e-10_WP,d0(2),name)
            call add(grp,'Hrec=0 m_a',1.0e-10_WP,d0(3),name)
         else
            call check_outcome(name,o0%outcome,VFC_COND)
         end if
         write(*,'(a40,3es10.2,a,i1,a,i1,a,3es8.1,a,es8.1,a,i1,a,i2,a,3es8.1)') name,h/mg0,ch,bt,' | out ',o%outcome,' held ',o%nheld,' d ',d,&
         &  ' VU ',dother,' | Hrec=0 out ',o0%outcome,' nsub',o0%nsub,' d ',d0
         if (o0%outcome.eq.VFC_COND) write(*,'(a40,a,es12.5,a,es12.5,a,es12.5)') name,' Hrec=0: dt''/dt',o0%dtp/dt,', p_l-p_j',o0%pl_cond,', m_l/(m_l0+m_g0)-1',o0%x(3)/(x(3)+mg0)-1.0_WP
         ! restore_M on against off
         call run(name,x,in,dt,Nsub,.true.,or)
         call run(name,x,in0,dt,Nsub,.true.,or0)
         call on_off(name,'cap    ',grp,mg0,o,or)
         call on_off(name,'Hrec=0 ',grp,mg0,o0,or0)
      end do
      close(u)
   end subroutine test_capC

   !> Difference of the end states with and without the restore
   subroutine on_off(name,tag,grp,mg0,o,r)
      character(len=*), intent(in) :: name,tag,grp
      real(WP),         intent(in) :: mg0
      type(vfc_output), intent(in) :: o,r
      real(WP) :: a(5),b(5),dm,d(5)
      integer :: k
      call prims(o%x,a(1),a(2),a(3),a(4),a(5))
      call prims(r%x,b(1),b(2),b(3),b(4),b(5))
      do k=1,5
         d(k)=rel(b(k),a(k))
      end do
      dm=max(abs(r%x(3)-o%x(3)),abs(r%x(6)-o%x(6)),abs(r%x(7)-o%x(7)))/mg0
      call add('on-off '//trim(grp),'masses (/m_g0)',-1.0_WP,dm,name)
      call add('on-off '//trim(grp),'T_l',-1.0_WP,d(1),name)
      call add('on-off '//trim(grp),'T_g',-1.0_WP,d(3),name)
      call add('on-off '//trim(grp),'p_g',-1.0_WP,d(4),name)
      call add('on-off '//trim(grp),'Y_v',-1.0_WP,d(5),name)
      write(*,'(4x,a40,a,a,es9.2,a,es9.2,a,es9.2,a,es9.2,a,es9.2,a,2i2,a,2i2)') name,' on-off ',tag,dm,' Tl',d(1),' Tg',d(3),' pg',d(4),' Y',d(5),&
      &  ' out',o%outcome,r%outcome,' held',o%nheld,r%nheld
   end subroutine on_off

   !> 12 states of seed.py
   subroutine test_seed()
      integer :: u,n,i,Nsub,van,acc,expected
      character(len=40) :: name
      real(WP) :: x(7),inp(11),Hrec,dt,dtp,pv,r,pg,mg0
      type(vfc_input) :: in
      type(vfc_output) :: o,o2
      call open_ref('ref_seed.txt',u,n)
      write(*,'(a)') '=== seed (restore off, N_sub=1): outcome, then dt''/dt, p_l-p_j, rel. diffs; survivors: m_g/m_g0, p_g'
      do i=1,n
         read(u,*) name,x,inp,Hrec,dt,Nsub,van,dtp,pv,acc,r,pg
         in=make_input(inp,Hrec)
         mg0=x(6)+x(7)
         call run(name,x,in,dt,Nsub,.false.,o)
         call run(name,x,in,dt,Nsub,.true.,o2)
         if (o2%outcome.ne.o%outcome) write(*,'(a40,a,2i2)') name,' outcome differs with restore (off, on)',o%outcome,o2%outcome
         expected=VFC_BOTH
         if (van.eq.1) expected=VFC_COND
         if (van.eq.1.and.acc.eq.0) expected=VFC_FAIL
         call check_outcome(name,o%outcome,expected)
         if (van.eq.1) then
            call add('seed','dt''',1.0e-10_WP,rel(o%dtp,dtp),name)
            call add('seed','p_l-p_j (info)',-1.0_WP,rel(o%pl_cond,pv),name)
            write(*,'(a40,i2,i3,es20.12,es14.6,2es9.1)') name,o%outcome,o%nsub,o%dtp/dt,o%pl_cond,rel(o%dtp,dtp),rel(o%pl_cond,pv)
         else
            call add('seed','m_g/m_g0 (info)',-1.0_WP,rel(o%mg/mg0,r),name)
            call add('seed','p_g (info)',-1.0_WP,rel(o%pg,pg),name)
            write(*,'(a40,i2,i3,2es14.6,2es9.1)') name,o%outcome,o%nsub,o%mg/mg0,o%pg,rel(o%mg/mg0,r),rel(o%pg,pg)
         end if
      end do
      close(u)
   end subroutine test_seed

   !> 16+6 states of film.py
   subroutine test_film()
      integer :: u,n,i,ierr
      character(len=40) :: name
      real(WP) :: Tl,Tg,Y,eps,p,kap,AUl,AUg,m,UC,TI,mdot,Ups,Tpl,F0,d(3)
      call open_ref('ref_film.txt',u,n)
      write(*,'(a)') '=== film: mdot_I, Upsilon_C, T_I; rel. diff; |F_C,I(0)|/(R_v T_g)'
      do i=1,n
         read(u,*) name,Tl,Tg,Y,eps,p,kap,AUl,AUg,m,UC,TI
         call get_UC(Tl,Tg,Y,p,AUl,AUg,kap,eps,mdot,Ups,Tpl,ierr)
         if (ierr.ne.0) write(*,'(a40,a)') name,' get_UC did not converge'
         F0=plane_force(Tl,Tg,Y,p,AUl,AUg)
         d=[rel(mdot,m),rel(Ups,UC),rel(Tpl,TI)]
         call add('film','mdot_I',1.0e-10_WP,d(1),name)
         call add('film','Upsilon_C',1.0e-10_WP,d(2),name)
         call add('film','T_I',1.0e-10_WP,d(3),name)
         write(*,'(a40,3es14.6,3es9.1,es10.2)') name,mdot,Ups,Tpl,d,abs(F0)/(gas%R(1)*Tg)
      end do
      close(u)
   end subroutine test_film

   !> cr_series (R_v T_I) against the solve at Y_v=Y_0*(1-1e-5), F_C,I(0)=0 at Y_0
   subroutine test_small_force()
      real(WP), parameter :: Tls(3)=[340.0_WP,330.0_WP,350.0_WP],Tgs(3)=[360.0_WP,400.0_WP,900.0_WP]
      real(WP), parameter :: p=1.0e5_WP,AUl=6500.0_WP,AUg=300.0_WP,kap=0.3_WP,eps=1.0_WP
      integer :: i,k,ierr,ierr2
      real(WP) :: lo,hi,Y0,Y,mid,m1,m2,U1,U2,T1,T2
      character(len=40) :: name
      write(*,'(a)') '=== small force: T_l T_g, Y_0, |F(0)|/(R_v T_g) at Y, Upsilon_C solve, limit/solve-1, mdot limit/solve-1'
      do i=1,3
         lo=1.0e-9_WP
         hi=1.0_WP-1.0e-9_WP
         do k=1,200
            mid=0.5_WP*(lo+hi)
            if ((plane_force(Tls(i),Tgs(i),mid,p,AUl,AUg).gt.0.0_WP).eqv.(plane_force(Tls(i),Tgs(i),lo,p,AUl,AUg).gt.0.0_WP)) then
               lo=mid
            else
               hi=mid
            end if
         end do
         Y0=0.5_WP*(lo+hi)
         Y=Y0*(1.0_WP-1.0e-5_WP)
         call get_UC(Tls(i),Tgs(i),Y,p,AUl,AUg,kap,eps,m1,U1,T1,ierr)
         call get_UC(Tls(i),Tgs(i),Y,p,AUl,AUg,kap,eps,m2,U2,T2,ierr2,force_limit=.true.)
         write(name,'(f5.0,a,f5.0)') Tls(i),'/',Tgs(i)
         call add('small force','UC limit-solve',-1.0_WP,abs(U2/U1-1.0_WP),name)
         write(*,'(2f7.1,2es14.6,es14.6,2es12.4,2i2)') Tls(i),Tgs(i),Y0,abs(plane_force(Tls(i),Tgs(i),Y,p,AUl,AUg))/(gas%R(1)*Tgs(i)),&
         &  U1,U2/U1-1.0_WP,m2/m1-1.0_WP,ierr,ierr2
      end do
   end subroutine test_small_force

   subroutine check_outcome(name,got,expected)
      character(len=*), intent(in) :: name
      integer,          intent(in) :: got,expected
      if (got.eq.expected) return
      nmismatch=nmismatch+1
      write(*,'(a40,a,2i3)') name,' MISMATCH outcome (got, expected)',got,expected
   end subroutine check_outcome

   subroutine summary()
      integer :: i
      character(len=4) :: verdict
      write(*,'(a)') '=== summary: group, quantity, number of values, largest difference, limit, verdict, state'
      do i=1,ns
         verdict='info'
         if (st(i)%limit.ge.0.0_WP) then
            verdict='FAIL'
            if (st(i)%worst.le.st(i)%limit) verdict='pass'
         end if
         write(*,'(a20,1x,a16,i4,es10.2,es10.1,1x,a4,2x,a)') st(i)%group,st(i)%q,st(i)%n,st(i)%worst,st(i)%limit,verdict,trim(st(i)%state)
      end do
      write(*,'(a,i0)') 'outcome/nheld mismatches: ',nmismatch
   end subroutine summary

end program test_vfc_step
