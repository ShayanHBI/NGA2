! ---- routines of task P2 (secant composition law V_sec, V_r); included in the contains section of vfc_sec.f90 ----

   subroutine load_set(sname,sel,nsel,hdr)
      character(len=*), intent(in) :: sname
      type(seld), allocatable, intent(out) :: sel(:)
      integer,    intent(out) :: nsel
      type(hdrt), intent(out) :: hdr
      integer :: f,u,nsl,i,nch
      character(len=256) :: fname
      nch=merge(2,5,sname.eq.'E')
      allocate(sel(25000)); nsel=0
      do f=1,nch
         write(fname,'(a,a,a,a,i0,a)') trim(bindir),'res_',trim(sname),'_',f,'.bin'
         open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',action='read')
         read(u) hdr
         read(u) nsl
         do i=1,nsl
            read(u) sel((i-1)*nch+f)
            nsel=max(nsel,(i-1)*nch+f)
         end do
         close(u)
      end do
   end subroutine load_set

   subroutine sprob_init(sd,sp)
      type(seld),  intent(in)  :: sd
      type(sprob), intent(out) :: sp
      integer :: k
      call build_prob(sd,4,sp%pb)
      do k=1,4
         sp%S3h(k)=sp%pb%S(3,k)-sp%pb%dmuY*sp%pb%S(4,k)
      end do
   end subroutine sprob_init

   !> sig1=R_v T_g0 [ln x(Y1)-ln x(Yn)]/(Y1-Yn) without cancellation; Y1c=1-Y1
   real(QP) function sigsec(pb,Yn,Y1,Y1c) result(sig1)
      type(prob), intent(in) :: pb
      real(QP),   intent(in) :: Yn,Y1,Y1c
      real(QP) :: u,v,Dn,D1,lnr,dY
      dY=Y1-Yn
      Dn=Yn*pb%Rv+(1.0_QP-Yn)*pb%Ra
      if (dY.eq.0.0_QP) then
         sig1=pb%RT*pb%Ra/(Yn*Dn); return
      end if
      u=dY/Yn
      if (abs(u).lt.0.5_QP) then
         v=(pb%Rv-pb%Ra)*dY/Dn
         lnr=2.0_QP*atanh(u/(2.0_QP+u))-2.0_QP*atanh(v/(2.0_QP+v))
      else
         D1=Y1*pb%Rv+Y1c*pb%Ra
         lnr=log(Y1/Yn)-log(D1/Dn)
      end if
      sig1=pb%RT*lnr/dY
   end function sigsec

   subroutine make_ssec(sp,Yn,mgn,Y1,Y1c,Ss)
      type(sprob), intent(in)  :: sp
      real(QP),    intent(in)  :: Yn,mgn,Y1,Y1c
      real(QP),    intent(out) :: Ss(4,4)
      real(QP) :: t4(4),sig1
      sig1=sigsec(sp%pb,Yn,Y1,Y1c)
      t4=[0.0_QP,0.0_QP,Y1c/mgn,1.0_QP/mgn]
      Ss(1,:)=sp%pb%S(1,:); Ss(2,:)=sp%pb%S(2,:)
      Ss(3,:)=sp%S3h+sig1*t4
      Ss(4,:)=t4
   end subroutine make_ssec

   !> R(z)=Y^n+dXi_4(Y1)-Y1 of one (sub-)step of length h from (Xin,Yn,mgn), Y1=1/(1+exp(-z))
   subroutine rsec(sp,Xin,Yn,mgn,h,z,R,dXi,Ss,En,ds,od)
      type(sprob), intent(in)  :: sp
      real(QP),    intent(in)  :: Xin(4),Yn,mgn,h,z
      real(QP),    intent(out) :: R,dXi(4),Ss(4,4)
      real(QP),    intent(out), optional :: En
      integer,     intent(in),  optional :: ds,od
      integer :: dsh,ord
      real(QP) :: Y1,Y1c,B5(5,5),E5(5,5),z0(5),ze(5)
      Y1=1.0_QP/(1.0_QP+exp(-z)); Y1c=1.0_QP/(1.0_QP+exp(z))
      call make_ssec(sp,Yn,mgn,Y1,Y1c,Ss)
      B5=0.0_QP
      B5(1:4,1:4)=-h*matmul(Ss,sp%pb%L)
      B5(1:4,5)=h*matmul(Ss,sp%pb%JB)
      z0=[Xin,1.0_QP]
      dsh=0; ord=30
      if (present(ds)) dsh=ds
      if (present(od)) ord=od
      call qp_expm(5,B5,E5,dsh,ord)
      ze=matmul(E5,z0)
      dXi=ze(1:4)-Xin
      R=Yn+dXi(4)-Y1
      if (present(En)) En=maxval(sum(abs(E5(1:4,1:4)),dim=1))
   end subroutine rsec

   logical function finq(a)
      real(QP), intent(in) :: a
      finq=(abs(a).le.huge(1.0_QP))
   end function finq

   real(QP) function zof(Y)
      real(QP), intent(in) :: Y
      zof=log(Y)-log(1.0_QP-Y)
   end function zof

   !> Robust bracketed root in z: expansion from z(Y^n), then Illinois regula falsi with bisection safeguard
   subroutine root_br(sp,Xin,Yn,mgn,h,zr,dXi,Ss,found,nev)
      type(sprob), intent(in)  :: sp
      real(QP),    intent(in)  :: Xin(4),Yn,mgn,h
      real(QP),    intent(out) :: zr,dXi(4),Ss(4,4)
      logical,     intent(out) :: found
      integer,     intent(out) :: nev
      real(QP), parameter :: zmax=11000.0_QP,ztol=1.0e-24_QP
      real(QP) :: za,zb,fa,fb,step,dirn,zn,fn,wold,d(4),S4(4,4),zl
      integer :: it,side,cnt
      found=.false.; nev=0
      za=zof(Yn); call rsec(sp,Xin,Yn,mgn,h,za,fa,dXi,Ss); nev=1
      zr=za
      if (.not.finq(fa)) return
      if (fa.eq.0.0_QP) then
         found=.true.; return
      end if
      dirn=sign(1.0_QP,fa); step=0.25_QP
      do
         zb=za+dirn*step
         call rsec(sp,Xin,Yn,mgn,h,zb,fb,d,S4); nev=nev+1
         if (.not.finq(fb)) then
            step=0.5_QP*step
            if (step.lt.1.0e-6_QP.or.nev.gt.400) return
            cycle
         end if
         if (fb.eq.0.0_QP) then
            zr=zb; dXi=d; Ss=S4; found=.true.; return
         end if
         if (sign(1.0_QP,fb).ne.sign(1.0_QP,fa)) exit
         za=zb; fa=fb; step=2.0_QP*step
         if (abs(za).gt.zmax.or.nev.gt.400) return
      end do
      found=.true.
      side=0; wold=abs(zb-za); cnt=0; zl=zb
      do it=1,400
         zn=zb-fb*(zb-za)/(fb-fa)
         cnt=cnt+1
         if (.not.(zn.gt.min(za,zb).and.zn.lt.max(za,zb))) zn=0.5_QP*(za+zb)
         if (cnt.ge.4) then
            if (abs(zb-za).gt.0.5_QP*wold) then
               zn=0.5_QP*(za+zb); side=0
            end if
            wold=abs(zb-za); cnt=0
         end if
         call rsec(sp,Xin,Yn,mgn,h,zn,fn,d,S4); nev=nev+1
         if (.not.finq(fn)) then
            zn=0.5_QP*(za+zb); call rsec(sp,Xin,Yn,mgn,h,zn,fn,d,S4); nev=nev+1
         end if
         zr=zn; dXi=d; Ss=S4
         if (fn.eq.0.0_QP) return
         if (abs(zn-zl).le.ztol) return
         zl=zn
         if (sign(1.0_QP,fn).eq.sign(1.0_QP,fa)) then
            za=zn; fa=fn
            if (side.eq.1) fb=0.5_QP*fb
            side=1
         else
            zb=zn; fb=fn
            if (side.eq.-1) fa=0.5_QP*fa
            side=-1
         end if
         if (abs(zb-za).le.ztol) return
      end do
      found=.false.
   end subroutine root_br

   !> Safeguarded secant in Y from Y0 (first step Y0+R(Y0)) until |dY1|<=1e-10 min(Y1,1-Y1); nev counts R evaluations
   subroutine root_sec(sp,Xin,Yn,mgn,h,Yr,nev,ok)
      type(sprob), intent(in)  :: sp
      real(QP),    intent(in)  :: Xin(4),Yn,mgn,h
      real(QP),    intent(out) :: Yr
      integer,     intent(out) :: nev
      logical,     intent(out) :: ok
      real(QP) :: Ya,Yb,fa,fb,lo,hi,Ynew,d(4),Ss(4,4)
      integer :: nbis
      ok=.false.; lo=0.0_QP; hi=1.0_QP; nbis=0
      Ya=Yn; call rsec(sp,Xin,Yn,mgn,h,zof(Ya),fa,d,Ss); nev=1; Yr=Ya
      if (.not.finq(fa)) return
      if (fa.eq.0.0_QP) then
         ok=.true.; return
      end if
      if (fa.gt.0.0_QP) then
         lo=Ya
      else
         hi=Ya
      end if
      Yb=Ya+fa
      if (.not.(Yb.gt.lo.and.Yb.lt.hi)) call bis(lo,hi,nbis,Yb)
      do
         Yr=Yb
         if (abs(Yb-Ya).le.1.0e-10_QP*min(Yb,1.0_QP-Yb)) then
            ok=.true.; return
         end if
         if (nev.ge.300) return
         call rsec(sp,Xin,Yn,mgn,h,zof(Yb),fb,d,Ss); nev=nev+1
         if (fb.eq.0.0_QP) then
            ok=.true.; return
         end if
         if (finq(fb)) then
            if (fb.gt.0.0_QP) then
               lo=max(lo,Yb)
            else
               hi=min(hi,Yb)
            end if
            Ynew=Yb-fb*(Yb-Ya)/(fb-fa)
         else
            Ynew=-1.0_QP
         end if
         if (.not.(Ynew.gt.lo.and.Ynew.lt.hi)) then
            ! a converged secant step onto the bracket end is accepted
            if (abs(Ynew-Yb).le.1.0e-10_QP*min(Yb,1.0_QP-Yb)) then
               ok=.true.; return
            end if
            call bis(lo,hi,nbis,Ynew)
         else
            nbis=0
         end if
         Ya=Yb; fa=fb; Yb=Ynew
      end do
   end subroutine root_sec

   !> Bisection in z inside (lo,hi) of root_sec, with a doubling step while one end is still 0 or 1
   subroutine bis(lo,hi,nbis,Ym)
      real(QP), intent(in)    :: lo,hi
      integer,  intent(inout) :: nbis
      real(QP), intent(out)   :: Ym
      real(QP) :: zm,w
      w=4.0_QP*2.0_QP**min(nbis,10)
      if (lo.le.0.0_QP) then
         zm=zof(hi)-w
      else if (hi.ge.1.0_QP) then
         zm=zof(lo)+w
      else
         zm=0.5_QP*(zof(lo)+zof(hi))
      end if
      nbis=nbis+1
      Ym=1.0_QP/(1.0_QP+exp(-zm))
   end subroutine bis

   !> Maximum of |a-b|_k/sc_k
   real(WP) function emax(a,b,sc)
      real(QP), intent(in) :: a(4),b(4)
      real(WP), intent(in) :: sc(4)
      integer :: k
      emax=0.0_WP
      do k=1,4
         ! components with a zero stored scale are counted separately
         if (sc(k).le.1.0e-200_WP) cycle
         emax=max(emax,real(abs(a(k)-b(k))/real(sc(k),QP),WP))
      end do
   end function emax

   !> Xi of V_CB at xi (xifun); ok=.false. when m_g<=0 or a log argument is not positive
   subroutine xi_cb(pb,xq,Xf,ok)
      type(prob), intent(in)  :: pb
      real(QP),   intent(in)  :: xq(4)
      real(QP),   intent(out) :: Xf(4)
      logical,    intent(out) :: ok
      real(QP) :: dX(4,4)
      call xifun(pb,xq,Xf,dX,.false.,ok)
   end subroutine xi_cb

   subroutine run_main(sname,isl,nsl)
      character(len=*), intent(in) :: sname
      integer,          intent(in) :: isl,nsl
      type(seld), allocatable :: sel(:)
      type(recd), allocatable :: rec(:)
      type(hdrt) :: hdr
      integer :: nsel,i,m,u
      character(len=64) :: fname
      call load_set(sname,sel,nsel,hdr)
      if (nlim.gt.0) nsel=min(nsel,nlim)
      allocate(rec(nsel))
      !$omp parallel do schedule(dynamic,4) default(shared) private(i)
      do i=1,nsel
         if (mod(i-1,nsl).eq.isl-1) call one_draw(sel(i),i,rec(i))
      end do
      !$omp end parallel do
      write(fname,'(a,a,a,i0,a)') 'sec_',trim(sname),'_',isl,'.bin'
      open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='replace')
      m=0
      do i=1,nsel
         if (mod(i-1,nsl).eq.isl-1) m=m+1
      end do
      write(u) nsel,m
      do i=1,nsel
         if (mod(i-1,nsl).eq.isl-1) write(u) i,rec(i)
      end do
      close(u)
      write(*,'(a,a,a,i0,a,i0,a,i0)') 'main set ',trim(sname),' slice ',isl,'/',nsl,' draws ',m
   end subroutine run_main

   subroutine one_draw(sd,idx,rc)
      type(seld), intent(in)  :: sd
      integer,    intent(in)  :: idx
      type(recd), intent(out) :: rc
      type(sprob) :: sp
      type(stres) :: res
      type(vdat) :: d
      real(QP) :: Y0,mg0,zr,dXi(4),Ss(4,4),R,En,xi(4),Sq(4,1),Xs(4),Xc(4),Xl(4),Yr,Y1,A4(4,4),B5(5,5),E5(5,5),xi2(4),Sq5(5,5)
      real(QP) :: dxe2(4),dxm2(4),dxe1(4),dxm1(4),wq(4),Mq(4,4),d2(4),dS,mv1,ma1,mg1,rowm
      real(WP) :: gn
      integer :: k,j,nev,nsec
      real(QP) :: Rm,Rp,d3(4),S3(4,4)
      logical :: found,ok,oks
      d=sd%d
      rc%n=sd%n; rc%grp=sd%grp; rc%ierr4=sd%ierr(4); rc%VF=sd%VF; rc%Sv=sd%Sv; rc%SBv=sd%SBv
      rc%muC=d%rC*abs(real(sd%Sx(3,3),WP)); rc%muBv=d%rBv*abs(real(sd%Sx(4,4),WP))
      rc%muBl=d%rBl*abs(real(sd%Sx(1,1),WP)); rc%muBg=d%rBg*abs(real(sd%Sx(2,2),WP)); rc%muT=d%rT*abs(d%S(1,1))
      rc%rC0=(d%rC.eq.0.0_WP.and.d%rCT.eq.0.0_WP)
      call sprob_init(sd,sp)
      Y0=sp%pb%Yq0; mg0=sp%pb%mv0+sp%pb%ma0
      ! C0a
      call make_ssec(sp,Y0,mg0,Y0,1.0_QP-Y0,Ss)
      rc%c0a=0.0_WP
      do k=1,4
         rowm=maxval(abs(sp%pb%S(k,:)))
         rc%c0a=max(rc%c0a,real(maxval(abs(Ss(k,:)-sp%pb%S(k,:)))/rowm,WP))
      end do
      rc%mgcbr=real((mg0+sd%xi(3,4))/mg0,WP)
      xi=sd%xi(:,4)
      call xi_cb(sp%pb,xi,Xc,oks)
      xi=sd%xi(:,1)
      Xl=sp%pb%Xi0+matmul(sp%pb%S,xi)
      rc%elin_xi=emax(sd%xi(:,1),sd%xi(:,4),sd%sc)
      rc%Xlin=-1.0_WP
      if (oks) rc%Xlin=emax(Xl,Xc,sd%s)
      ! secant count
      call root_sec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),Yr,nsec,ok)
      rc%nsec=nsec; rc%secok=merge(1,0,ok)
      ! robust root
      call root_br(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zr,dXi,Ss,found,nev)
      rc%found=merge(1,0,found); rc%nbr=nev; rc%secmis=0
      rc%z1=real(zr,WP); rc%mg1r=0.0_WP; rc%mv1r=0.0_WP; rc%ma1r=0.0_WP; rc%c0brel=-1.0_WP; rc%c0bs=-1.0_WP
      rc%esec_xi=-1.0_WP; rc%Xsec=-1.0_WP; rc%unst=0; rc%detneg=0; rc%detSneg=merge(1,0,qdet4(sp%pb%S).lt.0.0_QP)
      rc%c4app=0; rc%c4err=-1.0_WP; rc%xchk=-1.0_WP; rc%gn=-1.0_WP; rc%resid=-1.0_WP; rc%zconf=0; rc%nstat=count(sd%s.le.1.0e-200_WP); rc%statd=0.0_WP
      if (.not.found) return
      Y1=1.0_QP/(1.0_QP+exp(-zr))
      if (ok) then
         if (abs(Yr-Y1).gt.1.0e-8_QP*min(Y1,1.0_QP-Y1)) rc%secmis=1
      end if
      call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zr,R,dXi,Ss,En)
      rc%gn=real(min(En,1.0e300_QP),WP)
      rc%resid=real(min(abs(R),1.0e300_QP),WP)
      if (.not.(abs(R).le.1.0e-6_QP)) then
         ! sign change through overflow, not a zero of R
         rc%found=2; return
      end if
      call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zr-1.0e-6_QP,Rm,d3,S3,ds=4,od=40)
      call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zr+1.0e-6_QP,Rp,d3,S3,ds=4,od=40)
      rc%zconf=merge(1,0,Rm.gt.0.0_QP.and.Rp.lt.0.0_QP.or.Rm.lt.0.0_QP.and.Rp.gt.0.0_QP)
      call qp_solve(4,Ss,reshape(dXi,[4,1]),1,Sq)
      xi=Sq(:,1)
      mg1=mg0+xi(3); mv1=sp%pb%mv0+xi(3)+xi(4); ma1=sp%pb%ma0-xi(4)
      rc%mg1r=real(mg1/mg0,WP); rc%mv1r=real(mv1/mg0,WP); rc%ma1r=real(ma1/mg0,WP)
      Xs=sp%pb%Xi0+dXi
      ! C0b: only where the V_CB kinematics exists
      call xi_cb(sp%pb,xi,d2,ok)
      if (ok) then
         rc%c0brel=0.0_WP
         do k=1,4
            rc%c0brel=max(rc%c0brel,real(abs(Xs(k)-d2(k))/max(abs(Xs(k)),tiny(1.0_QP)),WP))
         end do
         rc%c0bs=emax(Xs,d2,sd%s)
         do k=1,4
            if (sd%s(k).le.1.0e-200_WP) rc%statd=max(rc%statd,real(abs(Xs(k)-d2(k))/abs(sp%pb%Xi0(k)),WP))
         end do
      end if
      rc%esec_xi=emax(xi,sd%xi(:,4),sd%sc)
      if (oks) rc%Xsec=emax(Xs,Xc,sd%s)
      ! C3
      call stab(Ss,d2r(d),.false.,res)
      rc%unst=merge(1,0,res%b); rc%detneg=merge(1,0,res%a)
      ! C4
      if (En.le.1.0e-16_QP.and.d%rT.gt.0.0_WP.and.d%rC.gt.0.0_WP.and.d%rBl.gt.0.0_WP.and.d%rBg.gt.0.0_WP.and.d%rBv.gt.0.0_WP) then
         Sq5=0.0_QP
         do k=1,4
            do j=1,4
               Sq5(ix(j),ix(k))=sp%pb%S(j,k)
            end do
         end do
         call refs(d,Sq5,0,1,dxe2,dxm2,dxe1,dxm1,wq,Mq,gn)
         rc%c4app=1; rc%c4err=0.0_WP
         do k=1,4
            rc%c4err=max(rc%c4err,real(abs(dXi(k)-wq(k))/real(sd%s(k),QP),WP))
         end do
      end if
      ! cross-check of xi by the augmented transfer-space exponential
      if (mod(idx,20).eq.0) then
         B5=0.0_QP
         B5(1:4,1:4)=-real(dt,QP)*matmul(sp%pb%L,Ss)
         B5(1:4,5)=real(dt,QP)*(sp%pb%JB-matmul(sp%pb%L,sp%pb%Xi0))
         call qp_expm(5,B5,E5,0,30)
         xi2=E5(1:4,5)
         rc%xchk=emax(xi2,xi,sd%sc)
      end if
   end subroutine one_draw

   !> V_sec with N equal sub-steps; flag 0 ok, 1 m_g<=0, 2 no bracket
   subroutine substeps(sp,N,xi,Xf,flag)
      type(sprob), intent(in)  :: sp
      integer,     intent(in)  :: N
      real(QP),    intent(out) :: xi(4),Xf(4)
      integer,     intent(out) :: flag
      real(QP) :: h,Xn(4),Yn,mgn,zr,dXi(4),Ss(4,4),Sq(4,1),mv,mg0
      integer :: j,nev
      logical :: found
      h=real(dt,QP)/real(N,QP)
      mg0=sp%pb%mv0+sp%pb%ma0
      Xn=sp%pb%Xi0; Yn=sp%pb%Yq0; mgn=mg0; xi=0.0_QP; flag=0; Xf=Xn
      do j=1,N
         call root_br(sp,Xn,Yn,mgn,h,zr,dXi,Ss,found,nev)
         if (.not.found) then
            flag=2; return
         end if
         call qp_solve(4,Ss,reshape(dXi,[4,1]),1,Sq)
         xi=xi+Sq(:,1)
         Xf=Xn+dXi
         mgn=mg0+xi(3)
         if (.not.(mgn.gt.0.0_QP)) then
            flag=1; return
         end if
         mv=sp%pb%mv0+xi(3)+xi(4)
         Yn=mv/mgn
         if (.not.(Yn.gt.0.0_QP.and.Yn.lt.1.0_QP)) then
            flag=1; return
         end if
         Xn(1:3)=Xf(1:3); Xn(4)=Yn
      end do
   end subroutine substeps

   !> ~ntot draws of one (set,grp) with ierr(4)=0, round-robin over the decades of mu_C (last bin r_C=0), evenly spaced in each
   subroutine pick_sub(sel,nsel,g,ntot,list,m)
      type(seld), intent(in)  :: sel(:)
      integer,    intent(in)  :: nsel,g,ntot
      integer,    intent(out) :: list(ntot),m
      integer, allocatable :: bin(:),memb(:)
      integer :: cnt(-40:41),q(-40:41),i,b,navail,c,j
      allocate(bin(nsel),memb(nsel))
      cnt=0; q=0
      do i=1,nsel
         bin(i)=-99
         if (sel(i)%grp.ne.g.or.sel(i)%ierr(4).ne.0) cycle
         bin(i)=decade(sel(i)%d%rC*abs(real(sel(i)%Sx(3,3),WP)))
         cnt(bin(i))=cnt(bin(i))+1
      end do
      navail=sum(cnt); m=0
      do while (m.lt.min(ntot,navail))
         do b=-40,41
            if (q(b).lt.cnt(b).and.m.lt.min(ntot,navail)) then
               q(b)=q(b)+1; m=m+1
            end if
         end do
      end do
      j=0
      do b=-40,41
         if (q(b).eq.0) cycle
         c=0
         do i=1,nsel
            if (bin(i).eq.b) then
               c=c+1; memb(c)=i
            end if
         end do
         do i=1,q(b)
            j=j+1; list(j)=memb(int((real(i,WP)-0.5_WP)*real(c,WP)/real(q(b),WP))+1)
         end do
      end do
   end subroutine pick_sub

   !> Decade of mu_C, 41 = zero
   integer function decade(mu)
      real(WP), intent(in) :: mu
      if (mu.le.0.0_WP) then
         decade=41
      else
         decade=max(-40,min(40,floor(log10(mu))))
      end if
   end function decade

   subroutine run_sub(sname,isl,nsl)
      character(len=*), intent(in) :: sname
      integer,          intent(in) :: isl,nsl
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      integer :: nsel,i,g,m(2),list(300,2),u,j,N,k,flag(7),nt
      integer, allocatable :: idx(:),fl(:,:)
      real(WP), allocatable :: ex(:,:),eX2(:,:),mu(:)
      real(QP) :: xi(4),Xf(4),Xc(4)
      type(sprob) :: sp
      logical :: ok
      character(len=64) :: fname
      call load_set(sname,sel,nsel,hdr)
      do g=1,2
         call pick_sub(sel,nsel,g,300,list(:,g),m(g))
      end do
      nt=m(1)+m(2)
      allocate(idx(nt),fl(7,nt),ex(7,nt),eX2(7,nt),mu(nt))
      idx(1:m(1))=list(1:m(1),1); idx(m(1)+1:nt)=list(1:m(2),2)
      !$omp parallel do schedule(dynamic,1) default(shared) private(i,k,N,sp,xi,Xf,Xc,ok,flag)
      do i=1,nt
         if (mod(i-1,nsl).ne.isl-1) cycle
         call sprob_init(sel(idx(i)),sp)
         call xi_cb(sp%pb,sel(idx(i))%xi(:,4),Xc,ok)
         do k=1,7
            N=2**(k-1)
            call substeps(sp,N,xi,Xf,fl(k,i))
            ex(k,i)=emax(xi,sel(idx(i))%xi(:,4),sel(idx(i))%sc)
            eX2(k,i)=emax(Xf,Xc,sel(idx(i))%s)
         end do
      end do
      !$omp end parallel do
      write(fname,'(a,a,a,i0,a)') 'sub_',trim(sname),'_',isl,'.bin'
      open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='replace')
      j=0
      do i=1,nt
         if (mod(i-1,nsl).eq.isl-1) j=j+1
      end do
      write(u) j
      do i=1,nt
         if (mod(i-1,nsl).ne.isl-1) cycle
         write(u) idx(i),sel(idx(i))%n,sel(idx(i))%grp,sel(idx(i))%d%rC*abs(real(sel(idx(i))%Sx(3,3),WP)),fl(:,i),ex(:,i),eX2(:,i)
      end do
      close(u)
      write(*,'(a,a,a,i0,a,i0,a,i0,a,2i5)') 'sub set ',trim(sname),' slice ',isl,'/',nsl,' draws ',j,' ; picked grp1,grp2 =',m
   end subroutine run_sub

   !> C1 scan: sign changes of R on ~186 z points; all grp 2 and evenly spaced grp 1 up to 1500 per set
   subroutine run_scan(sname,isl,nsl)
      character(len=*), intent(in) :: sname
      integer,          intent(in) :: isl,nsl
      integer, parameter :: np=186
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      type(sprob) :: sp
      integer :: nsel,i,j,k,n1,n2,m1,nt,u,m,c,mm
      integer, allocatable :: idx(:),ig1(:),nch(:),nnf(:),sg0(:)
      real(QP) :: z(np),zc(2),R,dXi(4),Ss(4,4),t,Rl,Y0,mg0,YB
      character(len=64) :: fname
      call load_set(sname,sel,nsel,hdr)
      allocate(idx(1500),ig1(nsel))
      n1=0; n2=0
      do i=1,nsel
         if (sel(i)%grp.eq.1) then
            n1=n1+1; ig1(n1)=i
         else
            n2=n2+1; idx(n2)=i
         end if
      end do
      m1=min(n1,1500-n2)
      do i=1,m1
         idx(n2+i)=ig1(int((real(i,WP)-0.5_WP)*real(n1,WP)/real(m1,WP))+1)
      end do
      nt=n2+m1
      if (nlim.gt.0) nt=min(nt,nlim)
      allocate(nch(nt),nnf(nt),sg0(nt))
      !$omp parallel do schedule(dynamic,4) default(shared) private(i,j,k,sp,z,zc,R,dXi,Ss,t,Rl,Y0,mg0,YB,mm)
      do i=1,nt
         if (mod(i-1,nsl).ne.isl-1) cycle
         call sprob_init(sel(idx(i)),sp)
         Y0=sp%pb%Yq0; mg0=sp%pb%mv0+sp%pb%ma0; YB=real(sel(idx(i))%d%YB,QP)
         zc=[zof(Y0),zof(YB)]
         ! 100 uniform in [-60,40], 41 around each of z(Y0), z(YB), 4 far points
         do j=1,100
            z(j)=-60.0_QP+100.0_QP*real(j-1,QP)/99.0_QP
         end do
         mm=100
         do k=1,2
            mm=mm+1; z(mm)=zc(k)
            do j=1,20
               t=10.0_QP**(-6.0_QP+7.0_QP*real(j-1,QP)/19.0_QP)
               mm=mm+1; z(mm)=zc(k)+t
               mm=mm+1; z(mm)=zc(k)-t
            end do
         end do
         z(183:186)=[-2000.0_QP,-200.0_QP,200.0_QP,2000.0_QP]
         call qsortz(np,z)
         nch(i)=0; nnf(i)=0; sg0(i)=0; Rl=0.0_QP
         do j=1,np
            call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),z(j),R,dXi,Ss)
            if (.not.finq(R)) then
               nnf(i)=nnf(i)+1; cycle
            end if
            if (R.eq.0.0_QP) cycle
            if (Rl.eq.0.0_QP) then
               sg0(i)=merge(1,-1,R.gt.0.0_QP)
            else if ((R.gt.0.0_QP).neqv.(Rl.gt.0.0_QP)) then
               nch(i)=nch(i)+1
            end if
            Rl=R
         end do
         if (Rl.gt.0.0_QP) sg0(i)=sg0(i)+10
      end do
      !$omp end parallel do
      write(fname,'(a,a,a,i0,a)') 'scan_',trim(sname),'_',isl,'.bin'
      open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='replace')
      m=0
      do i=1,nt
         if (mod(i-1,nsl).eq.isl-1) m=m+1
      end do
      write(u) m
      do i=1,nt
         if (mod(i-1,nsl).eq.isl-1) write(u) sel(idx(i))%n,sel(idx(i))%grp,nch(i),nnf(i),sg0(i)
      end do
      close(u)
      write(*,'(a,a,a,i0,a,i0,a,i0,a,2i6)') 'scan set ',trim(sname),' slice ',isl,'/',nsl,' draws ',m,' ; available grp1,grp2 =',n1,n2
   end subroutine run_scan

   subroutine qsortz(n,z)
      integer,  intent(in)    :: n
      real(QP), intent(inout) :: z(n)
      real(QP) :: t
      integer :: i,j
      do i=2,n
         t=z(i); j=i-1
         do
            if (j.lt.1) exit
            if (z(j).le.t) exit
            z(j+1)=z(j); j=j-1
         end do
         z(j+1)=t
      end do
   end subroutine qsortz

   !> Serial rerun of the make_draw sequence (50000 draws): A, U_C, m_l0 of the selected draws; identity and t=0 checks
   subroutine run_regen(sname)
      character(len=*), intent(in) :: sname
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      type(vdat) :: dd
      type(prm) :: pr
      type(auxt) :: ax
      type(prob) :: pb
      real(QP) :: Sq(5,5),xq(4),Xf(4),dX(4,4),rr(4),sig
      real(WP) :: x0(7),A,UC,Sd(5,5),eT,eS,ref(4)
      real(WP), allocatable :: Aa(:),UCa(:),mla(:)
      integer, allocatable :: map(:)
      integer :: nsel,i,j,k,nused,why,u,nid,nmatch
      logical :: ok,same
      character(len=64) :: fname
      call load_set(sname,sel,nsel,hdr)
      allocate(map(50000),Aa(nsel),UCa(nsel),mla(nsel))
      map=0
      do i=1,nsel
         map(sel(i)%n)=i
      end do
      nused=0; nid=0; nmatch=0; eT=0.0_WP; eS=0.0_WP
      do while (nused.lt.50000)
         call make_draw(trim(tag),dd,Sq,pr,ax,x0,ok,why)
         if (.not.ok) cycle
         nused=nused+1
         i=map(nused)
         if (i.eq.0) cycle
         nmatch=nmatch+1
         same=all(transfer(dd,[0_8]).eq.transfer(sel(i)%d,[0_8]))
         if (.not.(same.and.sel(i)%VF.eq.pr%VF.and.sel(i)%Sv.eq.pr%S.and.sel(i)%SBv.eq.pr%SB)) then
            nid=nid+1; cycle
         end if
         do k=1,5
            do j=1,5
               Sd(j,k)=real(Sq(j,k),WP)
            end do
         end do
         call ac_of(pr,Sd,ax,A,UC)
         Aa(i)=A; UCa(i)=UC; mla(i)=x0(3)
         ! t=0 rates and sigma of the state-following form
         call vr_prob(sel(i),A,UC,x0(3),pb)
         xq=0.0_QP
         call xifun(pb,xq,Xf,dX,.false.,ok)
         call vr_rates(pb,xq,Xf,rr,sig)
         ref=[dd%rT,dd%rC,dd%rCT,dd%rTC]
         do k=1,4
            if (ref(k).ne.0.0_WP) then
               eT=max(eT,real(abs(rr(k)-real(ref(k),QP))/abs(real(ref(k),QP)),WP))
            else if (rr(k).ne.0.0_QP) then
               eT=huge(1.0_WP)
            end if
         end do
         eS=max(eS,real(abs(sig-real(dd%sigma,QP))/abs(real(dd%sigma,QP)),WP))
      end do
      write(*,'(a,a,a,i0,a,i0,a,i0,a,es10.2,a,es10.2)') 'regen set ',trim(sname),' selected ',nsel,' matched by draw number ',nmatch,' not identical ',nid,' ; t=0 max rel rate error ',eT,' sigma ',eS
      write(fname,'(a,a,a)') 'vr_',trim(sname),'.bin'
      open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='replace')
      write(u) nsel,nmatch,nid,eT,eS
      write(u) Aa,UCa,mla
      close(u)
   end subroutine run_regen

   !> A and U_C of get_rates
   subroutine ac_of(p,S,ax,A,UC)
      type(prm),  intent(in)  :: p
      real(WP),   intent(in)  :: S(5,5)
      type(auxt), intent(in)  :: ax
      real(WP),   intent(out) :: A,UC
      type(rts) :: r
      r=get_rates(p,S,ax,A,UC)
   end subroutine ac_of

   subroutine vr_prob(sd,A,UC,ml0,pb)
      type(seld), intent(in)  :: sd
      real(WP),   intent(in)  :: A,UC,ml0
      type(prob), intent(out) :: pb
      call build_prob(sd,4,pb)
      pb%vr=.true.
      pb%A=real(A,QP); pb%UC=real(UC,QP); pb%Ul=real(sd%d%Ul,QP); pb%Ug=real(sd%d%Ug,QP); pb%ml0=real(ml0,QP)
      pb%cpv=real(gas%cp(1),QP); pb%qv=real(gas%q(1),QP)
      pb%hls0=pb%cpv*pb%Tg0+pb%qv-pb%Tg0*real(sd%d%sigma,QP)-real(sd%d%FC0,QP)
   end subroutine vr_prob

   !> State-following plane rates rr=[r_T,r_C,r_CT,r_TC] and sigma
   subroutine vr_rates(pb,xq,Xf,rr,sig)
      type(prob), intent(in)  :: pb
      real(QP),   intent(in)  :: xq(4),Xf(4)
      real(QP),   intent(out) :: rr(4),sig
      real(QP) :: Tl,Tg,FC,hls,w,Del
      Tl=Xf(1); Tg=Xf(2); FC=-Xf(3)
      hls=pb%hls0+xq(1)/pb%ml0
      sig=(pb%cpv*Tg+pb%qv-hls-FC)/Tg
      w=Tl*pb%UC*sig*sig
      Del=pb%Ul+pb%Ug+w
      rr(1)=pb%A*pb%Ul*(pb%Ug+w)/Del
      rr(2)=pb%A*pb%UC*(pb%Ul+pb%Ug)/Del
      rr(3)=pb%A*pb%Ul*pb%UC*sig/Del
      rr(4)=Tl*rr(3)
   end subroutine vr_rates

   !> Right-hand side and Jacobian of V_r (rates added to the Jacobian analytically)
   subroutine rhs_vr(pb,xq,f,Jm,jac,ok)
      type(prob), intent(in)  :: pb
      real(QP),   intent(in)  :: xq(4)
      real(QP),   intent(out) :: f(4),Jm(4,4)
      logical,    intent(in)  :: jac
      logical,    intent(out) :: ok
      real(QP) :: Xf(4),dX(4,4),L(4,4),rr(4),sig,Tl,Tg,w,Del,dTl,dTg,dsg,dw,drT,drC,drCT,drTC,d12
      integer :: i,j,k
      call xifun(pb,xq,Xf,dX,jac,ok)
      if (.not.ok) then
         f=0.0_QP; Jm=0.0_QP; return
      end if
      call vr_rates(pb,xq,Xf,rr,sig)
      L=pb%L
      call vr_L(pb,rr,L)
      do i=1,4
         f(i)=pb%JB(i)
         do j=1,4
            f(i)=f(i)-L(i,j)*Xf(j)
         end do
      end do
      if (.not.jac) return
      do j=1,4
         do i=1,4
            Jm(i,j)=0.0_QP
            do k=1,4
               Jm(i,j)=Jm(i,j)-L(i,k)*dX(k,j)
            end do
         end do
      end do
      Tl=Xf(1); Tg=Xf(2); w=Tl*pb%UC*sig*sig; Del=pb%Ul+pb%Ug+w; d12=Xf(1)-Xf(2)
      do j=1,4
         dTl=dX(1,j); dTg=dX(2,j)
         dsg=((pb%cpv-sig)*dTg+dX(3,j))/Tg
         if (j.eq.1) dsg=dsg-1.0_QP/(pb%ml0*Tg)
         dw=pb%UC*sig*sig*dTl+2.0_QP*Tl*pb%UC*sig*dsg
         drT=pb%A*pb%Ul*pb%Ul*dw/(Del*Del)
         drC=-rr(2)*dw/Del
         drCT=pb%A*pb%Ul*pb%UC*(dsg/Del-sig*dw/(Del*Del))
         drTC=rr(3)*dTl+Tl*drCT
         Jm(1,j)=Jm(1,j)-(drT*d12-drTC*Xf(3))
         Jm(2,j)=Jm(2,j)-(-drT*d12+drTC*Xf(3))
         Jm(3,j)=Jm(3,j)-(-drCT*d12+drC*Xf(3))
      end do
   end subroutine rhs_vr

   subroutine vr_L(pb,rr,L)
      type(prob), intent(in)    :: pb
      real(QP),   intent(in)    :: rr(4)
      real(QP),   intent(inout) :: L(4,4)
      L(1,1)=pb%rBl+rr(1); L(1,2)=-rr(1); L(1,3)=-rr(4)
      L(2,1)=-rr(1); L(2,2)=pb%rBg+rr(1); L(2,3)=rr(4)
      L(3,1)=-rr(3); L(3,2)=rr(3); L(3,3)=rr(2)
   end subroutine vr_L

   !> Jacobian check of V_r against central differences at the V_CB end state of some draws
   subroutine run_vrjac(sname)
      character(len=*), intent(in) :: sname
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      type(prob) :: pb
      real(WP), allocatable :: Aa(:),UCa(:),mla(:)
      real(QP) :: xq(4),xp(4),f(4),fp(4),fm(4),Jm(4,4),Jd(4,4),Jf(4,4),hh,err,mx
      integer :: nsel,i,j,k,n
      logical :: ok,ok1,ok2
      call load_set(sname,sel,nsel,hdr)
      call load_vr(sname,nsel,Aa,UCa,mla)
      mx=0.0_QP; n=0
      do i=1,nsel,97
         if (sel(i)%ierr(4).ne.0) cycle
         call vr_prob(sel(i),Aa(i),UCa(i),mla(i),pb)
         xq=0.5_QP*sel(i)%xi(:,4)
         call rhsf(pb,xq,f,Jm,.true.,ok)
         if (.not.ok) cycle
         do j=1,4
            hh=1.0e-12_QP*max(abs(xq(j)),1.0e-6_QP*(pb%mv0+pb%ma0))
            xp=xq; xp(j)=xq(j)+hh; call rhsf(pb,xp,fp,Jd,.false.,ok1)
            xp=xq; xp(j)=xq(j)-hh; call rhsf(pb,xp,fm,Jd,.false.,ok2)
            Jf(:,j)=(fp-fm)/(2.0_QP*hh)
         end do
         if (.not.(ok1.and.ok2)) cycle
         n=n+1
         do j=1,4
            err=maxval(abs(Jf(:,j)-Jm(:,j)))/max(maxval(abs(Jm(:,j))),tiny(1.0_QP))
            mx=max(mx,err)
         end do
      end do
      write(*,'(a,a,a,i0,a,es10.2)') 'V_r Jacobian check set ',trim(sname),': ',n,' draws, max column error analytic vs central difference ',real(mx,WP)
   end subroutine run_vrjac

   subroutine load_vr(sname,nsel,Aa,UCa,mla)
      character(len=*), intent(in) :: sname
      integer,          intent(in) :: nsel
      real(WP), allocatable, intent(out) :: Aa(:),UCa(:),mla(:)
      integer :: u,n,nm,ni
      real(WP) :: eT,eS
      character(len=64) :: fname
      write(fname,'(a,a,a)') 'vr_',trim(sname),'.bin'
      open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old')
      read(u) n,nm,ni,eT,eS
      if (n.ne.nsel.or.nm.ne.nsel.or.ni.ne.0) error stop 'regen file does not match'
      allocate(Aa(n),UCa(n),mla(n))
      read(u) Aa,UCa,mla
      close(u)
   end subroutine load_vr

   !> V_r on all grp 2 and every 10th grp 1 draw with ierr(4)=0
   subroutine run_vr(sname,isl,nsl)
      character(len=*), intent(in) :: sname
      integer,          intent(in) :: isl,nsl
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      type(prob) :: pb
      real(WP), allocatable :: Aa(:),UCa(:),mla(:),exi(:),erX(:),tm(:)
      integer, allocatable :: idx(:),ie(:),nst(:)
      integer :: nsel,i,n1,nt,m,u,nrej
      real(QP) :: xi(4),xf,Xr(4),Xc(4),dX(4,4)
      real(WP) :: t0
      logical :: ok,ok2
      character(len=64) :: fname
      call load_set(sname,sel,nsel,hdr)
      call load_vr(sname,nsel,Aa,UCa,mla)
      allocate(idx(nsel),exi(nsel),erX(nsel),tm(nsel),ie(nsel),nst(nsel))
      n1=0; nt=0
      do i=1,nsel
         if (sel(i)%grp.eq.1) then
            n1=n1+1
            if (mod(n1,10).ne.0) cycle
         end if
         if (sel(i)%ierr(4).ne.0) cycle
         nt=nt+1; idx(nt)=i
      end do
      if (nlim.gt.0) nt=min(nt,nlim)
      !$omp parallel do schedule(dynamic,1) default(shared) private(i,pb,xi,xf,Xr,Xc,dX,ok,ok2,nrej,t0)
      do i=1,nt
         if (mod(i-1,nsl).ne.isl-1) cycle
         call vr_prob(sel(idx(i)),Aa(idx(i)),UCa(idx(i)),mla(idx(i)),pb)
         t0=omp_get_wtime()
         call radau5(pb,xi,xf,nst(i),nrej,ie(i))
         tm(i)=omp_get_wtime()-t0
         exi(i)=-1.0_WP; erX(i)=-1.0_WP
         if (ie(i).ne.0) cycle
         exi(i)=emax(xi,sel(idx(i))%xi(:,4),sel(idx(i))%sc)
         call xifun(pb,xi,Xr,dX,.false.,ok)
         call xifun(pb,sel(idx(i))%xi(:,4),Xc,dX,.false.,ok2)
         if (ok.and.ok2) erX(i)=emax(Xr,Xc,sel(idx(i))%s)
      end do
      !$omp end parallel do
      write(fname,'(a,a,a,i0,a)') 'vre_',trim(sname),'_',isl,'.bin'
      open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='replace')
      m=0
      do i=1,nt
         if (mod(i-1,nsl).eq.isl-1) m=m+1
      end do
      write(u) m
      do i=1,nt
         if (mod(i-1,nsl).eq.isl-1) write(u) idx(i),ie(i),nst(i),exi(i),erX(i),tm(i)
      end do
      close(u)
      write(*,'(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,f8.1,a)') 'vr set ',trim(sname),' slice ',isl,'/',nsl,' draws ',m,' of ',nt,' ; ierr/=0: ',count([(mod(i-1,nsl).eq.isl-1.and.ie(i).ne.0,i=1,nt)]),' ; sum of times ',sum([(merge(tm(i),0.0_WP,mod(i-1,nsl).eq.isl-1),i=1,nt)]),' s'
   end subroutine run_vr

   !> Diagnostic: R(z) of one selected draw in three evaluations (expm controls, transfer-space form) and V_CB end Y
   subroutine run_diag(sname,idx)
      character(len=*), intent(in) :: sname
      integer,          intent(in) :: idx
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      type(sprob) :: sp
      integer :: nsel,j,k
      real(QP) :: z,R(3),Y0,mg0,Y1,Y1c,Ss(4,4),B5(5,5),E5(5,5),z0(5),ze(5),xi(4),mv,mg
      integer, parameter :: ds(2)=[0,4],od(2)=[30,40]
      call load_set(sname,sel,nsel,hdr)
      call sprob_init(sel(idx),sp)
      Y0=sp%pb%Yq0; mg0=sp%pb%mv0+sp%pb%ma0
      xi=sel(idx)%xi(:,4); mv=sp%pb%mv0+xi(3)+xi(4); mg=mg0+xi(3)
      write(*,'(a,i0,a,i0,a,es12.4,a,es12.4,a,es12.4)') 'draw ',sel(idx)%n,' V_CB ierr ',sel(idx)%ierr(4),' Y=m_v/m_g = ',real(mv/mg,WP),' m_g/m_g0 = ',real(mg/mg0,WP),' Y0 = ',real(Y0,WP)
      write(*,'(a)') '        z          Y1    R(dsh0,ord30)  R(dsh4,ord40)  R(transfer form)'
      do j=0,30
         z=-150.0_QP+5.0_QP*real(j,QP)
         if (j.gt.26) z=real((j-27)*2-4,QP)
         if (nlim.eq.2) z=-6.0_QP+0.25_QP*real(j,QP)
         if (nlim.eq.3) z=5.0_QP*real(j,QP)
         Y1=1.0_QP/(1.0_QP+exp(-z)); Y1c=1.0_QP/(1.0_QP+exp(z))
         call make_ssec(sp,Y0,mg0,Y1,Y1c,Ss)
         do k=1,2
            B5=0.0_QP
            B5(1:4,1:4)=-real(dt,QP)*matmul(Ss,sp%pb%L); B5(1:4,5)=real(dt,QP)*matmul(Ss,sp%pb%JB)
            z0=[sp%pb%Xi0,1.0_QP]
            call qp_expm(5,B5,E5,ds(k),od(k))
            ze=matmul(E5,z0)
            R(k)=Y0+(ze(4)-sp%pb%Xi0(4))-Y1
         end do
         B5=0.0_QP
         B5(1:4,1:4)=-real(dt,QP)*matmul(sp%pb%L,Ss); B5(1:4,5)=real(dt,QP)*(sp%pb%JB-matmul(sp%pb%L,sp%pb%Xi0))
         call qp_expm(5,B5,E5,0,30)
         xi=E5(1:4,5)
         R(3)=Y0+(Y1c*xi(3)+xi(4))/mg0-Y1
         write(*,'(f9.2,es12.3,3es15.5)') real(z,WP),real(Y1,WP),real(R,WP)
      end do
      signs: block
         real(QP) :: zz,Rz,Rl,zl,dX4(4),S4(4,4)
         integer :: i
         Rl=0.0_QP; zl=0.0_QP
         do i=0,6400
            zz=-120.0_QP+0.025_QP*real(i,QP)
            call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zz,Rz,dX4,S4)
            if (.not.finq(Rz)) cycle
            if (Rl.ne.0.0_QP.and.((Rz.gt.0.0_QP).neqv.(Rl.gt.0.0_QP))) write(*,'(a,2f10.3,a,2es12.3)') ' sign change z in',real(zl,WP),real(zz,WP),' R =',real(Rl,WP),real(Rz,WP)
            if (Rl.ne.0.0_QP.and.((Rz.gt.0.0_QP).neqv.(Rl.gt.0.0_QP))) then
               one_root: block
                  real(QP) :: a,b,c,Rc,Sq1(4,1)
                  integer :: j
                  a=zl; b=zz
                  do j=1,80
                     c=0.5_QP*(a+b)
                     call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),c,Rc,dX4,S4)
                     if ((Rc.gt.0.0_QP).eqv.(Rl.gt.0.0_QP)) then
                        a=c
                     else
                        b=c
                     end if
                  end do
                  call qp_solve(4,S4,reshape(dX4,[4,1]),1,Sq1)
                  write(*,'(a,f12.6,a,es11.3,a,es14.5)') '   root z =',real(c,WP),'  |R| =',real(abs(Rc),WP),'  m_g1/m_g0 =',real((mg0+Sq1(3,1))/mg0,WP)
               end block one_root
            end if
            Rl=Rz; zl=zz
         end do
      end block signs
      at_root: block
         real(QP) :: zr,dXi(4),S4(4,4),Sq(4,1),x1(4),x2(4),Re(2),mg1,mv1
         logical :: found
         integer :: nev
         call root_br(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zr,dXi,S4,found,nev)
         Y1=1.0_QP/(1.0_QP+exp(-zr)); Y1c=1.0_QP/(1.0_QP+exp(zr))
         call make_ssec(sp,Y0,mg0,Y1,Y1c,Ss)
         do k=1,2
            B5=0.0_QP
            B5(1:4,1:4)=-real(dt,QP)*matmul(Ss,sp%pb%L); B5(1:4,5)=real(dt,QP)*matmul(Ss,sp%pb%JB)
            z0=[sp%pb%Xi0,1.0_QP]
            call qp_expm(5,B5,E5,ds(k),od(k))
            ze=matmul(E5,z0)
            Re(k)=Y0+(ze(4)-sp%pb%Xi0(4))-Y1
         end do
         write(*,'(a,l2,a,es12.4,a,es12.4,a,2es11.3)') 'root found',found,' z = ',real(zr,WP),' Y1 = ',real(Y1,WP),' R/Y1 (two controls) = ',real(Re/Y1,WP)
         B5=0.0_QP
         B5(1:4,1:4)=-real(dt,QP)*matmul(Ss,sp%pb%L); B5(1:4,5)=real(dt,QP)*matmul(Ss,sp%pb%JB)
         write(*,'(a,es11.3)') '  1-norm of the augmented matrix = ',real(maxval(sum(abs(B5),dim=1)),WP)
         call qp_solve(4,S4,reshape(dXi,[4,1]),1,Sq); x1=Sq(:,1)
         B5=0.0_QP
         B5(1:4,1:4)=-real(dt,QP)*matmul(sp%pb%L,S4); B5(1:4,5)=real(dt,QP)*(sp%pb%JB-matmul(sp%pb%L,sp%pb%Xi0))
         call qp_expm(5,B5,E5,0,30); x2=E5(1:4,5)
         mg1=mg0+x1(3); mv1=sp%pb%mv0+x1(3)+x1(4)
         write(*,'(a,es11.3,a,es11.3)') '  xi=Ssec^-1 dXi: m_v1/(Y1 m_g1)-1 = ',real(mv1/(Y1*mg1)-1.0_QP,WP),' ; xi by transfer exponential: ',real((sp%pb%mv0+x2(3)+x2(4))/(Y1*(mg0+x2(3)))-1.0_QP,WP)
         do j=2,22,4
            do k=-1,1,2
               call rsec(sp,sp%pb%Xi0,Y0,mg0,real(dt,QP),zr+real(k,QP)*10.0_QP**(-j),R(1),dXi,Ss)
               write(*,'(a,i3,a,i0,a,es14.5)') '  dz ',k,'e-',j,'  R = ',real(R(1),WP)
            end do
         end do
      end block at_root
   end subroutine run_diag

   !> C0d addition: N=128..2048 on the 8 draws of a set with the largest error at N=64
   subroutine run_subx(sname)
      character(len=*), intent(in) :: sname
      type(seld), allocatable :: sel(:)
      type(hdrt) :: hdr
      type(sprob) :: sp
      integer :: nsel,u,m,j,i,dn,g,fl(7),k,n,kb,top(8),flx(5,8),idx(1000),gg(1000)
      real(WP) :: mu,ex(7),eX2(7),e64(1000),exx(5,8)
      real(QP) :: xi(4),Xf(4)
      logical :: left(1000)
      call load_set(sname,sel,nsel,hdr)
      n=0
      open(newunit=u,file='sub_'//trim(sname)//'_1.bin',form='unformatted',access='stream',status='old')
      read(u) m
      do j=1,m
         read(u) i,dn,g,mu,fl,ex,eX2
         n=n+1; idx(n)=i; gg(n)=g; e64(n)=merge(ex(7),-1.0_WP,fl(7).eq.0)
      end do
      close(u)
      left(1:n)=.true.
      do k=1,8
         kb=0
         do j=1,n
            if (.not.left(j)) cycle
            if (kb.eq.0) then
               kb=j
            else if (e64(j).gt.e64(kb)) then
               kb=j
            end if
         end do
         left(kb)=.false.; top(k)=kb
      end do
      !$omp parallel do schedule(dynamic,1) default(shared) private(k,j,sp,xi,Xf)
      do k=1,8
         call sprob_init(sel(idx(top(k))),sp)
         do j=1,5
            call substeps(sp,64*2**j,xi,Xf,flx(j,k))
            exx(j,k)=emax(xi,sel(idx(top(k)))%xi(:,4),sel(idx(top(k)))%sc)
         end do
      end do
      !$omp end parallel do
      write(*,'(a,a,a)') 'C0d addition set ',trim(sname),': 8 largest e(N=64); e_sec xi at N = 64 (saved), 128, 256, 512, 1024, 2048 ; flags'
      do k=1,8
         write(*,'(a,i6,a,i2,6es11.3,a,5i2)') '  draw',sel(idx(top(k)))%n,' grp',gg(top(k)),e64(top(k)),exx(:,k),'  flags',flx(:,k)
      end do
   end subroutine run_subx
