! ---- report of task P2 ----

   real(WP) function pctl(n,v,p)
      integer,  intent(in) :: n
      real(WP), intent(in) :: v(n),p
      pctl=v(max(1,min(n,ceiling(p*real(n,WP)-1.0e-9_WP))))
   end function pctl

   !> n, median, 90 %, 99 %, max of v(mask)
   subroutine qline(u,lab,n,v,mask)
      integer,          intent(in) :: u,n
      character(len=*), intent(in) :: lab
      real(WP),         intent(in) :: v(n)
      logical,          intent(in) :: mask(n)
      real(WP), allocatable :: w(:)
      integer :: m
      m=count(mask)
      if (m.eq.0) then
         write(u,'(4x,a,i7)') lab,0; return
      end if
      w=pack(v,mask)
      call sort_d(m,w)
      write(u,'(4x,a,i7,4es11.3)') lab,m,pctl(m,w,0.5_WP),pctl(m,w,0.9_WP),pctl(m,w,0.99_WP),w(m)
   end subroutine qline

   subroutine run_report()
      character(len=1), parameter :: sn(2)=['E','D']
      type(seld), allocatable :: sel(:)
      type(recd), allocatable :: rec(:)
      type(hdrt) :: hdr
      type(recd) :: rr
      integer :: is,f,u,v,nsel,ns,m,i,j,g,k,b,n0,uo,ud,uw,nt,nf
      integer, allocatable :: vie(:),vnst(:)
      real(WP), allocatable :: er(:),erX(:),vtm(:),a(:),c(:),rat(:),ratX(:)
      logical, allocatable :: mk(:),hv(:),dis(:)
      character(len=64) :: fname
      character(len=12) :: blab
      integer :: nall(2,2)
      open(newunit=uo,file='results_p2_tables.txt',status='replace')
      nrep=0
      do is=1,2
         call load_set(sn(is),sel,nsel,hdr)
         if (allocated(rec)) deallocate(rec)
         allocate(rec(nsel))
         nt=0
         do f=1,99
            write(fname,'(a,a,a,i0,a)') 'sec_',sn(is),'_',f,'.bin'
            open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',iostat=v)
            if (v.ne.0) exit
            read(u) ns,m
            do j=1,m
               read(u) i,rr
               rec(i)=rr; nt=nt+1
            end do
            close(u)
         end do
         if (nt.ne.nsel) error stop 'main records incomplete'
         if (allocated(er)) deallocate(er,erX,vie,vnst,vtm,hv,mk,a,c,rat,ratX,dis)
         allocate(er(nsel),erX(nsel),vie(nsel),vnst(nsel),vtm(nsel),hv(nsel),mk(nsel),a(nsel),c(nsel),rat(nsel),ratX(nsel),dis(nsel))
         hv=.false.; er=-1.0_WP; erX=-1.0_WP; vie=0; vnst=0; vtm=0.0_WP
         do f=1,99
            write(fname,'(a,a,a,i0,a)') 'vre_',sn(is),'_',f,'.bin'
            open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',iostat=v)
            if (v.ne.0) exit
            read(u) m
            do j=1,m
               read(u) i,vie(i),vnst(i),er(i),erX(i),vtm(i)
               hv(i)=.true.
            end do
            close(u)
         end do
         write(uo,'(/,a,a,a,i0,a)') '################ SET ',sn(is),' (',nsel,' selected draws)'
         do g=1,2
            mk=(rec(1:nsel)%grp.eq.g)
            write(uo,'(/,a,a,a,i1,a,i0,a,i0,a,i0,a,i0,a,i0)') '======== SET ',sn(is),' grp ',g,' : draws ',count(mk),' ; V_CB ierr 0/4/1/2 = ', &
               count(mk.and.rec(1:nsel)%ierr4.eq.0),'/',count(mk.and.rec(1:nsel)%ierr4.eq.4),'/',count(mk.and.rec(1:nsel)%ierr4.eq.1),'/',count(mk.and.rec(1:nsel)%ierr4.eq.2)
            write(uo,'(a,es10.2)') 'C0a max rowwise |Ssec(Y0)-S|/max|S row| = ',maxval(rec(1:nsel)%c0a,mask=mk)
            write(uo,'(a)') 'C0b |Xi0+dXi - xifun_VCB(xi)| at the root; columns n, median, 90%, 99%, max'
            call qline(uo,'rel to |Xi_k|  ',nsel,rec(1:nsel)%c0brel,mk.and.rec(1:nsel)%c0brel.ge.0.0_WP)
            call qline(uo,'rel to s_k     ',nsel,rec(1:nsel)%c0bs,mk.and.rec(1:nsel)%c0bs.ge.0.0_WP)
            call qline(uo,'s_k, V_CB ierr0',nsel,rec(1:nsel)%c0bs,mk.and.rec(1:nsel)%c0bs.ge.0.0_WP.and.rec(1:nsel)%ierr4.eq.0)
            do i=1,nsel
               ratX(i)=1.0_WP
               if (rec(i)%found.eq.1) ratX(i)=abs(rec(i)%mv1r*(1.0_WP+exp(-rec(i)%z1))/rec(i)%mg1r-1.0_WP)
            end do
            call qline(uo,'s_k, mv ok    ',nsel,rec(1:nsel)%c0bs,mk.and.rec(1:nsel)%c0bs.ge.0.0_WP.and.ratX(1:nsel).le.1.0e-6_WP)
            write(uo,'(a)') '    (mv ok: draws with |m_v1(xi)/(Y1 m_g1)-1|<=1e-6)'
            write(uo,'(a,i0,a,i0)') '  not evaluable (V_CB kinematics undefined at xi: m_g1<=0) = ',count(mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%c0brel.lt.0.0_WP),' of which m_g1>0: ', &
               count(mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%c0brel.lt.0.0_WP.and.rec(1:nsel)%mg1r.gt.0.0_WP)
            call listz(uo,nsel,rec(1:nsel),mk.and.rec(1:nsel)%found.eq.1)
            write(uo,'(a,i0,a,es10.2)') '  Xi components with stored s_k<=1e-200 (static, left out of all /s maxima): draws ',count(mk.and.rec(1:nsel)%nstat.gt.0), &
               ' ; max |Xi_sec-Xi_CB|/|Xi0_k| on them = ',maxval(rec(1:nsel)%statd,mask=mk)
            write(uo,'(a)') 'C0c draws with r_C=r_CT=0 and V_CB ierr=0: V_sec vs V_CB'
            call qline(uo,'e_sec xi (/sc) ',nsel,rec(1:nsel)%esec_xi,mk.and.rec(1:nsel)%rC0.and.rec(1:nsel)%ierr4.eq.0.and.rec(1:nsel)%found.eq.1)
            call qline(uo,'e_sec Xi (/s)  ',nsel,rec(1:nsel)%Xsec,mk.and.rec(1:nsel)%rC0.and.rec(1:nsel)%ierr4.eq.0.and.rec(1:nsel)%found.eq.1)
            write(uo,'(a,i0)') '    of these with e_sec xi > 1e-9: ',count(mk.and.rec(1:nsel)%rC0.and.rec(1:nsel)%ierr4.eq.0.and.rec(1:nsel)%esec_xi.gt.1.0e-9_WP)
            call xline(uo,'xi cross-check (5x5 transfer exponential, /sc), every 20th draw',nsel,rec(1:nsel)%xchk,mk.and.rec(1:nsel)%xchk.ge.0.0_WP)
            write(uo,'(a,i0,a,3(i0,1x))') 'C1 no bracket found: ',count(mk.and.rec(1:nsel)%found.eq.0),' draws ; V_CB ierr of them: ',pack(rec(1:nsel)%ierr4,mk.and.rec(1:nsel)%found.eq.0)
            call listn(uo,nsel,rec(1:nsel)%n,mk.and.rec(1:nsel)%found.eq.0)
            write(uo,'(a,i0,a,20(i0,1x))') 'C1 sign change through overflow only (|R|>1e-6 at it, no zero): ',count(mk.and.rec(1:nsel)%found.eq.2),' draws ; V_CB ierr of them: ',pack(rec(1:nsel)%ierr4,mk.and.rec(1:nsel)%found.eq.2)
            call listn(uo,nsel,rec(1:nsel)%n,mk.and.rec(1:nsel)%found.eq.2)
            write(uo,'(a,es10.2)') '    max |R| at the accepted roots = ',maxval(rec(1:nsel)%resid,mask=mk.and.rec(1:nsel)%found.eq.1)
            a(1:nsel)=real(rec(1:nsel)%nsec,WP)
            call qline(uo,'R evals secant ',nsel,a,mk)
            write(uo,'(a,i0,a,i0)') '    secant not converged: ',count(mk.and.rec(1:nsel)%secok.eq.0),' ; secant root differs from bracketed root (>1e-8 min(Y,1-Y)): ',count(mk.and.rec(1:nsel)%secmis.eq.1)
            call listn(uo,nsel,rec(1:nsel)%n,mk.and.rec(1:nsel)%secmis.eq.1)
            a(1:nsel)=real(rec(1:nsel)%nbr,WP)
            call qline(uo,'R evals bracket',nsel,a,mk)
            call report_c2(uo,sn(is),g,nsel,sel,rec,mk)
            write(uo,'(a,i0,a,i0)') 'C3 unstable Ssec(Y1)L at the root: ',count(mk.and.rec(1:nsel)%unst.eq.1),' of ',count(mk.and.rec(1:nsel)%found.eq.1)
            call listn(uo,nsel,rec(1:nsel)%n,mk.and.rec(1:nsel)%unst.eq.1)
            write(uo,'(a,i0,a,i0,a,i0,a,i0)') '  det Ssec<0: ',count(mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%detneg.eq.1),' ; det Ssec>0 (or 0): ',count(mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%detneg.eq.0), &
               ' ; det S<0: ',count(mk.and.rec(1:nsel)%detSneg.eq.1),' ; sign differs from det S: ',count(mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%detneg.ne.rec(1:nsel)%detSneg)
            write(uo,'(a)') 'C4 ||exp(-Ssec L)||_1<=1e-16, no zero rate: max_k|Xi(dt)-Xi_inf|/s_k (limit 1e-10)'
            call qline(uo,'all such draws ',nsel,rec(1:nsel)%c4err,mk.and.rec(1:nsel)%c4app.eq.1)
            write(uo,'(a,i0)') '    above 1e-10: ',count(mk.and.rec(1:nsel)%c4app.eq.1.and.rec(1:nsel)%c4err.gt.1.0e-10_WP)
            call listn(uo,nsel,rec(1:nsel)%n,mk.and.rec(1:nsel)%c4app.eq.1.and.rec(1:nsel)%c4err.gt.1.0e-10_WP)
            ! C5
            mk=mk.and.rec(1:nsel)%ierr4.eq.0
            write(uo,'(/,a,i0,a,i0,a,i0,a,i0)') 'C5 law errors on V_CB ierr=0 draws: ',count(mk),' ; without V_sec root: ',count(mk.and.rec(1:nsel)%found.ne.1), &
               ' ; V_r run: ',count(mk.and.hv(1:nsel)),' ; V_r ierr/=0: ',count(mk.and.hv(1:nsel).and.vie(1:nsel).ne.0)
            write(uo,'(4x,a,i0,a,i0,a,i0,a,i0)') 'V_r ierr 1/2/4: ',count(mk.and.hv(1:nsel).and.vie(1:nsel).eq.1),'/',count(mk.and.hv(1:nsel).and.vie(1:nsel).eq.2),'/',count(mk.and.hv(1:nsel).and.vie(1:nsel).eq.4), &
               ' ; V_sec m_g1<=0 among these draws: ',count(mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%mg1r.le.0.0_WP)
            write(uo,'(a)') '  rows: decade of mu_C = [1e(b),1e(b+1)); columns n, median, 90%, 99%, max'
            call dtable(uo,'e_sec in xi (/sc)',nsel,rec,rec(1:nsel)%esec_xi,mk.and.rec(1:nsel)%found.eq.1)
            call dtable(uo,'e_R2 (V_lin) in xi (/sc)',nsel,rec,rec(1:nsel)%elin_xi,mk)
            call dtable(uo,'e_r (V_r, subset) in xi (/sc)',nsel,rec,er(1:nsel),mk.and.hv(1:nsel).and.er(1:nsel).ge.0.0_WP)
            call dtable(uo,'e_sec in Xi (/s)',nsel,rec,rec(1:nsel)%Xsec,mk.and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%Xsec.ge.0.0_WP)
            call dtable(uo,'e_R2 (V_lin) in Xi (/s)',nsel,rec,rec(1:nsel)%Xlin,mk.and.rec(1:nsel)%Xlin.ge.0.0_WP)
            call dtable(uo,'e_r (V_r, subset) in Xi (/s)',nsel,rec,erX(1:nsel),mk.and.hv(1:nsel).and.erX(1:nsel).ge.0.0_WP)
            dis(1:nsel)=mk.and.hv(1:nsel).and.er(1:nsel).ge.0.0_WP.and.rec(1:nsel)%found.eq.1
            do i=1,nsel
               rat(i)=rec(i)%esec_xi/max(er(i),tiny(1.0_WP))
               ratX(i)=rec(i)%Xsec/max(erX(i),tiny(1.0_WP))
            end do
            m=count(dis(1:nsel))
            write(uo,'(a,i0,a,i0,a,f8.3,a)') '  xi: fraction e_sec<=max(e_r,1e-8) = ',count(dis(1:nsel).and.rec(1:nsel)%esec_xi.le.max(er(1:nsel),1.0e-8_WP)),'/',m,' = ', &
               100.0_WP*count(dis(1:nsel).and.rec(1:nsel)%esec_xi.le.max(er(1:nsel),1.0e-8_WP))/max(m,1),' %'
            write(uo,'(a,i0)') '  ratios e_sec/e_r: over draws with r_C/=0 only; r_C=0 draws left out (V_r is V_CB there, e_r at roundoff or zero) = ',count(dis(1:nsel).and.rec(1:nsel)%rC0)
            call qline(uo,'e_sec/e_r xi   ',nsel,rat(1:nsel),dis(1:nsel).and..not.rec(1:nsel)%rC0)
            write(uo,'(a,i0,a,i0,a,f8.3,a)') '  Xi: fraction e_sec<=max(e_r,1e-8) = ',count(dis(1:nsel).and.rec(1:nsel)%Xsec.le.max(erX(1:nsel),1.0e-8_WP)),'/',m,' = ', &
               100.0_WP*count(dis(1:nsel).and.rec(1:nsel)%Xsec.le.max(erX(1:nsel),1.0e-8_WP))/max(m,1),' %'
            call qline(uo,'e_sec/e_r Xi   ',nsel,ratX(1:nsel),dis(1:nsel).and.erX(1:nsel).ge.0.0_WP.and..not.rec(1:nsel)%rC0)
            dis(1:nsel)=dis(1:nsel).and..not.rec(1:nsel)%rC0
            write(blab,'(a,a,i1)') sn(is),'_g',g
            call worst(uo,'worst_'//trim(blab)//'.txt','20 worst e_sec/e_r (xi)',nsel,sel,rec,er,rat,dis(1:nsel))
            do i=1,nsel
               rat(i)=rec(i)%esec_xi/max(er(i),1.0e-8_WP)
            end do
            call qline(uo,'e/max(e_r,1e-8)',nsel,rat(1:nsel),dis(1:nsel))
            call worst(uo,'worst_floor_'//trim(blab)//'.txt','addition: 20 worst e_sec/max(e_r,1e-8) (xi; column ratio is this)',nsel,sel,rec,er,rat,dis(1:nsel))
         end do
         call report_sub(uo,sn(is))
         call report_scan(uo,sn(is))
         write(uo,'(/,a,a,a,i0,a,f8.1,a,f8.1)') 'V_r set ',sn(is),': runs ',count(hv(1:nsel)),' ; mean time [ms] ',1.0e3_WP*sum(vtm(1:nsel))/max(count(hv(1:nsel)),1),' ; mean steps ',real(sum(vnst(1:nsel)),WP)/max(count(hv(1:nsel)),1)
      end do
      close(uo)
      write(*,'(a)') 'report written: results_p2_tables.txt'
   end subroutine run_report

   subroutine xline(u,lab,n,v,mask)
      integer,          intent(in) :: u,n
      character(len=*), intent(in) :: lab
      real(WP),         intent(in) :: v(n)
      logical,          intent(in) :: mask(n)
      write(u,'(a)') lab
      call qline(u,'               ',n,v,mask)
   end subroutine xline

   subroutine listn(u,n,dn,mask)
      integer, intent(in) :: u,n,dn(n)
      logical, intent(in) :: mask(n)
      integer, allocatable :: l(:)
      integer :: m
      m=count(mask)
      if (m.eq.0) return
      l=pack(dn,mask)
      write(u,'(4x,a,20i7)') 'draws (first 20):',l(1:min(m,20))
   end subroutine listn

   !> Arithmetic limits at the root: m_v1 from xi against Y1 m_g1, and the sign change under other expm controls
   subroutine listz(u,n,rec,mask)
      integer,    intent(in) :: u,n
      type(recd), intent(in) :: rec(n)
      logical,    intent(in) :: mask(n)
      real(WP) :: inc(n),Y1(n)
      integer :: i
      do i=1,n
         inc(i)=0.0_WP; Y1(i)=1.0_WP
         if (.not.mask(i)) cycle
         Y1(i)=1.0_WP/(1.0_WP+exp(-rec(i)%z1))
         inc(i)=abs(rec(i)%mv1r/(Y1(i)*rec(i)%mg1r)-1.0_WP)
      end do
      write(u,'(a,i0,a,i0,a,i0,a,i0,a)') '  |m_v1(xi)/(Y1 m_g1)-1| > 1e-6 on ',count(mask.and.inc.gt.1.0e-6_WP),' draws (of these V_CB ierr=0: ',count(mask.and.inc.gt.1.0e-6_WP.and.rec%ierr4.eq.0), &
         ') ; > 1e-2 on ',count(mask.and.inc.gt.1.0e-2_WP),' (ierr=0: ',count(mask.and.inc.gt.1.0e-2_WP.and.rec%ierr4.eq.0),')'
      write(u,'(a,es10.2,a,es10.2)') '    Y1 of the >1e-6 draws: max ',maxval(Y1,mask=mask.and.inc.gt.1.0e-6_WP),' ; of the >1e-2 draws: max ',maxval(Y1,mask=mask.and.inc.gt.1.0e-2_WP)
      write(u,'(a,i0,a,i0,a)') '  root not confirmed to dz=1e-6 with expm (dsh 4, ord 40): ',count(mask.and.rec%zconf.eq.0),' draws (V_CB ierr=0: ',count(mask.and.rec%zconf.eq.0.and.rec%ierr4.eq.0),')'
      call listn(u,n,rec%n,mask.and.rec%zconf.eq.0.and.rec%ierr4.eq.0)
   end subroutine listz

   subroutine report_c2(uo,sname,g,nsel,sel,rec,mk)
      integer,          intent(in) :: uo,g,nsel
      character(len=*), intent(in) :: sname
      type(seld),       intent(in) :: sel(:)
      type(recd),       intent(in) :: rec(:)
      logical,          intent(in) :: mk(nsel)
      logical :: ok0(nsel),ok4(nsel),dis(nsel)
      integer :: i,ud,m,nd
      character(len=64) :: fname
      character(len=220) :: line
      ok0=mk.and.rec(1:nsel)%ierr4.eq.0.and.rec(1:nsel)%found.eq.1
      ok4=mk.and.rec(1:nsel)%ierr4.eq.4.and.rec(1:nsel)%found.eq.1
      write(uo,'(a,i0,a,i0,a,i0,a,i0)') 'C2 V_CB ierr=0 (with root: ',count(ok0),'): V_sec m_v1<0 = ',count(ok0.and.rec(1:nsel)%mv1r.lt.0.0_WP), &
         ' ; m_a1<0 = ',count(ok0.and.rec(1:nsel)%ma1r.lt.0.0_WP),' ; m_g1<=0 = ',count(ok0.and.rec(1:nsel)%mg1r.le.0.0_WP)
      write(uo,'(4x,a,i0,a,i0,a,es11.3,a,es11.3)') 'below -1e-9 m_g0: m_v1 = ',count(ok0.and.rec(1:nsel)%mv1r.lt.-1.0e-9_WP),' ; m_a1 = ',count(ok0.and.rec(1:nsel)%ma1r.lt.-1.0e-9_WP), &
         ' ; min m_v1/m_g0 = ',minval(rec(1:nsel)%mv1r,mask=ok0),' ; min m_a1/m_g0 = ',minval(rec(1:nsel)%ma1r,mask=ok0)
      write(uo,'(a,i0,a,i0,a,i0)') '   V_CB ierr=4 (with root: ',count(ok4),'): V_sec m_g1<=0 = ',count(ok4.and.rec(1:nsel)%mg1r.le.0.0_WP),' ; m_g1>0 = ',count(ok4.and.rec(1:nsel)%mg1r.gt.0.0_WP)
      if (count(ok4.and.rec(1:nsel)%mg1r.gt.0.0_WP).gt.0) then
         write(uo,'(4x,a,es11.3,a,es11.3,a,es11.3)') 'ierr=4 disagreements: V_sec m_g1/m_g0 min ',minval(rec(1:nsel)%mg1r,mask=ok4.and.rec(1:nsel)%mg1r.gt.0.0_WP), &
            ' max ',maxval(rec(1:nsel)%mg1r,mask=ok4.and.rec(1:nsel)%mg1r.gt.0.0_WP),' ; V_CB m_g/m_g0 max ',maxval(rec(1:nsel)%mgcbr,mask=ok4.and.rec(1:nsel)%mg1r.gt.0.0_WP)
      end if
      write(uo,'(4x,a,i0,a,i0)') 'other V_CB failures (ierr 1,2): ',count(mk.and.(rec(1:nsel)%ierr4.eq.1.or.rec(1:nsel)%ierr4.eq.2)),' ; of which V_sec m_g1<=0: ', &
         count(mk.and.(rec(1:nsel)%ierr4.eq.1.or.rec(1:nsel)%ierr4.eq.2).and.rec(1:nsel)%found.eq.1.and.rec(1:nsel)%mg1r.le.0.0_WP)
      dis=(ok0.and.(rec(1:nsel)%mg1r.le.0.0_WP.or.rec(1:nsel)%mv1r.lt.0.0_WP.or.rec(1:nsel)%ma1r.lt.0.0_WP)).or.(ok4.and.rec(1:nsel)%mg1r.gt.0.0_WP)
      write(fname,'(a,a,a,i1,a)') 'disagree_',sname,'_g',g,'.txt'
      open(newunit=ud,file=trim(fname),status='replace')
      write(ud,'(a)') '   draw ierr4        VF         S      mu_C     mu_Bv     m_g1/m_g0  V_CB m_g/m_g0     m_v1/m_g0     m_a1/m_g0'
      write(uo,'(a,i0,a,a)') '  disagreements: ',count(dis),' ; full list in ',trim(fname)
      if (count(dis).gt.0) write(uo,'(a)') '     draw ierr4        VF         S      mu_C     mu_Bv     m_g1/m_g0  V_CB m_g/m_g0     m_v1/m_g0     m_a1/m_g0'
      nd=0
      do i=1,nsel
         if (.not.dis(i)) cycle
         write(line,'(i7,i6,4es10.2,4es15.6)') rec(i)%n,rec(i)%ierr4,rec(i)%VF,rec(i)%Sv,rec(i)%muC,rec(i)%muBv,rec(i)%mg1r,rec(i)%mgcbr,rec(i)%mv1r,rec(i)%ma1r
         write(ud,'(a)') trim(line)
         nd=nd+1
         if (nd.le.20) write(uo,'(2x,a)') trim(line)
      end do
      close(ud)
   end subroutine report_c2

   subroutine dtable(u,title,n,rec,v,mask)
      integer,          intent(in) :: u,n
      character(len=*), intent(in) :: title
      type(recd),       intent(in) :: rec(:)
      real(WP),         intent(in) :: v(n)
      logical,          intent(in) :: mask(n)
      integer :: dec(n),b,i
      character(len=15) :: lab
      do i=1,n
         dec(i)=decade(rec(i)%muC)
      end do
      write(u,'(2x,a)') title
      do b=-40,41
         if (count(mask.and.dec.eq.b).eq.0) cycle
         if (b.eq.41) then
            lab='r_C=0'
         else
            write(lab,'(a,i0)') '1e',b
         end if
         call qline(u,lab,n,v,mask.and.dec.eq.b)
      end do
      call qline(u,'all            ',n,v,mask)
   end subroutine dtable

   subroutine worst(uo,fname,title,n,sel,rec,er,rat,mask)
      integer,          intent(in) :: uo,n
      character(len=*), intent(in) :: fname,title
      type(seld),       intent(in) :: sel(:)
      type(recd),       intent(in) :: rec(:)
      real(WP),         intent(in) :: er(n),rat(n)
      logical,          intent(in) :: mask(n)
      logical :: left(n)
      integer :: k,i,ib,ud
      character(len=260) :: line
      left=mask
      open(newunit=ud,file=fname,status='replace')
      write(uo,'(2x,a,a,a)') title,' ; also in ',fname
      write(uo,'(a)') '     draw     ratio     e_sec       e_r        VF         S        SB      mu_C      mu_T     mu_Bl     mu_Bg     mu_Bv   m_g1/m_g0 V_CB mg/mg0'
      write(ud,'(a)') '   draw     ratio     e_sec       e_r        VF         S        SB      mu_C      mu_T     mu_Bl     mu_Bg     mu_Bv   m_g1/m_g0 V_CB mg/mg0'
      do k=1,20
         ib=0
         do i=1,n
            if (.not.left(i)) cycle
            if (ib.eq.0) then
               ib=i
            else if (rat(i).gt.rat(ib)) then
               ib=i
            end if
         end do
         if (ib.eq.0) exit
         left(ib)=.false.
         write(line,'(i7,13es10.2)') rec(ib)%n,rat(ib),rec(ib)%esec_xi,er(ib),rec(ib)%VF,rec(ib)%Sv,rec(ib)%SBv,rec(ib)%muC,rec(ib)%muT,rec(ib)%muBl,rec(ib)%muBg,rec(ib)%muBv,rec(ib)%mg1r,rec(ib)%mgcbr
         write(uo,'(2x,a)') trim(line)
         write(ud,'(a)') trim(line)
      end do
      close(ud)
   end subroutine worst

   !> C0d tables of the sub-step runs
   subroutine report_sub(uo,sname)
      integer,          intent(in) :: uo
      character(len=*), intent(in) :: sname
      integer :: u,v,f,m,j,i,dn,g,k,n,fl(7),nn,cnt
      real(WP) :: mu,ex(7),eX2(7)
      integer :: gg(1000),fa(7,1000)
      real(WP) :: e1(7,1000),e2(7,1000),med(7),mx(7),w(1000),o(1000),medX(7),mxX(7)
      logical :: mk(1000)
      character(len=64) :: fname
      n=0
      do f=1,99
         write(fname,'(a,a,a,i0,a)') 'sub_',trim(sname),'_',f,'.bin'
         open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',iostat=v)
         if (v.ne.0) exit
         read(u) m
         do j=1,m
            read(u) i,dn,g,mu,fl,ex,eX2
            n=n+1; gg(n)=g; fa(:,n)=fl; e1(:,n)=ex; e2(:,n)=eX2
         end do
         close(u)
      end do
      do g=1,2
         write(uo,'(/,a,a,a,i1,a,i0,a)') 'C0d set ',trim(sname),' grp ',g,': V_sec with N sub-steps vs V_CB, ',count(gg(1:n).eq.g),' draws (ierr(4)=0, spread over decades of mu_C)'
         write(uo,'(a)') '      N      n  m_g<=0 nobrkt  median(xi)     max(xi)  order(med) median per-draw order    median(Xi)     max(Xi)'
         do k=1,7
            mk(1:n)=gg(1:n).eq.g.and.fa(k,1:n).eq.0
            cnt=count(mk(1:n))
            w(1:cnt)=pack(e1(k,1:n),mk(1:n)); call sort_d(cnt,w(1:cnt)); med(k)=pctl(cnt,w(1:cnt),0.5_WP); mx(k)=w(cnt)
            w(1:cnt)=pack(e2(k,1:n),mk(1:n)); call sort_d(cnt,w(1:cnt)); medX(k)=pctl(cnt,w(1:cnt),0.5_WP); mxX(k)=w(cnt)
            nn=0
            if (k.gt.1) then
               do i=1,n
                  if (gg(i).ne.g.or.fa(k,i).ne.0.or.fa(k-1,i).ne.0.or..not.(e1(k,i).gt.1.0e-9_WP)) cycle
                  nn=nn+1; o(nn)=log(e1(k-1,i)/e1(k,i))/log(2.0_WP)
               end do
               call sort_d(nn,o(1:nn))
            end if
            if (k.eq.1) then
               write(uo,'(i7,i7,i8,i7,2es12.3,34x,2es12.3)') 2**(k-1),cnt,count(gg(1:n).eq.g.and.fa(k,1:n).eq.1),count(gg(1:n).eq.g.and.fa(k,1:n).eq.2),med(k),mx(k),medX(k),mxX(k)
            else
               write(uo,'(i7,i7,i8,i7,2es12.3,f12.3,f12.3,a,i0,a,t92,2es12.3)') 2**(k-1),cnt,count(gg(1:n).eq.g.and.fa(k,1:n).eq.1),count(gg(1:n).eq.g.and.fa(k,1:n).eq.2),med(k),mx(k), &
                  log(med(k-1)/med(k))/log(2.0_WP),merge(pctl(max(nn,1),o(1:max(nn,1)),0.5_WP),0.0_WP,nn.gt.0),' (n=',nn,')',medX(k),mxX(k)
            end if
         end do
         ! draws clean at every N
         mk(1:n)=gg(1:n).eq.g
         do i=1,n
            if (any(fa(:,i).ne.0)) mk(i)=.false.
         end do
         cnt=count(mk(1:n))
         write(uo,'(a,i0,a)') '  same columns on the ',cnt,' draws unflagged at every N: N, median(xi), 90%, 99%, max'
         do k=1,7
            w(1:cnt)=pack(e1(k,1:n),mk(1:n)); call sort_d(cnt,w(1:cnt))
            write(uo,'(i7,4es12.3)') 2**(k-1),pctl(cnt,w(1:cnt),0.5_WP),pctl(cnt,w(1:cnt),0.9_WP),pctl(cnt,w(1:cnt),0.99_WP),w(cnt)
         end do
      end do
   end subroutine report_sub

   subroutine report_scan(uo,sname)
      integer,          intent(in) :: uo
      character(len=*), intent(in) :: sname
      integer :: u,v,f,m,j,dn,g,nch,nnf,sg,n,k
      integer :: a(4,4000)
      integer :: l(4000)
      character(len=64) :: fname
      n=0
      do f=1,99
         write(fname,'(a,a,a,i0,a)') 'scan_',trim(sname),'_',f,'.bin'
         open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',iostat=v)
         if (v.ne.0) exit
         read(u) m
         do j=1,m
            read(u) dn,g,nch,nnf,sg
            n=n+1; a(:,n)=[dn,g,nch,nnf]; l(n)=sg
         end do
         close(u)
      end do
      do g=1,2
         write(uo,'(/,a,a,a,i1,a,i0,a)') 'C1 scan set ',trim(sname),' grp ',g,': ',count(a(2,1:n).eq.g),' draws, 186 points of z'
         do k=0,maxval(a(3,1:n))
            write(uo,'(a,i0,a,i0)') '    sign changes = ',k,' : draws = ',count(a(2,1:n).eq.g.and.a(3,1:n).eq.k)
         end do
         call listn(uo,n,a(1,1:n),a(2,1:n).eq.g.and.a(3,1:n).ne.1)
         write(uo,'(a,i0,a,i0)') '    draws with non-finite R at some point: ',count(a(2,1:n).eq.g.and.a(4,1:n).gt.0),' ; max non-finite points in a draw: ',maxval(a(4,1:n),mask=a(2,1:n).eq.g)
         write(uo,'(a,i0)') '    draws whose scan does not run from R>0 (lowest z) to R<0 (highest z): ',count(a(2,1:n).eq.g.and.l(1:n).ne.1)
      end do
   end subroutine report_scan
