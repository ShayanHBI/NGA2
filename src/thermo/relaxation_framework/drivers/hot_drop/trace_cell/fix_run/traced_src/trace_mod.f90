!> Scratch only: stage snapshots of the finest level and reports of flagged cells
module trace_mod
   use precision, only: WP
   use amrex_amr_module, only: amrex_multifab,amrex_multifab_destroy,amrex_mfiter,amrex_box
   implicit none
   integer, parameter :: nc=20,ns=7,mxf=200,keep=6
   type(amrex_multifab) :: snap(0:ns-1)
   logical :: built=.false.
   integer :: tstep=0,tit=0,tu=0,nflag=0
   integer, dimension(4,mxf) :: flag=0
   character(len=10), dimension(0:ns-1), parameter :: nm=['0 old     ','1 transp  ','2 mech    ','3 rates   ','4 supply  ','5 heatstep','6 mech end']
contains
   subroutine tr_begin(fs,step,it)
      use amrmpcomp_class, only: amrmpcomp
      use parallel, only: rank
      class(amrmpcomp), intent(inout) :: fs
      integer, intent(in) :: step,it
      integer :: n
      character(len=20) :: fn
      if (tu.eq.0) then
         write(fn,'(a,i0,a)') 'trace_',rank,'.txt'
         open(newunit=tu,file=trim(fn),status='replace')
      end if
      tstep=step; tit=it
      call tr_end()
      do n=0,ns-1
         call fs%amr%mfab_build(lvl=fs%amr%maxlvl,mfab=snap(n),ncomp=nc,nover=1)
         call snap(n)%setval(0.0_WP)
      end do
      built=.true.
   end subroutine tr_begin
   subroutine tr_end()
      integer :: n
      if (.not.built) return
      do n=0,ns-1; call amrex_multifab_destroy(snap(n)); end do
      built=.false.
   end subroutine tr_end
   subroutine tr_snap(fs,n,RA,R_T)
      use amrmpcomp_class, only: amrmpcomp
      use amrdata_class, only: amrdata
      class(amrmpcomp), intent(inout) :: fs
      integer, intent(in) :: n
      type(amrdata), intent(inout), optional :: RA,R_T
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p,q
      integer :: l,i,j,k
      l=fs%amr%maxlvl
      call fs%amr%mfiter_build(l,mfi,tiling=.false.)
      do while (mfi%next())
         bx=mfi%tilebox(); p=>snap(n)%dataptr(mfi)
         q=>fs%VF%mf(l)%dataptr(mfi); call cp(1,1)
         q=>fs%Q%mf(l)%dataptr(mfi); call cp(2,5)
         q=>fs%TL%mf(l)%dataptr(mfi); call cp(7,1)
         q=>fs%TG%mf(l)%dataptr(mfi); call cp(8,1)
         q=>fs%PL%mf(l)%dataptr(mfi); call cp(9,1)
         q=>fs%PG%mf(l)%dataptr(mfi); call cp(10,1)
         q=>fs%diffL%mf(l)%dataptr(mfi); call cp(11,1)
         q=>fs%diffG%mf(l)%dataptr(mfi); call cp(12,1)
         q=>fs%SD%dataptr(mfi); call cp(13,1)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            q=>fs%PLIC%dataptr(mfi); p(i,j,k,14)=q(i,j,k,4)
         end do; end do; end do
         if (present(RA)) then; q=>RA%mf(l)%dataptr(mfi); call cp(15,4); end if
         if (present(R_T)) then; q=>R_T%mf(l)%dataptr(mfi); call cp(19,1); end if
      end do
      call fs%amr%mfiter_destroy(mfi)
      call snap(n)%fill_boundary(fs%amr%geom(l))
   contains
      subroutine cp(c,m)
         integer, intent(in) :: c,m
         p(bx%lo(1):bx%hi(1),bx%lo(2):bx%hi(2),bx%lo(3):bx%hi(3),c:c+m-1)=q(bx%lo(1):bx%hi(1),bx%lo(2):bx%hi(2),bx%lo(3):bx%hi(3),1:m)
      end subroutine cp
   end subroutine tr_snap
   subroutine tr_flag(i,j,k)
      integer, intent(in) :: i,j,k
      integer :: n
      do n=1,nflag
         if (all(flag(1:3,n).eq.[i,j,k])) then; flag(4,n)=tstep; return; end if
      end do
      ! Reuse the slots of expired cells
      do n=1,nflag
         if (tstep-flag(4,n).gt.keep) then; flag(:,n)=[i,j,k,tstep]; return; end if
      end do
      if (nflag.ge.mxf) then; write(tu,'(a,4i6)') 'TRACE FULL ',tstep,i,j,k; return; end if
      nflag=nflag+1; flag(:,nflag)=[i,j,k,tstep]
   end subroutine tr_flag
   !> After stage 6: new-cell log, small-gas log, cold cells, and the stages of the flagged cells
   subroutine tr_report(fs,last)
      use amrmpcomp_class, only: amrmpcomp,VFlo,VFhi
      class(amrmpcomp), intent(inout) :: fs
      logical, intent(in) :: last
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p,p0,p1,p2,p5
      integer :: l,i,j,k,n,m,d,s
      integer, dimension(3) :: c
      character(len=6) :: from
      l=fs%amr%maxlvl
      call fs%amr%mfiter_build(l,mfi,tiling=.false.)
      do while (mfi%next())
         bx=mfi%tilebox(); p=>snap(6)%dataptr(mfi); p0=>snap(0)%dataptr(mfi); p1=>snap(1)%dataptr(mfi); p2=>snap(2)%dataptr(mfi); p5=>snap(5)%dataptr(mfi)
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            if (.not.mix(p0(i,j,k,1)).and.(mix(p1(i,j,k,1)).or.mix(p2(i,j,k,1)))) then
               from='liquid'; if (p0(i,j,k,1).lt.0.5_WP) from='gas   '
               write(tu,'(a,2i6,3i5,1x,a,1x,a,es11.3,a,es11.3,a,2es11.3,a,4es11.3)') 'NEW ',tstep,tit,i,j,k,from,'1-VF1',1.0_WP-p1(i,j,k,1),' Q2',p1(i,j,k,3),' TG,PG transp',p1(i,j,k,8),p1(i,j,k,10),' diffL,diffG,SD,TG end',p1(i,j,k,11:13),p(i,j,k,8)
            end if
            if (last.and.mix(p(i,j,k,1)).and.1.0_WP-p(i,j,k,1).lt.0.02_WP) write(tu,'(a,i6,3i5,7es12.4)') 'SML ',tstep,i,j,k,1.0_WP-p(i,j,k,1),p(i,j,k,3),p(i,j,k,8),p(i,j,k,10),p(i,j,k,6)/max(p(i,j,k,3),tiny(1.0_WP)),p(i,j,k,12),p1(i,j,k,8)
            do n=1,6
               p2=>snap(n)%dataptr(mfi)
               if (mix(p2(i,j,k,1)).and.((p2(i,j,k,8).lt.300.0_WP.and.p2(i,j,k,3).gt.0.0_WP).or.p2(i,j,k,10).lt.0.0_WP)) then
                  call tr_flag(i,j,k)
                  write(tu,'(a,2i6,3i5,a,a,2es12.4)') 'COLD ',tstep,tit,i,j,k,' at ',nm(n),p2(i,j,k,8),p2(i,j,k,10)
               end if
            end do
            p2=>snap(2)%dataptr(mfi)
         end do; end do; end do
         do m=1,nflag
            if (tstep-flag(4,m).gt.keep) cycle
            c=flag(1:3,m)
            if (any(c.lt.bx%lo).or.any(c.gt.bx%hi)) cycle
            write(tu,'(a,2i6,a,3i5)') 'CELL step,it',tstep,tit,' cell',c
            write(tu,'(a)') '  stage       1-VF         Q1           Q2           Q3           Q4           Q5           TL           TG           PL           PG           diffL        diffG        SD           PLICd        RAl          RAg          RAv          Sig          R_T'
            do n=0,6
               p2=>snap(n)%dataptr(mfi)
               write(tu,'(2x,a10,19es13.5)') nm(n),1.0_WP-p2(c(1),c(2),c(3),1),p2(c(1),c(2),c(3),2:19)
            end do
            do n=0,4,2
            p2=>snap(n)%dataptr(mfi)
            do d=1,3; do s=-1,1,2
               c=flag(1:3,m); c(d)=c(d)+s
               write(tu,'(3x,a,a,i2,i3,a,11es12.4)') 'nb ',nm(n)(1:1),d,s,' 1-VF,Q1,Q2,Q5,TL,TG,PL,PG,kl,kg',1.0_WP-p2(c(1),c(2),c(3),1),p2(c(1),c(2),c(3),2:3),p2(c(1),c(2),c(3),6),p2(c(1),c(2),c(3),7:12)
            end do; end do
            end do
         end do
      end do
      call fs%amr%mfiter_destroy(mfi)
      flush(tu)
   contains
      pure logical function mix(v)
         real(WP), intent(in) :: v
         mix=v.ge.VFlo.and.v.le.VFhi
      end function mix
   end subroutine tr_report
end module trace_mod
