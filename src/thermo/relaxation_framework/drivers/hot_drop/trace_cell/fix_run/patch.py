F='mirror/src/amrmpsolvers/gas_supply.f90'
s=open(F).read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a)
    s=s.replace(a,b)
# marking pass, after the donor test and its ghost fill
a="""         call fill_ghosts(YT,0,signs([0,0,0,0,0,0,0],[0,0,0,0,0,0,0]),[0,0,0,0,0,0,0])
         ! Faces that are not modeled: end value"""
rep(a,"""         call fill_ghosts(YT,0,signs([0,0,0,0,0,0,0],[0,0,0,0,0,0,0]),[0,0,0,0,0,0,0])
         call mark_end_cells()
         ! Faces that are not modeled: end value""")
rep("if (Mcf.ne.0.0_WP.and.nint(pYT(cu(1),cu(2),cu(3),5)).eq.2) then","if (Mcf.ne.0.0_WP.and.nint(pYT(cu(1),cu(2),cu(3),5)).ge.2) then")
rep("                  if (dM.eq.0.0_WP) cycle\n","""                  ! Without a correction of its own a face changes only if its donor cell gives the end value to all outflow faces
                  if (dM.eq.0.0_WP.and.nint(pYT(cu(1),cu(2),cu(3),5)).ne.3) cycle
""")
rep("if (Mcf.ne.0.0_WP.and.(nint(pYT(cu(1),cu(2),cu(3),5)).eq.2.or.swept","if (Mcf.ne.0.0_WP.and.(nint(pYT(cu(1),cu(2),cu(3),5)).ge.2.or.swept")
rep("""      end subroutine donor_values
""","""      end subroutine donor_values

      !> Cells that receive a corrected flux and fail the donor test over all outflow faces give the end value to all of them (flag 3)
      subroutine mark_end_cells()
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pQold,pPGold,pRHOGold,pCgh,pYT,pFx,pFy,pFz,p
         real(WP), dimension(6) :: Mc,hY,hT
         real(WP) :: s,m0,m1,Y0,T0,Mf1,nnew
         integer :: i,j,k,f,a,nf,npass
         integer, dimension(3) :: fc,cu
         logical :: got,st,ok
         npass=0
         do
            nnew=0.0_WP; npass=npass+1
            call fs%amr%mfiter_build(lvl,mfi,tiling=.false.)
            do while (mfi%next())
               pQ=>fs%Q%mf(lvl)%dataptr(mfi); pQold=>fs%Qold%mf(lvl)%dataptr(mfi)
               pPGold=>fs%PGold%mf(lvl)%dataptr(mfi); pRHOGold=>fs%RHOGold%mf(lvl)%dataptr(mfi)
               pYT=>YT%dataptr(mfi); pCgh=>Cg%dataptr(mfi)
               pFx=>FD(1)%dataptr(mfi); pFy=>FD(2)%dataptr(mfi); pFz=>FD(3)%dataptr(mfi)
               bx=mfi%tilebox()
               do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                  if (nint(pYT(i,j,k,5)).eq.3) cycle
                  got=.false.; nf=0
                  do f=1,6
                     call face_of([i,j,k],f,a,s,fc,cu)
                     p=>pFx; if (a.eq.2) p=>pFy; if (a.eq.3) p=>pFz
                     Mf1=s*p(fc(1),fc(2),fc(3),FD_MC)
                     if (Mf1.lt.0.0_WP) then
                        got=got.or.p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP.or.p(fc(1),fc(2),fc(3),FD_DM).ne.0.0_WP.or.nint(pYT(cu(1),cu(2),cu(3),5)).eq.3
                     else if (Mf1.gt.0.0_WP) then
                        nf=nf+1
                        Mc(nf)=Mf1*dxi; hY(nf)=1.0_WP; hT(nf)=1.0_WP
                        if (p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP) then
                           hY(nf)=max(p(fc(1),fc(2),fc(3),FD_R),p(fc(1),fc(2),fc(3),FD_HY)); hT(nf)=max(p(fc(1),fc(2),fc(3),FD_RT),p(fc(1),fc(2),fc(3),FD_HT))
                        end if
                     end if
                  end do
                  if (.not.got.or.nf.eq.0) cycle
                  ! Same test as for the corrected outflow faces
                  m0=pQold(i,j,k,2); m1=pQ(i,j,k,2)
                  st=gs_donor_test(nf,dt,m0,m1,Mc(1:nf),hY(1:nf)).and.gs_donor_test(nf,dt,m0,m1,Mc(1:nf),maxval(gcp/gcv)*max(1.0_WP,hT(1:nf))).and.m0.gt.0.0_WP
                  if (st) cycle
                  write(tu,'(a,2i6,i3,3i5,i3,4es13.5)') 'MARK ',tstep,tit,npass,i,j,k,nint(pYT(i,j,k,5)),1.0_WP-pCgh(i,j,k,CG_VF),m0,m1,dt*sum(Mc(1:nf))
                  if (nint(pYT(i,j,k,5)).eq.0) then
                     call start_values(pQold,pPGold,pRHOGold,[i,j,k],Y0,T0,ok)
                     if (ok) then; pYT(i,j,k,6)=Y0; pYT(i,j,k,7)=T0; end if
                  end if
                  pYT(i,j,k,1)=pCgh(i,j,k,CG_YV); pYT(i,j,k,2)=pCgh(i,j,k,CG_TG)
                  pYT(i,j,k,5)=3.0_WP
                  nnew=nnew+1.0_WP
               end do; end do; end do
            end do
            call fs%amr%mfiter_destroy(mfi)
            call MPI_ALLREDUCE(MPI_IN_PLACE,nnew,1,MPI_REAL_WP,MPI_SUM,fs%amr%comm,ierr)
            if (nnew.eq.0.0_WP) exit
            call fill_ghosts(YT,0,signs([0,0,0,0,0,0,0],[0,0,0,0,0,0,0]),[0,0,0,0,0,0,0])
         end do
      end subroutine mark_end_cells
""")
# trace: flux print also for every cell the supply step leaves below 280 K
rep("               if (trsmall(1.0_WP-pCgh(i,j,k,CG_VF),i,j,k)) then\n","               if (trsmall(1.0_WP-pCgh(i,j,k,CG_VF),i,j,k).or.trcold(pQ,pU,pV,pW,i,j,k,dt*dxi*DY,dt*dxi*DE)) then\n")
rep("""      end function trsmall
""","""      end function trsmall

      !> Trace only: gas of an interfacial cell below 280 K after the changes -dDY, -dDE
      logical function trcold(pQ,pU,pV,pW,i,j,k,dDY,dDE)
         use amrmpcomp_class, only: VFlo
         real(WP), dimension(:,:,:,:), contiguous, pointer, intent(in) :: pQ,pU,pV,pW
         integer, intent(in) :: i,j,k
         real(WP), intent(in) :: dDY,dDE
         real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
         real(WP) :: mk(2),Eint,Ym
         trcold=.false.
         pVF=>fs%VF%mf(lvl)%dataptr(mfi)
         if (pVF(i,j,k,1).lt.VFlo.or.pVF(i,j,k,1).gt.VFhi.or.pQ(i,j,k,2).le.0.0_WP) return
         mk=max(pQ(i,j,k,1:2),0.0_WP)
         Eint=pQ(i,j,k,4)-dDE-mk(2)/max(sum(mk),fs%rho_floor)*cell_kin(pQ,pU,pV,pW,i,j,k)
         Ym=(pQ(i,j,k,fs%Yg_lo)-dDY)/pQ(i,j,k,2)
         trcold=(Eint/pQ(i,j,k,2)-(Ym*gq(1)+(1.0_WP-Ym)*gq(2)))/(Ym*gcv(1)+(1.0_WP-Ym)*gcv(2)).lt.280.0_WP
      end function trcold
""")
open(F,'w').write(s)
F='mirror/src/amrmpsolvers/trace_mod.f90'
s=open(F).read()
rep("""         if (all(flag(1:3,n).eq.[i,j,k])) return
      end do
      if (nflag.ge.mxf) return
""","""         if (all(flag(1:3,n).eq.[i,j,k])) then; flag(4,n)=tstep; return; end if
      end do
      ! Reuse the slots of expired cells
      do n=1,nflag
         if (tstep-flag(4,n).gt.keep) then; flag(:,n)=[i,j,k,tstep]; return; end if
      end do
      if (nflag.ge.mxf) then; write(tu,'(a,4i6)') 'TRACE FULL ',tstep,i,j,k; return; end if
""")
open(F,'w').write(s)
