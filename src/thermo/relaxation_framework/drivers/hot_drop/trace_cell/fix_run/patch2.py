F='mirror/src/amrmpsolvers/gas_supply.f90'
s=open(F).read()
def rep(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
rep("""                        Mc(nf)=Mf1*dxi; hY(nf)=1.0_WP; hT(nf)=1.0_WP
                        if (p(fc(1),fc(2),fc(3),FD_MOD).gt.0.0_WP) then
                           hY(nf)=max(p(fc(1),fc(2),fc(3),FD_R),p(fc(1),fc(2),fc(3),FD_HY)); hT(nf)=max(p(fc(1),fc(2),fc(3),FD_RT),p(fc(1),fc(2),fc(3),FD_HT))
                        end if
""","""                        Mc(nf)=Mf1*dxi; one(nf)=1.0_WP
""")
rep("real(WP), dimension(6) :: Mc,hY,hT\n         real(WP) :: s,m0,m1,Y0,T0,Mf1,nnew","real(WP), dimension(6) :: Mc,one\n         real(WP) :: s,m0,m1,Y0,T0,Mf1,nnew")
rep("""                  ! Same test as for the corrected outflow faces
""","""                  ! Total outflow against the gas of the cell: dt*sum(M_out)<=min(m0,m1)
""")
rep("""                  st=gs_donor_test(nf,dt,m0,m1,Mc(1:nf),hY(1:nf)).and.gs_donor_test(nf,dt,m0,m1,Mc(1:nf),maxval(gcp/gcv)*max(1.0_WP,hT(1:nf))).and.m0.gt.0.0_WP
""","""                  st=gs_donor_test(nf,dt,m0,m1,Mc(1:nf),one(1:nf))
""")
open(F,'w').write(s)
