F='mirror/src/thermo/relax_igmix_max_ent_finite_class.f90'
s=open(F).read()
def rep(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
rep("         real(WP) :: dUBl,dUBg,hg\n","         real(WP) :: dUBl,dUBg,hg,Qex\n")
rep("""         ! dt*h_g=dU_Bg+Q_l with Q_l=dU_Bl-dt*h_l
         hg=dUBg+(dUBl-t%hl)
""","""         ! dt*h_g=dU_Bg+Q_l, Q_l from the exchange itself: dU_Bl-dt*h_l carries the round-off of the liquid heat
         if (in%plane) then
            Qex=h*t%Ql
         else
            Qex=h*c%Ah*t%dTlg+c%lam*t%dm
         end if
         hg=dUBg+Qex
""")
rep("Qn(3)=Q(3)-st%pl*t%dV+t%hl-c%e*t%dm","Qn(3)=Q(3)-st%pl*t%dV+(dUBl-Qex)-c%e*t%dm")
open(F,'w').write(s)
for F in('mirror/src/amrmpsolvers/trace_mod.f90','mirror/src/amrmpsolvers/gas_supply.f90'):
    s=open(F).read(); rep('.lt.280.0_WP','.lt.300.0_WP'); open(F,'w').write(s)
