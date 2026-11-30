# Running-minimum liquid pressure PLMIN at Field frames i, j (8.72, 9.72 us): area and extent where PLMIN < p_cav (inside the drop)
import sys, numpy as np
sys.path.insert(0,__file__.rsplit('/',1)[0]); import field_pmin as F
lev=int(sys.argv[2]); d=sys.argv[1]
fs,tt=F.plots(d)
for tf in (5.72e-6,6.72e-6,7.72e-6,8.72e-6,9.72e-6):
    f=fs[int(np.argmin(abs(tt-tf)))]; t,x,y,P,TP,VF,dx=F.field(f,lev)
    m0=P<1e29
    out=f't={t*1e6:.2f} us min PLMIN={P[m0].min()/1e6:.1f} MPa |'
    for pc in (-25.2e6,-26.0e6,-28.0e6,-50e6,-90e6):
        m=m0&(P<pc)
        if m.any():
            Y=np.repeat(y[:,None],len(x),1)[m]; X=np.repeat(x[None,:],len(y),0)[m]
            out+=f' <{pc/1e6:.0f}: A={m.sum()*dx*dx*1e6:.2f}mm2 y[{Y.min()*1e3:.1f},{Y.max()*1e3:.1f}] |x|<={abs(X).max()*1e3:.1f}'
        else: out+=f' <{pc/1e6:.0f}: none'
    print(out)
