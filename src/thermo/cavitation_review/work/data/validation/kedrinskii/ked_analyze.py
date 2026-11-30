# Kedrinskii 2005 Table 6.2 vs gas branch: U = opening rate dLgas/dt of the cavitated zone after completed reflection (t in [T+0.5,T+3] us), phi=U/c;
# thresholds where phi crosses 1e-4 and 1e-3 (log-log interpolation in P)
import numpy as np,glob,re,sys
c=1483.; exp={2.9:6.5,3.2:5.25,4.0:3.4,4.5:3.1,4.8:2.7,6.0:1.8}
pat=sys.argv[1] if len(sys.argv)>1 else 's_'
res={}
for d in sorted(glob.glob(pat+'*/monitor/surface')):
    m=re.search(r'T([\d.e-]+)_P([\d.e]+)_N([\d.e]+)',d); T,P,N=float(m[1]),float(m[2]),float(m[3])
    a=np.loadtxt(d,skiprows=2); t,W,PL,Lg=a[:,1],a[:,3],a[:,6],a[:,9]
    w=(t>T+0.5e-6)&(t<T+3.0e-6); U=np.polyfit(t[w],Lg[w],1)[0] if w.sum()>3 else np.nan
    ion=np.argmax(Lg>0) if (Lg>0).any() else None
    res.setdefault((N,T),[]).append((P,U,PL[t<7e-6].min(),t[ion] if ion else np.nan))
for (N,T),L in sorted(res.items()):
    L=sorted(L); P=np.array([x[0] for x in L]); U=np.array([x[1] for x in L]); ph=U/c
    print(f"N={N:.0e} T={T*1e6:.1f} us: "+'  '.join(f"{p/1e6:.2f}:{f:.1e}" for p,f in zip(P,ph)))
    thr=[]
    for lev in (1e-4,1e-3):
        k=np.where((ph[:-1]<lev)&(ph[1:]>=lev))[0]
        if len(k): i=k[0]; thr.append(np.exp(np.interp(np.log(lev),np.log(np.maximum(ph[i:i+2],1e-12)),np.log(P[i:i+2])))/1e6)
        else: thr.append(np.nan if ph.max()<lev else -P[0]/1e6)
    print(f"   P_th(phi=1e-4)={thr[0]:.2f}  P_th(phi=1e-3)={thr[1]:.2f} MPa   measured {exp[round(T*1e6,1)]} MPa   onset t(P=max)={L[-1][3]*1e6:.2f} us  min p {L[-1][2]/1e6:.2f} MPa")
