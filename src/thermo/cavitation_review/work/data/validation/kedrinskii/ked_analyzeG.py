# Growth-limited relief scan: phi = d(Lgas+Lvoid)/dt / c after completed reflection (t in [T+0.5,T+3] us); thresholds at phi=1e-4,1e-3
import numpy as np,glob,re,sys
c=1483.; exp={2.9:6.5,3.2:5.25,4.0:3.4,4.5:3.1,4.8:2.7,6.0:1.8}
res={}
for d in sorted(glob.glob(sys.argv[1]+'*/monitor/surface')):
    m=re.search(r'T([\d.e-]+)_P([\d.e]+)_N([\d.e]+)',d); T,P,N=float(m[1]),float(m[2]),float(m[3])
    a=np.loadtxt(d,skiprows=2); t=a[:,1]; L=a[:,9]+(a[:,10] if a.shape[1]>10 else 0)
    w=(t>T+0.5e-6)&(t<T+3.0e-6); U=np.polyfit(t[w],L[w],1)[0]
    res.setdefault((N,T),[]).append((P,U/c,a[t<T+2e-6,6].min()))
for (N,T),Lr in sorted(res.items()):
    Lr=sorted(Lr); P=np.array([x[0] for x in Lr]); ph=np.array([x[1] for x in Lr]); out=[]
    for lev in (1e-4,1e-3):
        k=np.where((ph[:-1]<lev)&(ph[1:]>=lev))[0]
        out.append(np.exp(np.interp(np.log(lev),np.log(np.maximum(ph[k[0]:k[0]+2],1e-12)),np.log(P[k[0]:k[0]+2])))/1e6 if len(k) else (np.nan if ph.max()<lev else -1))
    print(f"N={N:.0e} T={T*1e6:.1f}: phi "+' '.join(f'{p/1e6:g}:{f:.1e}' for p,f in zip(P,ph))+f" | Pth(1e-4)={out[0]:.2f} Pth(1e-3)={out[1]:.2f} meas {exp[round(T*1e6,1)]}")
