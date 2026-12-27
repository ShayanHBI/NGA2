import numpy as np
for d,c in (("full_lev","Re1000_cpd10_mod_cfm"),("ref25_lev","Re1000_cpd25_mod_cfm")):
    m=np.genfromtxt(f"{d}/monitor/{c}_simulation",skip_header=2); T=m[:,17]; Y=m[:,21]
    b=(T<299)|(Y>0.0285); s=m[b,0].astype(int)
    print(d,"flagged",b.sum(),"of",len(m),"| T<299:",(T<299).sum(),"T<290:",(T<290).sum(),"Y>.0285:",(Y>.0285).sum())
    ev=np.split(s,np.where(np.diff(s)>1)[0]+1) if len(s) else []
    print("  events",len(ev),"longest",max(map(len,ev),default=0))
    for e in ev[:40]:
        q=(m[:,0]>=e[0])&(m[:,0]<=e[-1]); w=(m[:,0]>=e[0]-3)&(m[:,0]<=e[-1]+3)
        print("  %d-%d Tmin %.1f Ymax %.4f | rhoGmin %.4f PG %.0f-%.0f"%(e[0],e[-1],T[q].min(),Y[q].max(),m[q,13].min(),m[w,15].min(),m[w,16].max()))
    ms=np.loadtxt(f"{d}/monitor/{c}_massstep",skiprows=2)
    if d=="full_lev":
        i=np.where(ms[:,0]>0)[0]; print("massstep cols",ms.shape); print(open(f"{d}/monitor/{c}_massstep").readline().split()); 
        j=np.argmin(abs(ms[:,0]-2.4045e-4)); print(ms[j-4:j+6])
