"""Sh (definition of examples/gas_over_liq_drop/plot_Sh.py) and range checks of runs of the gas supply step. python evaluate.py <run folder> ..."""
import sys, numpy as np
from pathlib import Path
R=Path.home()/"Repositories/NGA2/examples/gas_over_liq_drop"; N="Re1000_cpd10_mod_cfm"
src=(R/"plot_Sh.py").read_text().split("def liquid_frames")[0].replace("import yt\n","").replace('yt.set_log_level("error")\n',"")
for d in sys.argv[1:]:
    d=Path(d).resolve(); g={"__file__":str(d/"x.py"),"__name__":"x"}; a=sys.argv; sys.argv=["x",N]; exec(src,g); sys.argv=a
    s=g["setup"](N); f=d/"monitor"; m=np.loadtxt(f/f"{N}_massstep",skiprows=2); t=m[1:,0]*s["U"]/s["D"]; ed=np.arange(t[0],t[-1]+1e-9,0.5); q,_=g["sherwood"](N,s,ed)
    print("==",d.name,"%.2f to %.2f D/U"%(t[0],t[-1])); print("  Sh in windows of 0.5 D/U:"," ".join("%.2f"%x for x in q[:,1]))
    for w in (1.0,2.0):
        if t[-1]-t[0]>=2*w: v=[g["sherwood"](N,s,np.array([t[-1]-k*w,t[-1]-(k-1)*w]))[0][0,1] for k in (2,1)]; print("  last two windows of %g D/U: %.2f %.2f, last to 18.16: %+.1f %%, to Ranz-Marshall %.2f: %+.1f %%"%(w,*v,100*(v[1]/18.16-1),s["ref"],100*(v[1]/s["ref"]-1)))
    p=f/f"{N}_supply"
    if p.exists():
        x=np.loadtxt(p,skiprows=2); x=x[x[:,1]>x[0,1]]; T=x[:,47]; c=lambda i:x[:,i+1]
        print("  steps %d, T_g max next to the drop %.2f K, steps above 374.85 K: %d (first %s), Y_v min %.1e, steps with Y_v<0: %d, unconverged %g, passes %g, net mass flux %.0e"%(len(x),T.max(),(T>374.85).sum(),x[T>374.85,1][:6].astype(int).tolist(),min(c(43).min(),c(47).min()),((c(43)<0)|(c(47)<0)).sum(),c(8).max(),c(6).max(),c(9).max()))
        print("  low-gas cells max %d; speed over model, last step: %s"%(c(5).max()," ".join("%.2f"%v for v in x[-1,33:37])))
