"""Sh at 12 to 14 D/U (definition of plot_Sh.py) of the drop runs, against the acceptance values. python evaluate_accept.py <run folder> ... (finds Re from the input file)"""
import sys, numpy as np
from pathlib import Path
R=Path.home()/"Repositories/NGA2/examples/gas_over_liq_drop"
REF={100:[("25 cells, resolved",6.64)],1000:[("25 cells, same settings",17.50),("25 cells, old settings",18.16)]}
src=(R/"plot_Sh.py").read_text().split("def liquid_frames")[0].replace("import yt\n","").replace('yt.set_log_level("error")\n',"")
for d in sys.argv[1:]:
    d=Path(d).resolve(); N=next(d.glob("input_*")).name[6:]; Re=int(N[2:].split("_")[0])
    g={"__file__":str(d/"x.py"),"__name__":"x"}; a=sys.argv; sys.argv=["x",N]; exec(src,g); sys.argv=a
    s=g["setup"](N); f=d/"monitor"; m=np.loadtxt(f/f"{N}_massstep",skiprows=2); t=m[1:,0]*s["U"]/s["D"]
    sh=lambda a,b: g["sherwood"](N,s,np.array([a,b]))[0][0,1]
    print("==",d.name,"%.2f to %.2f D/U"%(t[0],t[-1]))
    print("  windows of 1 D/U:"," ".join("%g:%.2f"%(k,sh(k,k+1)) for k in range(9,14) if t[0]<=k and t[-1]>=k+0.99))
    if t[-1]>=13.99:
        q=sh(12.0,14.0); print("  Sh at 12 to 14 D/U: %.2f"%q," ".join("| %s %.2f: %+.1f %%"%(n,v,100*(q/v-1)) for n,v in REF.get(Re,[])))
    x=np.loadtxt(f/f"{N}_simulation",skiprows=2); x=x[x[:,0]>x[0,0]]
    print("  whole field: T_g %.2f to %.2f K, p_g %.3f to %.3f bar, Y_v min %.1e"%(x[:,17].min(),x[:,18].max(),x[:,15].min()/1e5,x[:,16].max()/1e5,x[:,20].min()))
    h=np.loadtxt(f/f"{N}_heatstep",skiprows=2); print("  failed cells in the heat step: %g"%h[:,6].sum())
