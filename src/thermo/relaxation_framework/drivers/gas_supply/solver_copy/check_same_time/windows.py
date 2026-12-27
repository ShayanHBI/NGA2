"""Sh in windows of 1 and 2 D/U from 9 to 14 D/U, definition of plot_Sh.py. python -I windows.py label=monitor_parent:case ..."""
import sys, numpy as np
from pathlib import Path
R=Path.home()/"Repositories/NGA2/examples/gas_over_liq_drop"
src=(R/"plot_Sh.py").read_text().split("def liquid_frames")[0].replace("import yt\n","").replace('yt.set_log_level("error")\n',"")
for a in sys.argv[1:]:
    lab,rest=a.split("="); d,N=rest.rsplit(":",1); d=Path(d).resolve()
    g={"__file__":str(d/"x.py"),"__name__":"x"}; sv=sys.argv; sys.argv=["x",N]; exec(src,g); sys.argv=sv
    s=g["setup"](N); f=lambda e: g["sherwood"](N,s,np.array(e))[0][:,1]
    m=np.loadtxt(d/"monitor"/f"{N}_massstep",skiprows=2); t=m[1:,0]*s["U"]/s["D"]
    print("%-10s %.2f to %.2f D/U | 1 D/U windows from 9:"%(lab,t[0],t[-1])," ".join("%.2f"%x for x in f([9,10,11,12,13,14])),"| 10-12, 12-14:"," ".join("%.2f"%x for x in f([10,12,14])))
