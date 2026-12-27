import numpy as np, sys
N="Re1000_cpd10_mod_cfm"; R="/Users/shayanhbi/Repositories/NGA2/examples/gas_over_liq_drop/monitor/"; S="/private/tmp/claude-501/s/483057968911/scratchpad/"; C="/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/gas_supply/solver_copy/runs/"
for l,f in (("off10",R+N),("res10",R+"Re1000_cpd10_res_cfm"),("ref25",R+"Re1000_cpd25_mod_cfm"),("exp",S+"same_exp/monitor/"+N),("lev",S+"same_lev/monitor/"+N),("long_exp",C+"long_exp/monitor/"+N),("long_lev",C+"long_lev/monitor/"+N)):
    h=open(f+"_simulation").readlines()[:2]; w=14; L=len(h[0].rstrip("\n")); names=[(h[0][i:i+w].strip()+" "+h[1][i:i+w].strip()).strip() for i in range(0,L,w)]
    a=np.loadtxt(f+"_simulation",skiprows=2); 
    if l=="off10": print(list(enumerate(names)))
    c=[i for i,n in enumerate(names) if n.startswith(("PGmax","TGmax","Umax","Vmax","Wmax"))]
    p=a[:,names.index("PGmax")] if "PGmax" in names else None; t=a[:,1]; w=(t>1.5e-4)&(t<=2.42e-4)
    for tag,m in (("1.5-2.42e-4",w),("all t>5e-5",t>5e-5)):
        if m.any(): print("%-9s %-12s n %5d PGmax max %.3e, steps PG>1.3e5: %d, max TG %.1f, steps TG>374.85 %d, max |V| %.0f"%(l,tag,m.sum(),p[m].max(),(p[m]>1.3e5).sum(),a[m][:,names.index("TGmax")].max(),(a[m][:,names.index("TGmax")]>374.85).sum(),a[m][:,4:7].max()))
