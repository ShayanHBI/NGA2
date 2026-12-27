"""Still drop: mean error of Nu (T_s) against the exact solution over windows of t*, for the runs and the resolved references."""
import numpy as np, os, sys
S=os.path.dirname(os.path.abspath(__file__)); R=os.path.expanduser("~/Repositories/NGA2/examples/gas_over_liq_drop/monitor")
ex=lambda t:2+1/np.sqrt(np.pi*t)
F={"zero":f"{S}/monitor_zero/Re0_cpd10_mod_cfm_nusselt","cont":f"{S}/monitor_cont/Re0_cpd10_mod_cfm_nusselt","res_cf 10":f"{R}/Re0_cpd10_res_cf_nusselt","res_cf 25":f"{R}/Re0_cpd25_res_cf_nusselt"}
W=[(.1,2),(.1,.2),(.2,.4),(.4,.7),(.75,.9),(.9,1.1),(1.1,1.4),(1.4,1.7),(1.7,2.01)]
print("%-10s"%"t*"+" ".join("%10s"%("%g-%g"%w) for w in W))
for n,f in F.items():
    d=np.loadtxt(f,skiprows=2); d=d[(d[:,10]>0)&(d[:,17]>0)]; t=d[:,10]; e=100*(d[:,17]/ex(t)-1)
    print("%-10s"%n+" ".join("%+9.2f%s"%(e[m].mean()," " if t[-1]>=w[1]-.005 else "*") if (m:=(t>=w[0])&(t<=w[1])).sum()>5 else "%10s"%"-" for w in W)," end t* %.3f"%t[-1])
