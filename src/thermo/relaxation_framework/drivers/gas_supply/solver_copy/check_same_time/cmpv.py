import numpy as np
S="/private/tmp/claude-501/s/483057968911/scratchpad/"; N="Re1000_cpd10_mod_cfm"
L=lambda d,k:np.loadtxt(f"{S}{d}/monitor/{N}_{k}",skiprows=2)
r=L("same_exp","massstep"); rh=L("same_exp","heatstep")
for v in ("lev_erf","exp_lam","lev_lam"):
    a=L("v_"+v,"massstep"); a=a[a[:,1]>4000]; b=r[np.isin(r[:,1],a[:,1])]; q=a[:,2]/b[:,2]
    print(v,"evap rate / exp_erf at step 1,5,20,50,100,150,200,250,300:"," ".join("%.3f"%q[i-1] for i in (1,5,20,50,100,150,200,250,300)))
    h=L("v_"+v,"heatstep"); print("   mean 2dg/ell", h[-1,8:].round(3), "exp run", rh[rh[:,1]==4300][0,8:].round(3))
# growth of exp run from switch-on
b=r[r[:,1]>3000]; o=np.loadtxt("/Users/shayanhbi/Repositories/NGA2/examples/gas_over_liq_drop/monitor/"+N+"_massstep",skiprows=2)
for n in (3001,3005,3050,3100,3200,3400,3600,3800,4000,4400,4800):
    i=np.argmin(abs(o[:,0]-r[r[:,1]==n][0,0])); print(n,"new/off %.3f"%(r[r[:,1]==n][0,2]/o[i,2]/ (5e-8/(o[i,0]-o[i-1,0]))),end="; ")
