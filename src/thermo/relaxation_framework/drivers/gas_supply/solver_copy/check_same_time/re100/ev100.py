import numpy as np,os
c="Re100_cpd10_mod_cfm"; L=lambda d,k:np.loadtxt(f"{d}/monitor/{c}_{k}",skiprows=2)
r=L("full_100","massstep")
for v in ("off","pcon","exp","erf"):
    a=L("s100_"+v,"massstep"); s=L("s100_"+v,"simulation"); a=a[a[:,1]>a[0,1]]
    b=[r[r[:,1]==n][0,2] for n in a[:,1]]; q=a[:,2]/b
    print(v,"evap over full_100: "," ".join("%d:%.4f"%(a[i,1]-a[0,1]+1,q[i]) for i in (0,1,9,49,99,199,299) if i<len(q)),"| TG %.1f-%.2f PG %.0f-%.0f"%(s[:,17].min(),s[:,18].max(),s[:,15].min(),s[:,16].max()))
