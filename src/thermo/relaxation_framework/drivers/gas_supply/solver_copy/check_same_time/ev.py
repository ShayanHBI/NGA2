import numpy as np
S="/private/tmp/claude-501/s/483057968911/scratchpad/"; N="Re1000_cpd10_mod_cfm"
L=lambda d,k="massstep":np.loadtxt(S+d+"/monitor/"+N+"_"+k,skiprows=2)
r=L("same_lev")
for d in ("fix2A","fix2B"):
    a=L(d); print(d,"evaporation over same_lev:"," ".join("%d:%.4f"%(n,a[a[:,1]==n][0,2]/r[r[:,1]==n][0,2]) for n in a[20::50,1])); s=L(d,"simulation"); w=s[:,17]<299
    print("   steps TGmin<299:",w.sum(),"Yvmax>0.0275:",(s[:,21]>.0275).sum(),"steps PG>1.06e5:",(s[:,16]>1.06e5).sum(),s[s[:,16]>1.06e5,0][:5])
