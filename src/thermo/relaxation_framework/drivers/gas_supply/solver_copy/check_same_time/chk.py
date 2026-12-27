import numpy as np,sys
for d,c in (("full_lev","Re1000_cpd10_mod_cfm"),("ref25_lev","Re1000_cpd25_mod_cfm"),("same_lev","Re1000_cpd10_mod_cfm")):
    m=np.genfromtxt(f"{d}/monitor/{c}_simulation",skip_header=2)
    print(d,"steps",len(m),"bad rows",int((~np.isfinite(m)).any(1).sum()),"t %.5e %.5e"%(m[0,1],m[-1,1]))
    for n,k,f in (("Umax",4,np.max),("PGmin",15,np.min),("PGmax",16,np.max),("TGmin",17,np.min),("TGmax",18,np.max),("Yvmin",20,np.min),("Yvmax",21,np.max),("CFL",3,np.max)):
        i=f(m[:,k]); j=int(np.argmax(m[:,k]==i)); print("   %-6s %.5g at step %d t %.4e"%(n,i,m[j,0],m[j,1]))
    print("   steps with PGmax>1.2e5:",int((m[:,16]>1.2e5).sum()),"TGmax>376:",int((m[:,18]>376).sum()))
