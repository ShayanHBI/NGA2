import numpy as np
N="Re1000_cpd10_mod_cfm"; S="/private/tmp/claude-501/s/483057968911/scratchpad/"
for d in ("same_exp","same_lev","trace"):
    a=np.loadtxt(S+d+"/monitor/"+N+"_simulation",skiprows=2); p=a[:,16]; T=a[:,18]; w=(p>1.12e5)|(T>375.5); n=a[:,0].astype(int); s=n[w]
    g=np.split(s,np.where(np.diff(s)>5)[0]+1); print(d,"bursts:"," ".join("%d-%d(%.1fbar,%.0fK,%.0fm/s)"%(q[0],q[-1],p[(n>=q[0])&(n<=q[-1])].max()/1e5,T[(n>=q[0])&(n<=q[-1])].max(),a[(n>=q[0])&(n<=q[-1]),4:7].max()) for q in g if len(q)))
    i=np.where(p>1.2e5)[0]
    if len(i):
        i=i[0]; print("  step  t dt CFL U V W rhoGmin rhoGmax PGmin PGmax TGmin TGmax dPmax Yvmax PLmin PLmax")
        for r in a[max(i-8,0):i+10]: print("  %d %.5e %.2e %.2f %.0f %.0f %.0f %.3f %.3f %.4e %.4e %.1f %.1f %.2e %.4f %.3e %.3e"%tuple(r[[0,1,2,3,4,5,6,13,14,15,16,17,18,19,21,9,10]]))
