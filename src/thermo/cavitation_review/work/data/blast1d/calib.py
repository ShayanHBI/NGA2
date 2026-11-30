import numpy as np, sys
sys.path.insert(0,'.')
from blast1d import run, mach_at
R=287.0; T=300.0/0.9998  # slab at the same temperature as eq.(1): rho=p/(R*T), 5e7/580.7/287 -> T=300.0
def ma200(pHP,dx=20e-6):
    h,f,_=run(pHP=pHP,rhoHP=pHP/(287.0*(5e7/580.7/287.0)),dx=dx,L=0.215,probes=(0.2,))
    return mach_at(f,0.2),h[0.2][:,1].max()
for target in [2.4,1.75]:
    lo,hi=(5e7,2e8) if target>2.3 else (5e6,5e7)
    flo=ma200(lo)[0]-target; fhi=ma200(hi)[0]-target
    for it in range(12):
        # secant in log p
        lp=np.log(lo)-flo*(np.log(hi)-np.log(lo))/(fhi-flo); p=np.exp(lp); m,pk=ma200(p); f=m-target
        print("target %.2f  pHP=%.5e  Ma=%.5f  peak=%.4f bar"%(target,p,m,pk/1e5),flush=True)
        if abs(f)<2e-4: break
        if f*flo>0: lo,flo=p,f
        else: hi,fhi=p,f
