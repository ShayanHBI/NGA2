import numpy as np
rng=np.random.default_rng(7); n=20000; L=2.44e6
a=10**rng.uniform(1,4,n); b=10**rng.uniform(0,3,n); g=10**rng.uniform(-9,-3,n); ds=rng.uniform(1e3,1e4,n)
Tl=rng.uniform(280,400,n); Tg=rng.uniform(280,400,n)
c1=1/(Tl*Tg); c2=1/Tg
for name,Tx in (("FULL-Tl",Tl),("FULL-Tg",Tg)):
   Lam=Tx*ds; N=a+b+Lam*g*ds
   R=np.empty((n,2,2)); R[:,0,0]=a*(b+Lam*g*ds)/N; R[:,0,1]=a*Lam*g/N; R[:,1,0]=a*g*ds/N; R[:,1,1]=g*(a+b)/N
   CR=R.copy(); CR[:,0,:]*=c1[:,None]; CR[:,1,:]*=c2[:,None]
   asym=np.abs(CR[:,0,1]-CR[:,1,0])/np.abs(CR).reshape(n,4).max(axis=1)
   S=0.5*(CR+CR.transpose(0,2,1)); ev=np.linalg.eigvalsh(S)
   rel=ev[:,0]/ev[:,1]
   print("%s: max asymmetry |CR12-CR21|/max|CR_ij| = %.3e (median %.3e); min over states of lam_min/lam_max of sym(CR) = %.3e; states with lam_min<0: %d / %d; states with lam_min/lam_max < -1e-12: %d"%(name,asym.max(),np.median(asym),rel.min(),(ev[:,0]<0).sum(),n,(rel<-1e-12).sum()))
