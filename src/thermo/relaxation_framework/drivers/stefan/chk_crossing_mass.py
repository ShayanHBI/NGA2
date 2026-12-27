import numpy as np,sys
from math import sqrt,pi
lam=.2200156;al=1e-3;t0=8.263238e-4
for root,n,lo,hi in (('sm2',64,8.36e-4,8.7e-4),('smoke/x100',100,8.30e-4,8.44e-4),('smoke/pre_c100',100,8.30e-4,8.44e-4)):
    L=lambda k:np.loadtxt(f'{root}/monitor/{k}_stefan_nx{n}_cfm',skiprows=2)
    s,c,m,f=L('stefan'),L('conservation'),L('massstep'),L('simulation'); A=(4*1.2e-3/n)*(1.2e-3/n)
    ms=5*2*lam*np.sqrt(al)*(np.sqrt(c[:,1])-sqrt(t0)); M=(c[:,4]-c[0,4])/A; V=(c[:,5]-c[0,5])/A; ML=-(c[:,3]-c[0,3])/A
    print(root,'t | mgas/mex-1 % | evap_total/mex-1 % | Q/Qex-1 % | PI-psat | TGmax TGmin PGmax-psat | evapcells guard sliver | mixed')
    last=0
    for i in range(len(s)):
        if lo<=s[i,1]<=hi and s[i,1]-last>(hi-lo)/16:
            last=s[i,1]; print(f'{s[i,1]:.5e} {100*(M[i]/ms[i]-1):8.3f} {100*(m[i,3]/A/ms[i]-1):8.3f} {100*(s[i,8]/s[i,9]-1):7.3f} {s[i,7]-101350:7.1f} {f[i,12]:.3f} {f[i,11]:.3f} {f[i,10]-101350:.1f} | {m[i,6]:.0f} {c[i,7]:.0f} {c[i,8]:.0f} | {s[i,10]:.2f}')
