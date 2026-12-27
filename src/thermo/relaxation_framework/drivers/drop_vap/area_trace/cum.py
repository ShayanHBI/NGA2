import numpy as np,glob,os
from radial import *
te=np.arange(2.0,6.21,.05)*1e-6
m=M(Ng=200,Nl=60); a=m.run(m.u0(),0,6.3e-6,te); e=M(Ng=200,Nl=60,dens='eos'); b=e.run(a.y[:,0],2e-6,6.3e-6,te)
r_,tb=table(); V=lambda R:R**3
dT=lambda x:V(np.interp(2e-6,tb[:,0],tb[:,1])/R0)-V(np.interp(x,tb[:,0],tb[:,1])/R0)
RE=b.y[-1]/R0; dE=lambda x:V(RE[0])-np.interp(x,te,V(RE)); RC=a.y[-1]/R0; dC=lambda x:V(RC[0])-np.interp(x,te,V(RC))
MD=lambda x:np.interp(x,te,[4*np.pi*q[3]**2*q[2] for q in (e.mdot(b.y[:,i]) for i in range(len(te)))])
print('evaporated since 2 us, 1D eos / reference:',*['%.2f us %.4f (1D const %.4f)'%(t*1e6,dE(t)/dT(t),dC(t)/dT(t)) for t in (2.35e-6,2.7e-6,3.4e-6,6.2e-6)])
fs=[(r,glob.glob(r+'/monitor/*_drop')[0]) for r in ['.','run_ont','run_mov','run_both','run_hdt','run_frz','run_sub','run_subont40','run_b24','run_u0']]+[('old 120 steps',os.path.expanduser('~/Repositories/NGA2/src/thermo/relaxation_framework/drivers/drop_vap/drop_120steps_16p2.txt'))]
for r,f in fs:
    d=np.array([[float(x) for x in l.split()] for l in open(f) if l.split() and l.split()[0].isdigit()]); t=d[:,1]; w=d[:,2]**1.5; o='%-14s'%r
    for t0 in (2.35e-6,2.7e-6,3.4e-6,6.2e-6):
        if t[-1]<t0-2e-8: o+=' | '+'-'*28; continue
        i=np.argmin(abs(t-t0)); k=slice(max(i-7,1),i+1); o+=' | %.2f us mass/1Deos %.4f rate/1Deos %.4f'%(t[i]*1e6,(w[0]-w[i])/dE(t[i]),d[k,11].mean()/MD(t[k]-.5*(t[2]-t[1])).mean())
    print(o)
