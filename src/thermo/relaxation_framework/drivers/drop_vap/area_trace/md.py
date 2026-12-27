import numpy as np,glob
for r in ['.','run_ont','run_mov','run_both','run_hdt','run_frz','run_sub','run_subont40','run_noC','run_ptg','run_b24']:
    f=glob.glob(r+'/monitor/*_drop')[0]
    d=np.array([[float(x) for x in l.split()] for l in open(f) if l.split() and l.split()[0].isdigit()])
    t=d[:,1]; o='%-13s'%r
    for t0 in (2.35e-6,2.7e-6,3.4e-6):
        i=np.argmin(abs(t-t0))
        if abs(t[i]-t0)>3e-8: continue
        w=slice(max(i-4,1),i+1)
        o+=' | t=%.2f us mdot/ref %.4f'%(t[i]*1e6,(d[w,11]/d[w,12]).mean())
    print(o)
