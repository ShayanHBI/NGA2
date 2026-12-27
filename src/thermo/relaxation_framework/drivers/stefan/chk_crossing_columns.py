import numpy as np,yt,glob,sys
yt.set_log_level(50)
d,lo=sys.argv[1],float(sys.argv[2]); prev=None
for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')):
    ds=yt.load(f); t=float(ds.current_time)
    if t<lo: continue
    c=ds.covering_grid(0,ds.domain_left_edge,ds.domain_dimensions); V=np.array(c['boxlib','VF'])[:,:,0]
    ii=[i for i in range(len(V)) if ((V[i]>0)&(V[i]<1)).any()]
    sp=np.ptp(V.sum(axis=0))
    print(f'{t:.6e} spread of column liquid {sp:.1e} |',' | '.join(f'{i}: '+' '.join(f'{v:.3e}' for v in V[i]) for i in ii))
