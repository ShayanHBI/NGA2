import numpy as np,yt,glob,sys
yt.set_log_level(50)
S='/private/tmp/claude-501/s/142684108561/scratchpad/stefan/'
for d in sys.argv[1:]:
    print('==',d)
    for f in sorted(glob.glob(S+d+'/amrviz/*/plt.nga2.cell.*')):
        ds=yt.load(f); c=ds.covering_grid(0,ds.domain_left_edge,ds.domain_dimensions); g=lambda n:np.array(c['boxlib',n])[:,:,0]
        V=g('VF'); i=[i for i in range(len(V)) if ((V[i]>0)&(V[i]<1)).any()][0]; r=lambda n,k:(g(n)[k]-g(n)[k].mean())
        print(f'{float(ds.current_time):.5e} i {i} VF0 {V[i,0]:.4f} dVF',' '.join(f'{v:9.1e}' for v in r('VF',i)),'| dU left/cell/right',*[f'{np.ptp(g("U")[k]):.1e}' for k in (i-1,i,i+1)],'dP',f'{np.ptp(g("P")[i]):.1e} {np.ptp(g("P")[i+1]):.1e}')
