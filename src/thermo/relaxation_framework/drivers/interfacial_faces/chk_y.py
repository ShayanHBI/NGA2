import numpy as np,yt,glob,sys
yt.set_log_level(50)
for d in sys.argv[1:]:
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*'))[-2:]:
        ds=yt.load(f); c=ds.covering_grid(0,ds.domain_left_edge,ds.domain_dimensions); g=lambda n:np.array(c['boxlib',n])[:,:,0]
        V=g('VF'); i=[i for i in range(len(V)) if ((V[i]>0)&(V[i]<1)).any()][0]
        print(d,f'{float(ds.current_time):.5e} i {i} VF {V[i,0]:.4f} maxdev',*[f'{n} {np.ptp(g(n)[i]):.1e}' for n in ('VF','P','TG')])
