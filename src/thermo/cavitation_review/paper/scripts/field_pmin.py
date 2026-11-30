# Field pT runs: first crossing of thresholds (monitor global minimum) and the running-minimum field PLMIN at given times
import glob, sys, re, numpy as np, yt
yt.set_log_level(50)
def mon(d):
    L=open(d+'/monitor/impact').readlines()[2:]
    return np.array([[float(re.sub(r'(\d)([-+]\d{3})$',r'\1E\2',x)) for x in l.split()] for l in L])
def htime(f):
    h=open(f+'/Header').read().split('\n'); n=int(h[1]); return float(h[n+3])
def plots(d):
    fs=sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*')); tt=np.array([htime(f) for f in fs]); return fs,tt
def field(f,lev):
    ds=yt.load(f); g=ds.covering_grid(level=lev,left_edge=ds.domain_left_edge,dims=ds.domain_dimensions*2**lev)
    P=g['boxlib','PLMIN'].d[:,:,0].T; TP=g['boxlib','TPLMIN'].d[:,:,0].T; VF=g['boxlib','VF'].d[:,:,0].T
    dx=(ds.domain_right_edge[0].d-ds.domain_left_edge[0].d)/P.shape[1]
    x=ds.domain_left_edge[0].d+(np.arange(P.shape[1])+0.5)*dx; y=ds.domain_left_edge[1].d+(np.arange(P.shape[0])+0.5)*dx
    return float(ds.current_time),x,y,P,TP,VF,dx
if __name__=='__main__':
    thr=[-20e6,-25e6,-27e6,-30e6,-50e6,-90e6,-100e6]
    for d in sys.argv[1:]:
        a=mon(d); t,pl,xl,yl=a[:,1],a[:,8],a[:,9],a[:,10]
        k=np.argmin(pl); print(f'{d}: min PL {pl[k]/1e6:.1f} MPa at t={t[k]*1e6:.3f} us x={xl[k]*1e3:.2f} y={yl[k]*1e3:.2f} mm')
        for p in thr:
            j=np.where(pl<p)[0]
            print(f'   first p<{p/1e6:.0f}: '+(f't={t[j[0]]*1e6:.3f} us at x={xl[j[0]]*1e3:.2f} y={yl[j[0]]*1e3:.2f} mm' if len(j) else 'never'))
