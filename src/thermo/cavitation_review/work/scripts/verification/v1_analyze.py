import yt, numpy as np, glob, sys
yt.set_log_level(50)
B='/Users/shayanhbi/Desktop/cavitation_review/work/data/eos_checks/'
x0=0.025
def exact(lab,t,pstar=101325.0):
    I=np.loadtxt(B+'isen_%s.txt'%lab)          # p rho c u along the isentrope from pL
    p,c,u=I[:,0],I[:,2],I[:,3]; m=p>=pstar
    xc=x0+(u[m]-c[m])*t                      # C- characteristics of the centred fan
    return xc,p[m]
def width(x,p,pL,pR):
    # 10-90% width of the pressure drop
    f=(p-pR)/(pL-pR); i90=np.where(f>0.9)[0]; i10=np.where(f<0.1)[0]
    xa=x[i90[-1]] if len(i90) else np.nan
    xb=x[i10[i10>i90[-1]][0]] if len(i90) and np.any(i10>i90[-1]) else np.nan
    # linear interpolation at the crossings
    def cross(lv):
        k=np.where((f[:-1]-lv)*(f[1:]-lv)<=0)[0]; k=k[0]
        return x[k]+(lv-f[k])*(x[k+1]-x[k])/(f[k+1]-f[k])
    return cross(0.1)-cross(0.9)
for d in sys.argv[1:]:
    lab=d.split('/')[-1].split('_')[0]
    for f in sorted(glob.glob(d+'/amrviz/*/plt.nga2.cell.*'))[1:]:
        ds=yt.load(f); t=float(ds.current_time); ad=ds.all_data(); o=np.argsort(ad['index','x'].v)
        x=ad['index','x'].v[o]; P=ad['boxlib','PL'].v[o]; VF=ad['boxlib','VF'].v[o]; dx=x[1]-x[0]
        m=(VF>0.99)&(x<x0-5*dx); x,P=x[m],P[m]
        xe,pe=exact(lab,t); pL=pe[0]; pR=101325.0
        o2=np.argsort(xe); we=width(xe[o2],pe[o2],pL,pR); wn=width(x,P,pL,pR)
        print("%-16s t=%6.2f us dx=%7.2f um  w10-90 exact %8.1f um  num %8.1f um  num/exact %.3f  (num-exact)/dx %.2f"%(d.split('/')[-1],t*1e6,dx*1e6,we*1e6,wn*1e6,wn/we,(wn-we)/dx))
