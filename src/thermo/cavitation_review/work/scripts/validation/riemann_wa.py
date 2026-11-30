import numpy as np, sys, glob, re, os
from scipy.integrate import quad
from scipy.optimize import brentq
# NASG water (spall_stag input) and ideal-gas air
g,pinf,b,cv=1.12055,5.1911e8,7.43586e-4,3730.32
ga,cva=1.4,718.0; Ra=(ga-1)*cva
p0,T0,u0=101325.0,293.15,206.5
v0=b+(g-1)*cv*T0/(p0+pinf); K=(p0+pinf)*(v0-b)**g
vm=lambda p: b+(K/(p+pinf))**(1/g)
rc=lambda p: np.sqrt(g*(p+pinf)/(vm(p)-b))
uw=lambda p: quad(lambda q: 1/rc(q),p0,p,limit=200)[0]
TL=lambda p: (p+pinf)*(vm(p)-b)/((g-1)*cv)
p1=brentq(lambda p: uw(p)-u0,p0,5e9)
rhoa=p0/(Ra*T0); A=2/((ga+1)*rhoa); B=(ga-1)/(ga+1)*p0
ush=lambda p: (p-p0)*np.sqrt(A/(p+B))
ps=brentq(lambda p: 2*u0-uw(p)-ush(p),p0*1.0001,p1)
us=ush(ps); r2=rhoa*((ga+1)*ps+(ga-1)*p0)/((ga-1)*ps+(ga+1)*p0); T2=ps/(r2*Ra); S=us*r2/(r2-rhoa)
print('exact: p1 %.5e Pa  p* %.5e Pa  u* %.4f m/s  air rho2 %.4f  T2 %.2f K  shock speed %.2f  water T* %.3f K (T1 %.3f)'%(p1,ps,us,r2,T2,S,TL(ps),TL(p1)))
def readplt(d):
    H=open(d+'/Header').read().split('\n'); nv=int(H[1]); names=H[2:2+nv]
    ch=open(d+'/Level_0/Cell_H').read()
    fabs=re.findall(r'FabOnDisk: (\S+) (\d+)',ch)
    out={}
    for fn,off in fabs:
        with open(d+'/Level_0/'+fn,'rb') as f:
            f.seek(int(off)); hdr=f.readline().decode()
            m=re.search(r'\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\)',hdr); lo,hi=int(m.group(1)),int(m.group(4))
            nc=int(hdr.split()[-1]); n=hi-lo+1
            a=np.fromfile(f,dtype='<f8',count=n*nc).reshape(nc,n)
            for c in range(nc): out.setdefault(names[c],{})[lo]=a[c]
    res={k:np.concatenate([v[l] for l in sorted(v)]) for k,v in out.items()}
    t=float(H[2+nv+1]); return t,res
dx=1e-6; xfs=4.0e-3
for run in sys.argv[1:]:
    for p in sorted(glob.glob(run+'/amrviz/*/plt*'))[1:]:
        t,f=readplt(p); x=(np.arange(f['VF'].size)+0.5)*dx
        xc=xfs+us*t; xs=xfs+S*t
        gas=(f['VF']<0.5)&(x<xs+5*dx)&(x>xc-2*dx)
        TG=f['TG']; ic=np.argmax(x>xc)  # first cell right of exact contact
        iv=np.where(f['VF']<0.5)[0][0]
        mid=(x>xc+0.2*(xs-xc))&(x<xs-0.2*(xs-xc))
        print('%s t=%.3e: first gas cells (VF,TG): '%(os.path.basename(run),t)+' '.join('(%.2g,%.1f)'%(f['VF'][k],TG[k]) for k in range(iv-1,iv+6)),
              '| plateau TG mean %.2f (exact %.2f)  max TG in layer %.1f  cells > T2+20 K: %d  PG plateau %.4e'%(TG[mid].mean(),T2,TG[iv:iv+int((xs-xc)/dx)].max(),np.sum(TG[iv:iv+int((xs-xc)/dx)]>T2+20),f['PG'][mid].mean()))
        lq=(f['VF']>0.5)&(x>xc-40e-6)&(x<xc)
        print('      liquid near contact: TL min/max %.3f/%.3f (exact T* %.3f)  last liquid cells TL '%(f['TL'][lq].min(),f['TL'][lq].max(),TL(ps))+' '.join('%.2f'%f['TL'][k] for k in range(iv-4,iv)))
