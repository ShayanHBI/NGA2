# reduced C+Bv problem, scaled by m_g0: C'=kC*F, B'=kB*(YB-Y); F=F0-g*C-[ln x(Y)-ln x(Y0)], Y=(Y0+C+B)/(1+C)
import numpy as np
from scipy.integrate import solve_ivp
Rv,Ra=461.5,287.0
lx=lambda Y: np.log(Y*Rv/(Y*Rv+(1-Y)*Ra))
def sec(Y1,Y0):
    d=Y1-Y0
    t=Ra/(Y0*(Y0*Rv+(1-Y0)*Ra))
    return t if abs(d)<1e-9*Y0 else (lx(Y1)-lx(Y0))/d
def lin(kC,kB,g,F0,YB,Y0,s,q):
    a=np.array([kC*F0,kB*(YB-Y0)]); M=np.array([[kC*(g+s*q),kC*s],[kB*q,kB]])
    tr=M[0,0]+M[1,1]; det=kC*kB*g
    D=np.sqrt((M[0,0]-M[1,1])**2+4*M[0,1]*M[1,0]); l1=(tr+D)/2; l2=det/l1
    p=lambda l: -np.expm1(-l)/l if l>1e-300 else 1.0
    f1,f2=p(l1),p(l2)
    return f2*a+(f1-f2)/(l1-l2)*((M-l2*np.eye(2))@a)
def res(Y1,P):
    kC,kB,g,F0,YB,Y0=P; v=lin(kC,kB,g,F0,YB,Y0,sec(Y1,Y0),1-Y1)
    return Y0+(1-Y1)*v[0]+v[1]-Y1,v
def truth(P):
    kC,kB,g,F0,YB,Y0=P
    def f(t,v):
        mg=1+v[0]; Y=min(max((Y0+v[0]+v[1])/mg,1e-300),1.0)
        return [kC*(F0-g*v[0]-lx(Y)+lx(Y0)),kB*(YB-Y)]
    e=lambda t,v:1+v[0]-1e-6
    e.terminal=True
    r=solve_ivp(f,(0,1),[0,0],method='Radau',rtol=1e-9,atol=1e-13,events=e)
    return r
rng=np.random.default_rng(1); n=1500; out=[]; roots=[]; bad=0
for i in range(n):
    kC=10**rng.uniform(-3,5);kB=10**rng.uniform(-3,5);g=10**rng.uniform(-3,3)
    Y0=10**rng.uniform(-4,-0.05);YB=10**rng.uniform(-4,-0.02);F0=rng.uniform(-6,6)
    P=(kC,kB,g,F0,YB,Y0)
    gr=np.concatenate([np.logspace(-14,-2,150),np.linspace(.0101,.99,200),1-np.logspace(-2,-13,80)])
    R=np.array([res(y,P)[0] for y in gr]); sc=np.where(np.sign(R[:-1])!=np.sign(R[1:]))[0]; roots.append(len(sc))
    if len(sc)==0: bad+=1; continue
    a,b=gr[sc[0]],gr[sc[0]+1]; sa=np.sign(R[sc[0]])
    for _ in range(80):
        m=(a+b)/2
        if np.sign(res(m,P)[0])==sa:a=m
        else:b=m
    Y1=(a+b)/2; v=res(Y1,P)[1]
    t=truth(P); vt=t.y[:,-1]; gone=t.status==1
    x=Ra/(Y0*Rv+(1-Y0)*Ra); vl=lin(kC,kB,g,F0,YB,Y0,x/Y0,1-Y0)
    mvl,mal=Y0+vl.sum(),1-Y0-vl[1]
    out.append((gone,1+v[0],Y0+v.sum(),1-Y0-v[1],mvl,mal,(Y0+vt.sum())/(1+vt[0]),Y1,(Y0+vl.sum())/(1+vl[0]),vt[0],v[0],vl[0],kC,kB))
o=np.array(out,float); g_=o[:,0]>0; ok=~g_
print('draws',n,'no root',bad,'roots histogram',np.bincount(roots))
print('truth gas vanishes',g_.sum(),' secant m_g1<=0 among those',(o[g_,1]<=0).sum(),'; secant m_g1<=0 with truth surviving',(o[ok,1]<=0).sum())
s=ok&(o[:,1]>0)
print('m_g1>0: secant m_v<0',(o[s,2]<0).sum(),'m_a<0',(o[s,3]<0).sum(),' | linear m_v<0',(o[ok,4]<0).sum(),'m_a<0',(o[ok,5]<0).sum())
q=lambda z:np.array2string(np.quantile(z,[.5,.9,.99,1]),precision=2)
print('|Y1-Ytrue| secant [50,90,99,100%]',q(abs(o[s,7]-o[s,6])),' linear',q(abs(o[s,8]-o[s,6])))
print('|dC-dCtrue| secant',q(abs(o[s,10]-o[s,9])),' linear',q(abs(o[s,11]-o[s,9])))
for lo in range(-3,5,2):
    b=s&(o[:,12]>=10.**lo)&(o[:,12]<10.**(lo+2)); print('kC 1e%d..1e%d'%(lo,lo+2),b.sum(),'secant',q(abs(o[b,10]-o[b,9])),'linear',q(abs(o[b,11]-o[b,9])))
