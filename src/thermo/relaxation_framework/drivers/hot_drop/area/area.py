# Polygon area of the interface against the smooth closed surface fitted to the same polygons
import sys,re,base64,glob,os
import numpy as np
from numpy.polynomial import legendre as L
from math import factorial
def arr(txt,name=None,tag=None):
    pass
def read(f):
    s=open(f,'rb').read().decode('latin1')
    def dec(b,t):
        b=''.join(b.split())
        if not b: return np.zeros(0,t)
        if '=' in b[:8]:
            n=np.frombuffer(base64.b64decode(b[:8]),'<u4')[0];return np.frombuffer(base64.b64decode(b[8:])[:n],t)
        raw=base64.b64decode(b);n=np.frombuffer(raw[:4],'<u4')[0];return np.frombuffer(raw[4:4+n],t)
    ty=lambda a:{'Int32':'<i4','Int64':'<i8','UInt8':'u1'}[re.search(r'type="(\w+)"',a).group(1)]
    PP=[];CC=[];OO=[];np0=0;nc0=0
    for q in re.findall(r'<Piece.*?</Piece>',s,re.S):
        pts=re.search(r'<Points>.*?<DataArray[^>]*>(.*?)</DataArray>',q,re.S).group(1)
        P=dec(pts,'<f8').reshape(-1,3)
        if len(P)==0: continue
        pol=re.search(r'<Polys>(.*?)</Polys>',q,re.S).group(1)
        ds={re.search(r'Name="(\w+)"',a).group(1):(a,b) for a,b in re.findall(r'<DataArray([^>]*)>(.*?)</DataArray>',pol,re.S)}
        c=dec(ds['connectivity'][1],ty(ds['connectivity'][0]));o=dec(ds['offsets'][1],ty(ds['offsets'][0]))
        PP.append(P);CC.append(c+np0);OO.append(o+nc0);np0+=len(P);nc0+=len(c)
    return np.vstack(PP),np.concatenate(CC),np.concatenate(OO)
def polys(P,c,o):
    A=[];C=[];N=[];st=0
    for e in o:
        p=P[c[st:e]];st=e
        if len(p)<3: continue
        a=np.zeros(3);cc=np.zeros(3);T=0
        for i in range(1,len(p)-1):
            v=0.5*np.cross(p[i]-p[0],p[i+1]-p[0]);a=a+v;t=np.linalg.norm(v);cc+=t*(p[0]+p[i]+p[i+1])/3;T+=t
        if T<=0: continue
        A.append(np.linalg.norm(a));C.append(cc/T);N.append(a/np.linalg.norm(a))
    return np.array(A),np.array(C),np.array(N)
ls=1
def basis(mu,ph,lm,ms):
    from scipy.special import lpmv
    return np.array([lpmv(m,l,mu)/np.sqrt(factorial(l+m)/factorial(l-m)) *np.cos(m*ph) for l in range(0,lm+1,ls) for m in range(0,l+1,ms)]).T
def analyse(f,lm=6):
    P,c,o=read(f);A,C,N=polys(P,c,o)
    span=P.max(0)-P.min(0); 
    quarter=P[:,1].min()>-1e-9 and P[:,2].min()>-1e-9
    octant=quarter and P[:,0].min()>-1e-9
    global ls; ls=2 if octant else 1
    fs=8 if octant else (4 if quarter else 1)
    x0=np.array([0.5*(P[:,0].max()+P[:,0].min()),0,0]) if quarter else 0.5*(P.max(0)+P.min(0))
    # axis = x
    if octant: x0=np.zeros(3)
    d=C-x0;r=np.linalg.norm(d,axis=1);mu=d[:,0]/r;ph=np.arctan2(d[:,2],d[:,1])
    B=basis(mu,ph,lm,2);w=np.sqrt(A)
    k,*_=np.linalg.lstsq(B*w[:,None],r*w,rcond=None)
    rms=np.sqrt(np.sum(A*(r-B@k)**2)/A.sum())
    # smooth area and volume by quadrature
    gx,gw=np.polynomial.legendre.leggauss(60);ph1=(np.arange(64)+0.5)*2*np.pi/64
    M,Ph=np.meshgrid(gx,ph1,indexing='ij');W=np.repeat(gw[:,None],64,1)*2*np.pi/64
    R=lambda m,p:(basis(m.ravel(),p.ravel(),lm,2)@k).reshape(m.shape)
    h=1e-5;r0=R(M,Ph);th=np.arccos(M);rt=(R(np.cos(th+h),Ph)-R(np.cos(th-h),Ph))/(2*h);rp=(R(M,Ph+h)-R(M,Ph-h))/(2*h)
    S=np.sum(W*r0*np.sqrt(r0**2+rt**2+(rp/np.sin(th))**2));V=np.sum(W*r0**3/3)
    Ap=fs*A.sum();As=np.pi*(6*V/np.pi)**(2/3)
    return Ap,S,As,V,rms,len(A),(np.abs(np.sum(N*d/r[:,None],1))*A).sum()/A.sum(),span
if __name__=='__main__':
    for d in sys.argv[1:]:
        fl=sorted(glob.glob(d+'/plic_*.vtp'))
        print(os.path.basename(d.rstrip('/')))
        print('  octant' if False else '  snap  A_poly/A_smooth  A_smooth/A_sphere  2R(V)  rms/D  npoly')
        sel=fl if len(fl)<12 else [fl[i] for i in np.unique(np.linspace(0,len(fl)-1,9).astype(int))]
        for f in sel:
            Ap,S,As,V,rms,n,cs,sp=analyse(f);D=(6*V/np.pi)**(1/3)
            print('  %s  %.4f  %.4f  %.5e  %.5f  %d'%(f[-10:-4],Ap/S,S/As,D,rms/D,n))
