"""Face value from the cell and the gas outside the layer (two values fix the thickness). Plane value 0. Lengths in dx."""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+"/../modflux",H+"/../excess"]
import modflux as m, numpy as np
Ith,Th=m.Ith,m.Th
XM=60.; NX=np.concatenate([[0.],np.geomspace(1e-3,XM,400)])   # 1/ell
class Bounded:
    def __init__(B,G,E,F,lu,h=(2.5,3.5),slab=False):
        B.G,B.E,B.F=G,E,F; f=E.f; B.c=np.unique(np.concatenate([E.a,E.b])); n=np.abs(G.n); big,sm=max(n),min(n)
        def pure(ec,x):                       # mean of Theta over the square: exact in one direction, 3 Gauss points in the other
            if slab: gp,gw,b=np.zeros(1),np.ones(1),1.
            else: gp,gw=np.polynomial.legendre.leggauss(3); gp=gp*sm/2; gw=gw/2; b=big
            r=0.
            for p,w in zip(gp,gw):
                hi=np.maximum(ec+p+b/2,0); lo=np.maximum(ec+p-b/2,0); r=r+w*((Ith(hi*x)-Ith(lo*x))/(x*b) if x>0 else (hi**2-lo**2)/(2*b))
            return r
        def inter(dg,x): return m.G_lev(2*np.maximum(dg,1e-12)*x) if x>0 else np.maximum(dg,1e-12)
        gas=np.where(G.gas&~G.inter)[0]; s=np.where(G.inter,G.sI,G.sc); smp=gas[(G.ec[gas]>=h[0])&(G.ec[gas]<=h[1])]
        B.c=B.c[(G.ec[B.c]<h[0])|G.inter[B.c]]; W=np.maximum(0,1-abs(s[B.c][:,None]-G.sc[smp][None])/2.5); ok=W.sum(1)>0; B.c=B.c[ok]; W=W[ok]; B.W=W/W.sum(1)[:,None]; B.smp=smp
        P=np.array([pure(G.ec[smp],x) for x in NX]); B.Ts=P@B.W.T            # (x, cell)
        i=G.inter[B.c]; B.Tc=np.array([np.where(i,inter(G.dg[B.c],x),pure(G.ec[B.c],x)) for x in NX])
        B.rho=B.Tc/B.Ts; B.rho=np.maximum.accumulate(B.rho,axis=0); B.pos=np.full(G.nc,-1); B.pos[B.c]=np.arange(len(B.c)); B.lu=lu; B.dTs=None
    def ratio(B,th,U,ths=None):
        """r_f = y_f/y_U for the faces of E with upwind cell U; hat = (y_s-y_f)/(y_s-y_U)"""
        F=B.F; k=B.pos[U]; r=np.ones(len(U)); hat=np.ones(len(U)); ys=np.full(len(B.c),np.nan); ys=B.W@(th if ths is None else ths)[B.smp]; y=th[B.c]
        q=np.where(ys*y>0,np.abs(y)/np.maximum(np.abs(ys),1e-300),2.); lay=(q<1); x=np.zeros(len(B.c)); Ts=np.ones(len(B.c)); Tc=np.ones(len(B.c))
        for j in np.where(lay)[0]:
            if q[j]>B.rho[0,j]: x[j]=np.interp(q[j],B.rho[:,j],NX)
            Ts[j]=np.interp(x[j],NX,B.Ts[:,j]); Tc[j]=np.interp(x[j],NX,B.Tc[:,j])
        w=(k>=0)&lay[k]; kk=k[w]; e=F.e[w]; X=x[kk][:,None]; p=Th(e/B.lu[U[w]][:,None]); t=np.where(X>0,Th(e*X),e); den=(p*F.gw).sum(1)
        tf=np.where(den>0,(p*t*F.gw).sum(1)/np.where(den>0,den,1),0.); r[w]=tf/Tc[kk]
        hat[w]=(1/q[kk]-r[w])/(1/q[kk]-1); return r,hat
def end_rule(E,G,phi,S,U,r,hat,cfl):
    """cells that would need the end value at the Courant number cfl (largest face speed 1.. as in low_gas.tex): r=1 on their outflow faces"""
    ph=np.abs(phi[E.f]); um=(ph/np.maximum(G.w[E.f],1e-3))[S&(G.w[E.f]>.2)].max(); dt=cfl/um; need=np.bincount(U,ph*np.where(S,np.maximum(np.maximum(1,r),hat),1.),minlength=G.nc)*dt
    return need>G.V
def solve(E,G,fl,phi,de,S,B,cov0,tol=1e-6,nit=60,cfl=None):
    """steady solution by Newton on the face values: y_f = g(y_0)+g'(y_U-y_0), slope by a difference; start: fixed ratio"""
    ph=phi[E.f]; U=np.where(ph>0,E.a,E.b); th,ok=m.solve(E,G,fl,phi,de,S,cov0,np.zeros(len(U)))[:2]; w=1.; old=9e9; best=None
    for it in range(nit):
        r,hat=B.ratio(th,U); low=end_rule(E,G,phi,S,U,r,hat,cfl)[U] if cfl and it<8 else (low if cfl else np.zeros(len(U),bool)); r=np.where(low,1.,r); g=r*th[U]; d=1e-5; t2=th.copy(); t2[B.c]-=d; g2=B.ratio(t2,U,th)[0]*t2[U]; sl=np.maximum((g-g2)/d,0.)
        sl=np.where((B.pos[U]>=0)&~low,sl,1.); tn,ok=m.solve(E,G,fl,phi,de,S,np.where(S,sl,0.),np.where(S,ph*(g-sl*th[U]),0.))[:2]
        r1=np.where(low,1.,B.ratio(tn,U)[0]); e=np.abs(np.where(S,r1*tn[U]-(g+sl*(tn[U]-th[U])),0.)).max()
        if e<tol: th=tn; break
        w=max(0.5*w,0.1) if e>0.7*old else min(1.,1.5*w); old=e; th=th+w*(tn-th)
    return th,ok,e,it,(hat,np.unique(U[low&S]).size)
