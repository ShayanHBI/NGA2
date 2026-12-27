"""Checks for the modeled convected value on the exact layers (exact ell, theta_inf=1). Usage: python value.py
(a) mean of the profile over a pure cell: slab of width dx at the height of the centre, against the exact cell mean; (b) face value: speed-weighted Leveque mean over the wetted face, against the exact flux-weighted value;
(c) donor form theta_U*<Theta>_f/<Theta>_U with the exact cell mean theta_U, against the exact convected flux; (d) reference state: sum of the errors of the two cells of a face."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.special import gammainc
import oblique as o
from oblique import G_lev
C=o.gamma(4/3)**3 if hasattr(o,"gamma") else __import__("scipy.special",fromlist=["gamma"]).gamma(4/3)**3
Th=lambda x: gammainc(1/3,C*np.maximum(x,0)**3); I=lambda x: x*G_lev(np.maximum(x,1e-9)) # profile and its integral
gx,gw=np.polynomial.legendre.leggauss(10)
def facemeans(G,fl,f):
    q=0;m=0;a=0;b=0
    for x,w in zip(gx,gw):
        P=G.A_[f]+(G.B_[f]-G.A_[f])*(0.5*(1+x)); s=P@G.t; e=np.maximum((P-G.P0)@G.n,0); us,un=fl.vel(s,e); v=(us[:,None]*G.t+un[:,None]*G.n)[np.arange(len(f)),G.d[f]]
        q=q+w*v*fl.theta(s,e); m=m+w*v; lu=lamu(fl,s); p=Th(e/lu); a=a+w*p*Th(e/fl.ell(s)); b=b+w*p
    return q/2,m/2,a/np.maximum(b,1e-30)
def lamu(fl,s): return fl.lam(s)/(1.2326 if fl.name=="S" else 0.332)
def cellmean(G,fl,c,fun):
    # exact mean over the gas of the cell by a fine midpoint rule
    k=(np.arange(40)+.5)/40-.5; X,Y=np.meshgrid(k,k); out=np.zeros(len(c))
    for n,i in enumerate(c):
        P=G.xc[i]+np.stack([X.ravel(),Y.ravel()],-1); e=(P-G.P0)@G.n; m=e>0; out[n]=fun(P[m]@G.t,e[m]).mean() if m.any() else 0
    return out
print("flow r | (a) max |slab-exact|, pure cells | (b) rms, max |value error| faces of interfacial cells | (c) rms, max of donor value error; same with the donor value itself (today, band)")
for flow in ("S","P"):
    for r in (0.66,1.8,5.3):
        ea=[];eb=[];ec=[];ed=[]
        for A in (0,15,30,45,60,75):
            c0=o.offsets(A)[1]; fl,G=o.setup(flow,r,A,c0); E=o.Energy(G,fl); f=E.f[E.fint]; a,b=G.L[f],G.R[f]; lo,hi=(-5,8) if flow=="S" else (4,9)
            q,m,vm=facemeans(G,fl,f); keep=(abs(m)>1e-3*fl.ell(np.array(5.))) & (G.sc[a]>lo)&(G.sc[a]<hi)&(G.sc[b]>lo)&(G.sc[b]<hi); f,a,b,q,m,vm=[z[keep] for z in (f,a,b,q,m,vm)]
            U=np.where(m>0,a,b); u,iv=np.unique(U,return_inverse=True); th=cellmean(G,fl,u,fl.theta); l=fl.ell(G.sc[u]); e=G.ec[u]
            slab=np.where(G.inter[u],G_lev(np.maximum(2*G.dg[u],1e-9)/l),l*(I((e+.5)/l)-I(np.maximum(e-.5,0)/l)))
            ex=cellmean(G,fl,u,lambda s,h: Th(h/fl.ell(s))); pu=~G.inter[u]; ea.append(abs(slab-ex)[pu].max()) if pu.any() else None
            W=abs(m); W=W/W.sum(); val=q/m; dv=vm-val; dc=th[iv]*vm/slab[iv]-val; dd=th[iv]-val
            for z,L in ((dv,eb),(dc,ec),(dd,ed)): L.append((np.sqrt((W*z**2).sum()),abs(z[W>0.2*W.max()]).max()))
        R=lambda L: "%.3f %.3f"%(np.sqrt(np.mean([x[0]**2 for x in L])),max(x[1] for x in L)); print(flow,r,"| %.4f |"%max(ea),R(eb),"|",R(ec),"|",R(ed))
rng=np.random.default_rng(1); e=[]
for _ in range(5):
    D,qi,qj,qf,qr=rng.normal(size=5); e.append((D*(qf-qr)-D*(qf-qi))+(-D*(qf-qr)+D*(qf-qj))-D*(qi-qj))
print("(d) sum of the two cell errors minus D*(q_i-q_j):",max(map(abs,e)))
