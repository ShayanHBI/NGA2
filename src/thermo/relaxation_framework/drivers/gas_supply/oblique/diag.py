"""Attribution of the oblique-mesh error (lead's check of oblique.py). Exact velocity: convected theta_f exact (velocity-weighted mean over the wetted face) against WENO and donor;
own dense assembly, independent of Energy.solve. Also theta of the first pure layer for slow b=0 with and without C-exact. Usage: python diag.py"""
import numpy as np, sys
import oblique as o
gx, gw = np.polynomial.legendre.leggauss(12)
def thf_exact(G, fl, f):
    n=0; d=0
    for x,w in zip(gx,gw):
        P=G.A_[f]+(G.B_[f]-G.A_[f])*(0.5*(1+x)); s=P@G.t; e=np.maximum((P-G.P0)@G.n,0); us,un=fl.vel(s,e); v=(us[:,None]*G.t+un[:,None]*G.n)[np.arange(len(f)),G.d[f]]
        n=n+w*v*fl.theta(s,e); d=d+w*v
    return n*0.5*G.w[f]   # convected flux itself
def solve_exactconv(G, fl, E, deff):
    n=E.n; M=np.zeros((n,n)); r=np.zeros(n); q=thf_exact(G,fl,E.f); ix=E.idx
    for k in range(len(E.f)):
        i,j=ix[E.a[k]],ix[E.b[k]]; c=E.Gc[k]
        for p,m,mm,sg in ((i,j,E.b[k],1),(j,i,E.a[k],-1)):
            if p>=n: continue
            M[p,p]+=c; r[p]-=sg*q[k]
            if m<n: M[p,m]-=c
            else: r[p]+=c*E.thex[mm]
    ci=E.icell; M[ix[ci],ix[ci]]+=fl.D*G.AI[ci]/deff[ci]; th=E.thex.copy(); th[E.cells]=np.linalg.solve(M,r); return th
res={}
for flow in ("S","P"):
    for r in (0.66,1.8,5.3):
        for A in (0,15,30,45,60,75):
            for c in o.offsets(A):
                fl,G=o.setup(flow,r,A,c); E=o.Energy(G,fl); de=o.deffs(G,fl)["Leveque"]; phiex=G.fluxes(fl); Z=np.zeros(G.nf); vex=o.face_vel(G,phiex,1.0); phi=vex*G.w
                T={"exact conv":solve_exactconv(G,fl,E,de),"weno":E.solve(G,fl,phi,Z,de,False)[0],"donor":E.solve(G,fl,phi,Z,de,True)[0]}
                for wn,lo,hi in o.WIN[flow]:
                    for k,th in T.items(): res.setdefault((wn,r,k),{}).setdefault(A,[]).append(100*E.plane(G,fl,th,de,lo,hi))
print("exact velocity, Leveque, flux error % for A=0,15,30,45,60,75")
for (wn,r,k),v in sorted(res.items()): print(f"{wn:8s} r={r:<5} {k:11s}"," ".join("%7.1f"%np.mean(v[A]) for A in v))
print("theta(numerical)/theta(exact), mean over the first pure layer, S-front window: slow b=0, C-exact, exact velocity")
for r in (0.66,1.8,5.3):
    for A in (0,30,45):
        R=[]
        for c in o.offsets(A):
            fl,G=o.setup("S",r,A,c); E=o.Energy(G,fl); ns=o.NS(G,fl); sf=o.supply_faces(G); de=o.deffs(G,fl)["Leveque"]; phiex=G.fluxes(fl); vex=o.face_vel(G,phiex,1.0); Z=np.zeros(G.nf)
            vel,ok,it=ns.solve(G,o.face_vel(G,phiex,0.0),vex,order=3)
            if not ok: vel,_,_=ns.solve(G,o.face_vel(G,phiex,0.0),vex,order=1)
            S=o.supply(G,fl,"C-exact",vel,phiex,vel*G.w,None,sf); f,cc,sg=sf; pj=np.unique(np.where(sg>0,G.R[f],G.L[f])); pj=pj[abs(G.sc[pj])<2.5]; ci=E.icell[abs(G.mid[E.icell]@G.t)<2.5]
            R.append([x for ph,s in ((vel*G.w,Z),(vel*G.w,S),(vex*G.w,Z)) for th in [E.solve(G,fl,ph,s,de,False)[0]] for x in (th[pj].mean()/E.thex[pj].mean(), (th[ci]*G.V[ci]).sum()/(E.thex[ci]*G.V[ci]).sum())])
        print(f"r={r} A={A}: layer1, interfacial:", np.mean(R,0).round(2))
