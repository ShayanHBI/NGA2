"""Vapor carried by the gas flow through the outer boundary of the interfacial cells (faces to pure gas cells), 10-cell step (dump bal_*) against the 25-cell field on the same faces.
Y in units of 0.0272, fluxes in Sh units. python -I conv.py dumpdir coarse fine frame rhoD"""
import sys,glob,os,numpy as np
S="/private/tmp/claude-501/s/483057968911/scratchpad/"; a=sys.argv
sys.argv=["vel",a[2],a[3]]; exec(open(S+"vel.py").read().split("B = [(0, 30)")[0].replace('"TG", "Yv")}','"TG", "Yv", "RHOG")}',1)); sys.argv=a
YS=0.0272; rD=float(a[5]); B=[(0,30),(30,60),(60,90),(90,120),(120,180)]; un=1/(np.pi*D*rD*YS/4)
def show(n,T):
    T=np.array(T); s=T.sum(0)
    print("  %-14s M_out/M_in %.3f M_in %.4g  Y_in %.3f Y_out %.3f | net vapor out (Sh) %.2f, by angle %s | M_in by angle %s | Yout-Yin %s"%(n,s[2]/s[0],s[0],s[1]/s[0]/YS,s[3]/s[2]/YS,(s[3]-s[1])*un," ".join("%.2f"%((t[3]-t[1])*un) for t in T)," ".join("%.3g"%t[0] for t in T)," ".join("%.3f"%((t[3]/t[2]-t[1]/t[0])/YS) for t in T)))
# 10-cell dump: columns as in bal.py; M in kg/m^3 per step
b=np.vstack([np.loadtxt(f) for f in glob.glob(a[1]+"/bal_*.txt") if os.path.getsize(f)>0]); b=b[b[:,0]==b[:,0].max()]
# Three passes per step in the dump: keep the last row of each cell
last={tuple(r[1:4].astype(int)):r for r in b}; b=np.array(list(last.values()))
dx=D/10; dt=5e-8; VF={tuple(r[1:4].astype(int)):r[9] for r in b}; off=[(-1,0,0),(1,0,0),(0,-1,0),(0,1,0),(0,0,-1),(0,0,1)]
G=np.zeros((5,4)); H=np.zeros((5,4)); nf=0
for r in b:
    if not 1e-6<r[9]<1-1e-6: continue
    th=np.degrees(np.arccos(-r[6]/np.linalg.norm(r[6:9]))); q=[n for n,(l,h) in enumerate(B) if l<=th<=h][0]; i=r[1:4].astype(int)
    for f,o in enumerate(off):
        nb=tuple(i+np.array(o))
        if min(nb)<0 or VF.get(nb,1.0)>1e-6: continue
        M=r[27+f]*dx**3/dt; Y=r[39+f]; Ms=(r[27+f]-r[33+f])*dx**3/dt; MsY=r[45+f]*dx**3/dt; nf+=1
        G[q]+=[max(-M,0),max(-M,0)*Y,max(M,0),max(M,0)*Y]; H[q]+=[max(-Ms,0),max(-MsY,0),max(Ms,0),max(MsY,0)]
print(a[1:4],"faces",nf); show("10, with step",G); show("10, solver flux",H)
# 25-cell field on the faces of the 10-cell mesh
c,f=box(a[2],int(a[4])),box(a[3],int(a[4])); df=f["dx"]
def ov(xc,xf): return np.clip(np.minimum(xc[:,None]+dx/2,xf+df/2)-np.maximum(xc[:,None]-dx/2,xf-df/2),0,None)
X=[c["X"],c["y"],c["y"]]; x=[f["X"],f["y"],f["y"]]; I=(c["VF"]>1e-6)&(c["VF"]<1-1e-6); P=c["VF"]<=1e-6; F=np.zeros((5,4)); fl={}
for d,v in enumerate("UVW"):
    mv=lambda q:np.moveaxis(q,d,0); e=[k for k in range(3) if k!=d]; W=[ov(X[k],x[k]) for k in e]; m0=mv(f["G"]*f["RHOG"]*f[v]); y0=mv(f["Yv"]); Ic,Pc=mv(I),mv(P)
    for i in range(len(X[d])-1):
        s=(Ic[i]&Pc[i+1]).astype(float)-(Pc[i]&Ic[i+1]).astype(float)
        if not s.any(): continue
        p=X[d][i]+dx/2; m=np.searchsorted(x[d],p); w=(p-x[d][m-1])/df; M=(1-w)*m0[m-1]+w*m0[m]; Y=(1-w)*y0[m-1]+w*y0[m]
        A=W[0]@M@W[1].T; V=W[0]@(M*Y)@W[1].T
        for j,k in np.argwhere(s!=0):
            r=np.zeros(3); r[d]=p; r[e[0]]=X[e[0]][j]; r[e[1]]=X[e[1]][k]; r[d]-=s[j,k]*dx/2; th=np.degrees(np.arccos(-r[0]/np.linalg.norm(r))); q=[n for n,(l,h) in enumerate(B) if l<=th<=h][0]
            n,g=s[j,k]*A[j,k],s[j,k]*V[j,k]; F[q]+=[max(-n,0),-g if n<0 else 0,max(n,0),g if n>0 else 0]
show("25 cells",F)
