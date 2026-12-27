"""Diffusion through the faces between an interfacial cell and a gas cell of the 10-cell mesh, from the 25-cell field filtered to it.
two-point = (difference of the gas means)/(distance of the gas barycentres along the axis), as in the heat step; second number with dx; true = gradient of the 25-cell field averaged over the face (two estimates of the fine gradient: gas-only fine cells).
python -I facediff.py coarse fine frame"""
import sys, numpy as np
S="/private/tmp/claude-501/s/483057968911/scratchpad/"
a=sys.argv; sys.argv=["vel",a[1],a[2]]; exec(open(S+"vel.py").read().split("B = [(0, 30)")[0]); sys.argv=a
c,f=box(a[1],int(a[3])),box(a[2],int(a[3])); o=filt(f,c); dx,df=c["dx"],f["dx"]
def ov(xc,xf): return np.clip(np.minimum(xc[:,None]+dx/2,xf+df/2)-np.maximum(xc[:,None]-dx/2,xf-df/2),0,None)
X=[c["X"],c["y"],c["y"]]; x=[f["X"],f["y"],f["y"]]; I=(c["VF"]>1e-6)&(c["VF"]<1-1e-6); P=c["VF"]<=1e-6
B=[(0,30),(30,60),(60,90),(90,120),(120,180)]; R={q:np.zeros((5,5)) for q in ("Yv","TG")}; lost=0; n=0
pure=f["VF"]<=1e-6
# Gas barycentres of the coarse cells from the 25-cell run (fine cells as points at their centres)
V3=[ov(X[k],x[k]) for k in range(3)]; Vg=np.einsum("il,jm,kn,lmn->ijk",*V3,f["G"],optimize=True); BC=[]
for d in range(3):
    # first moment of each overlap length, exact within a fine cell
    lo=np.maximum(X[d][:,None]-dx/2,x[d]-df/2); hi=np.minimum(X[d][:,None]+dx/2,x[d]+df/2); mm=np.where(hi>lo,(hi**2-lo**2)/2,0.0); Q=list(V3); Q[d]=mm; BC.append(np.einsum("il,jm,kn,lmn->ijk",*Q,f["G"],optimize=True)/np.maximum(Vg,1e-30))
DD=[]
for d in range(3):
    mv=lambda q:np.moveaxis(q,d,0); e=[k for k in range(3) if k!=d]; W=[ov(X[k],x[k]) for k in e]
    Ic,Pc=mv(I),mv(P); bc=mv(BC[d]); xf=x[d][:-1]+df/2; both=mv(pure)[1:]&mv(pure)[:-1]
    g={q:(mv(f[q])[1:]-mv(f[q])[:-1])/df for q in R}; C={q:mv(o[q]) for q in R}; CC={q:mv(c[q]) for q in R}
    for i in range(len(X[d])-1):
        s=(Ic[i]&Pc[i+1]).astype(float)-(Pc[i]&Ic[i+1]).astype(float)   # +1: gas on the high side
        if not s.any(): continue
        p=X[d][i]+dx/2; m=np.searchsorted(xf,p)
        if m<1 or m>=len(xf): continue
        w=(p-xf[m-1])/df; M=(1-w)*both[m-1]+w*both[m]; A=W[0]@M@W[1].T
        for j,k in np.argwhere(s!=0):
            r=np.zeros(3); r[d]=p; r[e[0]]=X[e[0]][j]; r[e[1]]=X[e[1]][k]; th=np.degrees(np.arccos(-r[0]/np.linalg.norm(r))); b=[q for q,(l,h) in enumerate(B) if l<=th<=h][0]; n+=1
            if A[j,k]<0.5*dx*dx: lost+=1; continue
            for q in R:
                G=(1-w)*g[q][m-1]*both[m-1]+w*g[q][m]*both[m]; t=(W[0][j]@G@W[1][k])/A[j,k]
                dd=abs(bc[i+1,j,k]-bc[i,j,k])/dx; R[q][b]+=[s[j,k]*t*dx,s[j,k]*(C[q][i+1,j,k]-C[q][i,j,k])/dd,s[j,k]*(C[q][i+1,j,k]-C[q][i,j,k]),dd,0]; R[q][b,4]+=s[j,k]*(CC[q][i+1,j,k]-CC[q][i,j,k])/dd; DD.append(dd)
print(a[1:],"faces",n,"left out (less than half pure gas at 25 cells)",lost)
for q in R: print("  ",q,"two-point/true by angle"," ".join("%.2f"%(v[1]/v[0]) for v in R[q]),"| all %.3f, with dx %.3f"%(R[q][:,1].sum()/R[q][:,0].sum(),R[q][:,2].sum()/R[q][:,0].sum()),"| share of true flux"," ".join("%.2f"%z for z in R[q][:,0]/R[q][:,0].sum()))

print("   barycentre distance/dx mean %.3f min %.3f"%(np.mean(DD),min(DD)))

# Diffusive vapor flux in units of Sh (quarter drop, Ys=0.0272): 25-cell field, and what the 10-cell run itself carries
q="Yv"; u=-dx/(np.pi*D*0.0272/4)   # sum(dY/dn*dx*A)/(pi D^2/4*Ys/D), A=dx^2, dY/dn*dx stored
print("   diffusion in Sh units: 25-cell %.2f, 10-cell run %.2f, by angle"%(R[q][:,0].sum()*u,R[q][:,4].sum()*u)," ".join("%.2f/%.2f"%(v[4]*u,v[0]*u) for v in R[q]))
