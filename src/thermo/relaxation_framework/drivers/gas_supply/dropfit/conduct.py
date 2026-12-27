"""Effect of the fit on the gas conductance Sigma/d_g,eff of the stored drops (same fields, only ell and the profile changed; no feedback on the gas temperature). Usage: python conduct.py
Own fit without the iteration table of dropfit.py for F0 (check): numpy lstsq on the columns of main eqs. (186), (192)."""
import dropfit as d, numpy as np
from scipy.special import gammainc, gamma, erf
from multiprocessing import Pool
C3=gamma(4/3)**3
Ge=lambda x: 1+np.expm1(-x)/x
Gl=lambda x: gammainc(1/3,C3*x**3)-gamma(2/3)*gammainc(2/3,C3*x**3)/(3*C3**(2/3)*x)
def job(k):
    S=d.load(*k); cells,_,_=d.cells_of(S); ud=np.array([S["udrop"],0,0]); out=[]
    for C in cells:
        uf=d.face_vel(S,C); ui=d.cell_vel(S,C["t"]); q=[d.fit(C,v,uf,ui if d.VDEF[v][3]=="cell" else ud,S["R"],S["dx"])[3] for v in ("F0","F3","F4")]
        # Independent F0: 1/ell from a plain least squares
        m=(C["eta"]<=2.5*S["dx"])&C["in4"]; F=C["F"][m]; e=C["e"][m]; xf=(F+0.5+S["wlo"])*S["dx"]+S["xlo"]; xf[np.arange(len(e)),e]-=0.5*S["dx"]
        R=2/C["kappa"]; c=C["xI"]-R*C["n"]; r=xf-c; rho=np.linalg.norm(r,axis=1); nf=r/rho[:,None]; eta=rho-R; cp=nf@C["n"]; ph=np.arccos(np.clip(cp,-1,1)); sp=np.sin(ph)
        t1=np.linalg.svd(C["n"][None])[2][1]; t2=np.cross(C["n"],t1); dd=(nf-cp[:,None]*C["n"])/np.maximum(sp,1e-12)[:,None]; s=R*ph[:,None]*dd
        def rot(t): b=dd@t; return t-b[:,None]*dd+b[:,None]*(cp[:,None]*dd-sp[:,None]*C["n"])
        T1,T2=rot(t1),rot(t2); w=2*S["dx"]; g=erf(eta/w)/(1+eta/R); un=-(eta*erf(eta/w)+w/np.sqrt(np.pi)*np.expm1(-eta**2/w**2))/(1+eta/R)**2
        i=np.arange(len(e)); a1,a2,nn=T1[i,e],T2[i,e],nf[i,e]; s1,s2=s@t1,s@t2; h=S["dx"]
        A=np.stack([a1*g,a2*g,(s1*a1*g+un*nn)/h,(s2*a1+s1*a2)*g/h,(s2*a2*g+un*nn)/h],1); y=np.linalg.lstsq(A,uf[m]-ui[e],rcond=None)[0]
        q.append(d.inv_ell(max(0,(y[2]+y[4])/h),np.hypot(y[0],y[1]),C["nu"],C["Pr"],C["L"])); out.append([C["Sig"],C["dg"],C["theta"],*q])
    return k,np.array(out)
if __name__=="__main__":
    ks=[(c,i) for c in ("Re100_cpd10_res_cfm","Re100_cpd25_res_cfm","Re1000_cpd10_mod_cfm","Re1000_cpd25_mod_cfm","Re10000_cpd10_mod_cfm") for i in range(5)]
    with Pool(8) as p: R=p.map(job,ks,chunksize=1)
    print("max |1/ell own F0 / dropfit F0 - 1| = %.1e"%max(abs(q[:,6]/q[:,3]-1).max() for _,q in R))
    print("Sigma-weighted gas conductance relative to today (F0, exponential), %; whole drop | front half (theta<90). columns: F0 Lev | F3 exp, Lev | F4 exp, Lev")
    for c in dict.fromkeys(k[0] for k in ks):
        r=[]
        for half in (181,90):
            z=np.zeros(6)
            for k,q in R:
                if k[0]!=c: continue
                q=q[q[:,2]<half]; f=lambda i,G: (q[:,0]*q[:,i]/G(np.maximum(2*q[:,1]*q[:,i],1e-9))).sum(); z+=[f(3,Ge),f(3,Gl),f(4,Ge),f(4,Gl),f(5,Ge),f(5,Gl)]
            r.append(" ".join("%6.1f"%(100*(v/z[0]-1)) for v in z[1:]))
        print(f"  {c:24s}"," | ".join(r))
