"""Outer-flow fit of NGA2 (heat_rate_tools.lr_fit, 3D) and variants on stored drop checkpoints and on a synthetic flow.
Usage: python dropfit.py            (reads once into cache/, writes results.txt, results.csv, checks.txt)"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[k]="1"
import sys, re, glob, base64, pickle, time, csv
import xml.etree.ElementTree as ET
import numpy as np
from scipy.special import erf, gammainc, gamma as Gam
from multiprocessing import Pool

HERE=os.path.dirname(os.path.abspath(__file__))
EX=os.path.expanduser("~/Repositories/NGA2/examples/gas_over_liq_drop")
CACHE=HERE+"/cache"
D=1.0e-3
# Gas: free-stream air, vapor cp
rhoG1=101325.0/((1.4-1.0)*717.50*373.15)
UINF=0.15*np.sqrt(1.4*101325.0/rhoG1)
CPA=1.4*717.50; CPV=1.47*955.0; PR0=0.7
VFLO=1.0e-12
TIMES=[1.5e-4,2.0e-4,2.5e-4,3.0e-4,3.5e-4]
# name: (Re, cells per diameter, finest level, domain length in D)
CASES={"Re100_cpd10_res_cfm":(100,10,3,12.8),"Re100_cpd25_res_cfm":(100,25,4,10.24),"Re1000_cpd10_mod_cfm":(1000,10,3,12.8),
       "Re1000_cpd10_res_cfm":(1000,10,3,12.8),"Re1000_cpd25_mod_cfm":(1000,25,4,10.24),"Re10000_cpd10_mod_cfm":(10000,10,3,12.8),
       "Re10000_cpd10_res_cfm":(10000,10,3,12.8)}
BINS=[(0,30),(30,60),(60,90),(90,120),(120,180.001)]
BNAME=["0-30","30-60","60-90","90-120","120-180"]
VARS=["F0","F1","F2","F3","F4","F5"]
# variant: (profile, decay, window, frame)
VDEF={"F0":("erf","h1","A","cell"),"F1":("erf","h1","A","liq"),"F2":("lam","h1","A","liq"),"F3":("lam","h1","B","liq"),"F4":("lam","h4","B","liq"),"F5":("erf","h4","A","cell")}

# ---------------------------------------------------------------- reader
def read_mf(path):
    """Valid-box data of an AMReX MultiFab: list of (lo,hi,array[nx,ny,nz,ncomp]) restricted to the valid box"""
    with open(path+"_H") as f: L=f.read().split("\n")
    ncomp=int(L[2]); ng=L[3].strip()
    ng=int(ng) if "(" not in ng else int(ng.strip("()").split(",")[0])
    n=int(L[4].strip("( ").split()[0])
    pat=re.compile(r"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \((\d),(\d),(\d)\)\)")
    boxes=[]
    for s in L[5:5+n]:
        v=[int(x) for x in pat.search(s).groups()]; boxes.append((np.array(v[:3]),np.array(v[3:6])))
    fod=[s.split() for s in L if s.startswith("FabOnDisk:")]
    # raw data without per-FAB headers (header version 2): box grown by the ghosts, Fortran-order doubles
    assert int(L[0])==2 and any("(8, (8 7 6 5 4 3 2 1))" in s for s in L)
    out=[]; end={}
    for (lo,hi),f in zip(boxes,fod):
        sh=tuple(hi-lo+1+2*ng)+(ncomp,); size=8*int(np.prod(sh)); off=int(f[2])
        with open(os.path.join(os.path.dirname(path),f[1]),"rb") as g:
            g.seek(off); a=np.frombuffer(g.read(size),dtype="<f8").reshape(sh,order="F")
        end[f[1]]=max(end.get(f[1],0),off+size)
        s=tuple(slice(ng,ng+h-l+1) for l,h in zip(lo,hi))
        out.append((lo,hi,np.array(a[s])))
    for k,v in end.items(): assert os.path.getsize(os.path.join(os.path.dirname(path),k))==v, (path,k,v)
    return out

def ckpt_dir(case,t):
    d=glob.glob(f"{EX}/restart/{case}/*")
    best=min(d,key=lambda p:abs(float(os.path.basename(p))-t))
    assert abs(float(os.path.basename(best))-t)<2e-7, (case,t,best)
    return best

def load(case,it):
    """Dense arrays of the finest level in a window round the interface, with mirrored layers at y<0 and z<0; cached"""
    fn=f"{CACHE}/{case}_{it}.pkl"
    if os.path.exists(fn):
        with open(fn,"rb") as f: return pickle.load(f)
    Re,cpd,lev,Ld=CASES[case]; dx=D/cpd; xlo=np.array([-0.25*Ld*D,0.0,0.0])
    path=ckpt_dir(case,TIMES[it])+f"/Level_{lev}/"
    raw={k:read_mf(path+k) for k in ("VF","PLIC","CL","CG","U","V","W","Q")}
    # window: liquid-containing cells +- 14
    imin=np.array([10**9]*3); imax=-imin
    for lo,hi,a in raw["VF"]:
        w=np.argwhere(a[...,0]>=VFLO)
        if len(w): imin=np.minimum(imin,w.min(0)+lo); imax=np.maximum(imax,w.max(0)+lo)
    M=14
    wlo=np.array([imin[0]-M,-M,-M]); whi=imax+M
    sh=tuple(whi-wlo+1)
    def fill(name,ncomp,init,nodal):
        s=tuple(sh[d]+(1 if d==nodal else 0) for d in range(3))
        out=np.full(s+(ncomp,),init)
        for lo,hi,a in raw[name]:
            l=np.maximum(lo,wlo); h=np.minimum(hi,whi+np.array([1 if d==nodal else 0 for d in range(3)]))
            if np.any(h<l): continue
            out[tuple(slice(l[d]-wlo[d],h[d]-wlo[d]+1) for d in range(3))]=a[tuple(slice(l[d]-lo[d],h[d]-lo[d]+1) for d in range(3))]
        return out
    A={"VF":fill("VF",1,1.0,-1)[...,0],"U":fill("U",1,0.0,0)[...,0],"V":fill("V",1,0.0,1)[...,0],"W":fill("W",1,0.0,2)[...,0],
       "PLIC":fill("PLIC",4,1.0e10,-1),"CL":fill("CL",3,0.0,-1),"CG":fill("CG",3,0.0,-1),"Q":fill("Q",5,0.0,-1)}
    # mirror layers (cell directions: -j-1 <- j ; nodal direction: -j <- j with sign change)
    for d,name in ((1,"V"),(2,"W")):
        o=-wlo[d]
        for key in ("VF","U","V","W"):
            a=np.moveaxis(A[key],d,0)
            for g in range(1,M+1):
                if key==name:
                    if o+g<a.shape[0]: a[o-g]=-a[o+g]
                else:
                    a[o-g]=a[o+g-1]
    # global liquid sums of the finest level (valid cells of the quarter)
    vol=0.0; m=0.0; mx=0.0; mu=0.0; my2=0.0; mz2=0.0; mxx=0.0
    cg_err=0.0
    U,V,W=A["U"],A["V"],A["W"]
    o=tuple(slice(-wlo[d],None) for d in range(3))
    vf=A["VF"].copy()
    have=np.zeros(sh,bool)
    for lo,hi,a in raw["VF"]:
        l=np.maximum(lo,wlo); h=np.minimum(hi,whi)
        if np.all(h>=l): have[tuple(slice(l[d]-wlo[d],h[d]-wlo[d]+1) for d in range(3))]=True
    for d in range(3):
        idx=[slice(None)]*3; idx[d]=slice(0,-wlo[d]); have[tuple(idx)]=False if d>0 else have[tuple(idx)]
    ind=np.argwhere(have&(vf>=VFLO)); t=tuple(ind.T)
    xc=xlo+(ind+wlo+0.5)*dx
    Q1=A["Q"][t+(0,)]; cl=A["CL"][t]
    cl=np.where((vf[t]<1.0-VFLO)[:,None],cl,xc)
    uc=0.5*(U[t]+U[ind[:,0]+1,ind[:,1],ind[:,2]])
    vol=4.0*vf[t].sum()*dx**3
    xcm=(Q1*cl[:,0]).sum()/Q1.sum()
    udrop=(Q1*uc).sum()/Q1.sum()
    xx=(Q1*((cl[:,0]-xcm)**2+dx**2/12*(vf[t]>=1-VFLO))).sum()/Q1.sum()
    yy=(Q1*(cl[:,1]**2+dx**2/12*(vf[t]>=1-VFLO))).sum()/Q1.sum()
    zz=(Q1*(cl[:,2]**2+dx**2/12*(vf[t]>=1-VFLO))).sum()/Q1.sum()
    R=(3.0*vol/(4.0*np.pi))**(1.0/3.0)
    # CG check on pure gas cells
    pg=np.argwhere(have&(vf<VFLO))
    cgd=A["CG"][tuple(pg.T)]-(xlo+(pg+wlo+0.5)*dx)
    cg_err=np.abs(cgd).max()/dx
    S={"case":case,"it":it,"Re":Re,"cpd":cpd,"dx":dx,"xlo":xlo,"wlo":wlo,"A":A,"have":have,"R":R,"c":np.array([xcm,0.0,0.0]),
       "udrop":udrop,"Urel":UINF-udrop,"aspect":np.sqrt(0.5*(yy+zz)/xx),"vol_ratio":vol/(np.pi*D**3/6.0),"cg_err":cg_err,"t":float(os.path.basename(ckpt_dir(case,TIMES[it]))),
       "mug":rhoG1*UINF*D/Re}
    os.makedirs(CACHE,exist_ok=True)
    with open(fn,"wb") as f: pickle.dump(S,f,protocol=4)
    return S

# ---------------------------------------------------------------- geometry
EDGES=[(a,b) for a in range(8) for b in range(a+1,8) if bin(a^b).count("1")==1]
CORN=np.array([[(i>>0)&1,(i>>1)&1,(i>>2)&1] for i in range(8)],float)
def plane_area(n,d,lo,dx):
    """Area of the plane n.x=d inside the cube [lo,lo+dx]"""
    P=lo+CORN*dx; f=P@n-d; pts=[]
    for a,b in EDGES:
        if (f[a]<=0)!=(f[b]<=0):
            s=f[a]/(f[a]-f[b]); pts.append(P[a]+s*(P[b]-P[a]))
    if len(pts)<3: return 0.0
    pts=np.array(pts); c=pts.mean(0); nn=n/np.linalg.norm(n)
    h=np.zeros(3); h[np.argmin(abs(nn))]=1.0
    e1=h-(h@nn)*nn; e1/=np.linalg.norm(e1); e2=np.cross(nn,e1)
    u=(pts-c)@e1; v=(pts-c)@e2; o=np.argsort(np.arctan2(v,u)); u=u[o]; v=v[o]
    return 0.5*abs(np.dot(u,np.roll(v,-1))-np.dot(v,np.roll(u,-1)))

def cells_of(S,kappa_override=None):
    """Interfacial cells with their plane geometry and the sample sets (superset: stencil 7, 0<eta<=3.5dx, |s|<=2.5dx)"""
    A=S["A"]; dx=S["dx"]; xlo=S["xlo"]; wlo=S["wlo"]; R=S["R"]
    VF=A["VF"]; pure=VF<VFLO
    sh=VF.shape
    face_pure=[]
    for d in range(3):
        s=list(sh); s[d]+=1
        fp=np.zeros(s,bool)
        a=[slice(None)]*3; b=[slice(None)]*3; c=[slice(None)]*3
        a[d]=slice(1,sh[d]); b[d]=slice(0,sh[d]-1); c[d]=slice(1,sh[d])
        fp[tuple(a)]=pure[tuple(c)]&pure[tuple(b)]
        face_pure.append(fp)
    off=-wlo
    valid=np.zeros(sh,bool); valid[off[0]*0:,off[1]:,off[2]:]=True
    cand=np.argwhere(valid&S["have"]&(np.abs(A["PLIC"][...,3])<1.0e9))
    out=[]; skip_area=0; skip_gas=0
    for ic0 in cand:
        t=tuple(ic0); ic=ic0+wlo
        xc=xlo+(ic+0.5)*dx
        P=A["PLIC"][t]; nraw=P[:3]; nn2=nraw@nraw
        n=nraw/np.sqrt(nn2)
        n=np.copysign(1.0,n@(A["CG"][t]-A["CL"][t]))*n
        xI=xc-(nraw@xc-P[3])/nn2*nraw
        Sig=plane_area(nraw,P[3],xlo+ic*dx,dx)/dx**3
        if Sig<=0.0: skip_area+=1; continue
        q2=A["Q"][t+(1,)]
        if q2<=0.0 or VF[t]>=1.0: skip_gas+=1; continue
        rho=q2/(1.0-VF[t]); Yv=min(max(A["Q"][t+(4,)]/q2,0.0),1.0)
        cpg=CPA+(CPV-CPA)*Yv
        nu=S["mug"]/rho; Pr=PR0*cpg/CPA
        kappa=2.0/R if kappa_override is None else kappa_override.get(tuple(ic),2.0/R)
        dg=abs(n@(A["CG"][t]-xI))
        rv=xI-S["c"]; cth=-rv[0]/np.linalg.norm(rv); theta=np.degrees(np.arccos(np.clip(cth,-1,1)))
        C={"ic":ic,"t":t,"xc":xc,"n":n,"xI":xI,"Sig":Sig,"nu":nu,"Pr":Pr,"kappa":kappa,"L":max(2.0/abs(kappa),dx) if kappa!=0 else 1e300,"dg":dg,"theta":theta,"sdev":(np.linalg.norm(rv)-R)/dx}
        C.update(samples(S,face_pure,ic0,n,xI,kappa))
        out.append(C)
    return out,skip_area,skip_gas

def samples(S,face_pure,ic0,n,xI,kappa,st=7):
    A=S["A"]; dx=S["dx"]; xlo=S["xlo"]; wlo=S["wlo"]
    # tangents
    h=np.zeros(3); h[np.argmin(np.abs(n))]=1.0
    t1=h-(h@n)*n; t1/=np.sqrt(t1@t1)
    t2=np.cross(n,t1)
    E=[]; F=[]; I4=[]
    for d in range(3):
        flo=ic0-st; fhi=ic0+st; flo=flo.copy(); fhi=fhi.copy()
        flo[d]=ic0[d]-st+1; fhi[d]=ic0[d]+st
        fp=face_pure[d]
        flo=np.maximum(flo,0); fhi=np.minimum(fhi,np.array(fp.shape)-1)
        sl=tuple(slice(flo[k],fhi[k]+1) for k in range(3))
        w=np.argwhere(fp[sl])+flo
        if not len(w): continue
        rel=w-ic0
        lo4=np.full(3,-4); hi4=np.full(3,4); lo4[d]=-3; hi4[d]=4
        I4.append(np.all((rel>=lo4)&(rel<=hi4),1))
        E.append(np.full(len(w),d)); F.append(w)
    E=np.concatenate(E); F=np.concatenate(F); I4=np.concatenate(I4)
    fm=np.eye(3)[E]
    xf=xlo+(F+wlo+0.5)*dx-0.5*dx*fm
    if kappa!=0.0:
        Rc=2.0/kappa; xcen=xI-Rc*n; sg=np.copysign(1.0,Rc)
        dv=xf-xcen; rho=np.sqrt((dv**2).sum(1)); nf=sg*dv/rho[:,None]; eta=sg*(rho-abs(Rc))
        cr=np.cross(n,nf); sphi=np.sqrt((cr**2).sum(1)); cphi=nf@n; phi=np.arctan2(sphi,cphi)
        good=sphi>1.0e-14
        sp=np.where(good,sphi,1.0); kk=cr/sp[:,None]; dd=(nf-cphi[:,None]*n)/sp[:,None]
        c=np.cos(phi)[:,None]; s=np.sin(phi)[:,None]
        tf1=t1*c+np.cross(kk,t1)*s+kk*(kk@t1)[:,None]*(1-c)
        tf2=t2*c+np.cross(kk,t2)*s+kk*(kk@t2)[:,None]*(1-c)
        tf1[~good]=t1; tf2[~good]=t2
        s1=np.where(good,abs(Rc)*phi*(dd@t1)/dx,0.0); s2=np.where(good,abs(Rc)*phi*(dd@t2)/dx,0.0)
        rtn=abs(Rc)*phi
    else:
        r=xf-xI; eta=r@n; rt=r-eta[:,None]*n; rtn=np.sqrt((rt**2).sum(1))
        nf=np.tile(n,(len(E),1)); tf1=np.tile(t1,(len(E),1)); tf2=np.tile(t2,(len(E),1)); s1=r@t1/dx; s2=r@t2/dx
    k=(eta>0)&(eta<=3.5*dx)&(rtn<=2.5*dx)
    j=np.arange(k.sum()); e=E[k]
    return {"e":e,"F":F[k],"xf":xf[k],"eta":eta[k],"s1":s1[k],"s2":s2[k],"t1e":tf1[k][j,e],"t2e":tf2[k][j,e],"ne":nf[k][j,e],"in4":I4[k]}

# ---------------------------------------------------------------- profiles
CL=Gam(4.0/3.0)**3
XT=np.linspace(0.0,8.0,160001); HT=XT[1]
def _cum(f): return np.concatenate([[0.0],np.cumsum(0.5*(f[1:]+f[:-1])*HT)])
PSIT=gammainc(1.0/3.0,CL*XT**3)
ITAB=XT*PSIT-_cum(XT*np.exp(-CL*XT**3))
def psi_lam(x): return np.interp(x,XT,PSIT,right=1.0)
def Ipsi_lam(x): return np.where(x<=8.0,np.interp(x,XT,ITAB),ITAB[-1]+(x-8.0))
def hfun(h,eta,R):
    if h=="h1": return 1.0/(1.0+eta/R)
    return (2.0/3.0)*(1.0+R**3/(2.0*(R+eta)**3))
gq,gw=np.polynomial.legendre.leggauss(32)
def quad_split(fun,eta,m):
    """int_0^eta fun(x) dx with a break at min(eta,m); eta array"""
    b=np.minimum(eta,m)
    x1=0.5*b[:,None]*(1+gq); r1=0.5*b*(fun(x1)@gw)
    x2=b[:,None]+0.5*(eta-b)[:,None]*(1+gq); r2=0.5*(eta-b)*(fun(x2)@gw)
    return r1+r2

def shape(prof,hk,eta,R,dx,q):
    """tangential shape g=h*psi and unit normal velocity (trL=1/dx)"""
    if prof=="erf":
        w=2.0*dx; psi=erf(eta/w); f=lambda x: erf(x/w); m=4.0*w
    else:
        psi=psi_lam(eta*q); f=lambda x: psi_lam(x*q); m=3.0/q
    g=hfun(hk,eta,R)*psi
    if hk=="h1":
        if prof=="erf": integ=eta*erf(eta/w)+w/np.sqrt(np.pi)*(np.exp(-eta**2/w**2)-1.0)
        else: integ=Ipsi_lam(eta*q)/q
        un=-(1.0/dx)/(1.0+eta/R)**2*integ
    else:
        integ=quad_split(lambda x:(R+x)*hfun(hk,x,R)*f(x),eta,m)
        un=-(1.0/dx)*R/(R+eta)**2*integ
    return g,un

def chol_solve(M,rhs):
    nu=5; Lc=np.zeros((5,5)); dmax=max(0.0,M.diagonal().max())
    for j in range(nu):
        piv=M[j,j]-Lc[j,:j]@Lc[j,:j]
        if piv<=1.0e-12*dmax: return None
        Lc[j,j]=np.sqrt(piv)
        for i in range(j+1,nu): Lc[i,j]=(M[i,j]-Lc[i,:j]@Lc[j,:j])/Lc[j,j]
    y=np.zeros(5); x=np.zeros(5)
    for i in range(nu): y[i]=(rhs[i]-Lc[i,:i]@y[:i])/Lc[i,i]
    for i in range(nu-1,-1,-1): x[i]=(y[i]-Lc[i+1:,i]@x[i+1:])/Lc[i,i]
    return x

def solve(C,k,g,un,uc,dx):
    s1=C["s1"][k]; s2=C["s2"][k]; t1=C["t1e"][k]; t2=C["t2e"][k]; ne=C["ne"][k]
    X=np.empty((len(g),5))
    X[:,0]=t1*g; X[:,1]=t2*g; X[:,2]=s1*t1*g+un*ne; X[:,3]=(s2*t1+s1*t2)*g; X[:,4]=s2*t2*g+un*ne
    sol=chol_solve(X.T@X,X.T@uc)
    if sol is None: return None
    return np.hypot(sol[0],sol[1]),(sol[2]+sol[4])/dx

def inv_ell(a,Us,nu,Pr,L):
    return max(0.5392*Pr**0.3825*np.sqrt(max(a,0.0)/nu),0.332*Pr**(1.0/3.0)*np.sqrt(max(Us,0.0)/(nu*L)))
def inv_lu(a,Us,nu,L):
    return max(0.928*np.sqrt(max(a,0.0)/nu),0.332*np.sqrt(max(Us,0.0)/(nu*L)))

def fit(C,var,uf,ui,R,dx):
    """returns (us, a, trL, inv_ell, nfit, ok, converged)"""
    prof,hk,win,frame=VDEF[var]
    eta=C["eta"]
    if win=="A": k=(eta<=2.5*dx)&C["in4"]
    else: k=(eta>1.5*dx)&(eta<=3.5*dx)
    nfit=int(k.sum())
    bad=(0.0,0.0,0.0,0.0,nfit,False,True)
    if nfit<10 or C["kappa"]*dx<=-0.8: return bad
    uc=uf[k]-ui[C["e"][k]]
    et=eta[k]; Rm=2.0/C["kappa"]; L=C["L"]; nu=C["nu"]
    g,un=shape("erf",hk,et,Rm,dx,None)
    r=solve(C,k,g,un,uc,dx)
    if r is None: return bad
    conv=True
    if prof=="lam":
        q=inv_lu(max(r[1],0.0),r[0],nu,L)
        conv=False
        for itn in range(100):
            if q<=0.0: return bad
            g,un=shape("lam",hk,et,Rm,dx,q)
            r=solve(C,k,g,un,uc,dx)
            if r is None: return bad
            qt=inv_lu(max(r[1],0.0),r[0],nu,L)
            if abs(qt-q)<=1.0e-6*q: conv=True; break
            q=0.5*(q+qt)
    us,trL=r; a=max(0.0,trL)
    return us,a,trL,inv_ell(a,us,nu,C["Pr"],L),nfit,True,conv

def face_vel(S,C):
    A=S["A"]; uf=np.empty(len(C["e"]))
    for d,key in enumerate("UVW"):
        m=C["e"]==d; uf[m]=A[key][tuple(C["F"][m].T)]
    return uf
def cell_vel(S,t):
    A=S["A"]; i,j,k=t
    return np.array([0.5*(A["U"][i,j,k]+A["U"][i+1,j,k]),0.5*(A["V"][i,j,k]+A["V"][i,j+1,k]),0.5*(A["W"][i,j,k]+A["W"][i,j,k+1])])

# ---------------------------------------------------------------- synthetic flow
def synth_u(x,c,R,U,nu,d):
    """velocity component d (array) of the exact flow round a sphere at rest, at points x"""
    r=x-c; rr=np.sqrt((r**2).sum(1)); er=r/rr[:,None]
    eta=rr-R; out=np.zeros(len(x)); m=eta>0
    if not m.any(): return out
    er=er[m]; rr=rr[m]; eta=eta[m]; d=d[m]
    ea=np.array([-1.0,0.0,0.0])
    cth=np.clip(er@ea,-1,1); sth=np.sqrt(1-cth**2)
    qa=0.928*np.sqrt(np.maximum(6*U*cth/(2*R),0.0)/nu); qp=0.332*np.sqrt(1.5*U*sth/(nu*R))
    q=np.maximum(np.maximum(qa,qp),1.0e-6)
    # sin(theta)*dq/dtheta on the active branch
    sdq=np.where(qa>=qp, -0.5*q*sth**2/np.where(np.abs(cth)>1e-12,cth,1e-12), 0.5*q*cth)
    K=np.zeros(len(rr)); Kq=np.zeros(len(rr)); mm=3.0/q
    for i0 in range(0,len(rr),4000):
        s=slice(i0,i0+4000); qq=q[s][:,None]
        K[s]=quad_split(lambda y:(R+y)*hfun("h4",y,R)*psi_lam(y*qq),eta[s],mm[s])
        Kq[s]=quad_split(lambda y:(R+y)*hfun("h4",y,R)*y*np.exp(-CL*(qq*y)**3),eta[s],mm[s])
    ur=-(1.5*U/rr**2)*(2*cth*K+sdq*Kq)
    uth=1.5*U*sth*hfun("h4",eta,R)*psi_lam(q*eta)
    # e_theta, increasing angle from the front stagnation point
    s=np.where(sth>1e-12,sth,1.0)
    eth=-(ea[None,:]-cth[:,None]*er)/s[:,None]
    j=np.arange(len(rr))
    out[m]=ur*er[j,d]+uth*eth[j,d]
    return out

# ---------------------------------------------------------------- per-snapshot jobs
def run_snapshot(key):
    case,it=key
    S=load(case,it)
    cells,sa,sg=cells_of(S)
    R=S["R"]; dx=S["dx"]
    ud=np.array([S["udrop"],0.0,0.0])
    res={v:[] for v in VARS}
    for C in cells:
        uf=face_vel(S,C); ui=cell_vel(S,C["t"])
        for v in VARS:
            res[v].append(fit(C,v,uf,ui if VDEF[v][3]=="cell" else ud,R,dx))
    res={v:np.array(res[v],float) for v in VARS}
    geo={k:np.array([C[k] for C in cells]) for k in ("Sig","theta","nu","Pr","dg","sdev")}
    # candidate faces of the no-limit window cut short by the finest level
    cover=[((C["eta"]>1.5*dx)&(C["eta"]<=3.5*dx)).sum() for C in cells]
    out={"key":key,"res":res,"geo":geo,"R":R,"Urel":S["Urel"],"udrop":S["udrop"],"aspect":S["aspect"],"vol":S["vol_ratio"],"cg":S["cg_err"],
         "xc":S["c"][0],"t":S["t"],"ncell":len(cells),"skip":(sa,sg),"nB":np.array(cover),"raw":raw_profile(S)}
    out["syn"]=synthetic(S,cells)
    return out

def synthetic(S,cells):
    """fits of the exact flow round a sphere at rest on the given cells: {(Re,slow):{variant:array}}"""
    R=S["R"]; dx=S["dx"]
    # synthetic flow on this geometry
    syn={}
    Res=[100,1000,10000] if S["cpd"]==10 else [100,1000]
    U=UINF
    # union of faces (sample faces and interfacial-cell faces)
    allx=[C["xf"] for C in cells]; alld=[C["e"] for C in cells]
    cx=[]; cd=[]
    for C in cells:
        for d in range(3):
            for s in (-0.5,0.5):
                p=C["xc"].copy(); p[d]+=s*dx; cx.append(p); cd.append(d)
    nsm=[len(a) for a in allx]
    X=np.concatenate(allx+[np.array(cx)]); Dd=np.concatenate(alld+[np.array(cd)])
    for Re in Res:
        nu=U*D/Re
        V=synth_u(X,S["c"],R,U,nu,Dd)
        uf=np.split(V[:sum(nsm)],np.cumsum(nsm)[:-1])
        ucf=V[sum(nsm):].reshape(len(cells),3,2).mean(2)
        for slow in (1.0,0.25):
            r={v:[] for v in VARS}
            for i,C in enumerate(cells):
                C2=dict(C); C2["nu"]=nu; C2["Pr"]=PR0
                for v in VARS:
                    ui=slow*ucf[i] if VDEF[v][3]=="cell" else np.zeros(3)
                    if slow!=1.0 and VDEF[v][3]!="cell": continue
                    r[v].append(fit(C2,v,uf[i],ui,R,dx))
            r={v:(np.array(r[v],float) if r[v] else syn[(Re,1.0)][v]) for v in VARS}
            syn[(Re,slow)]=r
    return syn

def raw_profile(S):
    A=S["A"]; dx=S["dx"]; wlo=S["wlo"]; R=S["R"]; Ur=S["Urel"]
    VF=A["VF"]; off=-wlo
    ok=(VF<VFLO)&S["have"]
    ok[:,:off[1],:]=False; ok[:,:,:off[2]]=False
    ind=np.argwhere(ok); x=S["xlo"]+(ind+wlo+0.5)*dx
    r=x-S["c"]; rr=np.sqrt((r**2).sum(1)); eta=rr-R
    m=(eta>0)&(eta<0.4*D); ind=ind[m]; r=r[m]; rr=rr[m]; eta=eta[m]
    er=r/rr[:,None]; ea=np.array([-1.0,0,0]); cth=er@ea; sth=np.sqrt(np.maximum(1-cth**2,0))
    th=np.degrees(np.arccos(np.clip(cth,-1,1)))
    i,j,k=ind.T
    u=np.stack([0.5*(A["U"][i,j,k]+A["U"][i+1,j,k])-S["udrop"],0.5*(A["V"][i,j,k]+A["V"][i,j+1,k]),0.5*(A["W"][i,j,k]+A["W"][i,j,k+1])],1)
    s=np.where(sth>1e-12,sth,1.0); eth=-(ea[None,:]-cth[:,None]*er)/s[:,None]
    ut=(u*eth).sum(1)
    nu=S["mug"]/rhoG1
    q=np.maximum(0.928*np.sqrt(np.maximum(6*Ur*cth/(2*R),0)/nu),0.332*np.sqrt(1.5*Ur*sth/(nu*R)))
    h=hfun("h4",eta,R); hp=h*psi_lam(q*eta)
    tab=np.full((2,10,4),np.nan)
    for a,(lo,hi) in enumerate([(15,45),(45,75)]):
        for b in range(10):
            w=(th>=lo)&(th<hi)&(eta>=0.04*b*D)&(eta<0.04*(b+1)*D)
            if w.sum():
                tab[a,b]=[np.mean(ut[w]/(1.5*Ur*np.sin(np.radians(th[w])))),h[w].mean(),hp[w].mean(),w.sum()]
    return tab

# ---------------------------------------------------------------- control: planes tangent to an ideal sphere (extra, not in the spec)
def ideal_geometry(cpd,off):
    dx=D/cpd; R=0.5*D; xlo=np.array([-3.2*D,0.0,0.0]); c=np.array([off*dx,0.0,0.0])
    M=14; n=int(round(R/dx))+2
    i0=int(np.floor((c[0]-R-xlo[0])/dx))-M
    wlo=np.array([i0,-M,-M]); sh=(int(2*n+2*M),n+M,n+M)
    idx=np.stack(np.meshgrid(*[np.arange(k) for k in sh],indexing="ij"),-1)
    lo=xlo+(idx+wlo)*dx; hi=lo+dx
    near=np.clip(c,lo,hi)-c; far=np.maximum(np.abs(lo-c),np.abs(hi-c))
    dmin=np.sqrt((near**2).sum(-1)); dmax=np.sqrt((far**2).sum(-1))
    VF=np.where(dmax<=R,1.0,np.where(dmin>=R,0.0,0.5))
    xc=lo+0.5*dx; r=xc-c; rr=np.sqrt((r**2).sum(-1)); er=r/np.where(rr>0,rr,1.0)[...,None]
    PLIC=np.zeros(sh+(4,)); PLIC[...,3]=1.0e10
    cut=VF==0.5
    PLIC[cut,:3]=er[cut]; PLIC[cut,3]=(er[cut]*(c+R*er[cut])).sum(-1)
    CG=xc+0.25*dx*er; CLq=xc-0.25*dx*er
    Q=np.zeros(sh+(5,)); Q[...,1]=rhoG1*(1.0-VF)
    have=(idx[...,1]+wlo[1]>=0)&(idx[...,2]+wlo[2]>=0)
    return {"cpd":cpd,"dx":dx,"xlo":xlo,"wlo":wlo,"R":R,"c":c,"mug":rhoG1*UINF*D/100,"have":have,"A":{"VF":VF,"PLIC":PLIC,"CG":CG,"CL":CLq,"Q":Q}}

def run_ideal(key):
    cpd,off=key
    S=ideal_geometry(cpd,off)
    cells,sa,sg=cells_of(S)
    geo={k:np.array([C[k] for C in cells]) for k in ("Sig","theta")}
    return {"key":key,"geo":geo,"R":S["R"],"syn":synthetic(S,cells),"ncell":len(cells)}

def syn_table(sel,Re,slow,v,cpd):
    acc=[]
    for o in sel:
        th=np.radians(o["geo"]["theta"]); R=o["R"]; nu=UINF*D/Re
        us=1.5*UINF*np.sin(th); a=6*UINF*np.cos(th)/(2*R)
        il=np.array([inv_ell(aa,u,nu,PR0,R) for aa,u in zip(a,us)])
        acc.append(ratios(o["syn"][(Re,slow)][v],o["geo"],80.0,{"us":us,"a":a,"il":il}))
    acc=np.array(acc)[:,:3,:]
    return np.nanmean(acc,0),np.nanstd(acc,0)

# ---------------------------------------------------------------- validation
def monitor_row(case,t):
    """row of the heatstep monitor nearest to t, and whether it holds the two layer columns"""
    best=None; has=False
    for s in open(f"{EX}/monitor/{case}_heatstep"):
        if "2dg/ell" in s: has=True
        f=s.split()
        try: v=[float(x) for x in f]
        except ValueError: continue
        if best is None or abs(v[0]-t)<abs(best[0]-t): best=v
    return best,has

def read_vtp(case,t):
    """solver curvature and polygon centroid/area from the PLIC output at time t, or None"""
    pvd=f"{EX}/amrviz/{case}/plic.pvd"
    hit=None
    for m in re.finditer(r'timestep="([^"]+)" file="([^"]+)"',open(pvd).read()):
        if abs(float(m.group(1))-t)<1e-8: hit=m.group(2)
    if hit is None: return None
    root=ET.parse(f"{EX}/amrviz/{case}/{hit}").getroot()
    def arr(a):
        s="".join(a.text.split()); dt={"Float64":"<f8","Int32":"<i4","Float32":"<f4"}[a.get("type")]
        b=base64.b64decode(s)
        n=int(np.frombuffer(b[:4],"<u4")[0])
        if len(b)-4<n:  # header encoded separately
            n=int(np.frombuffer(base64.b64decode(s[:8])[:4],"<u4")[0]); b=b"0000"+base64.b64decode(s[8:])
        return np.frombuffer(b[4:4+n],dt)
    P=C=None; res=[]
    for piece in root.iter("Piece"):
        if int(piece.get("NumberOfPolys"))==0: continue
        pts=arr(piece.find("Points").find("DataArray")).reshape(-1,3)
        conn=off=None
        for a in piece.find("Polys").findall("DataArray"):
            if a.get("Name")=="connectivity": conn=arr(a)
            if a.get("Name")=="offsets": off=arr(a)
        curv=[a for a in piece.find("CellData").findall("DataArray") if a.get("Name")=="curv"][0]
        curv=arr(curv)
        s=0
        for p,e in enumerate(off):
            v=pts[conn[s:e]]; s=e
            c=v.mean(0); ar=0.0
            for i in range(1,len(v)-1): ar+=0.5*np.linalg.norm(np.cross(v[i]-v[0],v[i+1]-v[0]))
            res.append((c,ar,curv[p]))
    return res

def validate(key):
    case,it=key
    S=load(case,it)
    dx=S["dx"]; R=S["R"]
    def run(cells):
        num=0.0; den=0.0; nf=0
        for C in cells:
            r=fit(C,"F0",face_vel(S,C),cell_vel(S,C["t"]),R,dx)
            if not r[5]: nf+=1; continue
            num+=C["Sig"]*2*C["dg"]*r[3]; den+=C["Sig"]
        return num/den,nf/len(cells),len(cells)
    cells,_,_=cells_of(S)
    m,has=monitor_row(case,S["t"])
    out={"key":key,"mine":run(cells),"mon":(m[-1] if has else np.nan,m[-2] if has else np.nan,int(m[2])),"monT":m[0],"t":S["t"]}
    vt=read_vtp(case,S["t"])
    if vt is not None:
        kap={}; area={}
        for c,ar,cv in vt:
            ic=tuple(np.floor((c-S["xlo"])/dx).astype(int)); kap[ic]=cv; area[ic]=area.get(ic,0.0)+ar/dx**3
        da=[abs(C["Sig"]-area[tuple(C["ic"])]/1.0) if tuple(C["ic"]) in area else np.nan for C in cells]
        # smesh areas are physical: compare Sigma*dx^3 with polygon area
        rel=[C["Sig"]*dx**3/(area[tuple(C["ic"])]*dx**3)-1.0 for C in cells if tuple(C["ic"]) in area and C["Sig"]*dx>1e-3]
        k=[kap[tuple(C["ic"])]*R/2.0 for C in cells if tuple(C["ic"]) in kap]
        cells2,_,_=cells_of(S,kappa_override=kap)
        out["vtp"]=(run(cells2),len(k),len(cells),float(np.mean(k)),float(np.std(k)),float(np.max(np.abs(rel))))
    return out

# ---------------------------------------------------------------- checks
def checks(f):
    f.write("== numerical checks\n")
    x=np.linspace(0,7,2000)
    f.write(f"psi table against gammainc, max abs diff: {np.abs(psi_lam(x)-gammainc(1/3,CL*x**3)).max():.2e}\n")
    from scipy.integrate import quad
    e=max(abs(float(Ipsi_lam(v))-quad(lambda y:gammainc(1/3,CL*y**3),0,v,epsabs=1e-13)[0]) for v in (0.05,0.3,1.0,2.5,9.0))
    f.write(f"integral of psi table against quad, max abs diff: {e:.2e}\n")
    R=5e-4; dx=1e-4; eta=np.linspace(1e-6,3.5e-4,50); w=2*dx
    qd=-(1/dx)*R/(R+eta)**2*quad_split(lambda y:(R+y)*hfun("h1",y,R)*erf(y/w),eta,4*w)
    cl=shape("erf","h1",eta,R,dx,None)[1]
    f.write(f"general u_n quadrature with h=R/rho against lr_un closed form, max rel diff: {np.abs(qd/cl-1).max():.2e}\n")
    for q in (3e3,2e4,2e5):
        e=0.0
        for v in (1e-4,3.5e-4):
            ex=quad(lambda y:(R+y)*hfun("h4",y,R)*gammainc(1/3,CL*(q*y)**3),0,v,epsabs=1e-16,epsrel=1e-12,points=[min(v,3/q)],limit=200)[0]
            ap=quad_split(lambda y:(R+y)*hfun("h4",y,R)*psi_lam(y*q),np.array([v]),3/q)[0]
            e=max(e,abs(ap/ex-1))
        f.write(f"F4 u_n quadrature against quad, 1/lu={q:.0e}, max rel diff: {e:.2e}\n")
    # recovery of a manufactured model flow
    S=load("Re100_cpd25_res_cfm",0); cells,_,_=cells_of(S); R=S["R"]; dx=S["dx"]
    rng=np.random.default_rng(1); err={v:0.0 for v in VARS}
    for C in cells[::37]:
        Us1,Us2,L11,L12,L22=rng.uniform(5,40,5)
        for v in VARS:
            prof,hk,win,_=VDEF[v]
            trL=(L11+L22)/dx
            q=inv_lu(max(trL,0),np.hypot(Us1,Us2),C["nu"],C["L"]) if prof=="lam" else None
            g,un=shape(prof,hk,C["eta"],2/C["kappa"],dx,q)
            uf=C["t1e"]*g*(Us1+L11*C["s1"]+L12*C["s2"])+C["t2e"]*g*(Us2+L12*C["s1"]+L22*C["s2"])+C["ne"]*un*(L11+L22)
            r=fit(C,v,uf,np.zeros(3),R,dx)
            if r[5]: err[v]=max(err[v],abs(r[0]/np.hypot(Us1,Us2)-1),abs(r[2]/trL-1))
    f.write("recovery of a flow manufactured from each variant's own model, max rel error of us, trL: "+" ".join(f"{v}={err[v]:.1e}" for v in VARS)+"\n")
    # divergence of the synthetic field
    c=np.zeros(3); R=5e-4; U=UINF
    for Re in (100,10000):
        nu=U*D/Re; pts=[]
        while len(pts)<400:
            p=rng.uniform(-1e-3,1e-3,3); rr=np.linalg.norm(p); th=np.degrees(np.arccos(-p[0]/rr))
            if 5.2e-4<rr<9e-4 and 5<th<80: pts.append(p)
        pts=np.array(pts); h=1e-8; div=0
        for d in range(3):
            e=np.zeros(3); e[d]=h; dd=np.full(len(pts),d)
            div=div+(synth_u(pts+e,c,R,U,nu,dd)-synth_u(pts-e,c,R,U,nu,dd))/(2*h)
        f.write(f"synthetic field Re {Re}: median |div u|/(U/D) = {np.median(np.abs(div))/(U/D):.2e}, 99th percentile {np.percentile(np.abs(div),99)/(U/D):.2e}\n")

# ---------------------------------------------------------------- aggregation
def ratios(res,geo,theta_max,ex):
    """per bin: us ratio, a ratio, 1/ell (D-scaled mean, or ratio to exact), trL ratio, n used"""
    out=[]
    th=geo["theta"]; W=geo["Sig"]
    for b,(lo,hi) in enumerate(BINS):
        m=(th>=lo)&(th<min(hi,theta_max))&(res[:,5]>0.5)
        if m.sum()==0: out.append([np.nan]*4+[0]); continue
        w=W[m]; us_ex=ex["us"][m]; a_ex=ex["a"][m]
        r_us=(w*res[m,0]).sum()/(w*us_ex).sum()
        r_a=(w*res[m,1]).sum()/(w*a_ex).sum() if b<3 else np.nan
        r_tr=(w*res[m,2]).sum()/(w*a_ex).sum() if b<3 else np.nan
        if "il" in ex: r_il=(w*res[m,3]).sum()/(w*ex["il"][m]).sum()
        else: r_il=(w*res[m,3]).sum()/w.sum()*D
        out.append([r_us,r_a,r_il,r_tr,int(m.sum())])
    return np.array(out,float)

def main():
    t0=time.time()
    os.makedirs(CACHE,exist_ok=True)
    keys=[(c,i) for c in CASES for i in range(5)]
    with Pool(8) as p:
        p.starmap(load_quiet,keys,chunksize=1)
        print("read done",time.time()-t0,flush=True)
        vkeys=[k for k in keys if "_mod_" in k[0]]
        V=p.map(validate,vkeys,chunksize=1)
        print("validation done",time.time()-t0,flush=True)
        OUT=p.map(run_snapshot,keys,chunksize=1)
        IDEAL=p.map(run_ideal,[(c,o) for c in (10,25) for o in (0.0,0.25,0.5,0.75)],chunksize=1)
        print("fits done",time.time()-t0,flush=True)
    O={o["key"]:o for o in OUT}
    ck=open(HERE+"/checks.txt","w")
    checks(ck)
    ck.write("\n== geometry per snapshot (dx from input; CG err = max |CG - cell centre|/dx over pure gas cells)\n")
    ck.write("case t x_c/D u_drop U_rel 2R/D aspect(transverse/streamwise) V/V0 CGerr ncell skipped(area0,nogas) (|xI-c|-R)/dx:mean,rms,max minSamplesF3\n")
    for k in keys:
        o=O[k]; s=o["geo"]["sdev"]
        ck.write(f"{k[0]} {o['t']:.5e} {o['xc']/D:.4f} {o['udrop']:.3f} {o['Urel']:.3f} {2*o['R']/D:.4f} {o['aspect']:.3f} {o['vol']:.4f} {o['cg']:.1e} {o['ncell']} {o['skip']} {s.mean():+.3f} {np.sqrt((s**2).mean()):.3f} {np.abs(s).max():.3f} {o['nB'].min()}\n")
    ck.write("centroid speed from checkpoint differences (m/s) against liquid-mass velocity, per case:\n")
    for c in CASES:
        v=[(O[(c,i+1)]["xc"]-O[(c,i)]["xc"])/(O[(c,i+1)]["t"]-O[(c,i)]["t"]) for i in range(4)]
        u=[0.5*(O[(c,i+1)]["udrop"]+O[(c,i)]["udrop"]) for i in range(4)]
        ck.write(f"  {c}: dx_c/dt "+" ".join(f"{a:.3f}" for a in v)+" | u_drop "+" ".join(f"{a:.3f}" for a in u)+"\n")

    res=open(HERE+"/results.txt","w"); rows=[]
    res.write("== validation: Sigma-weighted mean 2dg/ell of F0 (kappa=2/R) against monitor heatstep\n")
    res.write("case t mine monitor rel% fallback_mine fallback_mon cells_mine cells_mon | with solver curvature (vtp): mine rel% matched/cells mean(kappa R/2) std max|area ratio-1|\n")
    for v in V:
        c,i=v["key"]; a,fb,n=v["mine"]; m,mf,mn=v["mon"]
        line=f"{c} {v['t']:.5e} {a:.4f} {m:.4f} {100*(a/m-1):+.2f} {fb:.4f} {mf:.4f} {n} {mn}"
        if "vtp" in v:
            r,nk,nc,km,ks,ae=v["vtp"]
            line+=f" | {r[0]:.4f} {100*(r[0]/m-1):+.2f} {nk}/{nc} {km:.3f} {ks:.3f} {ae:.1e}"
        res.write(line+"\n")
        rows.append(["validation",c,v["t"],"F0","all","2dg/ell",a,m])

    # counts
    res.write("\n== fallback and nonconverged counts, stored drops (cells summed over 5 times): variant fallback/nonconverged/total\n")
    for c in CASES:
        s=c+" "
        for v in VARS:
            fb=sum(int((O[(c,i)]["res"][v][:,5]<0.5).sum()) for i in range(5))
            nc=sum(int((O[(c,i)]["res"][v][:,6]<0.5).sum()) for i in range(5))
            n=sum(O[(c,i)]["ncell"] for i in range(5))
            s+=f" {v}:{fb}/{nc}/{n}"
        res.write(s+"\n")
    res.write("== same, synthetic flow (all theta)\n")
    for cpd in (10,25):
        for Re in ((100,1000,10000) if cpd==10 else (100,1000)):
            for slow in (1.0,0.25):
                s=f"cpd{cpd} Re{Re} slow{slow}"
                for v in VARS:
                    if slow!=1.0 and VDEF[v][3]!="cell": continue
                    sel=[O[k] for k in keys if CASES[k[0]][1]==cpd]
                    fb=sum(int((o["syn"][(Re,slow)][v][:,5]<0.5).sum()) for o in sel)
                    nc=sum(int((o["syn"][(Re,slow)][v][:,6]<0.5).sum()) for o in sel)
                    n=sum(o["ncell"] for o in sel)
                    s+=f" {v}:{fb}/{nc}/{n}"
                res.write(s+"\n")

    # synthetic errors
    res.write("\n== synthetic flow: ratios fit/exact (exact errors), mean(rms) over all stored geometries of the resolution, theta<80; bins 0-30 | 30-60 | 60-80\n")
    SY={}
    for cpd in (10,25):
        sel=[O[k] for k in keys if CASES[k[0]][1]==cpd]
        for Re in ((100,1000,10000) if cpd==10 else (100,1000)):
            for slow in (1.0,0.25):
                for v in VARS:
                    if slow!=1.0 and VDEF[v][3]!="cell": continue
                    mn,sd=syn_table(sel,Re,slow,v,cpd); SY[(cpd,Re,slow,v)]=mn
                    for j,q in ((0,"us"),(1,"a"),(2,"1/ell"),(3,"trL")):
                        for b in range(3): rows.append(["synthetic",f"cpd{cpd}_Re{Re}_slow{slow}",q,v,BNAME[b],"mean_rms",mn[b,j],sd[b,j]])
                    res.write(f"cpd{cpd} Re{Re} slow{slow} {v}: "+"  ".join(f"{q} "+" | ".join(f"{mn[b,j]:.3f}({sd[b,j]:.3f})" for b in range(3)) for j,q in ((0,"us"),(1,"a"),(2,"1/ell")))+"\n")

    for title,tag,groups in (("control (extra): planes tangent to an ideal sphere R=D/2, four sub-cell offsets of the centre","ideal",
                              {cpd:[o for o in IDEAL if o["key"][0]==cpd] for cpd in (10,25)}),
                             ("subset (extra): stored geometries at t=3.5e-4 only (nearly spherical)","late",
                              {cpd:[O[k] for k in keys if CASES[k[0]][1]==cpd and k[1]==4] for cpd in (10,25)})):
        res.write(f"\n== synthetic flow, {title}; bins 0-30 | 30-60 | 60-80\n")
        for cpd in (10,25):
            for Re in ((100,1000,10000) if cpd==10 else (100,1000)):
                for slow in (1.0,0.25):
                    for v in VARS:
                        if slow!=1.0 and VDEF[v][3]!="cell": continue
                        mn,sd=syn_table(groups[cpd],Re,slow,v,cpd)
                        for j,q in ((0,"us"),(1,"a"),(2,"1/ell"),(3,"trL")):
                            for b in range(3): rows.append(["synthetic_"+tag,f"cpd{cpd}_Re{Re}_slow{slow}",q,v,BNAME[b],"mean_rms",mn[b,j],sd[b,j]])
                        res.write(f"cpd{cpd} Re{Re} slow{slow} {v}: "+"  ".join(f"{q} "+" | ".join(f"{mn[b,j]:.3f}({sd[b,j]:.3f})" for b in range(3)) for j,q in ((0,"us"),(1,"a"),(2,"1/ell")))+"\n")

    # stored drops
    res.write("\n== stored drops: us/(1.5 U_rel sin th), a/(6 U_rel cos th/2R) as ratio of means, mean D/ell; mean(rms) over 5 times; bins 0-30 30-60 60-90 90-120 120-180\n")
    ST={}
    for c in CASES:
        for v in VARS:
            acc=[]
            for i in range(5):
                o=O[(c,i)]; th=np.radians(o["geo"]["theta"]); R=o["R"]; Ur=o["Urel"]
                acc.append(ratios(o["res"][v],o["geo"],181.0,{"us":1.5*Ur*np.sin(th),"a":6*Ur*np.cos(th)/(2*R)}))
            acc=np.array(acc)
            with np.errstate(invalid="ignore"):
                mn=np.nanmean(acc,0); sd=np.nanstd(acc,0)
            ST[(c,v)]=mn
            for j,q in ((0,"us"),(1,"a"),(2,"D/ell"),(3,"trL")):
                for b in range(5):
                    if j in (1,3) and b>=3: continue
                    rows.append(["stored",c,q,v,BNAME[b],"mean_rms",mn[b,j],sd[b,j]])
            res.write(f"{c} {v}: us "+" ".join(f"{mn[b,0]:.3f}({sd[b,0]:.3f})" for b in range(5))+"  a "+" ".join(f"{mn[b,1]:.3f}({sd[b,1]:.3f})" for b in range(3))+"  D/ell "+" ".join(f"{mn[b,2]:.2f}({sd[b,2]:.2f})" for b in range(5))+"\n")
    res.write("\n== stored drops, cells used per bin (mean over 5 times), F0\n")
    for c in CASES: res.write(c+" "+" ".join(f"{x:.0f}" for x in ST[(c,"F0")][:,4])+"\n")

    res.write("\n== 1/ell of the 10-cell run over that of the 25-cell run at the same Re; bins 0-30 30-60 60-90 90-120 120-180\n")
    for a,b in (("Re100_cpd10_res_cfm","Re100_cpd25_res_cfm"),("Re1000_cpd10_mod_cfm","Re1000_cpd25_mod_cfm"),("Re1000_cpd10_res_cfm","Re1000_cpd25_mod_cfm")):
        for v in VARS:
            r=ST[(a,v)][:,2]/ST[(b,v)][:,2]
            res.write(f"{a}/{b} {v}: "+" ".join(f"{x:.3f}" for x in r)+"\n")
            for k in range(5): rows.append(["ell_10_over_25",f"{a}/{b}","1/ell",v,BNAME[k],"ratio",r[k],""])
    res.write("\n== F0 over F3 and F0 over F4 (1/ell) within each run; bins as above\n")
    for c in CASES:
        for v in ("F3","F4"):
            r=ST[(c,"F0")][:,2]/ST[(c,v)][:,2]
            res.write(f"{c} F0/{v}: "+" ".join(f"{x:.3f}" for x in r)+"\n")
            for k in range(5): rows.append(["F0_over",c,"1/ell","F0/"+v,BNAME[k],"ratio",r[k],""])

    res.write("\n== raw flow: u_theta/(1.5 U_rel sin th), mean over 5 times; columns eta/D bin centres 0.02..0.38; h = potential decay, hpsi = h*laminar profile on the same cells; n = cells per time\n")
    for c in CASES:
        tab=np.array([O[(c,i)]["raw"] for i in range(5)])
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mn=np.nanmean(tab,0)
        for a,an in enumerate(("15-45","45-75")):
            for j,q in enumerate(("u","h","hpsi","n")):
                res.write(f"{c} th{an} {q:5s}"+" ".join(("%6.0f" if q=="n" else "%6.3f")%mn[a,b,j] for b in range(10))+"\n")
                for b in range(10): rows.append(["raw",c,q,"",an,f"eta/D={0.04*b+0.02:.2f}",mn[a,b,j],""])
    res.close()
    with open(HERE+"/results.csv","w") as f:
        w=csv.writer(f); w.writerow(["section","case","quantity_or_t","variant","bin","stat","value","rms_or_monitor"]); w.writerows(rows)
    ck.close()
    print("total",time.time()-t0)

def load_quiet(c,i): load(c,i); return None

if __name__=="__main__":
    main()
