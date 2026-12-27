"""How many interfacial cells pass more gas in one time step than they hold? Stored drops, 10 cells/D.
nu = dt*sum_out(|u.e_f| a_f)/V_g with the MODEL flow: tangential, 1.5*U_rel*sin(theta) (upper bound: no profile) or times the Leveque profile at the mean gas height of the face"""
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+"/../missflow",H+"/../dropfit"]
import numpy as np, missflow as m, dropfit as d
from multiprocessing import Pool
CS=("Re100_cpd10_res_cfm","Re1000_cpd10_mod_cfm","Re10000_cpd10_mod_cfm")
def run(key):
    S=d.load(*key); cells,_,_=d.cells_of(S); dx=S["dx"]; phi,al,_=m.drop_fields(S); VF=S["A"]["VF"]; ux=np.array([1.,0,0]); q=[]
    ell=dict(Re100=1/.66,Re1000=1/1.8,Re10000=1/5.3)[key[0].split("_")[0]]*dx*1.15   # momentum layer about the thermal one times Pr^-1/3
    idx={tuple(C["t"]):i for i,C in enumerate(cells)}
    for C in cells:
        t=C["t"]; n=C["n"]; e=ux-(ux@n)*n; s=np.linalg.norm(e); e=e/s if s>1e-9 else e; g=1-VF[tuple(t)]; o=[0.,0.]; dn=[]
        u0=1.5*S["Urel"]*np.sin(np.radians(C["theta"]))
        for k in range(3):
            for side in (0,1):
                f=list(t); f[k]+=side; a=al[k][tuple(f)]; un=e[k]*(2*side-1)
                if a<=0 or un<=0: continue
                fc=np.zeros(3); fc[k]=side-.5; xc=S["xlo"]+(np.array(t)+S["wlo"]+.5)*dx+fc*dx
                het=max((xc-C["xI"])@n,0.)+ .5*dx*(abs(n).sum()-abs(n[k]))*(1-a)   # height of the middle of the gas part, rough
                o[0]+=un*a; o[1]+=un*a*m.Th(het/ell); nb=list(t); nb[k]+=2*side-1; dn.append(tuple(nb))
        q.append([g,C["Sig"],5e-8*u0*o[0]/(g*dx),5e-8*u0*o[1]/(g*dx),dn,tuple(t)])
    return key,q
if __name__=="__main__":
    with Pool(8) as p: R=p.map(run,[(c,i) for c in CS for i in range(5)])
    for c in CS:
        Q=[r for k,r in R if k[0]==c]; print(c)
        for lab,j in (("no profile",2),("profile",3)):
            for fac in (1,10):
                n=low=pair=0; a=al=0.; mx=0.; ch=0
                for q in Q:
                    L={x[5]:x for x in q if x[j]*fac>1}; n+=len(q); low+=len(L); a+=sum(x[1] for x in q); al+=sum(x[1] for x in L.values()); mx=max([mx]+[x[j]*fac for x in q])
                    pair+=sum(y in L for x in L.values() for y in x[4])
                    def ln(y,s=0): return 1+max([ln(z,s+1) for z in L[y][4] if z in L] or [0]) if s<50 else 99
                    ch=max([ch]+[ln(y) for y in L])
                print("  %-10s dt x%-2d low-gas cells %4d of %d (%.1f %%), plane area share %.2f %%, faces low->low %d, longest chain %d, largest nu %.1f"%(lab,fac,low,n,100*low/n,100*al/a,pair,ch,mx))
