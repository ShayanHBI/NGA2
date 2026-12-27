"""Not in SPEC: which fitted input breaks B3/B4 (flux from fit + values true, and the reverse); fitted inputs over exact; h1,h2 effect. Usage: python diagsplit.py"""
import pickle
import numpy as np
from multiprocessing import Pool
import modflux as m, oblique as o
def job(key):
    flow,r,A,k=key; fl,G=o.setup(flow,r,A,o.offsets(A)[k]); E=o.Energy(G,fl); N=m.Nodes(G); F=m.Faces(G,fl,E)
    ct=m.cell_data(G,fl,"true",None); tv=(m.cell_profile(G,ct),o.deffs(G,fl)["Leveque"]); rows=[]; rat=[]
    for b in o.BB:
        vel,flag,div=m.ns_vel(G,fl,key,b); phi0=vel*G.w; psi=N.psi_solver(phi0)[0]
        fit=o.lr_fit(G,vel,np.where(G.inter)[0]); cf=m.cell_data(G,fl,"fit",fit); cp=m.cell_data(G,fl,"fit",fit,prof=True)
        fv=(m.cell_profile(G,cp),o.deffs(G,fl,fit)["Leveque"])
        for kind in "ab":
            for tag,src,cd,((ell,lu),dd) in (("fitflux","fit",cf,tv),("fitvalue","true",ct,fv)):
                phi=phi0+np.where(G.w>0,N.flux(m.nodal_correction(G,N,kind,src,cd,psi,2.0,4.0)[0]),0.0)
                ph=phi[E.f]; mask=F.set["I+1"]; cov=np.where(mask,F.ratio(G,np.where(ph>0,E.a,E.b),ell,lu),0.0)
                th=m.solve(E,G,fl,phi,dd,mask,cov,0*cov)[0]
                for wn,lo,hi in o.WIN[flow]: rows.append((wn,r,A,kind+" "+tag,b,100*E.plane(G,fl,th,dd,lo,hi)))
        # fitted over exact, interfacial cells of the window
        c=np.where(G.inter&G.reg)[0]; us,La,good,ui=fit
        for wn,lo,hi in o.WIN[flow]:
            w=c[(G.sI[c]>=lo)&(G.sI[c]<=hi)&good[c]]; use,Le=fl.outer(G.sI[w]); ut=ui[w]@G.t
            inv=0.5707*o.Pr**0.3945*np.sqrt(np.maximum(La[w],0)/fl.nu)
            if fl.name=="P": inv=np.maximum(inv,0.332*o.Pr**(1/3)*np.sqrt(np.abs(us[w])/(fl.nu*np.maximum(G.sI[w],0.05))))
            for j in range(len(w)):
                if abs(use[j])<0.5: continue
                rat.append((wn,r,b,(us[w][j]+ut[j])/use[j],us[w][j]/use[j],La[w][j] if fl.name=="S" else np.nan,inv[j]*fl.ell(G.sI[w][j:j+1])[0] if fl.name=="S" else inv[j]*float(fl.ell(G.sI[w][j]))))
    return rows,rat
if __name__=="__main__":
    with Pool(8) as p: res=p.map(job,m.jobs_all(),chunksize=1)
    acc={}
    for q in res:
        for wn,r,A,n,b,e in q[0]: acc.setdefault((n,b,wn,r),{}).setdefault(A,[]).append(e)
    cols=[(wn,r) for wn in m.WINS for r in o.RR]
    out=["largest |error| over A of the offset mean (fitflux: us,L,lu of the nodes from the fit, ell of the values true; fitvalue: the reverse)","%-18s"%"case"+"".join("%14s"%("%s %g"%c) for c in cols)]
    for n in ("a fitflux","a fitvalue","b fitflux","b fitvalue"):
        for b in o.BB: out.append("%-18s"%(n+" b=%g"%b)+"".join("%14.1f"%max(abs(np.mean(v)) for v in acc[(n,b)+c].values()) for c in cols))
    out.append("\nfitted over exact, interfacial window cells with |us exact|>0.5: median [10th, 90th percentile]")
    R=[x for q in res for x in q[1]]
    for wn,r in cols:
        for b in o.BB:
            s=np.array([x[3:] for x in R if x[0]==wn and x[1]==r and x[2]==b],float)
            f=lambda i: "%.2f [%.2f, %.2f]"%(np.median(s[:,i]),np.percentile(s[:,i],10),np.percentile(s[:,i],90))
            out.append("%-8s r=%-4g b=%-4g (us+t.ui)/us %s | us/us %s | L/L %s | ell_exact/ell_fit %s"%(wn,r,b,f(0),f(1),f(2) if wn!="P" else "-",f(3)))
    rows,lay,inf,rows2,lay2,inf2=pickle.load(open(m.HERE+"/raw.pkl","rb"))
    _,mean,_=m.means(rows+rows2)
    out.append("\nh1,h2 effect: largest change of an offset-mean entry against h=(2,4)")
    for n in ("B1","B4"):
        for h in m.HVAR:
            d=[(abs(v-mean[k[:5]+m.HH]),k) for k,v in mean.items() if k[3]==n and k[5:]==h]; w=max(d,key=lambda x:x[0])
            out.append("%s h=%g,%g: max %.2f at %s, median %.3f"%(n,h[0],h[1],w[0],w[1][:3]+(w[1][4],),np.median([x[0] for x in d])))
    open(m.HERE+"/diagsplit.txt","w").write("\n".join(out)+"\n"); print("\n".join(out))
