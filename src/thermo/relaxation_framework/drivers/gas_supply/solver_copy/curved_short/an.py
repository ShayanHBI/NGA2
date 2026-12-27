import sys, numpy as np
from pathlib import Path
M=Path("/private/tmp/claude-501/s594638233470/scratchpad/mirror")
R=Path.home()/"Repositories/NGA2/examples/gas_over_liq_drop"
def load(tag,kind):
    f=list((M/"runs"/tag/"monitor").glob("*_"+kind)); 
    if not f: return None,None
    L=f[0].read_text().split("\n"); x=np.loadtxt(f[0],skiprows=2,ndmin=2); return x,L
def setup(tag):
    inp=list((M/"runs"/tag).glob("input_*"))[0]; N=inp.name[6:]
    src=(R/"plot_Sh.py").read_text().split("def liquid_frames")[0].replace("import yt\n","").replace('yt.set_log_level("error")\n',"")
    g={"__file__":str(M/"runs"/tag/"x.py"),"__name__":"x"}; a=sys.argv; sys.argv=["x",N]; exec(src,g); sys.argv=a
    return g,N,g["setup"](N)
def stats(tag,ref):
    g,N,s=setup(tag)
    m,_=load(tag,"massstep"); r,_=load(ref,"massstep")
    n,_=load(tag,"nusselt"); sim,_=load(tag,"simulation"); sp,_=load(tag,"supply")
    st0=int(m[0,1])
    k=m[:,1].astype(int)-st0; kr=r[:,1].astype(int)-st0
    TLall=n[n[:,12]>0]
    TL=np.interp(m[:,0],TLall[:,1],TLall[:,12])
    print("==",tag,"rows",len(m),"last step",k[-1])
    for stp in (1,50,100,200,300):
        i=np.where(k==stp)[0]; j=np.where(kr==stp)[0]
        if not len(i) or not len(j): continue
        i=i[0]; j=j[0]
        cum=m[(k>=1)&(k<=stp),2].sum(); cumr=r[(kr>=1)&(kr<=stp),2].sum()
        Y=s["ys"](TL[(k>=0)&(k<=stp)].mean())
        Sh=4*cum/(stp*5e-8)/(np.pi*s["D"]*s["rhoD"]*np.log(1/(1-Y)))
        print("  step %3d: dm/dm_i %.4f  cum/cum_i %.4f  Sh(1..k) %.3f"%(stp,m[i,2]/r[j,2],cum/cumr,Sh))
    # windows
    for a,b in ((100,200),(200,300)):
        sel=(k>a)&(k<=b)
        if sel.sum()==b-a:
            Y=s["ys"](TL[(k>=a)&(k<=b)].mean()); print("  Sh over steps %d-%d: %.3f"%(a,b,4*m[sel,2].sum()/((b-a)*5e-8)/(np.pi*s["D"]*s["rhoD"]*np.log(1/(1-Y)))))
    x=sim[sim[:,0]>sim[0,0]] if sim[0,0]==st0 else sim
    L=list((M/"runs"/tag/"monitor").glob("*_simulation"))[0].read_text().split("\n")
    print("  T_g %.2f..%.2f K  p_g %.4f..%.4f bar  Yv min %.2e"%(x[:,17].min(),x[:,18].max(),x[:,15].min()/1e5,x[:,16].max()/1e5,x[:,20].min()), end="")
    h,_=load(tag,"heatstep"); c,_=load(tag,"conservation")
    hl=list((M/"runs"/tag/"monitor").glob("*_heatstep"))[0].read_text().split("\n")[:2]
    print("  failed cells: heat step sum %g, MT max %g"%(h[:,6].sum(),c[:,-1].max()), end="")
    if sp is not None:
        y=sp[sp[:,1]>st0]
        print("  | supply: unconverged max %g, Tg max next to drop %.2f, Yv min(I,F) %.1e"%(y[:,9].max(),y[:,47].max(),min(y[:,44].min(),y[:,48].min())))
ref=sys.argv[1]
for t in sys.argv[1:]: stats(t,ref)
