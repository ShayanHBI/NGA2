from cr2bcore import *
import re, glob, io
from matrix3 import CASES,DXS,ALPHAS,NREF
out=io.StringIO()
def P(*a): print(*a,file=out)
NAMES={"DIAG":"DIAG","FULL":"FULL-Tg","NL":"FULL-NL","TI":"FULL-TI"}
c1=open("check1.log").read().strip().split("\n"); mesh=[l for l in open("mesh3.log") if l.startswith("MESH")]
mx=dict(c=0,r=0,E0=0,dM=0,it=0,nc=0)
for l in open("matrix3.log"):
   m=re.search(r"^(\S+) wall \S+ nfev \d+ dE/Escale (\S+) dM/Mscale (\S+) dE/E0 (\S+) TImaxit (\d+) TInonconv (\d+)",l)
   if m:
      k="r" if "ref" in m.group(1) else "c"; mx[k]=max(mx[k],float(m.group(2))); mx["dM"]=max(mx["dM"],float(m.group(3))); mx["E0"]=max(mx["E0"],float(m.group(4))); mx["it"]=max(mx["it"],int(m.group(5))); mx["nc"]+=int(m.group(6))
for fn in glob.glob(RUNS+"/mesh_*.csv"):
   d=load_csv(fn); Ms=max(abs(d["m"]).max(),abs(d["Mv"]-d["Mv"][0]).max(),abs(d["Vb"]).max())
   mx["E0"]=max(mx["E0"],abs(d["dE"]).max()/(rho_l*c_l*1e-3*T0)); mx["dM"]=max(mx["dM"],abs(d["dM"]).max()/Ms)
c5={l.split(":")[0].replace("MESH case ","").replace(" m(10s)",""):float(re.search(r"rel change 1000->2000 (\S+)",l).group(1)) for l in mesh if "m(10s)" in l}
P("CR2b: isobaric dilute mole-fraction Fick (air cases A,B,C sigma=1). Scripts: cr2bcore.py, check1.py, mesh3.py, matrix3.py, report3.py (cr1.py, cr2core.py copied from cr2/).")
P("Changes vs CR2: vapour mass flux j=-(D/(Rv T_f)) dp_v/dx, p_v=rho_v Rv T, T_f=arithmetic face mean (Dirichlet face: mean of cell and T_inf), in the reference, coarse pure gas cells and interfacial gas face; enthalpy flux h_v(T_f) j unchanged.")
P("Plane (reference and FULL-NL): mdot=(D/(Rv T_m d))(p_vI-p_vg), T_m=(T_I+T_g)/2 with T_g the adjacent gas cell (d=half cell / d_g), kinetics unchanged, p_vI eliminated, root for T_I-T0.")
P("Coarse secants: g_D=D p_v e1/((Rv T)^2 d_g) (identical to CR2 at T_g, so DIAG and FULL-Tg are unchanged); FULL-TI: g_D, g_K, Phi_I at T_I with p_vg=rho_v Rv T_g (read literally: both g_D and g_K use p_vg at T_g; T_m not used in the coarse secants).")
P("")
P("1. Check 1 (linear limit, plane with T_m; same 100 states/scaling as CR2):")
for l in c1: P("   "+l.replace("CHECK1 ",""))
P("4. Conservation: max dE/E0 %.2e, max dM/Mscale %.2e (tol 1e-7): %s; stricter energy scale: coarse max %.2e, refs max %.2e"%(mx["E0"],mx["dM"],"PASS" if max(mx["E0"],mx["dM"])<1e-7 else "FAIL",mx["c"],mx["r"]))
P("   FULL-TI fixed point: max iterations %d, non-converged calls %d"%(mx["it"],mx["nc"]))
P("5. Reference mesh, m(10 s) change N=1000->2000: "+", ".join("%s %.2e"%(k,v) for k,v in c5.items())+": %s"%("PASS" if max(c5.values())<1e-3 else "FAIL"))
P("")
P("REFERENCE MESH STUDY"); [P(l.strip()) for l in mesh]; P("")
def slope(x,y): return np.polyfit(np.log10(x),np.log10(np.maximum(y,1e-300)),1)[0]
for c,s in CASES:
   P("="*120); P("CASE %s sigma=%g (dT=max_t|<T_l>-ref| [K]; m rel err at 0.1,1,10,40 s; dTend=<T_l>(40 s)-ref)"%(c,s)); rec={}
   for dx in DXS:
      for a in ALPHAS:
         ref=load_csv(os.path.join(RUNS,runname2(("ref",c,s,dx,a,NREF,40.0))+".csv"))
         for m in VARS:
            d=load_csv(os.path.join(RUNS,runname2(("coarse",c,s,dx,a,m,40.0))+".csv"))
            ids=[np.argmin(abs(ref["t"]-tt)) for tt in (0.1,1.0,10.0,40.0)]
            rec[(dx,a,m)]=(abs(d["Tl"]-ref["Tl"]).max(),[abs(d["m"][i]-ref["m"][i])/abs(ref["m"][i]) for i in ids],d["Tl"][-1]-ref["Tl"][-1])
   for m in VARS:
      P("-- variant %s"%NAMES[m]); P("%-5s %-5s | %-10s | %-40s | %-10s"%("dx","alpha","dT","m rel err 0.1 1 10 40 s","dTend"))
      for dx in DXS:
         for a in ALPHAS:
            r=rec[(dx,a,m)]; P("%-5g %-5g | %10.3e | %-40s | %+10.2e"%(dx,a,r[0]," ".join("%.2e"%v for v in r[1]),r[2]))
   P("Observed order in dx (LS over 4 dx / slope 0.1->0.05): variants "+" | ".join(NAMES[m] for m in VARS))
   for a in ALPHAS:
      for lab,f in (("dT",lambda r:r[0]),("m-err(10s)",lambda r:r[1][2])):
         txt=[]
         for m in VARS:
            e=np.array([f(rec[(dx,a,m)]) for dx in DXS]); txt.append("%6.2f /%6.2f"%(slope(DXS,e),np.log(e[2]/e[3])/np.log(DXS[2]/DXS[3])))
         P("   alpha %.2f %-10s  %s"%(a,lab,"   ".join(txt)))
   P("")
P("LINEARIZATION DIAGNOSTIC (FULL-Tg vs FULL-NL, max over output times, unnormalised)")
for c in ("A","B"):
   vals=[]
   for dx in DXS:
      for a in ALPHAS:
         d=load_csv(os.path.join(RUNS,runname2(("coarse",c,1.0,dx,a,"FULL",40.0))+".csv")); vals.append((dx,a,d["linq"].max(),d["linm"].max()))
         P("  %s dx %-5g alpha %-5g q %.3e mdot %.3e"%(c,dx,a,d["linq"].max(),d["linm"].max()))
   P("  max over runs case %s: q %.3e mdot %.3e"%(c,max(v[2] for v in vals),max(v[3] for v in vals)))
open("results_cr2b.txt","w").write(out.getvalue())
