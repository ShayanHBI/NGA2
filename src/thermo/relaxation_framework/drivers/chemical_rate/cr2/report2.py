import cr2core
from cr2core import *
import re, glob, io
from matrix2 import CASES,DXS,ALPHAS,NREF
out=io.StringIO()
def P(*a): print(*a,file=out)
c1=open("check1.log").read().strip().split("\n"); st=open("steady2.log").read().strip().split("\n"); mesh=[l for l in open("mesh2.log") if l.startswith("MESH")]
mx=dict(c=0,r=0,E0=0,dM=0,it=0,nc=0,calls=0,Es_pure_ref=0)
for l in open("matrix2.log"):
   m=re.search(r"^(\S+) wall \S+ nfev \d+ dE/Escale (\S+) dM/Mscale (\S+) dE/E0 (\S+) TImaxit (\d+) TInonconv (\d+) TIcalls (\d+)",l)
   if m:
      k="r" if "ref" in m.group(1) else "c"; mx[k]=max(mx[k],float(m.group(2))); mx["dM"]=max(mx["dM"],float(m.group(3))); mx["E0"]=max(mx["E0"],float(m.group(4)))
      mx["it"]=max(mx["it"],int(m.group(5))); mx["nc"]+=int(m.group(6)); mx["calls"]+=int(m.group(7))
      if "ref" in m.group(1) and m.group(1)[0] in "DE": mx["Es_pure_ref"]=max(mx["Es_pure_ref"],float(m.group(2)))
for fn in glob.glob(RUNS+"/mesh_*.csv")+glob.glob(RUNS+"/steady_*.csv"):
   d=load_csv(fn); Es=max(abs(d["Wh"]).max(),abs(d["Qb"]).max(),abs(d["Etot"]-d["Etot"][0]).max()); Ms=max(abs(d["m"]).max(),abs(d["Mv"]-d["Mv"][0]).max(),abs(d["Vb"]).max())
   mx["E0"]=max(mx["E0"],abs(d["dE"]).max()/(rho_l*c_l*1e-3*T0)); mx["dM"]=max(mx["dM"],abs(d["dM"]).max()/Ms)
c5=max(float(re.search(r"rel change 1000->2000 (\S+)",l).group(1)) for l in mesh if "m(10s)" in l)
c5per={}
for l in mesh:
   if "m(10s)" in l: c5per[l.split(":")[0].replace("MESH case ","").replace(" m(10s)","")]=float(re.search(r"rel change 1000->2000 (\S+)",l).group(1))
dD=[float(re.search(r"diff=(\S+) K",l).group(1)) for l in st if l.startswith("N=")]
P("CR2 results (SPEC_CR2.md). Scripts in /private/tmp/claude-501/s/671810137684/scratchpad/cr2: cr1.py (copied from cr1/), cr2core.py, check1.py, steady2.py, mesh2.py, matrix2.py, report2.py")
P("Model/constants/outputs/tolerances as in CR1 (see cr1/results_cr1.txt header). Variants: DIAG, FULL-Tg (=CR1 FULL), FULL-NL (nonlinear plane problem of the coarse cell), FULL-TI (block with all temperatures at T_I, fixed-point T_I). Departures:")
P(" - plane/NL root solved for delta=T_I-T0 (brentq xtol 1e-18, rtol 8.9e-16) with expm1 for p_sat/p0-1; the CR1 plane solver (T_I as unknown, rtol 1e-14) gave ~1e-8 relative noise in mdot for the pure-vapour kinetics (T_I-300 ~ 2e-4 K) and 150k RHS calls per run. Air-vapour references A,B,C reuse the CR1 reference code unchanged.")
P(" - NL bracket [min(T_l,T_g)-50, max+50] expanded in 50 K steps if the sign test fails.")
P(" - pure vapour: gas energy variable E_g=rho_v0*h_v(T) per volume (rho_v0 constant); upwind for cell faces and the Dirichlet face; the energy flux at the plane face is q_g + mdot*h_v(T_I) for both signs of u (no upwind at the plane); u=mdot/rho_v0 uniform, so the vapour mass balance is identically satisfied (drift check on mass trivial for D, E).")
P(" - pure vapour coarse: F_C=Rv T_g ln(p_sat(T_g)/p0), g=g_K secant (g_K=beta*p0*e1/(Rv T sqrt(2 pi Rv T)), e1=expm1(z)/z), b=k_v/d_g; interfacial gas part sends rho_v0*u*h_v(T_up) through its gas face (T_up = interfacial gas part if u>=0 else first gas cell).")
P(" - FULL-TI: fixed point started at T_I=T_g, T_I:=T_g+(a F_T - L g F_C)/(L^2 g/T_I+a+b) with g at T_I; final q=[a(b+L^2 g/T_I)F_T+a L g F_C]/Den, mdot=[a L g F_T+g T_I (a+b)F_C]/(T_I Den), F_C at T_g (framework force).")
P(" - Linearization diagnostic: |FULL-Tg - FULL-NL|/|FULL-NL| separately for q and mdot at each output time (including t=0), max over time; not normalised by run scale.")
P(" - Check 1 states: T_g=T random 280-400 K, alpha, dx, sigma random as CR1 check; T_l=T(1+eps s1), rho_v=rho_sat(T)exp(-eps s2), (s1,s2) random in [-1,1] rescaled per state so max(|T_l-T_g|/T,|T_I-T_g|/T,|F_C|/(Rv T)) = eps (T_I from the NL solve).")
P("")
P("ACCEPTANCE")
pm=float(re.search(r"exponent of max-over-states \(q,mdot\) error: (\S+)",c1[2]).group(1))
P("1. FULL-NL -> FULL-Tg in the linear limit: FAIL. "+c1[0].replace("CHECK1 ","q: ").strip()); P("   "+c1[1].replace("CHECK1 ","").strip()); P("   "+c1[2].replace("CHECK1 ","").strip())
P("   "+c1[3].strip()); P("   "+c1[4].strip()); P("   "+c1[5].strip())
P("   "+c1[6].strip()+"  (hypothesis, checked numerically: the plateau equals the R_v*theta vs L*theta/T mismatch between the density-based plane kinetics/diffusion and Phi=F_C+(L/T)theta; replacing L/T by L/T-R_v in Phi makes the difference O(eps))")
P("   "+c1[7].strip())
P("2. FULL-TI fixed point (all runs, all RHS+Jacobian calls): %d calls, max iterations %d (cap 50), non-converged calls %d: %s"%(mx["calls"],mx["it"],mx["nc"],"PASS" if mx["nc"]==0 else "FAIL"))
P("3. Case D (sigma=1) steady vs analytic (liquid uniform at T_I, gas advection-diffusion profile, q_l=0, kinetics; includes enthalpy terms): "+st[0].split(": ")[1])
for l in st[1:4]: P("   t_end=40 s "+l)
for l in st[4:]: P("   t_end=4000 s "+l if not l.startswith("analytic") else "")
P("   finest mesh |diff| = %.2e K (t_end 40 s; steady there: dT_l/dt ~1e-9 K/s, same at 4000 s %.2e K), tol 1e-4: %s"%(abs(dD[0]),abs(dD[3]),"PASS" if abs(dD[0])<1e-4 and abs(dD[3])<1e-4 else "FAIL"))
P("4. Conservation drift (all %d matrix runs + mesh + steady): max dE/E0 %.2e; max dM/Mscale %.2e (trivial for pure vapour); tol 1e-7: %s"%(len(CASES)*len(DXS)*len(ALPHAS)*5,mx["E0"],mx["dM"],"PASS" if max(mx["E0"],mx["dM"])<1e-7 else "FAIL"))
P("   stricter scale (largest exchanged energy): coarse runs max dE/Escale %.2e, reference runs max %.2e (case B air refs), pure-vapour refs max %.2e"%(mx["c"],mx["r"],mx["Es_pure_ref"]))
P("5. Reference mesh convergence, m(10 s) change N=1000->2000: "+", ".join("%s %.2e"%(k,v) for k,v in c5per.items())+"; max %.2e (tol 1e-3): %s"%(c5,"PASS" if c5<1e-3 else "FAIL"))
P("")
P("REFERENCE MESH STUDY (H_l=1 mm, H_g=2 mm; N=500,1000,2000 per mm; also 125,250,500). Pure-vapour references use first-order upwind (expect order 1). 'order -inf/nan' = change below time-integration noise.")
for l in mesh: P(l.strip())
P("")
def slope(x,y): return np.polyfit(np.log10(x),np.log10(np.maximum(y,1e-300)),1)[0]
NAMES={"DIAG":"DIAG","FULL":"FULL-Tg","NL":"FULL-NL","TI":"FULL-TI"}
for c,s in CASES:
   P("="*130); P("CASE %s sigma=%g  (dT=max_t|<T_l>-ref| [K]; m rel err at 0.1,1,10,40 s; dTend=<T_l>(40 s)-ref [K])"%(c,s))
   rec={}
   for dx in DXS:
      for a in ALPHAS:
         ref=load_csv(os.path.join(RUNS,runname2(("ref",c,s,dx,a,NREF,40.0))+".csv"))
         for m in VARS:
            d=load_csv(os.path.join(RUNS,runname2(("coarse",c,s,dx,a,m,40.0))+".csv"))
            me=[abs(d["m"][np.argmin(abs(ref["t"]-tt))]-ref["m"][np.argmin(abs(ref["t"]-tt))])/abs(ref["m"][np.argmin(abs(ref["t"]-tt))]) for tt in (0.1,1.0,10.0,40.0)]
            rec[(dx,a,m)]=(abs(d["Tl"]-ref["Tl"]).max(),me,d["Tl"][-1]-ref["Tl"][-1])
   for m in VARS:
      P("-- variant %s"%NAMES[m]); P("%-5s %-5s | %-10s | %-40s | %-10s"%("dx","alpha","dT","m rel err 0.1 1 10 40 s","dTend"))
      for dx in DXS:
         for a in ALPHAS:
            r=rec[(dx,a,m)]; P("%-5g %-5g | %10.3e | %s | %+10.2e"%(dx,a," ".join("%.3e"%v for v in r[1]) if False else "",r[2]) if False else "%-5g %-5g | %10.3e | %-40s | %+10.2e"%(dx,a,r[0]," ".join("%.2e"%v for v in r[1]),r[2]))
   P("Observed order in dx (LS over 4 dx / slope 0.1->0.05), per alpha: quantity, variants "+" | ".join(NAMES[m] for m in VARS))
   for a in ALPHAS:
      for lab,f in (("dT",lambda r:r[0]),("m-err(10s)",lambda r:r[1][2])):
         txt=[]
         for m in VARS:
            e=np.array([f(rec[(dx,a,m)]) for dx in DXS]); txt.append("%6.2f /%6.2f"%(slope(DXS,e),np.log(e[2]/e[3])/np.log(DXS[2]/DXS[3])))
         P("   alpha %.2f %-10s  %s"%(a,lab,"   ".join(txt)))
   P("")
P("="*130); P("LINEARIZATION DIAGNOSTIC (FULL-Tg vs FULL-NL at the same coarse state, along the FULL-Tg runs): max over output times of |q_Tg-q_NL|/|q_NL| and |mdot_Tg-mdot_NL|/|mdot_NL|")
lin={}
for c in ("A","B"):
   P("case %s:  dx alpha | max_t rel diff q | max_t rel diff mdot"%c)
   for dx in DXS:
      for a in ALPHAS:
         d=load_csv(os.path.join(RUNS,runname2(("coarse",c,1.0,dx,a,"FULL",40.0))+".csv"))
         lin[(c,dx,a)]=(d["linq"].max(),d["linm"].max()); P("   %-5g %-5g | %.3e | %.3e"%(dx,a,d["linq"].max(),d["linm"].max()))
   P("   max over runs of case %s: q %.3e mdot %.3e"%(c,max(v[0] for k,v in lin.items() if k[0]==c),max(v[1] for k,v in lin.items() if k[0]==c)))
open("results_cr2.txt","w").write(out.getvalue())
