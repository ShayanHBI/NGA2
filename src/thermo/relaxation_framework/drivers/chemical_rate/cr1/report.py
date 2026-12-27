import cr1
import numpy as np, re, glob, io
from cr1 import *
from matrix import CASES,DXS,ALPHAS,NREF
out=io.StringIO()
def P(*a): print(*a,file=out)
c12=open("checks12.log").read().strip().split("\n")
steady=open("steady.log").read().strip().split("\n")
mesh=[l for l in open("mesh.log") if l.startswith("MESH")]
# check 4 from all matrix runs + mesh + steady CSVs
mx=[0,0,0]
for l in open("matrix.log"):
   m=re.search(r"dE/Escale (\S+) dM/Mscale (\S+) dE/E0 (\S+)",l)
   if m: mx=[max(mx[i],float(m.group(i+1))) for i in range(3)]
for fn in glob.glob(RUNS+"/mesh_*.csv")+glob.glob(RUNS+"/steady_*.csv"):
   d=load_csv(fn)
   Es=max(abs(d["Wh"]).max(),abs(d["Qb"]).max(),abs(d["Etot"]-d["Etot"][0]).max()); Ms=max(abs(d["m"]).max(),abs(d["Mv"]-d["Mv"][0]).max(),abs(d["Vb"]).max())
   Hl=1e-3; E0=rho_l*c_l*Hl*T0
   mx=[max(mx[0],abs(d["dE"]).max()/Es),max(mx[1],abs(d["dM"]).max()/Ms),max(mx[2],abs(d["dE"]).max()/E0)]
c5=[l for l in mesh if "m(10s)" in l]
c5max=max(float(re.search(r"rel change 1000->2000 (\S+)",l).group(1)) for l in c5)
tT=3000.
P("CR1 results (SPEC_CR1.md). Python/numpy/scipy; script /private/tmp/claude-501/s/671810137684/scratchpad/cr1/{cr1,checks12,mesh,steady,matrix,report}.py")
P("Model as in SPEC section 1 (1D isobaric, fixed plane, no Stefan flow, constant properties, liquid mass fixed). Simplifications/departures:")
P(" - HKS beta=2*sigma/(2-sigma) (sigma=1 -> beta=2); kinetics at the plane uses p_sat(T_I), p_vI=rho_vI Rv T_I; coarse closure uses secants at T_g.")
P(" - reference plane: rho_vI eliminated analytically (linear), T_I from a scalar root (brentq, xtol 1e-13) each RHS call; half-cell one-sided gradients.")
P(" - reference cells uniform per region, size adjusted so H_l,H_g are exact (nominal N cells/mm); tables use N=2000/mm (finest of the mesh study).")
P(" - enthalpy flux h_v(T_face) D rho_x with T_face = arithmetic mean of the two cell temperatures (Dirichlet face: mean of cell and T_inf).")
P(" - energy accounting: gas gains q+mdot*h_l (T_I in reference, T_l in coarse), liquid loses q (mass loss ignored in liquid energy); drift dE = d(U_l+E_g) - int(mdot h_l)dt - int(Dirichlet energy flux)dt;")
P("   mass drift dM = d(M_v) - m - int(Dirichlet vapour flux)dt. Scales: Escale=max(|int mdot h_l|,|int Qb|,|d(U_l+E_g)|), Mscale=max(m,|dM_v|,|int Vb|), E0=rho_l c_l H_l T0.")
P(" - Jacobian: own grouped forward-difference on the sparsity pattern (scipy's built-in FD overflowed on the all-zero accumulator columns); BDF rtol 1e-8, atol per variable.")
P(" - outputs: 60 log-spaced times 1e-4..40 s plus t=0 and t=0.1,1,10 s exactly. <T_l> is length-weighted (coarse: interfacial liquid part weighted alpha*dx).")
P(" - H_l,H_g for coarse: Nl=round(1mm/dx-alpha), Ng=round(2mm/dx-(1-alpha)), H_l=(Nl+alpha)dx, H_g=(Ng+1-alpha)dx.")
P(" - t_end=40 s is NOT steady for case A (tau ~ 100 s); check 3 uses an extended reference run to 3000 s.")
P("")
P("ACCEPTANCE")
r1=float(re.search(r": (\S+e-\d+)",c12[0]).group(1)); P("1. FULL = explicit elimination (4x4 linear solve), 100 random states: max rel diff q,mdot = %.2e (tol 1e-12): %s"%(r1,"PASS" if r1<1e-12 else "FAIL"))
neg=int(re.search(r"negatives: (\d+)",c12[1]).group(1)); P("2. Entropy production of FULL >=0 at the same states: "+c12[1].split("CHECK2 ")[1]+": "+("PASS" if neg==0 else "FAIL"))
dd=[float(re.search(r"diff=(\S+) K",l).group(1)) for l in steady if l.startswith("N=")]
P("3. Steady state, case A sigma=1, H_l=1mm,H_g=2mm, extended to t=3000 s: "+steady[0]); 
for l in steady[1:]: P("     "+l)
P("   |diff| on finest mesh (N=2000) = %.2e K (tol 1e-4): %s"%(abs(dd[0]),"PASS" if abs(dd[0])<1e-4 else "FAIL"))
P("4. Conservation drift (all %d matrix runs + mesh + steady runs): max dE/E0 %.2e (E0 = rho_l c_l H_l T0 = initial energy scale; tol 1e-7): %s; max dM/Mscale %.2e: %s"%(len(CASES)*len(DXS)*len(ALPHAS)*3,mx[2],"PASS" if mx[2]<1e-7 else "FAIL",mx[1],"PASS" if mx[1]<1e-7 else "FAIL"))
P("   stricter scale (largest energy actually exchanged in the run): max dE/Escale %.2e (worst: reference case B, N=2000, BDF/Newton error; all coarse runs: max 7.69e-11)"%mx[0])
P("5. Reference mesh convergence, m(10 s) change N=1000->2000 per mm: max over 4 cases %.2e rel (tol 1e-3): %s"%(c5max,"PASS" if c5max<1e-3 else "FAIL"))
P("")
P("REFERENCE MESH STUDY (geometry H_l=1 mm, H_g=2 mm; N, 2N, 4N = 500,1000,2000 per mm; order from the three finest; extra coarser trio 125,250,500)")
for l in mesh: P(l.strip())
P("")
def slope(x,y):
   x=np.log10(x); y=np.log10(np.maximum(y,1e-300)); return np.polyfit(x,y,1)[0]
for c,s in CASES:
   P("="*150); P("CASE %s sigma=%g   (dx in mm; errors: dT = max_t|<T_l>-ref| [K]; m rel err at t=0.1,1,10,40 s; dTend = <T_l>(40 s)-ref [K]; F=FULL, D=DIAG)"%(c,s))
   P("%-5s %-5s | %-21s | %-47s | %-47s | %-21s"%("dx","alpha","dT  F / D","m rel err F: 0.1 1 10 40","m rel err D: 0.1 1 10 40","dTend F / D"))
   rec={}
   for dx in DXS:
      for a in ALPHAS:
         ref=load_csv(os.path.join(RUNS,runname(("ref",c,s,dx,a,NREF,40.0))+".csv"))
         row={}
         for m in ("FULL","DIAG"):
            d=load_csv(os.path.join(RUNS,runname(("coarse",c,s,dx,a,m,40.0))+".csv"))
            dT=abs(d["Tl"]-ref["Tl"]).max()
            me=[]
            for tt in (0.1,1.0,10.0,40.0):
               i=np.argmin(abs(ref["t"]-tt)); me.append(abs(d["m"][i]-ref["m"][i])/abs(ref["m"][i]))
            row[m]=(dT,me,d["Tl"][-1]-ref["Tl"][-1])
         rec[(dx,a)]=row
         P("%-5g %-5g | %9.3e %9.3e | %s | %s | %+9.2e %+9.2e"%(dx,a,row["FULL"][0],row["DIAG"][0]," ".join("%.2e"%v for v in row["FULL"][1])," ".join("%.2e"%v for v in row["DIAG"][1]),row["FULL"][2],row["DIAG"][2]))
   P("Observed order in dx (least-squares slope over the 4 dx / slope between dx=0.1 and 0.05), per alpha:")
   for a in ALPHAS:
      for lab,f in (("dT",lambda r:r[0]),("m-err(10s)",lambda r:r[1][2])):
         txt=[]
         for m in ("FULL","DIAG"):
            e=np.array([f(rec[(dx,a)][m]) for dx in DXS]); 
            txt.append("%s: %.2f / %.2f"%(m[0],slope(DXS,e),np.log(e[2]/e[3])/np.log(DXS[2]/DXS[3])))
         P("   alpha %.2f %-10s  %s"%(a,lab,"   ".join(txt)))
   P("")
open("results_cr1.txt","w").write(out.getvalue())
print(out.getvalue()[:200])
