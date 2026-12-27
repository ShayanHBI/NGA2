# cr3 with the T10 mass conductance (cr4core.ups); reads the functions of cr3.py, not its main part
import sys,os
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import cr4core
src=open(os.path.join(H,"..","cr3","cr3.py")).read().split("# ---------------- main ----------------")[0]
src="\n".join(l for l in src.split("\n") if not l.startswith("sys.path.insert"))
exec(src)
cell_old=cell; MODE=None
def cell(Tl,Tg,pv,Tinf,dg,dT,dv,beta):
   if MODE is None: return cell_old(Tl,Tg,pv,Tinf,dg,dT,dv,beta)
   a=k_l/dg; b=k_g/dT; kD=D/(Rv*Tinf*dv); FC=Rv*Tg*np.log(psat(Tg)/pv); ds=L/Tg if MODE=="L" else (L+FC)/Tg
   return cr4core.blk(Tl,Tg,FC,a,b,cr4core.ups(Tl,Tg,pv,a,b,kD,beta,ds),ds)
print("err mdot  (err q): block present | new, ds=L/Tg | new, ds of the tex | nonlinear")
worst=0
for g in GEOMS:
   for cs in "ABCDE":
      for r in (.1,1.,3.,10.,30.):
         o=[]
         for MODE_ in (None,"L","S"):
            MODE=MODE_; ref,rows=run_case(g,cs,r,1.,Sc,["RES","MOD"]); o.append(rows)
         MODE=None; ref,nl=run_case(g,cs,r,1.,Sc,["RES-NL","MOD-NL"])
         worst=max(worst,*(abs((1+o[2][i]["em"])/(1+nl[i]["em"])-1) for i in (0,1)))
         if g=="planar": print(cs,r,"RES "+" ".join("%+.3f"%x[0]["em"] for x in o)+" %+.3f"%nl[0]["em"],"| MOD "+" ".join("%+.3f(%+.3f)"%(x[1]["em"],x[1]["eq"]) for x in o)+" %+.3f(%+.3f)"%(nl[1]["em"],nl[1]["eq"]))
print("largest |mdot(new,S)/mdot(nonlinear)-1| over geometries, cases, ratios: %.2e"%worst)
