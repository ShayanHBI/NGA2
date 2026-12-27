exec(open("cr3_new.py").read().split('print("err mdot')[0])
spread=0; res=[]; wq={None:0,"S":0,"NL":0}; lin={}
for cs in "AEDBC":
   for r in (.1,1.,10.):
      t={}
      for g in GEOMS:
         for M in (None,"S","NL"):
            MODE=None if M=="NL" else M
            ref,x=run_case(g,cs,r,1.,Sc,["RES-NL","MOD-NL"] if M=="NL" else ["RES","MOD"])
            t[g,M]=(x[0]["em"],x[1]["em"],(x[1]["q"]-x[1]["qref"])/(L*abs(x[1]["mdref"])))
      MODE=None
      if cs in "AED": spread=max(spread,*(max(t[g,"S"][i] for g in GEOMS)-min(t[g,"S"][i] for g in GEOMS) for i in (0,1)))
      if r==10.: res+=[(cs,round(t[g,"S"][0],3)) for g in GEOMS]
      p=t["planar","S"]; o=t["planar",None]; n=t["planar","NL"]
      print(cs,r,"new RES %+.3f MOD %+.3f NL %+.3f | present MOD %+.3f | (q-qref)/(L mref): present %+.3f new %+.3f NL %+.3f"%(p[0],p[1],n[1],o[1],o[2],p[2],n[2]))
print("spread over flows A,E,D",spread); print(res)
MODE="S"; mx=0
for g in GEOMS:
   for cs in "ABCDE":
      for r in RATIOS:
         ref,x=run_case(g,cs,r,1.,Sc,["MOD","MOD-PR"]); mx=max(mx,abs(x[1]["em"]-x[0]["em"]))
print("Pr for Sc: max change of err",mx)
