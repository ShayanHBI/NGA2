from cr2bcore import *
rng=np.random.default_rng(2026)
S=[]
for _ in range(100):
   T=rng.uniform(280,400); alpha=rng.uniform(0.1,0.9); dx=10**rng.uniform(-4.5,-3.2); sig=rng.uniform(0.04,1.0)
   a=k_l/(alpha*dx/2); dg=(1-alpha)*dx/2; b=k_g/dg
   S.append((T,a,b,dg,beta_of(sig),rng.uniform(-1,1),rng.uniform(-1,1)))
def fl(st,eps):
   T,a,b,dg,beta,s1,s2=st; return T*(1+eps*s1),T,rhosat(T)*np.exp(-eps*s2)
res={1e-3:[],1e-4:[]}; resTI={1e-3:[],1e-4:[]}; ratios=[]
for st in S:
   T,a,b,dg,beta,s1,s2=st
   Tl,Tg,rv=fl(st,1e-4); TI,md,_=plane_p(Tl,Tg,rv*Rv*Tg,a,b,dg,beta)
   FC=Rv*Tg*np.log(psat(Tg)/(rv*Rv*Tg)); m=max(abs(Tl-Tg)/T,abs(TI-Tg)/T,abs(FC)/(Rv*T))/1e-4
   st2=(T,a,b,dg,beta,s1/m,s2/m)
   for eps in (1e-3,1e-4):
      Tl,Tg,rv=fl(st2,eps)
      q1,m1=closure_p("FULL",Tl,Tg,rv,a,b,dg,beta); q2,m2=closure_p("NL",Tl,Tg,rv,a,b,dg,beta); q3,m3=closure_p("TI",Tl,Tg,rv,a,b,dg,beta)
      res[eps].append((abs(q1-q2)/abs(q2),abs(m1-m2)/abs(m2))); resTI[eps].append((abs(q3-q2)/abs(q2),abs(m3-m2)/abs(m2)))
r3=np.array(res[1e-3]); r4=np.array(res[1e-4]); t3=np.array(resTI[1e-3]); t4=np.array(resTI[1e-4])
for nm,A3,A4 in (("FULL-Tg vs NL",r3,r4),("FULL-TI vs NL",t3,t4)):
   for k,lab in ((0,"q"),(1,"mdot")):
      p=np.log10(A3[:,k]/A4[:,k])
      print("CHECK1 %s %-4s: rel diff eps=1e-3 max %.3e median %.3e | eps=1e-4 max %.3e median %.3e | per-state exponent min %.3f median %.3f max %.3f, %d/100 in [0.9,1.1]"%(nm,lab,A3[:,k].max(),np.median(A3[:,k]),A4[:,k].max(),np.median(A4[:,k]),p.min(),np.median(p),p.max(),((p>=0.9)&(p<=1.1)).sum()))
for nm,A3,A4 in (("FULL-Tg vs NL",r3,r4),("FULL-TI vs NL",t3,t4)):
   print("CHECK1 %s exponent of max-over-states error (q,mdot): %.3f ; of median: %.3f ; rel diff max at eps=1e-4: %.3e"%(nm,np.log10(A3.max()/A4.max()),np.log10(np.median(A3.max(axis=1))/np.median(A4.max(axis=1))),A4.max()))
