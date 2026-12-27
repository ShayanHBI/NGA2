import cr2core
from cr2core import *
rng=np.random.default_rng(2026)
N=100
S=[]
for _ in range(N):
   T=rng.uniform(280,400); alpha=rng.uniform(0.1,0.9); dx=10**rng.uniform(-4.5,-3.2); sig=rng.uniform(0.04,1.0)
   a=k_l/(alpha*dx/2); dg=(1-alpha)*dx/2; b=k_g/dg; beta=beta_of(sig)
   s1=rng.uniform(-1,1); s2=rng.uniform(-1,1)
   S.append((T,a,b,dg,beta,s1,s2))
def state(st,eps):
   T,a,b,dg,beta,s1,s2=st
   return T*(1+eps*s1*SC[0]),T,rhosat(T)*np.exp(-eps*s2*SC[1])
def fl(st,eps):
   T,a,b,dg,beta,s1,s2=st
   Tl=T*(1+eps*s1); rv=rhosat(T)*np.exp(-eps*s2)
   return Tl,T,rv
res={1e-3:[],1e-4:[]}; resTI={1e-3:[],1e-4:[]}; ratios=[]
for st in S:
   T,a,b,dg,beta,s1,s2=st
   # normalise direction so that max(|T_l-T_g|/T,|T_I-T_g|/T,|F_C|/(RvT)) = eps (leading order, measured at eps=1e-4)
   Tl,Tg,rv=fl(st,1e-4)
   TI,md,dI=plane_ab(Tl,Tg,rv,a,b,D/dg,beta,False)
   FC=Rv*Tg*np.log(psat(Tg)/(rv*Rv*Tg))
   m=max(abs(Tl-Tg)/T,abs(TI-Tg)/T,abs(FC)/(Rv*T))/1e-4
   st2=(T,a,b,dg,beta,s1/m,s2/m)
   for eps in (1e-3,1e-4):
      Tl,Tg,rv=fl(st2,eps)
      q1,m1=closure("FULL",Tl,Tg,rv,a,b,dg,beta,False); q2,m2=closure("NL",Tl,Tg,rv,a,b,dg,beta,False)
      res[eps].append((abs(q1-q2)/abs(q2),abs(m1-m2)/abs(m2)))
      q3,m3=closure("TI",Tl,Tg,rv,a,b,dg,beta,False); resTI[eps].append((abs(q3-q2)/abs(q2),abs(m3-m2)/abs(m2)))
      if eps==1e-3:
         TI,_,_=plane_ab(Tl,Tg,rv,a,b,D/dg,beta,False); ratios.append(max(abs(Tl-Tg)/T,abs(TI-Tg)/T,abs(Rv*Tg*np.log(psat(Tg)/(rv*Rv*Tg)))/(Rv*T))/eps)
r3=np.array(res[1e-3]); r4=np.array(res[1e-4])
for k,lab in ((0,"q"),(1,"mdot")):
   p=np.log10(r3[:,k]/r4[:,k])
   print("CHECK1 %-4s: rel diff eps=1e-3 max %.3e median %.3e | eps=1e-4 max %.3e median %.3e | per-state exponent min %.3f median %.3f max %.3f, %d/%d states in [0.9,1.1]"%(lab,r3[:,k].max(),np.median(r3[:,k]),r4[:,k].max(),np.median(r4[:,k]),p.min(),np.median(p),p.max(),((p>=0.9)&(p<=1.1)).sum(),len(p)))
pmax=np.log10(np.maximum(r3[:,0],r3[:,1]).max()/np.maximum(r4[:,0],r4[:,1]).max()); pmed=np.log10(np.median(np.maximum(r3[:,0],r3[:,1]))/np.median(np.maximum(r4[:,0],r4[:,1])))
print("CHECK1 exponent of max-over-states (q,mdot) error: %.3f ; of median: %.3f ; achieved max(|dTl|,|TI-Tg|,|FC|/RvT)/eps over states at eps=1e-3: min %.2f max %.2f"%(pmax,pmed,min(ratios),max(ratios)))

t3=np.array(resTI[1e-3]); t4=np.array(resTI[1e-4])
for k,lab in ((0,"q"),(1,"mdot")):
   p=np.log10(t3[:,k]/t4[:,k])
   print("EXTRA FULL-TI vs NL %-4s: rel diff eps=1e-3 max %.3e median %.3e | eps=1e-4 max %.3e median %.3e | exponent min %.3f median %.3f max %.3f"%(lab,t3[:,k].max(),np.median(t3[:,k]),t4[:,k].max(),np.median(t4[:,k]),p.min(),np.median(p),p.max()))
print("EXTRA mean of Rv*T/L over states (size of the Rv*theta vs L*theta/T term): %.3f"%np.mean([Rv*st[0]/L for st in S]))

def mod(Tl,Tg,rv,a,b,dg,beta):
   g,_=gsec(Tg,rv*Rv*Tg,rv,dg,beta,False); FT=Tl-Tg; FC=Rv*Tg*np.log(psat(Tg)/(rv*Rv*Tg)); c=L/Tg-Rv
   th=(a*FT-L*g*FC)/(a+b+L*g*c); return a*(FT-th),g*(FC+c*th)
for eps in (1e-3,1e-4):
   r=[]
   for st in S:
      T,a,b,dg,beta,s1,s2=st; Tl=T*(1+eps*s1); rv=rhosat(T)*np.exp(-eps*s2)
      q2,m2=closure("NL",Tl,T,rv,a,b,dg,beta,False); q1,m1=mod(Tl,T,rv,a,b,dg,beta); r.append((abs(q1-q2)/abs(q2),abs(m1-m2)/abs(m2)))
   r=np.array(r); print("DIAGNOSTIC (not a variant) FULL with L/T replaced by L/T-Rv in Phi vs NL, eps=%g: max q %.2e mdot %.2e"%(eps,r[:,0].max(),r[:,1].max()))
