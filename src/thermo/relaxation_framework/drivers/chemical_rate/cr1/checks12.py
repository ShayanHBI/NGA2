import numpy as np
from cr1 import *
rng=np.random.default_rng(12345)
maxrel=0.0; minS=1e300; nneg=0; N=100; minSrel=1e300
for _ in range(N):
   Tg=rng.uniform(280,400); Tl=Tg+rng.uniform(-30,30); rv=rhosat(Tg)*rng.uniform(0.05,3.0)
   alpha=rng.uniform(0.1,0.9); dx=10**rng.uniform(-4.5,-3.2); sigma=rng.uniform(0.04,1.0)
   a=k_l/(alpha*dx/2); dg=(1-alpha)*dx/2; b=k_g/dg
   q,md,FT,FC,g=rates(Tl,Tg,rv,a,b,dg,beta_of(sigma),"FULL")
   # explicit plane problem, unknowns [q_l,q_g,mdot,theta], theta=T_I-T_g
   M=np.array([[1,0,0,a],[0,1,0,-b],[0,0,1,-g*L/Tg],[1,-1,-L,0.0]]); rhs=np.array([a*FT,0,g*FC,0])
   ql,qg,mdx,th=np.linalg.solve(M,rhs)
   maxrel=max(maxrel,abs(ql-q)/abs(ql),abs(mdx-md)/abs(mdx))
   S=q*FT/(Tl*Tg)+md*FC/Tg
   minS=min(minS,S); nneg+=(S<0)
   minSrel=min(minSrel,S/(abs(q*FT/(Tl*Tg))+abs(md*FC/Tg)))
print("CHECK1 max rel diff (q,mdot) over %d states: %.3e"%(N,maxrel))
print("CHECK2 entropy production min over %d states: %.3e, negatives: %d, min S/(sum|terms|): %.3e"%(N,minS,nneg,minSrel))
