# Toy chain: pure reservoir P - IP face - c[n-1] - II - ... - c[0] (smallest C, owner), each cell exchanges with liquid at T_L (C_l -> inf)
# Checks: M5 steady flux = exact network with series resistance 1/C_r on receiver faces; M7 (V1) steady flux = exact
import numpy as np
TP,TL=303.15,293.15
def run(C,G,GP,Hx,mode,nstep=20000):
   n=len(C); T=np.full(n,TL)
   for s in range(nstep):
      T0=T.copy()
      def solve(T0,src):
         # cell i owns face to i+1 (i+1 has larger C), implicit with neighbour at start T; last cell implicit to P; exchange implicit
         Tn=np.empty(n)
         for i in range(n):
            a=C[i]+Hx[i]; b=C[i]*T0[i]+Hx[i]*TL+src[i]
            if i<n-1: a+=G[i]; b+=G[i]*T0[i+1]
            else: a+=GP; b+=GP*TP
            Tn[i]=b/a
         return Tn
      TA=solve(T0,np.zeros(n))
      if mode=='M5':
         T=TA.copy()
         for i in range(1,n): T[i]+=G[i-1]*(TA[i-1]-T0[i])/C[i]
      elif mode=='V1':
         S=np.zeros(n); S[1:]=G*(TA[:-1]-T0[1:])
         TB=solve(T0,S); T=TB.copy()
         for i in range(1,n): T[i]+=G[i-1]*(TB[i-1]-TA[i-1])/C[i]
      flux=GP*(TP-(TA[-1] if mode=='M5' else (TB[-1] if mode=='V1' else T[-1])))
      if mode=='J':
         # coupled implicit step, dense solve
         A=np.diag(C+Hx).astype(float); b=C*T0+Hx*TL
         for i in range(n-1): A[i,i]+=G[i]; A[i+1,i+1]+=G[i]; A[i,i+1]-=G[i]; A[i+1,i]-=G[i]
         A[-1,-1]+=GP; b[-1]+=GP*TP; T=np.linalg.solve(A,b); flux=GP*(TP-T[-1])
      if np.abs(T-T0).max()<1e-13: break
   return flux,T
def exact(C,G,GP,Hx,extra=None):
   n=len(C); A=np.diag(Hx).astype(float); b=Hx*TL
   Ge=G.copy() if extra is None else G/(1+G/extra)
   for i in range(n-1): A[i,i]+=Ge[i]; A[i+1,i+1]+=Ge[i]; A[i,i+1]-=Ge[i]; A[i+1,i]-=Ge[i]
   A[-1,-1]+=GP; b[-1]+=GP*TP; T=np.linalg.solve(A,b); return GP*(TP-T[-1])
rng=np.random.default_rng(1)
for case in range(4):
   n=2 if case<2 else 3
   C=np.sort(rng.uniform(0.05,1,n)); G=rng.uniform(0.01,0.1,n-1)*C[1:]; GP=rng.uniform(0.02,0.3)*C[-1]; Hx=rng.uniform(0.05,5,n)*C
   fe=exact(C,G,GP,Hx); fJ,_=run(C,G,GP,Hx,'J'); f5,_=run(C,G,GP,Hx,'M5'); f1,_=run(C,G,GP,Hx,'V1')
   pred=exact(C,G,GP,Hx,extra=C[1:]) if n==2 else float('nan')
   print('n=%d  G/C_r=%s  exact %.6f  J %.6f  M5 %.6f (%.3f%%)  M5 pred(series 1/C_r) %.6f  V1 %.6f (%.4f%%)'%(n,np.round(G/C[1:],3),fe,fJ,f5,100*(f5/fe-1),pred,f1,100*(f1/fe-1)))
