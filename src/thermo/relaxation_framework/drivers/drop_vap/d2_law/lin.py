import sys; sys.path.insert(0,'/Users/shayanhbi/Repositories/NGA2/examples/drop_vap')
import numpy as np, water_model as W
f='/Users/shayanhbi/Repositories/NGA2/examples/drop_vap/input'; X,re,Ng=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3])
d=W.read_input(f); c=W.Case(Te=573.,Td0=float(d['Drop temperature']),R0=150e-6,re_R0=re,rho_l=X*1.226,Mv=W.MV,Ma=W.MA,Ysat=W.solver_ysat(f),hlg=8e4,D=3.752039e-5,k_l=0.0345*X/1.5,cp_l=1000.)
M=W.Model(c,Nl=60,Ng=Ng).solve(X/1.5*4e-4,nout=6001,d2_stop=0.03); d2=M.R**2; t=M.t; K=-np.gradient(d2,t); D=c.alpha_g/c.Le
Kc=8*D/X*np.log(1/(1-M.YG[-1]))/(2*c.R0)**2
at=lambda q:np.interp(-q,-d2,K)/Kc
w=(d2<=0.9)&(d2>=0.1); p=np.polyfit(t[w],d2[w],1); dev=np.abs(np.polyval(p,t[w])-d2[w]).max()
print(f"X={X:5g} re={re:3g} life={t[-1]*1e3:8.3f} ms  K* at .9 .7 .5 .3 .1: "+" ".join(f"{at(q):.3f}" for q in (.9,.7,.5,.3,.1))+f"  max dev from straight line (0.9-0.1) {dev:.4f}")
