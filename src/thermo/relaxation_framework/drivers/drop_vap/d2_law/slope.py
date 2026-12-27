import sys; sys.path.insert(0,'/Users/shayanhbi/Repositories/NGA2/examples/drop_vap')
import numpy as np, dataclasses
import water_model as W
f='/Users/shayanhbi/Repositories/NGA2/examples/drop_vap/input'
q=np.array([0.95,0.9,0.8,0.7,0.5,0.3,0.1,0.05])
def case(X,re):
    d=W.read_input(f)
    return W.Case(Te=573.,Td0=float(d['Drop temperature']),R0=150e-6,re_R0=re,rho_l=X*1.226,Mv=W.MV,Ma=W.MA,Ysat=W.solver_ysat(f),hlg=8e4,D=3.752039e-5,k_l=0.0345,cp_l=1000.)
print("K* = -d(d2/d0^2)/dt / [8 rho_g D ln(1+B)/(rho_l d0^2)]  (1 = classical d2 law, unbounded, steady); K*qs = 1/(1-R/re)")
for X,re,Ng in ((1.5,3,320),(1.5,20,2400),(1000,3,320),(1000,20,2400)):
    c=case(X,re); D=c.alpha_g/c.Le
    M=W.Model(c,Nl=80,Ng=Ng).solve(2.0*X/1.5*4e-4,nout=6001,d2_stop=0.03)
    d2=M.R**2; B=M.YG/(1-M.YG); K=-np.gradient(d2,M.t); Kc=8*D/X*np.log(1+B)/(2*c.R0)**2; r=K/Kc
    j=[np.argmax(d2<=x) for x in q]
    print(f"X={X:g} re/R0={re} life={M.t[-1]:.3e} s, D*life/R0^2={D*M.t[-1]/c.R0**2:.2f}")
    print("   d2      "," ".join(f"{x:7.2f}" for x in q)); print("   K*      "," ".join(f"{r[i]:7.3f}" for i in j)); print("   K*qs    "," ".join(f"{1/(1-M.R[i]/re):7.3f}" for i in j)); print("   YG      "," ".join(f"{M.YG[i]:7.3f}" for i in j)); print("   dK/dt fall 0.7->0.1: %.3f"%(K[j[6]]/K[j[3]]))
