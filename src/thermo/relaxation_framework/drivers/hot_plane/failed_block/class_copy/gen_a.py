import sys,os,numpy as np
sys.dont_write_bytecode=True
HP="/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/hot_plane"; sys.path.insert(0,HP)
import hotv
from evap import QPV,RA,B,CL,QL,Pi,Gl_
from film import RV,GV,CV,QV
print("constants: Gl %r Pi %r B %r CL %r QL %r CV %r GV %r QV %r QPV %r RV %r RA %r"%tuple(float(v) for v in (Gl_,Pi,B,CL,QL,CV,GV,QV,QPV,RV,RA)))
d=1e-4
T=[(a,b,.01,1e5,3e-5/d,.65/d,.03/d) for a,b in ((300,340),(330,400),(350,600),(350,900),(350,1800))]
N=1000; g=np.random.default_rng(1); u=g.uniform; Tl=u(280,450,N); Tg=np.exp(u(np.log(280),np.log(2000),N)); Y=np.minimum(10**u(-6,0,N),.9999); p=10**u(4.7,6.7,N); L=10**u(-7,-3,N)
kap=3e-5/L*10**u(-.5,.5,N); Ul=.65/L*10**u(-1.5,1.5,N); Ug=.03/L*10**u(-.5,.5,N)*(Tg/300)**.7
X=[np.concatenate([np.array([float(t[i]) for t in T]),v]) for i,v in enumerate((Tl,Tg,Y,p,kap,Ul,Ug))]
R=hotv.plane(*X)
r=R["r"]; rT,rTC,rCT,rC=r[0,0],r[0,1],r[1,0],r[1,1]
np.savetxt(sys.argv[1],np.array(X+[R["m"],R["T"],R["Ql"],rT,rTC,rCT,rC]).T,fmt="%.17e")
