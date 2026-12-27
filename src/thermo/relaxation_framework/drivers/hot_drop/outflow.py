# Leveque layer u=a*y with a wall outflow v_w ~ x^(-1/3): th''+(3 eta^2-f)th'=0, f=B*th'(0) (energy balance at the wall, k dT/dy = rho v_w L)
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
g=lambda f:1/quad(lambda e:np.exp(-e**3+f*e),0,12)[0]
g0=g(0.)
def F(B): f=brentq(lambda f:f-B*g(f),0,5); return g(f)/g0
# direct check: finite-difference solution of the ODE at B=0.211
B=.211; f=B*F(B)*g0; from scipy.integrate import solve_bvp
s=solve_bvp(lambda x,y:np.vstack((y[1],-(3*x**2-f)*y[1])),lambda a,b:np.array([a[0],b[0]-1]),np.linspace(0,4,400),np.vstack((np.tanh(np.linspace(0,4,400)),np.ones(400))),tol=1e-9)
print('gamma',g0,'F(0.211)=%.4f ODE %.4f'%(F(B),s.y[1,0]/g0),'film ln(1+B)/B %.4f'%(np.log(1+B)/B),'exp (1+B)^-0.7 %.4f'%((1+B)**-.7))
for Re,Nu,cold in ((125,7.07,None),(1249,20.83,None)):
    n=2+.57*Re**.5*.7**(1/3); print(Re,'no-outflow corr %.2f, eq13 %.2f, run %.2f: run/no-outflow %.3f, run*F %.2f to eq13 %+.1f%%'%(n,n*(1+B)**-.7,Nu,Nu/n,Nu*F(B),100*(Nu*F(B)/(n*(1+B)**-.7)-1)))
