# Lead's design check of the 1D evaporation/condensation case: conventional and EOS-density similarity solutions
import numpy as np
from scipy.special import erf
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
R,cp,L,p,k,Le=40.,2000.,1e5,1e5,1.,0.85
TI=500.; YI=0.4; rho0=p/(R*TI); a0=k/(rho0*cp)
f=lambda l: np.sqrt(np.pi)*l*np.exp(l*l)*(1+erf(l))
def conv(Yinf):
    B=(YI-Yinf)/(1-YI); lv=brentq(lambda l:f(l)-B,-3,3); lam=lv/np.sqrt(Le)
    return lam,TI+f(lam)*L/cp,B
def shoot(M,full=False,eta=9.):
    # independent variable s=distance from the interface in units of 2 sqrt(a0 t), into the gas; z=[m,T,q=T',Y,g=Y'] (derivatives in eta)
    rhs=lambda s,z:[-p/(R*z[1])/rho0,-z[2],2*z[0]*z[2],-z[4],2*Le*z[0]*z[4]]
    z0=[M,TI,-2*M*L/cp,YI,2*Le*M*(1-YI)]
    r=solve_ivp(rhs,[0,eta],z0,rtol=1e-11,atol=1e-13,dense_output=full)
    return r
def eos(Yinf,l0):
    M=brentq(lambda M:shoot(M).y[3,-1]-Yinf,0.7*l0,1.3*l0,xtol=1e-13)
    r=shoot(M,True); z=r.y[:,-1]; rinf=p/(R*z[1])/rho0
    lam=z[0]/rinf+9.   # far gas at rest: m=rho*eta
    return lam,M,z[1]
for n,Y in (('evap',0.),('cond',0.7)):
    l,Ti,B=conv(Y); le,M,Te=eos(Y,l)
    S=max(Y,1e-30)*1/(YI*np.exp(-L/R*(1/Ti-1/TI)))
    print(n,'B',B,'conv lam',l,'Tinf',Ti,'| eos lam',le,'M/rho0',M,'Tinf',Te,'S_inf',S)
