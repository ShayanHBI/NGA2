# Closed law with the liquid properties of the solver (NASG water at T and p_sat-s_cav): all Bogach tests, the Sosikov range, sensitivities
import numpy as np
from scipy.optimize import brentq
kB,h,m=1.380649e-23,6.62607015e-34,18.015e-3/6.02214076e23
g,pinf,b,cv=1.12055,5.1911e8,7.43586e-4,3730.32
def nasg(p,T):
    rho=1/((g-1)*cv*T/(p+pinf)+b); return rho,rho*g*(p+pinf)/(rho*(1-b*rho))
def scav(T,V=8.65e-17):
    tau=1-T/647.096; sig=235.8e-3*tau**1.256*(1-.625*tau); P=.4869-6.1425e-4*T; rho=nasg(2.3e3,T)[0]
    return np.sqrt(16*np.pi*(P*sig)**3/(3*kB*T*np.log(rho/m*np.sqrt(2*P*sig/np.pi/m)*V)))
def sr(T,E,fn=1.,V=8.65e-17):
    s0=scav(T,V); rho,K=nasg(-s0,T); n0=fn*1.4e16*(9.1e13/1.4e16)**((T-273.25)/79.9); J=n0*kB*T/h; L=np.log(J*V)
    def f(x):
        s=np.exp(x); B=L*(s0/s)**2
        return np.log(8*np.pi*J/E)+1.5*np.log(2*s/3/rho)-B-3*np.log(2*B*K*E/s)
    r=np.exp(brentq(f,np.log(1e6),np.log(5e8))); B=L*(s0/r)**2; return r,4/(10.5+2*B)
if __name__=='__main__':
    print('rho,K at p_cav(20 C)',nasg(-scav(293.15),293.15))
    for t,e,q in ((2,9e4,'42.0'),(3,5e4,'41.0'),(4,2.7e4,'>38'),(5,5e4,'46'),(6,1.4e5,'44'),(7,1e5,'39'),(8,2e4,'22.5')): print('test',t,'e %.1e measured'%e,q,'law %.1f slope %.3f'%(sr(293.15,2*e)[0]/1e6,sr(293.15,2*e)[1]))
    for e in (1.8e4,5.2e4): print('0.7 C e %.1e law %.1f'%(e,sr(273.85,2*e)[0]/1e6))
    print('test 2: E/2 %.1f 2E %.1f n0/10 %.1f 10n0 %.1f V/10 %.1f 10V %.1f'%tuple(x[0]/1e6 for x in (sr(293.15,9e4),sr(293.15,3.6e5),sr(293.15,1.8e5,.1),sr(293.15,1.8e5,10),sr(293.15,1.8e5,1,8.65e-18),sr(293.15,1.8e5,1,8.65e-16))))
    print('1 MHz focus 7e4: %.1f; 1e7: %.1f 2e7: %.1f; crossover E: %.2e'%(sr(293.15,7e4)[0]/1e6,sr(293.15,1e7)[0]/1e6,sr(293.15,2e7)[0]/1e6,brentq(lambda E:sr(293.15,E)[0]-scav(293.15),1e2,1e5)))
