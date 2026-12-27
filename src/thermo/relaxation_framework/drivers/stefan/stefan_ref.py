import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.integrate import solve_ivp
# fluid pair of examples/stefan/input
gl,pinf,cvl,ql,qpl=1.8,1.767642777777778e7,222.2222222222222,-1.1e5,1237.526939189342
gv,cvv,qv,qpv=1.254233036498181,159.46,0.,0.
k,Ts,dT=1.,500.,5.
cpl,cpv=gl*cvl,gv*cvv; Rv=cpv-cvv
mul=lambda p,T:cpl*T-T*(cvl*np.log(T**gl/(p+pinf)**(gl-1))+qpl)+ql
muv=lambda p,T:cpv*T-T*(cvv*np.log(T**gv/p**(gv-1))+qpv)+qv
psat=lambda T:brentq(lambda p:mul(p,T)-muv(p,T),1e3,1e6)
ps=psat(Ts); h=cpv*Ts+qv-cpl*Ts-ql; rv=ps/(Rv*Ts); rl=(ps+pinf)/((gl-1)*cvl*Ts)
dp=(psat(Ts+.01)-psat(Ts-.01))/.02
St=cpv*dT/h; lam=brentq(lambda x:x*np.exp(x*x)*erf(x)-St/np.sqrt(np.pi),1e-6,2)
al=k/(rv*cpv); t0=(4e-4/2/lam)**2/al
print(f'psat {ps:.6e} rho_v {rv:.4f} rho_l {rl:.3f} h {h:.4e} dp/dT {dp:.3f} St {St:.4f} lam {lam:.5f} alpha {al:.4e} t0 {t0:.5e}')
# kinetic resistance of the plane (cr_kin): p_v^e-p_v = m sqrt(2 pi R T)(2-e)/(2e)
for e in (1.,1.9,1.99,1.999):
    Rk=np.sqrt(2*np.pi*Rv*Ts)*(2-e)/(2*e)/dp/h
    print(f'eps {e}: kinetic resistance {Rk:.3e} m2K/W, over delta/k at 4e-4 m: {Rk*k/4e-4:.4f}, at 1e-3 m: {Rk*k/1e-3:.4f}')
# Variable vapor density at constant p (rho*T const): Lagrangian similarity solution, tau=T/Ts, eta=m/(2 rho_v sqrt(alpha t))
B=cpv*Ts/h
def shoot(L,g0):
    s=solve_ivp(lambda e,y:[y[0]*y[1],-2*e*y[0]*y[1],y[0]],[0,L],[1+dT/Ts,g0,0],rtol=1e-11,atol=1e-13)
    return s.y[:,-1]
def res(L):
    g0=brentq(lambda g:shoot(L,g)[0]-1,-1,-1e-6); y=shoot(L,g0); return L+B*y[0]*y[1]/2
L=brentq(res,.1,.4)
g0=brentq(lambda g:shoot(L,g)[0]-1,-1,-1e-6); X=shoot(L,g0)[2]
print(f'constant rho_v: lam {lam:.6f}; variable rho_v: mass {L:.6f} ({L/lam-1:+.3%}), position {X:.6f} ({X/lam-1:+.3%})')
for x0,x1 in ((4e-4,1e-3),(1e-4,4e-4)):
    ta,tb=[(x/2/lam)**2/al for x in (x0,x1)]
    print(x0,x1,'t',f'{ta:.4e} {tb:.4e}',[f'nx{n}: {(tb-ta)/d:.0f}' for n,d in ((50,2.5e-8),(100,1.25e-8),(200,3.125e-9))])
