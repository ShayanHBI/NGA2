# One mixed cell between two staggered faces: equal-strain transport + instantaneous M, iterated midpoint vs converged vs time-resolved.
# Liquid: NASG-like (gl,pinf,b=0 after free-volume scaling), gas: ideal. SI, water/air. Neighbour pressures fixed at p0.
import numpy as np
from scipy.optimize import brentq
gl,pinf=2.35,1.0e9*0.6; gg=1.4
rl0,rg0,p0=1000.,1.2,1.0e5
Kl=gl*(p0+pinf); Kg=gg*p0; cl=np.sqrt(Kl/rl0); cg=np.sqrt(Kg/rg0)
def Mrelax(Vl,pl,Vg,pg):                       # note eq. (eos), closed cell, p_I=p*
    f=lambda p: Vl*(pl-p)/(gl*(p+pinf))+Vg*(pg-p)/(gg*p)
    a,b=min(pl,pg),max(pl,pg)
    if b-a<1e-9*abs(b): return p_id(pl,pg),Vl,Vg
    p=brentq(f,max(a,1e-6),b,xtol=1e-9,rtol=1e-14)
    dV=Vl*(pl-p)/(gl*(p+pinf)); return p,Vl+dV,Vg-dV
p_id=lambda a,b:.5*(a+b)
def cell(ag,div):                               # total strain div=dV/V of the material, equal in both phases, then back to cell volume by M
    # each phase isentropic at the same strain (end-pressure-free): p_k=(p0+pinf_k)(1+div)^-g - pinf_k
    pl=(p0+pinf)*(1+div)**(-gl)-pinf; pg=p0*(1+div)**(-gg)
    p,Vl,Vg=Mrelax((1-ag)*(1+div),pl,ag*(1+div),pg); return p,pl,pg
print('cl,cg',cl,cg,'Kl/Kg',Kl/Kg)
print('--- identity: equal strain + M  vs  Wood K_W*(-div)   (div=-1e-9)')
for ag in (.5,.1,1e-2,1e-3,1e-4):
    KW=1/((1-ag)/Kl+ag/Kg); p,pl,pg=cell(ag,-1e-9)
    print(f'ag={ag:7.0e} dp*={p-p0:.6e}  KW*strain={KW*1e-9:.6e}  gas strain amplification KW/Kg={KW/Kg:.3e}  inside [pg,pl]: {pg<=p<=pl}')
print('--- linear cell: omega*dt/2 at CFL=0.5 on max(c), and tau_B of the note')
dx=1e-5; dt=.5*dx/cl
for ag in (.5,.1,1e-2,1e-3,1e-4):
    KW=1/((1-ag)/Kl+ag/Kg); rm=(1-ag)*rl0+ag*rg0
    rf_l=.5*(rm+rl0); rf_g=.5*(rm+rg0)
    om=np.sqrt(KW*(1/rf_l+1/rf_g))/dx
    tauB=dx/KW*(rg0*cg)                         # note: gas aperture open, C/Y with Y=A/Zg
    print(f'ag={ag:7.0e} cW={np.sqrt(KW/rm):8.1f} omega*dt/2={om*dt/2:.4f}  contraction (om dt/2)^2={(om*dt/2)**2:.4f}  tau_B/dt(note, gas impedance)={tauB/dt:.3e}')
print('--- nonlinear: sub-iterations vs converged midpoint; left face closing at du, right face at rest')
def step(ag,du,nit):
    rm=(1-ag)*rl0+ag*rg0; rl=.5*(rm+rl0); rr=.5*(rm+rg0)
    uL,uR=du,0.; p=p0
    uLn,uRn=uL,uR
    for it in range(nit):
        pm=.5*(p0+p)
        uLn=uL+dt*(p0-pm)/(rl*dx); uRn=uR+dt*(pm-p0)/(rr*dx)
        div=dt*(.5*(uR+uRn)-.5*(uL+uLn))/dx
        p=cell(ag,div)[0]
    return p
def resolved(ag,du,n=4000):
    rm=(1-ag)*rl0+ag*rg0; rl=.5*(rm+rl0); rr=.5*(rm+rg0); h=dt/n; uL,uR,s,p=du,0.,0.,p0
    for _ in range(n):
        uL+=h*(p0-p)/(rl*dx); uR+=h*(p-p0)/(rr*dx); s+=h*(uR-uL)/dx; p=cell(ag,s)[0]
    return p
for ag in (.5,.1,1e-2,1e-3):
    for du in (1.,20.):
        r=[step(ag,du,n)/p0 for n in (1,2,3,4,40)]
        print(f'ag={ag:6.0e} du={du:4.0f}  p/p0: it1..4 '+' '.join(f'{x:10.4f}' for x in r[:4])+f'  conv {r[4]:10.4f}  resolved {resolved(ag,du)/p0:10.4f}')
print('--- one-step path: T*/T0 with p_I=p* vs isentrope, r=p*/pg0')
for r in (1.1,1.5,2,5,10): print(r,1+(gg-1)/gg*(r-1),r**((gg-1)/gg))
