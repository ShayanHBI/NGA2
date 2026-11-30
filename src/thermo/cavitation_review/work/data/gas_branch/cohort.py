# Independent check: per-nucleus cohort integration of the same 0D ramp (bins in R0), vs the class moments (gas_check_ramp.txt);
# and the class sweep (counts, moments, exponent) vs direct quadrature of Pardo-Vigil eqs. 38, 40-42
import numpy as np, sys
from scipy.integrate import quad
from scipy.optimize import brentq
hdr=open('gas_check_ramp.txt').readline().split('=')[1].split()
psat,rho,K,S,p0=map(float,hdr); dp0=p0-psat
def sB(R0): pG0=dp0+2*S/R0; Rc=np.sqrt(3*pG0*R0**3/(2*S)); return 4*S/(3*Rc),Rc
cases={'mono':(1e9,0.,1.3e-6,1.7e-6,2e3),'b4':(1e12,4.,1e-7,1e-4,2e3),'b6p2':(1e12,6.2,1e-7,1e-4,2e3),'b4r3':(1e10,4.,1e-8,1e-5,1e3),'b4r4':(1e10,4.,1e-8,1e-5,1e4),'b6r3':(1e12,6.2,1e-8,1e-5,1e3),'b6r4':(1e12,6.2,1e-8,1e-5,1e4)}
# sweep
sw=np.array([l.split()[1:] for l in open('gas_check_sweep.txt') if not l.startswith('#')],float)
lab=[l.split()[0] for l in open('gas_check_sweep.txt') if not l.startswith('#')]
for c,(N,b,Rl,Rh,ed) in list(cases.items())[:3]:
    a=N/quad(lambda R:R**-b,Rl,Rh)[0]; err=[0,0,0,0,0]
    rows=sw[[i for i,l in enumerate(lab) if l==c]]
    for s,g0,g1,g2,g3,mg in rows:
        if sB(Rh)[0]>=s: R1=Rh
        elif sB(Rl)[0]<=s: R1=Rl
        else: R1=brentq(lambda R:sB(R)[0]-s,Rl,Rh,xtol=1e-20,rtol=1e-14)
        ex=[quad(lambda R:a*R**-b*sB(R)[1]**k,R1,Rh,epsrel=1e-12,limit=200)[0] if R1<Rh else 0 for k in range(4)]
        for k,g in enumerate([g0,g1,g2,g3]):
            if ex[k]>0: err[k]=max(err[k],abs(g/ex[k]-1))
        # exponent by central difference of the count
        if 0<ex[0]<a*quad(lambda R:R**-b,Rl,Rh)[0]*(1-1e-9):
            h=1e-4; f=lambda ss: quad(lambda R:a*R**-b,(brentq(lambda R:sB(R)[0]-ss,Rl,Rh,xtol=1e-20,rtol=1e-14) if sB(Rl)[0]>ss>sB(Rh)[0] else (Rl if ss>=sB(Rl)[0] else Rh)),Rh,epsrel=1e-12)[0]
            fd=(np.log(f(s*(1+h)))-np.log(f(s*(1-h))))/(np.log(1+h)-np.log(1-h))
            err[4]=max(err[4],abs(mg/fd-1))
    print(f"sweep {c}: max rel err G0..G3 {err[0]:.1e} {err[1]:.1e} {err[2]:.1e} {err[3]:.1e}, mg {err[4]:.1e}")
# ramp: cohort integration with the same step rule (activation at step start, growth at v(s) over dt)
lines=open('gas_check_ramp.txt').read().split('# case ')[1:]
for blk in lines:
    c=blk.split()[0]; N,b,Rl,Rh,ed=cases[c]
    dat=np.array([l.split()[1:] for l in blk.splitlines()[1:] if not l.startswith('#')],float)
    gate=[l for l in blk.splitlines() if l.startswith('# gate')]
    if dat.ndim<2: continue
    a=N/quad(lambda R:R**-b,Rl,Rh)[0]
    edges=np.geomspace(Rl,Rh,20001); Rm=np.sqrt(edges[1:]*edges[:-1]); nb=a*np.diff(edges)*Rm**-b
    sb,Rc=sB(Rm); R=np.zeros_like(Rm); act=np.zeros(len(Rm),bool)
    dt=1e-10/max(1,ed/2e3); t=0; smax=0; out=[]
    for n in range(1,4000001):
        al=4*np.pi/3*np.sum(nb*R**3); s=K*(ed*t-al)
        if s<=0 and t>0 and smax>0: break
        if s>0:
            new=(~act)&(sb<s); R[new]=Rc[new]; act|=new
            R[act]+=np.sqrt(2*s/(3*rho))*dt; smax=max(smax,s)
        t+=dt
        if n%200==0: out.append((t,s,4*np.pi/3*np.sum(nb*R**3)))
        if s<0.5*smax: break
    out=np.array(out); m=min(len(out),len(dat))
    print(f"ramp {c}: class peak s {dat[:,1].max()/1e6:.4f} MPa, cohort peak {out[:,1].max()/1e6:.4f} MPa, max |d alpha|/alpha_max {np.abs(out[:m,2]-dat[:m,2]).max()/dat[:,2].max():.1e}; {gate[0] if gate else 'no gate'}")
