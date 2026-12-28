# 1D linear acoustics by exact characteristic shift (CFL=1), planar pulse reflecting at a free surface.
# ref: nucleation (sites) + inertial growth. thr: p_cav(T,E) with instantaneous relief, E=div u+c|dp/dx|/K.
import numpy as np
from scipy.optimize import brentq
kB,h,NA=1.380649e-23,6.62607e-34,6.02214e23
T=293.15; K,rho=2.19e9,998.; c=np.sqrt(K/rho)
tau=1-T/647.096; sig=235.8e-3*tau**1.256*(1-.625*tau); Psi=.4869-6.1425e-4*T; m1=18.015e-3/NA
L0=np.log(998/m1*np.sqrt(2*Psi*sig/np.pi/m1)*8.65e-17)
s0=np.sqrt(16*np.pi*(Psi*sig)**3/(3*kB*T*L0)); n0=3.99e15; J0=n0*kB*T/h; L=np.log(J0*8.65e-17)
def law(E,held=False):   # E = total rate; held: 8 pi u^3 J = (3/32) m E b^3
    def g(ls):
        s=np.exp(ls); m=2*L*(s0/s)**2; b=m*K*E/s
        return np.log(8*np.pi)+1.5*np.log(2*s/3/rho)+np.log(J0)-L*(s0/s)**2-np.log(E*b**3)-(np.log(3*m/32) if held else 0)
    if g(np.log(3e8))<0: return 3e8
    return np.exp(brentq(g,np.log(2e6),np.log(3e8)))
Et=np.logspace(-2,10,400); St=np.array([law(e) for e in Et])
def run(e,mode,dx=1e-6,w=20e-6,P0=100e6,H=1.0e-3,fac=1.,noise=0.):
    rng=np.random.default_rng(1)
    n=int(H/dx); dt=dx/c; x=(np.arange(n)+.5)*dx; r=K*e
    ln=P0/r*c   # tail length
    front=H-w-5*dx
    A=np.where(x<front,P0-(front-x)/ln*P0,np.clip(P0*(1-(x-front)/w),0,None)); A=np.where(x<front-ln,0,A)
    B=np.zeros(n); N=np.zeros(n);M1=N.copy();M2=N.copy();al=N.copy();op=np.zeros(n,bool)
    W=[];pmin=0.;first=None
    for it in range(int(2.2*H/dx)):
        tail=max(P0-(front+ (it+1)*dx)/ln*P0,0) if front<ln else 0   # incoming tail at the left end
        As=A[-1]; A=np.r_[tail,A[:-1]]; B=np.r_[B[1:],-As]; W.append(As); p=A+B
        pmin=min(pmin,p.min()); d=np.zeros(n)
        if mode=='ref':
            s=np.clip(-p,0,None); a=s>1e5; U=np.where(a,np.sqrt(2*s/3/rho),0); J=np.where(a,J0*np.exp(-L*(s0/np.maximum(s,1e5))**2),0)
            M2n=M2+dt*2*U*M1; M1n=M1+dt*U*N; N=N+dt*J; M1=M1n; M2=M2n
            sn=np.where(a,np.clip(np.sqrt(s)-K*2*np.pi*M2*np.sqrt(2/3/rho)*dt,0,None)**2,s); d=np.where(a,s-sn,0)
        else:
            if mode=='T': S=s0
            else:
                Ap=np.gradient(A,dx);Bp=np.gradient(B,dx); E=fac*2*c/K*np.maximum(np.maximum(Ap,-Bp),0)*np.exp(noise*rng.standard_normal(n))
                S=np.maximum(np.interp(np.log(np.maximum(E,1e-2)),np.log(Et),St),s0)
            new=(~op)&(-p>S)
            if new.any() and first is None: first=(it*dt*1e9,(H-x[new][-1])*1e6,-p[new].min()/1e6)
            op|=new; d=np.where(op,-p,0); da=d/K; al2=np.clip(al+da,0,None); d=np.where(op,(al2-al)*K,0); al=al2
        A=A+d/2;B=B+d/2
    W=np.array(W); i=W.argmax(); q=W[i:]
    # pull-back minimum: running minimum at the first later rise above it by 1 MPa
    rm=np.minimum.accumulate(q); k=np.where(q>rm+1e6)[0]; j=q[:k[0]].argmin() if len(k) else q.argmin()
    return (P0-q[j])/1e6,-pmin/1e6,first
if __name__=='__main__':
    print('s_cav %.1f MPa c %.0f L %.1f'%(s0/1e6,c,L))
    ex={2:(9e4,42),3:(5e4,41),5:(5e4,46),6:(1.4e5,44),7:(1e5,39)}
    for t,(e,me) in ex.items():
        o=['test %d e %.1e meas %d | law(e) %.1f law(2e) %.1f held %.1f'%(t,e,me,law(e)/1e6,law(2*e)/1e6,law(2*e,True)/1e6)]
        for mode in ('ref','T','E'):
            for dx in (2e-6,1e-6,.5e-6):
                a,b,f=run(e,mode,dx=dx); o.append('%s dx%.1f Ps %.1f max %.1f'%(mode,dx*1e6,a,b)+(' first t%.0fns z%.0fum s%.1f'%f if f else ''))
        print('\n   '.join(o))
