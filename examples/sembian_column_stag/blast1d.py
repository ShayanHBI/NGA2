"""Planar blast of Sembian et al. (2016) eq. (1) in 1D, tabulated as the initial gas state of the column case.
MUSCL-Hancock + HLLC, ideal gas g=1.4, reflecting wall at x1=0, slab 1.5 mm < x1 <= 2.5 mm at 300 K, ambient 1.01 bar, 1.17 kg/m3.
Eq. (1) as printed (500 bar) gives Ma 2.31 at 200 mm; the slab pressure is calibrated so the front has the target Mach number at
x1=200 mm (Table I); the decay is the eq. (1) blast family (matches the computed trace of their Fig. 5 within 1 % of peak over 25 us).
Usage: python blast1d.py Ma out_file [gap]   (front gap upstream of the column at t=0 [m], default 15e-3: the start-up error of the 2D scheme decays before contact;
writes: header line, n, then n rows x[m, case frame] rho[kg/m3] u[m/s] p[Pa])"""
import numpy as np, sys
g=1.4; p0=1.01e5; r0=1.17; THP=5e7/580.7          # p/rho of the eq. (1) slab
def prim2cons(r,u,p): return np.array([r,r*u,p/(g-1)+0.5*r*u*u])
def cons2prim(U): r=U[0]; u=U[1]/r; return r,u,(g-1)*(U[2]-0.5*r*u*u)
def flux(r,u,p): return np.array([r*u,r*u*u+p,(p/(g-1)+0.5*r*u*u+p)*u])
def hllc(rL,uL,pL,rR,uR,pR):
    cL=np.sqrt(g*pL/rL); cR=np.sqrt(g*pR/rR); SL=np.minimum(uL-cL,uR-cR); SR=np.maximum(uL+cL,uR+cR)
    Ss=(pR-pL+rL*uL*(SL-uL)-rR*uR*(SR-uR))/(rL*(SL-uL)-rR*(SR-uR))
    UL=prim2cons(rL,uL,pL); UR=prim2cons(rR,uR,pR); FL=flux(rL,uL,pL); FR=flux(rR,uR,pR)
    def star(r,u,p,S,U): return r*(S-u)/(S-Ss)*np.array([np.ones_like(r),Ss,U[2]/r+(Ss-u)*(Ss+p/(r*(S-u)))])
    return np.where(SL>=0,FL,np.where(Ss>=0,FL+SL*(star(rL,uL,pL,SL,UL)-UL),np.where(SR>0,FR+SR*(star(rR,uR,pR,SR,UR)-UR),FR)))
def minmod(a,b): return np.where(a*b>0,np.sign(a)*np.minimum(abs(a),abs(b)),0.0)
def blast(pHP,L,dx,stop):
    """Advance until stop(t,x,r,u,p,xfront) returns True; returns the state then and the front history."""
    n=int(round(L/dx)); x=(np.arange(n)+0.5)*dx; hp=(x>1.5e-3)&(x<=2.5e-3)
    U=prim2cons(np.where(hp,pHP/THP,r0),0*x,np.where(hp,pHP,p0)); t=0.0; front=[]
    while True:
        r,u,p=cons2prim(U); dt=0.5*dx/np.max(abs(u)+np.sqrt(g*p/r))
        W=[np.concatenate(([q[1],q[0]],q,[q[-1],q[-1]])) for q in (r,u,p)]; W[1][0]=-u[1]; W[1][1]=-u[0]
        (rr,sr),(uu,su),(pp,sp)=[(q[1:-1],minmod(q[1:-1]-q[:-2],q[2:]-q[1:-1])) for q in W]
        rt=-(uu*sr+rr*su)*0.5*dt/dx; ut=-(uu*su+sp/rr)*0.5*dt/dx; pt=-(uu*sp+g*pp*su)*0.5*dt/dx
        F=hllc((rr+rt+0.5*sr)[:-1],(uu+ut+0.5*su)[:-1],(pp+pt+0.5*sp)[:-1],(rr+rt-0.5*sr)[1:],(uu+ut-0.5*su)[1:],(pp+pt-0.5*sp)[1:])
        U=U-dt/dx*(F[:,1:]-F[:,:-1]); t+=dt; r,u,p=cons2prim(U)
        i=np.nonzero(p>1.05*p0)[0]; xf=x[i[-1]] if len(i) else 0.0; front.append((t,xf))
        if stop(t,x,r,u,p,xf): return x,r,u,p,np.array(front)
def mach200(pHP,dx=20e-6):
    *_,f=blast(pHP,0.215,dx,lambda t,x,r,u,p,xf: xf>0.205)
    m=abs(f[:,1]-0.2)<2e-3; return np.polyfit(f[m,0],f[m,1],1)[0]/np.sqrt(g*p0/r0)
def calibrate(Ma):
    lo,hi=(2e7,2e8) if Ma>2 else (5e6,5e7); flo=mach200(lo)-Ma; fhi=mach200(hi)-Ma
    for it in range(20):
        p=np.exp(np.log(lo)-flo*(np.log(hi)-np.log(lo))/(fhi-flo)); f=mach200(p)-Ma
        if abs(f)<2e-4: return p
        if f*flo>0: lo,flo=p,f
        else: hi,fhi=p,f
    return p
if __name__=="__main__":
    Ma=float(sys.argv[1]); out=sys.argv[2]; xc=0.2; R=0.011; xlo,xhi=-0.065,0.030; dx=10e-6
    gap=float(sys.argv[3]) if len(sys.argv)>3 else 15e-3
    pHP=calibrate(Ma)
    x,r,u,p,f=blast(pHP,xc+xhi+0.01,dx,lambda t,x,r,u,p,xf: xf>=xc-R-gap)
    m=(x>=xc+xlo)&(x<=xc+xhi)
    with open(out,'w') as fo:
        fo.write("# Sembian 2016 eq.(1) blast, Ma=%.3f at 200 mm, pHP=%.6e Pa, rhoHP=%.6e kg/m3; column centre at x=0 (x1=200 mm), front at x=%.4f m\n"%(Ma,pHP,pHP/THP,-R-gap))
        fo.write("%d\n"%m.sum())
        for q in zip(x[m]-xc,r[m],u[m],p[m]): fo.write("%.10e %.10e %.10e %.10e\n"%q)
    print("Ma=%.3f pHP=%.6e Pa, peak p behind front %.4f bar"%(Ma,pHP,p.max()/1e5))
