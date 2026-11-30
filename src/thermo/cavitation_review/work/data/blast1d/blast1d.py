"""1D planar blast of Sembian et al. 2016 eq. (1): MUSCL-Hancock + HLLC, ideal gas, reflecting wall at x=0."""
import numpy as np, sys
g=1.4; R=287.0
def prim2cons(r,u,p): return np.array([r,r*u,p/(g-1)+0.5*r*u*u])
def cons2prim(U): r=U[0]; u=U[1]/r; p=(g-1)*(U[2]-0.5*r*u*u); return r,u,p
def flux(r,u,p): E=p/(g-1)+0.5*r*u*u; return np.array([r*u,r*u*u+p,(E+p)*u])
def hllc(rL,uL,pL,rR,uR,pR):
    cL=np.sqrt(g*pL/rL); cR=np.sqrt(g*pR/rR)
    SL=np.minimum(uL-cL,uR-cR); SR=np.maximum(uL+cL,uR+cR)
    Ss=(pR-pL+rL*uL*(SL-uL)-rR*uR*(SR-uR))/(rL*(SL-uL)-rR*(SR-uR))
    FL=flux(rL,uL,pL); FR=flux(rR,uR,pR); UL=prim2cons(rL,uL,pL); UR=prim2cons(rR,uR,pR)
    def star(r,u,p,S,U):
        f=r*(S-u)/(S-Ss); E=U[2]
        return f*np.array([np.ones_like(r),Ss,E/r+(Ss-u)*(Ss+p/(r*(S-u)))])
    FsL=FL+SL*(star(rL,uL,pL,SL,UL)-UL); FsR=FR+SR*(star(rR,uR,pR,SR,UR)-UR)
    return np.where(SL>=0,FL,np.where(Ss>=0,FsL,np.where(SR>0,FsR,FR)))
def minmod(a,b): return np.where(a*b>0,np.sign(a)*np.minimum(abs(a),abs(b)),0.0)
def run(pHP=5e7,rhoHP=580.7,x0=1.5e-3,x1=2.5e-3,p0=1.01e5,r0=1.17,L=0.26,dx=20e-6,probes=(0.2,0.24),snap_xs=None,cfl=0.5,tend=None):
    n=int(round(L/dx)); x=(np.arange(n)+0.5)*dx
    hp=(x>x0)&(x<=x1); r=np.where(hp,rhoHP,r0); u=0*x; p=np.where(hp,pHP,p0)
    U=prim2cons(r,u,p); t=0.0; hist={xp:[] for xp in probes}; ip={xp:int(xp/dx) for xp in probes}
    front=[]; snap=None
    while True:
        r,u,p=cons2prim(U); c=np.sqrt(g*p/r); dt=cfl*dx/np.max(abs(u)+c)
        # ghost cells: wall at left (reflect), outflow at right
        W=[np.concatenate(([q[1],q[0]],q,[q[-1],q[-1]])) for q in (r,u,p)]; W[1][0]=-u[1]; W[1][1]=-u[0]
        Wp=[]
        for q in W:
            s=minmod(q[1:-1]-q[:-2],q[2:]-q[1:-1]); Wp.append((q[1:-1],s))
        rr,sr=Wp[0]; uu,su=Wp[1]; pp,sp=Wp[2]
        # Hancock half-step predictor in primitive form
        rt=-(uu*sr+rr*su)*0.5*dt/dx; ut=-(uu*su+sp/rr)*0.5*dt/dx; pt=-(uu*sp+g*pp*su)*0.5*dt/dx
        rL=rr+rt+0.5*sr; uL=uu+ut+0.5*su; pL=pp+pt+0.5*sp
        rR=rr+rt-0.5*sr; uR=uu+ut-0.5*su; pR=pp+pt-0.5*sp
        F=hllc(rL[:-1],uL[:-1],pL[:-1],rR[1:],uR[1:],pR[1:])
        U=U-dt/dx*(F[:,1:]-F[:,:-1]); t+=dt
        r,u,p=cons2prim(U)
        for xp in probes: hist[xp].append((t,p[ip[xp]]))
        i=np.nonzero(p>1.05*p0)[0]; xs=x[i[-1]] if len(i) else 0.0; front.append((t,xs))
        if snap_xs is not None and snap is None and xs>=snap_xs: snap=(t,x.copy(),r.copy(),u.copy(),p.copy())
        if xs>L-0.012 or (tend and t>tend): break
    return {k:np.array(v) for k,v in hist.items()},np.array(front),snap
def mach_at(front,xq,p0=1.01e5,r0=1.17,w=2e-3):
    t,xs=front[:,0],front[:,1]; m=(xs>xq-w)&(xs<xq+w)
    Us=np.polyfit(t[m],xs[m],1)[0]; return Us/np.sqrt(g*p0/r0)
if __name__=="__main__":
    for dx in [40e-6,20e-6,10e-6]:
        h,f,_=run(dx=dx)
        print("dx=%5.0f um  Ma(200mm)=%.4f Ma(240mm)=%.4f  peak p(200)=%.3f bar  peak p(240)=%.3f bar  t_arr(200)=%.1f us"%(dx*1e6,mach_at(f,0.2),mach_at(f,0.24),h[0.2][:,1].max()/1e5,h[0.24][:,1].max()/1e5,h[0.2][np.argmax(h[0.2][:,1]>1.5e5),0]*1e6))
        np.save('hist_dx%d.npy'%int(dx*1e6),np.array([h[0.2],h[0.24]],dtype=object),allow_pickle=True)
