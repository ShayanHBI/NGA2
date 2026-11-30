"""Sembian et al. 2016 eq. (1) planar blast in 1D (MUSCL-Hancock/HLLC, ideal gas g=1.4, wall at x=0), tabulated for the 2D column case.
Case frame: x=x1-xc (column centre xc=200 mm). Table: initial profile on [xlo,xhi] when the front reaches xc-R-gap, and an (x,t) strip at the
x-low boundary for the inflow ghosts. Usage: python gen_tables.py pHP out_file"""
import numpy as np, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from blast1d import prim2cons, cons2prim, hllc, minmod, g
def main(pHP,out,xc=0.2,R=0.011,gap=1e-3,xlo=-0.048,xhi=0.026,strip=(-0.054,-0.0475),dx=10e-6,tspan=40e-6,dts=0.05e-6,p0=1.01e5,r0=1.17):
    rhoHP=pHP*580.7/5e7; L=xc+xhi+0.01; n=int(round(L/dx)); x=(np.arange(n)+0.5)*dx
    hp=(x>1.5e-3)&(x<=2.5e-3); U=prim2cons(np.where(hp,rhoHP,r0),0*x,np.where(hp,pHP,p0)); t=0.0
    xs_lo,xs_hi=xc+strip[0],xc+strip[1]; si=(x>=xs_lo-dx)&(x<=xs_hi+dx)
    t0=None; rows=[]; probe=[]; ip=int(xc/dx)
    while True:
        r,u,p=cons2prim(U); c=np.sqrt(g*p/r); dt=0.5*dx/np.max(abs(u)+c)
        if t0 is not None and len(rows)>0: dt=min(dt,t0+len(rows)*dts-t) if t0+len(rows)*dts-t>1e-15 else dt
        W=[np.concatenate(([q[1],q[0]],q,[q[-1],q[-1]])) for q in (r,u,p)]; W[1][0]=-u[1]; W[1][1]=-u[0]
        Wp=[(q[1:-1],minmod(q[1:-1]-q[:-2],q[2:]-q[1:-1])) for q in W]
        (rr,sr),(uu,su),(pp,sp)=Wp
        rt=-(uu*sr+rr*su)*0.5*dt/dx; ut=-(uu*su+sp/rr)*0.5*dt/dx; pt=-(uu*sp+g*pp*su)*0.5*dt/dx
        F=hllc((rr+rt+0.5*sr)[:-1],(uu+ut+0.5*su)[:-1],(pp+pt+0.5*sp)[:-1],(rr+rt-0.5*sr)[1:],(uu+ut-0.5*su)[1:],(pp+pt-0.5*sp)[1:])
        U=U-dt/dx*(F[:,1:]-F[:,:-1]); t+=dt
        r,u,p=cons2prim(U)
        if t0 is None:
            i=np.nonzero(p>1.05*p0)[0]; xf=x[i[-1]] if len(i) else 0.0
            if xf>=xc-R-gap:
                t0=t; m=(x>=xc+xlo-2*dx)&(x<=xc+xhi+2*dx); prof=np.c_[x[m]-xc,r[m],u[m],p[m]]
        if t0 is not None:
            if t>=t0+len(rows)*dts-1e-15: rows.append((t-t0,r[si].copy(),u[si].copy(),p[si].copy()))
            probe.append((t-t0,p[ip]))
            if t-t0>tspan: break
    xsr=x[si]-xc
    with open(out,'w') as f:
        f.write("# Sembian 2016 eq.(1) planar blast, pHP=%.6e Pa rhoHP=%.6e kg/m3, case x=x1-%.3f m, front at x=%.4f m at t=0\n"%(pHP,rhoHP,xc,-R-gap))
        f.write("%d\n"%len(prof))
        for q in prof: f.write("%.10e %.10e %.10e %.10e\n"%tuple(q))
        f.write("%d %d\n"%(len(xsr),len(rows)))
        f.write(" ".join("%.10e"%v for v in xsr)+"\n")
        for (tt,rr_,uu_,pp_) in rows:
            f.write("%.10e\n"%tt); f.write(" ".join("%.10e"%v for v in rr_)+"\n"); f.write(" ".join("%.10e"%v for v in uu_)+"\n"); f.write(" ".join("%.10e"%v for v in pp_)+"\n")
    np.savetxt(out+'.probe200',np.array(probe),header='t [s] since table t=0, p at x=0 (column centre, no column) [Pa]')
    print(out,"rows",len(rows),"profile",len(prof))
if __name__=="__main__": main(float(sys.argv[1]),sys.argv[2])
