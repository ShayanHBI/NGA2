# pk1d with bubble inertia: same 1D linear-acoustic bubbly column as pk1d.py; growth law 'qs' (model: Blake, R_c, v(s) while s>0)
# or 'rp' (full Rayleigh-Plesset from R0 at rest: isothermal gas, vapour, surface tension, viscosity), monodisperse nuclei R0
import numpy as np, sys
from multiprocessing import Pool
rho,c=998.2,1483.; K=rho*c*c; p0=101325.; pv=2339.; S=0.0727; T1=2.85e-6; mu=1e-3
def Pm1(T): tm=T/np.pi*np.arctan(np.pi*T1/T); return np.sin(np.pi*tm/T)*np.exp(-tm/T1)
def run(args):
    Pm,T,N,law=args; R0=1.5e-6; dx=10e-6; L=20e-3
    nx=int(L/dx); x=(np.arange(nx)+0.5)*dx; xf=np.arange(nx+1)*dx
    PA=Pm/Pm1(T); f=lambda xi: np.where((xi>0)&(xi<T),PA*np.sin(np.pi*xi/T)*np.exp(-xi/T1),0.)
    dt=0.4*dx/c; p=p0+f(x/c); u=-f(xf/c)/(rho*c)
    pG0=p0-pv+2*S/R0; Rc=np.sqrt(3*pG0*R0**3/(2*S)); sb=4*S/(3*Rc)
    act=np.zeros(nx,bool); R=np.full(nx,R0) if law=='rp' else np.zeros(nx); U=np.zeros(nx)
    if law=='rp':
        # nuclei inside the initial pulse start at their static equilibrium at the local pressure (Newton)
        lo=np.full(nx,1e-10); hi=np.full(nx,R0)
        for _ in range(100):
            m=np.sqrt(lo*hi); gt=(pG0*(R0/m)**3+pv-2*S/m-p)>0; lo=np.where(gt,m,lo); hi=np.where(gt,hi,m)
        R=np.sqrt(lo*hi)
    a=4*np.pi/3*N*(R**3-(R0**3 if law=='rp' else 0))    # bubble volume beyond the nucleus volume
    t=0.; ts=[]; Ls=[]; nsub_max=0; grown=np.zeros(nx,bool); ncol=0
    while t<T+3e-6:
        u[1:-1]-=dt/(rho*dx)*(p[1:]-p[:-1]); u[0]-=dt/(rho*0.5*dx)*(p[0]-p0); u[-1]=u[-2]
        p+=-K*dt/dx*(u[1:]-u[:-1])
        if law=='qs':
            s=pv-p; new=(~act)&(s>sb); act|=new; R[new]=Rc
            g=act&(s>0); R[g]+=np.sqrt(2*s[g]/(3*rho))*dt
            an=4*np.pi/3*N*R**3; p+=K*(an-a); a=an
        elif law=='in':
            sl=pv-p; new=(~act)&(sl>sb); act|=new; R[new]=Rc; U[new]=0.0
            rate=np.max(np.where(act&(R>0),np.abs(U)/np.maximum(R,1e-12)+np.sqrt(np.abs(sl)/rho+K*4*np.pi*N*R**3/rho)/np.maximum(R,1e-12),0)); ns=int(min(max(1,np.ceil(rate*dt/0.02)),20000)); nsub_max=max(nsub_max,ns); h=dt/ns
            for _ in range(ns):
                sl=pv-p; g=act&((U>0)|(sl>0))
                A1=np.where(g,(sl/rho-1.5*U*U)/np.maximum(R,1e-12),0.); Rm=R+0.5*h*U*g; Um=U+0.5*h*A1
                pm=p+K*4*np.pi/3*N*(Rm**3-R**3); A2=np.where(g,((pv-pm)/rho-1.5*Um*Um)/np.maximum(Rm,1e-12),0.)
                Rn=np.where(g,R+h*Um,R); U=np.where(g,U+h*A2,U)
                an=4*np.pi/3*N*Rn**3; p+=K*(an-a); a=an; R=Rn
                # wall at rest under compression: instantaneous collapse down to saturation, radii scaled to the remaining void
                sl=pv-p; col=act&(U<=0)&(sl<0)&(a>0)
                if col.any():
                    da=np.minimum(a,-sl/K); a2=np.where(col,a-da,a); p=np.where(col,p-K*da,p)
                    R=np.where(col,R*np.cbrt(np.where(a>0,a2/np.maximum(a,1e-300),1.0)),R); a=a2; U=np.where(col,0.0,U); ncol+=col.sum()
                    gone=col&(a2<=0); act&=~gone; R=np.where(gone,0.0,R)
        else:
            # RP sub-cycled with the bubble feedback on p (linear liquid compressibility), RK2
            rate=np.max(np.abs(U)/R+np.sqrt(3*(pG0*(R0/R)**3+np.abs(p)+K*4*np.pi*N*R**3)/rho)/R); ns=int(min(max(1,np.ceil(rate*dt/0.02)),20000)); nsub_max=max(nsub_max,ns); h=dt/ns
            for _ in range(ns):
                def acc(R_,U_,p_): return ((pv+pG0*(R0/R_)**3-2*S/R_-4*mu*U_/R_-p_)/rho-1.5*U_*U_)/R_
                A1=acc(R,U,p); Rm=R+0.5*h*U; Um=U+0.5*h*A1
                pm=p+K*4*np.pi/3*N*(Rm**3-R**3)
                A2=acc(Rm,Um,pm); Rn=R+h*Um; U=U+h*A2
                # end of a collapse: below the nucleus radius the bubble is put at rest at R0 (rebound energy radiated)
                grown|=(Rn>2*R0); col=grown&(Rn<R0)&(U<0); grown&=~col; Rn=np.where(col,R0,Rn); U=np.where(col,0.0,U); ncol+=col.sum()
                an=4*np.pi/3*N*(Rn**3-R0**3); p+=K*(an-a); a=an; R=Rn
        t+=dt; ts.append(t); Ls.append(a.sum()*dx)
    ts=np.array(ts); Ls=np.array(Ls); w=(ts>T+0.5e-6)&(ts<T+3e-6)
    return np.polyfit(ts[w],Ls[w],1)[0]/c, nsub_max, ncol
if __name__=='__main__':
    exp={2.9:6.5,4.0:3.4,6.0:1.8}
    Ps=[0.25e6,0.5e6,1e6,2e6,3.4e6,5e6,6.5e6,9e6,13e6]
    LAWS=sys.argv[1].split(','); Ns=[float(a) for a in sys.argv[2:]] or [1e7,1e8,1e9]
    jobs=[(P,T*1e-6,N,law) for N in Ns for law in LAWS for T in exp for P in Ps]
    with Pool(10) as pool: out=pool.map(run,jobs)
    res=dict(zip(jobs,out))
    for N in Ns:
      for law in LAWS:
        for T in exp:
            ph=np.array([res[(P,T*1e-6,N,law)][0] for P in Ps]); nsm=max(res[(P,T*1e-6,N,law)][1] for P in Ps); th=[]
            for lev in (1e-4,1e-3):
                k=np.where((ph[:-1]<lev)&(ph[1:]>=lev))[0]
                th.append(np.exp(np.interp(np.log(lev),np.log(np.maximum(ph[k[0]:k[0]+2],1e-12)),np.log(Ps[k[0]:k[0]+2])))/1e6 if len(k) else np.nan)
            nc=sum(res[(P,T*1e-6,N,law)][2] for P in Ps)
            print(f"N={N:.0e} {law} T={T:.1f}: phi "+' '.join(f'{v:.1e}' for v in ph)+f"  Pth(1e-4)={th[0]:.2f} Pth(1e-3)={th[1]:.2f}  meas {exp[T]}  nsub {nsm} ncol {nc}",flush=True)
