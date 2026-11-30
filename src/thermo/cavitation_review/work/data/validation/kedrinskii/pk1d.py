# 1D linear-acoustic bubbly model of Kedrinskii's free-surface experiment (his eq. 6.3 form): p_t=-K(u_x-alpha_t), rho u_t=-p_x,
# free surface p=p0 at x=0, incident pulse p0+PA sin(pi xi/T)exp(-xi/T1). Nuclei: Blake activation at sB, start at Rc, growth v(s).
# relief='growth': bubble volume feeds back on p; relief='cutoff': NGA2-like gate (3 alpha>=smax/K) then p>=pv in the cell.
import numpy as np, sys
rho,c=998.2,1483.; K=rho*c*c; p0=101325.; pv=2339.; S=0.0727; T1=2.85e-6
def sB(R0): pG0=p0-pv+2*S/R0; Rc=np.sqrt(3*pG0*R0**3/(2*S)); return 4*S/(3*Rc),Rc
def Pm1(T): tm=T/np.pi*np.arctan(np.pi*T1/T); return np.sin(np.pi*tm/T)*np.exp(-tm/T1)
def run(Pm,T,N,relief,R0=1.5e-6,dx=10e-6,L=20e-3,q=3.0,obs='W'):
    nx=int(L/dx); x=(np.arange(nx)+0.5)*dx; xf=np.arange(nx+1)*dx
    PA=Pm/Pm1(T); f=lambda xi: np.where((xi>0)&(xi<T),PA*np.sin(np.pi*xi/T)*np.exp(-xi/T1),0.)
    dt=0.4*dx/c; p=p0+f(x/c); u=-f(xf/c)/(rho*c)   # wave moving to -x (toward the surface at x=0)
    sb,Rc=sB(R0); R=np.zeros(nx); act=np.zeros(nx,bool); smax=np.zeros(nx); cav=np.zeros(nx,bool)
    t=0.; ts=[]; Ws=[]; Ls=[]
    while t<T+3e-6:
        # momentum on interior faces; surface face from p=p0 ghost (mirror)
        u[1:-1]-=dt/(rho*dx)*(p[1:]-p[:-1]); u[0]-=dt/(rho*0.5*dx)*(p[0]-p0)
        u[-1]=u[-2]
        s=pv-p; new=(~act)&(s>sb); act|=new; R[new]=Rc
        g=act&(s>0); dR=np.zeros(nx); dR[g]=np.sqrt(2*s[g]/(3*rho))*dt
        a_old=4*np.pi/3*N*R**3; R+=dR; a_new=4*np.pi/3*N*R**3
        smax=np.maximum(smax,s)
        p+=-K*dt/dx*(u[1:]-u[:-1])
        if relief=='growth': p+=K*(a_new-a_old)
        else:
            cav|=act&(q*a_new>=smax/K)&(s>0)
            p=np.where(cav,np.maximum(p,pv),p)
        t+=dt; ts.append(t); Ws.append(-u[0]); Ls.append((4*np.pi/3*N*R**3).sum()*dx if relief=='growth' else 0.)
    ts=np.array(ts); Ws=np.array(Ws); w=(ts>T+0.5e-6)&(ts<T+3e-6)
    if obs=='L': return np.polyfit(ts[w],np.array(Ls)[w],1)[0]/c
    return Ws[w].mean()/c
if __name__=='__main__':
    exp={2.9:6.5,3.2:5.25,4.0:3.4,4.5:3.1,4.8:2.7,6.0:1.8}
    Ps=[0.25e6,0.5e6,1e6,2e6,3.4e6,5e6,6.5e6,9e6]
    for N in [float(a) for a in sys.argv[1:]] or [1e9]:
      for relief in ['cutoff','growth']:
        for T in exp:
            ph=np.array([run(P,T*1e-6,N,relief) for P in Ps])
            th=[]
            for lev in (1e-4,1e-3):
                k=np.where((ph[:-1]<lev)&(ph[1:]>=lev))[0]
                th.append(np.exp(np.interp(np.log(lev),np.log(np.maximum(ph[k[0]:k[0]+2],1e-12)),np.log(Ps[k[0]:k[0]+2])))/1e6 if len(k) else np.nan)
            print(f"N={N:.0e} {relief:6s} T={T:.1f}: phi "+' '.join(f'{v:.1e}' for v in ph)+f"  Pth(1e-4)={th[0]:.2f} Pth(1e-3)={th[1]:.2f}  meas {exp[T]}",flush=True)
