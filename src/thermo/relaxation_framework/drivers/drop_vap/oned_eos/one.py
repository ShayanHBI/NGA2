import sys; sys.path.insert(0,'.')
import numpy as np, radial as r, time
from scipy.integrate import solve_ivp
dens,N=sys.argv[1],int(sys.argv[2]); t0=time.time()
m=r.M(Ng=N,Nl=N//3,b=3.0,dens='const'); u=solve_ivp(m.rhs,(0,2e-6),m.u0(),method='LSODA',rtol=1e-5,atol=1e-7).y[:,-1]
e=r.M(Ng=N,Nl=N//3,b=3.0,dens=dens); T=[2e-6]; Q=[(u[-1]/r.R0)**2]; print('start',Q[0],time.time()-t0,flush=True)
ev=lambda t,u: u[-1]/r.R0-0.1
ev.terminal=True
for a in np.arange(2e-6,2.4e-4,1e-5):
    s=solve_ivp(e.rhs,(a,a+1e-5),u,method='LSODA',t_eval=np.linspace(a,a+1e-5,21)[1:],rtol=1e-5,atol=1e-7,events=ev)
    T+=list(s.t); Q+=list((s.y[-1]/r.R0)**2) if len(s.t) else []; np.savez(f'{dens}{N}.npz',t=T,q=Q)
    print('%.0f us d2 %.4f wall %.1f nfev %d'%(T[-1]*1e6,Q[-1],time.time()-t0,s.nfev),flush=True)
    if s.status!=0: break
    u=s.y[:,-1]
