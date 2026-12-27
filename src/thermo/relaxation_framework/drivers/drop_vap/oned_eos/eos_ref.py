"""1D reference with the EOS gas density (radial.py, dens='eos', N=100) -> drp_fast_eos.npz. Usage: python -I eos_ref.py [out.npz], reads input_c.
Keys: t [s], d2=(R/R0)^2, TI [K]; profile times tp and r [m], T [K], Y_v there (3,npts), Y_v=nan in the liquid."""
import sys; sys.path.insert(0,'.')
import numpy as np, radial as r, time
from scipy.integrate import solve_ivp
N=100; tp=np.array([2e-5,7e-5,1.4e-4]); out=sys.argv[1] if len(sys.argv)>1 else 'drp_fast_eos.npz'; t0=time.time()
# Constant-density model up to the solver start time, then the EOS density
m=r.M(Ng=N,Nl=N//3,b=3.0,dens='const'); u=solve_ivp(m.rhs,(0,2e-6),m.u0(),method='LSODA',rtol=1e-5,atol=1e-7).y[:,-1]
e=r.M(Ng=N,Nl=N//3,b=3.0,dens='eos')
ev=lambda t,u: u[-1]/r.R0-0.1
ev.terminal=True
def profile(u):
    Tl=u[:e.Nl]; T=u[e.Nl:e.Nl+e.Ng]; Y=u[e.Nl+e.Ng:-1]; R=u[-1]; TG,YG,_=e.iface(Tl,T,Y,R)
    rr=np.concatenate((e.xl*R,[R],R+e.zc*(r.re-R),[r.re]))
    return rr,np.concatenate((Tl,[TG],T,[r.Te]))-r.S,np.concatenate((np.full(e.Nl,np.nan),[YG],Y,[0.0]))
TI=lambda u: e.iface(u[:e.Nl],u[e.Nl:e.Nl+e.Ng],u[e.Nl+e.Ng:-1],u[-1])[0]-r.S
T=[2e-6]; Q=[(u[-1]/r.R0)**2]; Ti=[TI(u)]; prof={}
for a in np.arange(2e-6,2.4e-4,1e-5):
    te=np.linspace(a,a+1e-5,21)[1:]
    for x in tp:
        if a<x<=a+1e-5+1e-12: te[np.argmin(np.abs(te-x))]=x
    s=solve_ivp(e.rhs,(a,max(a+1e-5,te[-1])),u,method='LSODA',t_eval=te,rtol=1e-5,atol=1e-7,events=ev)
    assert s.success,s.message
    for t,y in zip(s.t,np.asarray(s.y).T):
        T.append(t); Q.append((y[-1]/r.R0)**2); Ti.append(TI(y))
        if t in tp: prof[t]=profile(y)
    if s.status!=0: break
    u=s.y[:,-1]
assert len(prof)==len(tp),'profile time missed'
np.savez(out,t=T,d2=Q,TI=Ti,tp=tp,r=[prof[x][0] for x in tp],T=[prof[x][1] for x in tp],Y=[prof[x][2] for x in tp])
print('wrote %s: t %.1f-%.1f us, d2 end %.4f, %.0f s'%(out,T[0]*1e6,T[-1]*1e6,Q[-1],time.time()-t0))
