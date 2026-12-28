# Verification of the closed threshold: constant-rate integration, planar pulse with resolved nucleation and growth, held-step form
import spall1d as m, numpy as np
from scipy.integrate import solve_ivp
def ramp(E):
    def f(t,y):
        s=max(y[0],1.); U=np.sqrt(2*s/3/m.rho); J=m.J0*np.exp(-min(m.L*(m.s0/s)**2,600))
        return [m.K*(E-4*np.pi*y[3]*U),J,U*y[1],2*U*y[2]]
    r=solve_ivp(f,(0,3e8/(m.K*E)),[0,0,0,0],rtol=1e-9,atol=[1,1e-3,1e-9,1e-15],max_step=5e7/(m.K*E)/400); return r.y[0].max()/1e6
