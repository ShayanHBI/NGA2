import numpy as np
rho,c=998.,1483.; K=rho*c**2; p0=1.013e5; pv=2.34e3; S=0.0728; T1=2.85e-6
def sB(R0):  # Blake critical tension (Pardo-Vigil eqs 38,40), measured from pv
    pG0=p0-pv+2*S/R0; Rc=np.sqrt(3*pG0*R0**3/(2*S)); return 4*S/(3*Rc),Rc
def pinc(t,PA,T): return np.where((t>0)&(t<T),PA*np.sin(np.pi*t/T)*np.exp(-t/T1),0.)
def Pm(PA,T): tm=T/np.pi*np.arctan(np.pi*T1/T); return PA*np.sin(np.pi*tm/T)*np.exp(-tm/T1)
def run(Pmax,T,N,R0,x):
    PA=Pmax/Pm(1.,T); sb,Rc=sB(R0)
    t=np.linspace(0,T+2*x/c+2e-6,20000); dt=t[1]-t[0]
    p=p0+pinc(t+x/c,PA,T)-pinc(t-x/c,PA,T); s=pv-p
    R=0.; act=False
    for k in range(len(t)):
        if not act and s[k]>sb: act=True; R=Rc
        if act and s[k]>0: R+=np.sqrt(2*s[k]/(3*rho))*dt
        if act and s[k]>0 and 3*(4*np.pi/3)*N*R**3>=s[k]/K: return True,t[k],s[k],R
    return False,0,0,R
for N in [1e7,1e8,1e9,1e10]:
  for T in [2.9e-6,4e-6,6e-6]:
    lo,hi=1e3,2e7
    for it in range(40):
        mid=np.sqrt(lo*hi); g=any(run(mid,T,N,1.5e-6,x)[0] for x in np.linspace(0.5e-3,8e-3,16))
        if g: hi=mid
        else: lo=mid
    print(f"N={N:.0e} T={T*1e6:.1f}us  P_th={hi/1e6:.3f} MPa")
print('sB(1.5um)=%.1f kPa'%(sB(1.5e-6)[0]/1e3))
