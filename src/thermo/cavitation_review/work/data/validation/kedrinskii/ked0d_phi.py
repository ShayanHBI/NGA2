import numpy as np
rho,c=998.,1483.; K=rho*c**2; p0=1.013e5; pv=2.34e3; S=0.0728; T1=2.85e-6
def sB(R0):
    pG0=p0-pv+2*S/R0; Rc=np.sqrt(3*pG0*R0**3/(2*S)); return 4*S/(3*Rc),Rc
def pinc(t,PA,T): return np.where((t>0)&(t<T),PA*np.sin(np.pi*t/T)*np.exp(-t/T1),0.)
def Pm(PA,T): tm=T/np.pi*np.arctan(np.pi*T1/T); return PA*np.sin(np.pi*tm/T)*np.exp(-tm/T1)
def phimax(Pmax,T,N,R0,x,tend=20e-6):
    PA=Pmax/Pm(1.,T); sb,Rc=sB(R0)
    t=np.arange(0,tend,2e-9); p=p0+pinc(t+x/c,PA,T)-pinc(t-x/c,PA,T); sac=pv-p
    R=0.; act=False; a=0.; am=0.
    for k in range(len(t)):
        s=sac[k]-K*a
        if not act and s>sb: act=True; R=Rc
        if act and s>0: R+=np.sqrt(2*s/(3*rho))*2e-9; a=4*np.pi/3*N*(R**3-Rc**3); am=max(am,a)
    return am
xs=np.linspace(1e-3,8e-3,8)
for N in [1e7,1e8,1e9,1e10]:
  for T in [2.9e-6,4e-6,6e-6]:
    row=[]
    for P in [0.5e6,1e6,2e6,4e6,6.5e6]:
        row.append(max(phimax(P,T,N,1.5e-6,x) for x in xs))
    print(f"N={N:.0e} T={T*1e6:.1f}  phi_max at P=0.5/1/2/4/6.5 MPa: "+' '.join(f'{v:.1e}' for v in row))
