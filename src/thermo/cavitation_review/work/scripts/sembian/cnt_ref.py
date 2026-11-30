import sys, numpy as np
sys.path.insert(0, sys.argv[1])
from cnt import sigma, psat as psatIF97, kB
m=18.0153e-3/6.02214076e23; Vt=2.4e-18
# models.py pB as written (lambda=1, rhol=998, zeta=1, IF97 psat), its m uses M=18.015e-3
mB=18.015e-3/6.02214076e23
def pB(T,Vtau,rhol=998.0):
    s=(0.4869-6.1425e-4*T)*sigma(T); J0=rhol/mB*np.sqrt(2*s/(np.pi*mB)); L=np.log(J0*Vtau)
    return psatIF97(T)-np.sqrt(16*np.pi*s**3/(3*kB*T*L))
print("models.py pB(20C, Vtau=2.4e-18) = %.4f MPa"%(pB(293.15,Vt)/1e6))
# eq. 11 with lambda and zeta, fed the Fortran's psat, rhol, rhov
maxrel=0
for line in open('out.txt'):
    if line.startswith('#'): 
        if 'gate' in line: break
        continue
    lam,TC,ps,rl,rv,pc=map(float,line.split()); T=TC+273.15
    s=lam*(0.4869-6.1425e-4*T)*sigma(T); z=1-rv/rl+0.5*(rv/rl)**2
    J0=rl/m*np.sqrt(2*s/(np.pi*m)); ref=ps-np.sqrt(16*np.pi*s**3/(3*z*kB*T*np.log(J0*Vt)))
    maxrel=max(maxrel,abs(pc-ref)/abs(ref))
    if lam==1.0 or TC==20: print("lam=%.2f T=%5.1fC  Fortran %.6f  python %.6f MPa  pB %.4f"%(lam,TC,pc/1e6,ref/1e6, pB(T,Vt)/1e6 if lam==1 else float('nan')))
print("max relative difference Fortran vs python eq.11: %.2e"%maxrel)
