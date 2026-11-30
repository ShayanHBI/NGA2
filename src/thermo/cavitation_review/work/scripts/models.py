import numpy as np, sys
sys.path.insert(0,'/Users/shayanhbi/Desktop/cavitation_review/work/scripts')
from cnt import sigma, psat, kB, h
ln2=np.log(2)
# Model A: Herbert 2006 type-I impurity: sigma_eff, Gamma0=n0 kT/h (endpoints 0.1 C and 80 C)
def A_par(T):
    f=(T-273.25)/80.0
    seff=14.7e-3+f*(11.1e-3-14.7e-3)
    n0=np.exp(np.log(1.4e16)+f*(np.log(9.1e13)-np.log(1.4e16)))   # m^-3
    return seff,n0
def pA(T,Vtau):
    seff,n0=A_par(T); L=np.log(n0*kB*T/h*Vtau/ln2)
    return psat(T)-np.sqrt(16*np.pi*seff**3/(3*kB*T*L)), 2*L
# Model B: de Andrade 2021, Psi_E(T)=0.4869-6.1425e-4 T, J0=N0 sqrt(2 sigma/(pi m)), V0 tN = 1.73 mm^3 * 5e-8 s
m=18.015e-3/6.02214076e23
def pB(T,Vtau,rhol=998.0):
    s=(0.4869-6.1425e-4*T)*sigma(T); J0=rhol/m*np.sqrt(2*s/(np.pi*m)); L=np.log(J0*Vtau)
    return psat(T)-np.sqrt(16*np.pi*s**3/(3*kB*T*L)), 2*L
# Model C: Vlaisavljevich 2016, 0.275 sigma, G0=1e34
def pC(T,Vtau):
    s=0.275*sigma(T); L=np.log(1e34*Vtau/ln2); return psat(T)-np.sqrt(16*np.pi*s**3/(3*kB*T*L)), 2*L
VtH=2.1e-13*4.5e-8        # Herbert V tau (m^3 s)
VtV=6.64e-9*0.5e-6        # Vlaisavljevich
VtD=1.73e-9*5e-8          # de Andrade
herb={0.1:-26.0,20:-24.0,80:-17.0}
vl={10:-29.8,90:-14.9}; vlfit=lambda t:-(32.24-0.19*t)
print("T[C]  Herbert  A(VtH)  xiA | Vlais-fit  B(VtD)  C(VtV)  xiB xiC")
for tc in [0.1,10,20,40,60,80,90]:
    T=tc+273.15; a,xa=pA(T,VtH); b,xb=pB(T,VtD); c,xc=pC(T,VtV)
    print("%5.1f  %6s  %7.2f  %4.0f | %7.2f  %7.2f  %7.2f  %4.0f %4.0f"%(tc,str(herb.get(tc,'')),a/1e6,xa,vlfit(tc),b/1e6,c/1e6,xb,xc))
print("\nVtau sweep at 20 C (MPa):  Vtau[m3 s]   A      B      C")
for lab,Vt in [("Stan X-ray drops (J*=4.78e26)",1/4.78e26),("Herbert acoustic",VtH),("droplet focus (50um)^3x0.1us",(50e-6)**3*1e-7),("droplet focus (200um)^3x0.3us",(200e-6)**3*3e-7),("droplet focus (1mm)^3x1us",(1e-3)**3*1e-6),("Vlaisavljevich",VtV),("Briggs centrifuge (0.38mm3,10s)",0.38e-9*10),("Berthelot (47mm3,5s)",47e-9*5)]:
    T=293.15; print("  %-34s %8.1e  %6.1f %6.1f %6.1f"%(lab,Vt,pA(T,Vt)[0]/1e6,pB(T,Vt)[0]/1e6,pC(T,Vt)[0]/1e6))
print("\nHerbert Table I measured: Briggs -27.7 @10C, Berthelot -18.5 @53C, Greenspan acoustic -21 @30C, shock-wave -27 @25C (J=3.3e10 mm-3s-1)")
print("type-I impurity spacing n0^(-1/3): 0.1C %.1f um, 80C %.1f um"%(1.4e16**(-1/3)*1e6,9.1e13**(-1/3)*1e6))
