import numpy as np
kB=1.380649e-23; h=6.62607015e-34
def sigma(T):  # IAPWS 2014 surface tension
    t=1-T/647.096; return 235.8e-3*t**1.256*(1-0.625*t)
def psat(T):   # IAPWS-IF97 region 4
    n=[0.11670521452767e4,-0.72421316703206e6,-0.17073846940092e2,0.12020824702470e5,-0.32325550322333e7,0.14915108613530e2,-0.48232657361591e4,0.40511340542057e6,-0.23855557567849,0.65017534844798e3]
    th=T+n[8]/(T-n[9]); A=th**2+n[0]*th+n[1]; B=n[2]*th**2+n[3]*th+n[4]; C=n[5]*th**2+n[6]*th+n[7]
    return (2*C/(-B+np.sqrt(B**2-4*A*C)))**4*1e6
def dp_cnt(T,Vtau,phi=1.0,G0=None,sfac=1.0):
    s=sfac*sigma(T)
    if G0 is None:   # Caupin: kT/h * 1/Rc^3, iterate
        dp=1.5e8
        for _ in range(50):
            Rc=2*s/dp; G=kB*T/h/Rc**3
            dp=np.sqrt(16*np.pi*phi*s**3/(3*kB*T*np.log(G*Vtau/np.log(2))))
        return dp
    return np.sqrt(16*np.pi*phi*s**3/(3*kB*T*np.log(G0*Vtau/np.log(2))))
TC=np.array([0,1,10,20,40,60,80,90,100,150,200])
T=TC+273.15
print("psat(20C)=%.1f Pa"%psat(293.15))
print("\n(1) homogeneous CNT, Caupin G0, V=(10um)^3, tau=1s  [Caupin quotes -168 MPa at 20C]")
for tc,t in zip(TC,T): print("  %5.0f C  pcav=%8.1f MPa"%(tc,(psat(t)-dp_cnt(t,1e-15))/1e6))
print("\n(2) Vlaisavljevich 2016 CNT: alpha=0.275 sigma, G0=1e34, V=6.64mm^3, tau=0.5us  [paper: 29.5 MPa @1C, 17.5 @100C]")
for tc,t in zip(TC,T): print("  %5.0f C  pcav=%8.2f MPa   exp fit -(32.24-0.19T)=%6.2f"%(tc,(psat(t)-dp_cnt(t,6.64e-9*0.5e-6,G0=1e34,sfac=0.275))/1e6,-(32.24-0.19*tc)))
print("\n(3) ratios pcav(80C)/pcav(0C): Herbert exp = %.3f"%(17/26))
r=lambda f: f(353.15)/f(273.15)
print("   CNT shape (any phi, fixed Vtau,G0=1e34) = %.3f"%r(lambda t: dp_cnt(t,3.3e-15,G0=1e34,sfac=0.275)))
print("   Vlais exp fit 10->90C: %.3f ; CNT shape 10->90: %.3f"%(14.9/29.8, dp_cnt(363.15,3.3e-15,G0=1e34)/dp_cnt(283.15,3.3e-15,G0=1e34)))
print("\n(4) Wu et al. 2018 line: -115 MPa@0C, -100@15C -> slope 1 MPa/K, zero at %.0f C"%(115))
print("\n(5) sensitivity to V*tau with alpha=0.275sigma, G0=1e34, T=20C:")
for V,tau in [(1e-15,1e-7),(1e-12,1e-7),(1e-12,1e-6),(1e-9,1e-6),(6.64e-9,5e-7),(1e-6,1e-3),(1e-6,1.0)]:
    print("   V=%7.0e m3 tau=%6.0e s  pcav=%6.2f MPa"%(V,tau,(psat(293.15)-dp_cnt(293.15,V*tau,G0=1e34,sfac=0.275))/1e6))
print("\n(6) equivalent phi=(0.275)^3=%.4f ; Volmer contact angle with f(theta)=phi:"%(0.275**3))
from scipy.optimize import brentq
f=lambda th:(2-np.cos(th))*(1+np.cos(th))**2/4-0.275**3
print("   theta = %.1f deg"%np.degrees(brentq(f,0.1,np.pi-1e-6)))
print("\n(7) Blake threshold p_v - 4 sigma/(3 Rc), Rc=sqrt(3 pg0 R0^3/(2 sigma)), pg0=p0+2s/R0-pv, 20C, p0=1 bar")
s=sigma(293.15); pv=psat(293.15)
for R0 in [1e-9,2e-9,3e-9,1e-8,1e-7,1e-6,1e-5]:
    pg0=1e5+2*s/R0-pv; Rc=np.sqrt(3*pg0*R0**3/(2*s)); print("   R0=%6.0e m  pBlake=%9.3f MPa"%(R0,(pv-4*s/(3*Rc))/1e6))
