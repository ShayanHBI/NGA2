import sys,numpy as np; sys.path.insert(0,sys.argv[1]); 
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import wb
gl,cv,ql=wb.gl,wb.cvl,wb.ql; T0=300.; p=101325.; R=(gl-1)*cv
v=R*T0/(p+wb.pinf)+wb.b; c0=1500.; c=lambda P,b:np.sqrt(gl*(p+P))*v/np.sqrt(v-b)
P=wb.pinf*854/c(wb.pinf,wb.b); P=float('%.4g'%P); b=v-R*T0/(p+P); b=float('%.5g'%b); qp=-R*np.log((p+wb.pinf)/(p+P)); qp=float('%.6g'%qp)
print('pinf',P,'b',b,'qp',qp,'c %.1f (was %.1f) rho %.3f (was %.3f)'%(c(P,b),c(wb.pinf,wb.b),1/(R*T0/(p+P)+b),1/v))
from scipy.optimize import brentq
def ps(T): return brentq(lambda x: wb.gvf(T,x)-wb.G(gl,cv,P,ql,qp,b,T,p),1,5e6)
for T in(290,300,320): print('psat %.0f K new %.2f old %.2f'%(T,ps(T),wb.psat(T,p)))
src=open('input_Re1000_cpd25_mod_cf').read()
def sub(s,k,val):
    out=[];n=0
    for l in s.split('\n'):
        if l.split(':')[0].strip()==k and not l.startswith('#'): l=l.split(':')[0]+': '+str(val); n+=1
        out.append(l)
    assert n==1,(k,n); return '\n'.join(out)
Twb={100:299.83,1000:299.95,10000:300.00}; lay={100:6.5e-5,1000:2.055e-5,10000:6.5e-6}
for Re,cpd in((1000,10),(10000,10),(1000,25),(100,25)):
  for m,h in(('res','resolved'),('mod','modeled')):
    s=src
    for k,x in {'GammaV':1.47,'Vapor cv':955.0,'Vapor q':2077616.0,'Vapor qp':14317.0,'GammaL':1.19,'Liquid pinf':'%.4e'%P,'Liquid covolume':'%.4e'%b,'Liquid cv':3610.0,'Liquid q':-1177788.0,'Liquid qp':qp,
      'Heat rate':h,'Gas temperature':373.15,'Drop temperature':'%.2f'%Twb[Re],'Reynolds number':Re,'Initial layer thickness':'%.3e'%lay[Re],'Max time':'1.8e-4','Output period':'2.0e-5'}.items(): s=sub(s,k,x)
    if cpd==10:
        for k,x in {'Domain length':12.8,'Max level':3,'Max dt':'5e-8'}.items(): s=sub(s,k,x)
    r=[('# Vapor water (amrcomp_impact Ms 5.12 values in SI: rho2=7.3065 kg/m3, U=1429.2 m/s, T2=1439.8 K)','# Vapor water (Le Metayer & Saurel 2016)'),
       ('# Liquid water: NASG of amrcomp_impact in SI (same scales)','# Liquid water: NASG (Le Metayer & Saurel 2016), p_sat(300 K) = 4.25 kPa'),
       ('# Same liquid as the Re 0 runs: pinf lowered, covolume reset to keep rho_l(1 atm, T_l) = 1009.475 kg/m3 and cp, cv; c_l 854 m/s','# pinf lowered, covolume and qp reset to keep rho_l(1 atm, 300 K), cp, cv and p_sat; c_l 1500 -> 854 m/s'),
       ('# Drop and free stream (U = Mach*c_g = 52.351 m/s, D/U = 1.9102e-5 s, sigma = rho_g U^2 D/We)','# Dry air over a drop at its wet-bulb temperature (U = Mach*c_g = 58.1 m/s, D/U = 1.722e-5 s, sigma = rho_g U^2 D/We)'),
       ('# Max time 2.0e-4 s = 10.5 D/U; Max dt from probe (dt 1e-8): CFLst 0.33 (binds), CFLa 0.23, CFLv 0.003','# Max time 1.8e-4 s = 10.5 D/U'),
       ('Heat step                     : coupled\n','Heat step                     : coupled\nMass step                     : true\nAccommodation coefficient     : 1.0\nCoupled sub-steps             : 1\n'),
       ('Prandtl number         : 0.7\n','Prandtl number         : 0.7\nSchmidt number         : 0.6\n')]
    for a,bb in r: assert s.count(a)==1,a; s=s.replace(a,bb)
    f='input_Re%d_cpd%d_%s_cfm'%(Re,cpd,m); open(f,'x').write(s.rstrip('\n')+'\n'); print(f)
