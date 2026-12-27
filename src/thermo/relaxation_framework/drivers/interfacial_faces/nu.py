import numpy as np,sys,glob
ex=lambda t:2+1/np.sqrt(np.pi*t)
R='/Users/shayanhbi/Repositories/NGA2/examples/gas_over_liq_drop/monitor/'
a=np.loadtxt(R+'Re0_cpd10_res_cf_nusselt',skiprows=2); b=np.loadtxt(glob.glob(sys.argv[1]+'/monitor/*_nusselt')[0],skiprows=2)
n=min(len(a),len(b)); a,b=a[:n],b[:n]
for t0,t1 in ((0.02,0.05),(0.05,0.1),(0.1,0.2),(0.2,0.3)):
    m=(a[:,10]>t0)&(a[:,10]<=t1)&(a[:,17]>0)
    e=lambda d:100*np.mean(d[m,17]/ex(d[m,10])-1)
    print(f't* {t0}-{t1}: mean Nu error old {e(a):.3f} %  new {e(b):.3f} %  n {m.sum()}')
