# Spall strength by the bench_spall.json method (spall_calib.analyze): W0 = unloading line extrapolated to arrival,
# Wm = raw minimum near the smoothed minimum before the spall pulse; Ps=0.75*(W0-Wm) MPa (rho0c0=1.5e6)
import sys, re, numpy as np
def ld(d): return np.array([[float(re.sub(r'(\d)([-+]\d{3})$',r'\1E\2',x)) for x in l.split()] for l in open(d+'/monitor/surface').readlines()[2:]])
def analyze(d,win=10e-9):
    a=ld(d); t0,W0r=a[:,1],a[:,3]
    t=np.arange(t0[0],t0[-1],1e-9); Wr=np.interp(t,t0,W0r); n=int(round(win/1e-9))
    W=np.convolve(Wr,np.ones(n)/n,mode='same')
    ta=t[np.argmax(Wr>0.5*np.nanmax(Wr))]
    m=(t>=ta)&(t<ta+60e-9); tp=t[m][np.argmax(W[m])]
    run=np.inf; jm=None; rise=False
    for j in np.where(t>tp)[0]:
        if W[j]<run: run=W[j]; jm=j
        if W[j]>run+5.0: rise=True; break
    tm=t[jm]
    mm=(t0>tm-15e-9)&(t0<tm+15e-9); Wm=float(W0r[mm].min()) if mm.any() else float(W[jm])
    fit=(t>tp+10e-9)&(t<tp+10e-9+0.6*(tm-tp-10e-9))
    p=np.polyfit(t[fit],W[fit],1); W0=float(np.polyval(p,ta))
    return W0,Wm,0.75*(W0-Wm),rise,a[:,6].min()/1e6
if __name__=='__main__':
    for d in sys.argv[1:]:
        W0,Wm,Ps,rise,pm=analyze(d); print(f"{d}: W0={W0:.1f} Wm={Wm:.1f} Ps={Ps:.1f} MPa rise={rise} PLmin={pm:.1f}")
def pulse(d,win=60e-9):
    # spall pulse after the pull-back minimum: amplitude (max W within win minus Wm) over dW, 10-90 % rise time, peak-to-peak of the ringing after the peak
    a=ld(d); t,W=a[:,1],a[:,3]; W0,Wm,Ps,rise,pm=analyze(d)
    j=np.where(t>0)[0]; tm=None
    tt=np.arange(t[0],t[-1],1e-9); Wr=np.interp(tt,t,W); Ws=np.convolve(Wr,np.ones(5)/5,mode='same')
    ta=tt[np.argmax(Wr>0.5*Wr.max())]; k=np.where((tt>ta+20e-9)&(Ws<=Wm+1.0))[0][0]; tm=tt[k]
    m=(tt>tm)&(tt<tm+win); Wp=Ws[m].max(); tp=tt[m][np.argmax(Ws[m])]
    A=Wp-Wm; r=(tt>tm)&(tt<=tp); t10=tt[r][np.argmax(Ws[r]>=Wm+0.1*A)]; t90=tt[r][np.argmax(Ws[r]>=Wm+0.9*A)]
    m2=(tt>tp)&(tt<tp+80e-9)
    return dict(dW=W0-Wm,A=A,ratio=A/(W0-Wm),rise=(t90-t10)*1e9,ring=Ws[m2].max()-Ws[m2].min())
