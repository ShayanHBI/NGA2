# Free-surface velocity analysis of spall_stag runs: W0, W_m, acoustic Ps=0.5*rho0c0*dW (rho0c0=1.5e6), unloading slope, spall-pulse rise
import sys, numpy as np
for d in sys.argv[1:]:
    a=np.loadtxt(d+'/monitor/surface',skiprows=2)
    t,W,PLrun,Lgas=a[:,1],a[:,3],a[:,6],a[:,9]
    ia=np.argmax(W>0.5*W.max()); ta=t[ia]                      # arrival
    # plateau maximum within 40 ns of arrival
    m=(t>ta)&(t<ta+40e-9); W0=W[m].max()
    # first minimum after the plateau: W_m before the spall pulse
    m2=(t>ta+20e-9)&(t<ta+400e-9); i2=np.where(m2)[0]
    k=i2[0]
    while k<i2[-1] and not (W[k+1]>W[k]+0.5): k+=1   # first rise >0.5 m/s per step
    j=np.argmin(W[i2[0]:k+1])+i2[0]; Wm=W[j]; tm=t[j]
    # spall pulse peak within 60 ns after the minimum
    m3=(t>tm)&(t<tm+60e-9); Wp=W[m3].max(); tp=t[m3][np.argmax(W[m3])]
    # unloading slope between 30% and 80% of the drop
    seg=(t>ta+10e-9)&(t<tm)
    sl=np.polyfit(t[seg][-max(3,seg.sum()//2):],W[seg][-max(3,seg.sum()//2):],1)[0] if seg.sum()>4 else np.nan
    print(f"{d}: arrival {ta*1e9:.1f} ns  W0={W0:.1f}  Wm={Wm:.1f} at +{(tm-ta)*1e9:.0f} ns  dW={W0-Wm:.1f}  Ps_ac={0.75*(W0-Wm):.1f} MPa  "
          f"slope={sl*1e-6:.0f} m/s/us (rate={-sl/(2*1500):.2e} 1/s)  spall pulse {Wp-Wm:.1f} m/s in {(tp-tm)*1e9:.0f} ns  run PLmin={PLrun.min()/1e6:.2f} MPa  Lgas_end={Lgas[-1]*1e6:.2f} um")
