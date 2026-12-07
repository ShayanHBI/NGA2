"""Gas-volume-weighted <T_g-T_l>/(T0-<T_l>) over all mixed cells, T0 = post-shock stagnation temperature, per frame (frame n <-> t=(n-1)*0.1).
Usage: python -I iface_all.py MTtauT1 21 41 61 81"""
import sys, numpy as np, yt
yt.set_log_level("error")
case=sys.argv[1]; frames=[int(f) for f in sys.argv[2:]]
base=f"/Users/shayanhbi/Repositories/NGA2/examples/amrcomp_impact_stag/amrviz/impact_{case}_cpd100"
T0=1+0.15*1.95**2
for n in frames:
    ds=yt.load(f"{base}/plt.nga2.cell.{n:06d}"); t=float(ds.current_time)
    ad=ds.all_data(); g=lambda k: np.asarray(ad["boxlib",k])
    VF=g("VF"); TG=g("TG"); TL=g("TL"); dA=np.asarray(ad["index","dx"])*np.asarray(ad["index","dy"])
    mix=(VF>1e-6)&(VF<1-1e-6); w=(1-VF[mix])*dA[mix]
    dT=((TG-TL)[mix]*w).sum()/w.sum(); Tl=(TL[mix]*w).sum()/w.sum()
    print(f"t={t:4.1f} all mixed cells: <Tg-Tl>/(T0-<Tl>)={dT/(T0-Tl):.2f}")
