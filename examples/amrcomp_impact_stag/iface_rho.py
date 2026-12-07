"""Gas-volume-weighted rho_g/rho2 and T_g in windward and all mixed cells, per frame (frame n <-> t=(n-1)*0.1).
Usage: python -I iface_rho.py MTtauT1 21 41 61 81"""
import sys, numpy as np, yt
yt.set_log_level("error")
case=sys.argv[1]; frames=[int(f) for f in sys.argv[2:]]
base=f"/Users/shayanhbi/Repositories/NGA2/examples/amrcomp_impact_stag/amrviz/impact_{case}_cpd100"
for n in frames:
    ds=yt.load(f"{base}/plt.nga2.cell.{n:06d}"); t=float(ds.current_time)
    ad=ds.all_data(); g=lambda k: np.asarray(ad["boxlib",k])
    VF=g("VF"); TG=g("TG"); RG=g("RHOG"); RL=g("RHOL"); x=np.asarray(ad["index","x"]); y=np.asarray(ad["index","y"])
    dA=np.asarray(ad["index","dx"])*np.asarray(ad["index","dy"])
    m=VF*RL*dA; xcm=(m*x).sum()/m.sum()
    mix=(VF>1e-6)&(VF<1-1e-6)
    win=mix&(x<xcm)&(np.abs(y)<0.4)
    for lab,sel in (("windward",win),("all mixed",mix)):
        w=(1-VF[sel])*dA[sel]
        print(f"t={t:4.1f} {lab:9s} gas-vol-weighted <rho_g>/rho2={(RG[sel]*w).sum()/w.sum():.2f} <T_g>={(TG[sel]*w).sum()/w.sum():.3f} ncells={sel.sum()}")
