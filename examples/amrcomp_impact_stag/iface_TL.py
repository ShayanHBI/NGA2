"""Liquid-mass-weighted T_l in mixed cells and mass fraction above 0.25/0.30 T2, per case and frame (frame n <-> t=(n-1)*0.1).
Usage: python -I iface_TL.py M,MTtauT1,MT,MTC 41 81"""
import sys, numpy as np, yt
yt.set_log_level("error")
frames=[int(f) for f in sys.argv[2:]]
for case in sys.argv[1].split(","):
    base=f"/Users/shayanhbi/Repositories/NGA2/examples/amrcomp_impact_stag/amrviz/impact_{case}_cpd100"
    for n in frames:
        ds=yt.load(f"{base}/plt.nga2.cell.{n:06d}"); t=float(ds.current_time)
        ad=ds.all_data(); g=lambda k: np.asarray(ad["boxlib",k])
        VF=g("VF"); TL=g("TL"); RL=g("RHOL"); dA=np.asarray(ad["index","dx"])*np.asarray(ad["index","dy"])
        mix=(VF>1e-6)&(VF<1-1e-6); w=VF[mix]*RL[mix]*dA[mix]; T=TL[mix]
        print(f"{case:10s} t={t:4.1f} mixed cells: liquid-mass-weighted <T_l>={(T*w).sum()/w.sum():.3f}  liquid mass fraction with T_l>0.25: {w[T>0.25].sum()/w.sum():.3f}, T_l>0.30: {w[T>0.30].sum()/w.sum():.3f}  (ncells={mix.sum()})")
