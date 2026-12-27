"""Gas next to the interface of the stream drops: 10 cells/D against the 25-cell run filtered to the 10-cell mesh (gas-volume mean over each coarse cell, positions relative to the drop centroid).
Layers: 0 interfacial cells, 1 gas cells with an interfacial face neighbour, 2 the next ones. Velocity relative to the drop. Usage: python -I vel.py coarse_case fine_case [first last frame]"""
import sys, numpy as np, yt
yt.set_log_level("error")
A = "/private/tmp/claude-501/s/483057968911/scratchpad/viz/"; D = 1e-3; U0 = 58.08; TS = 300.0; TI = 373.15
cc, fc = sys.argv[1:3]; f0, f1 = (int(a) for a in sys.argv[3:5]) if len(sys.argv) > 4 else (8, 18)


def box(case, i, h=0.95):
    ds = yt.load(f"{A}{case}/plt.nga2.cell.{i:06d}"); lv = ds.index.max_level; dx = float(ds.index.get_smallest_dx()); lo = ds.domain_left_edge.d; i0 = int(round((-h*D-lo[0])/dx)); n = int(round(h*D/dx))
    g = ds.covering_grid(lv, left_edge=[lo[0]+i0*dx, 0, 0], dims=[2*n, n, n]); q = {k: np.array(g["boxlib", k]) for k in ("VF", "RHOL", "U", "V", "W", "TG", "Yv")}
    x = lo[0]+(i0+np.arange(2*n)+0.5)*dx; y = (np.arange(n)+0.5)*dx; w = q["VF"]*q["RHOL"]; q["xc"] = (w.sum((1, 2))@x)/w.sum(); q["uc"] = (w*q["U"]).sum()/w.sum()
    q.update(X=x-q["xc"], y=y, dx=dx, G=np.where(q["VF"] < 1-1e-9, 1-q["VF"], 0.0), t=float(ds.current_time)); q["U"] = q["U"]-q["uc"]; return q


def filt(f, c):
    """Gas-volume mean of the fine fields over the coarse cells, by overlap lengths in the three directions."""
    def ov(xc, xf): return np.clip(np.minimum(xc[:, None]+c["dx"]/2, xf+f["dx"]/2)-np.maximum(xc[:, None]-c["dx"]/2, xf-f["dx"]/2), 0, None)
    P = [ov(c["X"], f["X"]), ov(c["y"], f["y"]), ov(c["y"], f["y"])]; F = lambda a: np.einsum("il,jm,kn,lmn->ijk", *P, a, optimize=True); V = F(f["G"]); o = {k: F(f["G"]*f[k])/np.maximum(V, 1e-30) for k in ("U", "V", "W", "TG", "Yv")}; o["G"] = V/c["dx"]**3; return o


def nb(m):
    o = np.zeros_like(m); o[1:] |= m[:-1]; o[:-1] |= m[1:]; o[:, 1:] |= m[:, :-1]; o[:, :-1] |= m[:, 1:]; o[:, :, 1:] |= m[:, :, :-1]; o[:, :, :-1] |= m[:, :, 1:]; return o


B = [(0, 30), (30, 60), (60, 90), (90, 120), (120, 180)]; S = np.zeros((3, len(B), 9))
for i in range(f0, f1+1):
    c, f = box(cc, i), box(fc, i); assert abs(c["t"]/f["t"]-1) < 5e-3; o = filt(f, c); X, Y, Z = np.meshgrid(c["X"], c["y"], c["y"], indexing="ij"); r = np.sqrt(X**2+Y**2+Z**2); th = np.degrees(np.arccos(-X/r)); n = np.array([X, Y, Z])/r
    # Tangential unit vector along the flow, from the front to the rear
    s = np.sin(np.radians(th)); e = np.array([s, *(np.cos(np.radians(th))*np.array([Y, Z])/np.maximum(np.hypot(Y, Z), 1e-12))]); ut = lambda q: e[0]*q["U"]+e[1]*q["V"]+e[2]*q["W"]; un = lambda q: n[0]*q["U"]+n[1]*q["V"]+n[2]*q["W"]
    I = (c["VF"] > 1e-6) & (c["VF"] < 1-1e-6); pure = c["VF"] <= 1e-6; L1 = pure & nb(I); L2 = pure & nb(L1) & ~L1
    for a, L in enumerate((I, L1, L2)):
        for b, (t0, t1) in enumerate(B):
            m = L & (th >= t0) & (th < t1) & (o["G"] > 1e-3); w = c["G"][m]; g = o["G"][m]
            S[a, b] += [w.sum(), (w*ut(c)[m]).sum(), (w*ut(o)[m]).sum(), (w*un(c)[m]).sum(), (w*un(o)[m]).sum(), (w*c["TG"][m]).sum(), (w*o["TG"][m]).sum(), (w*c["Yv"][m]).sum(), (w*o["Yv"][m]).sum()]
print(f"{cc} against {fc} filtered, frames {f0}-{f1}: gas-volume means; ut, un in units of U; Tn=(TG-Ts)/(Tinf-Ts)")
for a, l in enumerate(("interfacial cells", "first gas cells", "second gas cells")):
    print(l)
    for b, (t0, t1) in enumerate(B):
        v = S[a, b, 1:]/S[a, b, 0]; T = (v[4:6]-TS)/(TI-TS); print(f"   {t0:3d}-{t1:3d} deg  ut {v[0]/U0:6.3f} ({v[1]/U0:6.3f}) ratio {v[0]/v[1]:5.2f}   un {v[2]/U0:7.3f} ({v[3]/U0:7.3f})   Tn {T[0]:.3f} ({T[1]:.3f})   Yv/Ys {v[6]/0.0272:.3f} ({v[7]/0.0272:.3f})")
# Driving differences of the interfacial cells: 1-Yv/Ys and Tn, plain mean over cells and weighted by the gas fraction (15 to 165 deg together)
r=[]
for i in range(f0,f1+1):
    c, f = box(cc, i), box(fc, i); o = filt(f, c); m=(c["VF"]>1e-6)&(c["VF"]<1-1e-6)&(o["G"]>1e-3)
    ys=0.0272; r.append([ (1-c["Yv"][m]/ys).mean(),(1-o["Yv"][m]/ys).mean(),((c["TG"][m]-TS)/(TI-TS)).mean(),((o["TG"][m]-TS)/(TI-TS)).mean()])
r=np.mean(r,0); print("driving difference coarse/filtered fine: vapor %.3f/%.3f = %.3f, heat %.3f/%.3f = %.3f"%(r[0],r[1],r[0]/r[1],r[2],r[3],r[2]/r[3]))
