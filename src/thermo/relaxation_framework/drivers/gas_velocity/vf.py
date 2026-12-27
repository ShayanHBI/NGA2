"""Tangential gas speed of the interfacial cells against their liquid fraction, 30 to 90 deg from the front: run at 10 cells/D over the 25-cell run filtered to the same cells.
r_mix: the ratio if the cell had the mixture momentum with the liquid at rest, (1-VF)rho_g/(VF rho_l+(1-VF)rho_g). Usage: python -I vf.py coarse_case fine_case"""
import sys, numpy as np, yt
yt.set_log_level("error")
A = "/Users/shayanhbi/Repositories/NGA2/examples/gas_over_liq_drop/amrviz/"; D = 1e-3; U0 = 58.08; TS = 300.0; TI = 373.15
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


E = [0, 1e-3, 1e-2, 0.05, 0.2, 0.4, 0.6, 0.8, 1]; S = np.zeros((len(E)-1, 5))
for i in range(f0, f1+1, 2):
    c, f = box(cc, i), box(fc, i); o = filt(f, c); X, Y, Z = np.meshgrid(c["X"], c["y"], c["y"], indexing="ij"); r = np.sqrt(X**2+Y**2+Z**2); th = np.arccos(-X/r); h = np.maximum(np.hypot(Y, Z), 1e-12)
    ut = lambda q: np.sin(th)*q["U"]+np.cos(th)*(Y*q["V"]+Z*q["W"])/h; I = (c["VF"] > 1e-9) & (c["VF"] < 1-1e-6) & (o["G"] > 1e-3) & (th > np.pi/6) & (th < np.pi/2); a, b = ut(c), ut(o)
    for k in range(len(E)-1):
        m = I & (c["VF"] >= E[k]) & (c["VF"] < E[k+1]); V = c["VF"][m]; S[k] += [m.sum(), a[m].sum(), b[m].sum(), V.sum(), ((1-V)*1.0/(V*1000+(1-V))).sum()]
print(f"{cc} / {fc}\n   VF range        cells  mean VF   ut/U run  ut/U fine  ratio   r_mix")
for k in range(len(E)-1):
    n = max(S[k, 0], 1); print(f"   {E[k]:.3f}-{E[k+1]:.3f}  {S[k,0]:6.0f}  {S[k,3]/n:7.4f}  {S[k,1]/n/U0:8.3f}  {S[k,2]/n/U0:8.3f}  {S[k,1]/S[k,2] if S[k,2] else 0:6.2f}  {S[k,4]/n:6.3f}")
