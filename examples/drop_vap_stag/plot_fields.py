"""Water drop in air: mixture temperature T = VF*TL+(1-VF)*TG on the z=0 symmetry plane, and T(r) of all cells against
water_model.py (drp_573.ref), at a few plotfile times.
Usage: python plot_fields.py [case, default drp_b16_l1] [input file, default input] [times in s, default 0.05/0.2/0.5/1 of the last plotfile]
  ->  <case>_Tfield.pdf/.png, <case>_Tr.pdf/.png"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
ARGS = sys.argv[1:]
CASE = next((a for a in ARGS if not a[0].isdigit() and not a.startswith("input")), "drp_b16_l1")
INPUT = next((a for a in ARGS if a.startswith("input")), "input")
TIMES = [float(a) for a in ARGS if a[0].isdigit()]
SIM, EXA = "#2a78d6", "#3d3d3d"


def read_input(fname):
    d = {}
    for line in open(fname):
        line = line.split("#")[0].split("!")[0]
        if ":" in line:
            k, v = line.split(":", 1); d[k.strip()] = v.strip()
    return d


inp = read_input(HERE/INPUT)
# Reference table: line 2 nt nr R0 re X Te Td0 S, line 3 radii, rows t R T_Gamma+S Y_Gamma T(r)+S Y(r)
hdr = open(HERE/inp["Reference table"]).readlines()[1:3]
nt, nr = map(int, hdr[0].split()[:2]); R0, re, X, Te, Td0, S = map(float, hdr[0].split()[2:])
rr = np.array(hdr[1].split(), dtype=float)
tab = np.loadtxt(HERE/inp["Reference table"], skiprows=3)
tm, Rm, Tm = tab[:, 0], tab[:, 1], tab[:, 4:4+nr]-S


def model(t):
    t = min(t, tm[-1]); j = min(max(np.searchsorted(tm, t), 1), len(tm)-1); w = (t-tm[j-1])/(tm[j]-tm[j-1])
    return (1-w)*Tm[j-1]+w*Tm[j], (1-w)*Rm[j-1]+w*Rm[j]


def shell_avg(r, val, w, dr, rmax):
    """Weighted mean of val in radial shells of width dr (one finest cell); empty shells dropped."""
    edges = np.arange(0.0, rmax+dr, dr); k = np.digitize(r, edges)-1
    sw = np.bincount(k, weights=w, minlength=len(edges)); sv = np.bincount(k, weights=w*val, minlength=len(edges))
    m = sw > 0
    return (0.5*(edges[:-1]+edges[1:]))[m[:-1]], (sv[:-1]/np.where(m[:-1], sw[:-1], 1.0))[m[:-1]]


def paint(x, y, h, val, dxf, n):
    """n x n finest-level image of the z=0 plane: each leaf cell fills the finest cells it covers."""
    img = np.full((n, n), np.nan)
    for hl in np.unique(h):
        m = np.isclose(h, hl); r = int(round(hl/dxf))
        i0 = np.rint((x[m]-0.5*hl)/dxf).astype(int); j0 = np.rint((y[m]-0.5*hl)/dxf).astype(int)
        for a in range(r):
            for b in range(r):
                img[i0+a, j0+b] = val[m]
    return img


yt.set_log_level(40)
files = sorted((HERE/"amrviz"/CASE).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
ftimes = np.array([float(yt.load(str(f)).current_time) for f in files])
TIMES = TIMES or [f*ftimes[-1] for f in (0.05, 0.2, 0.5, 1.0)]
TU, TUN = (1e-6, "us") if ftimes[-1] < 1e-3 else ((1e-3, "ms") if ftimes[-1] < 1.0 else (1.0, "s"))
snaps = []
for tq in TIMES:
    ds = yt.load(str(files[np.argmin(abs(ftimes-tq))])); ad = ds.all_data(); tt = float(ds.current_time)
    x, y, z, h = (np.array(ad["index", c]) for c in ("x", "y", "z", "dx"))
    VF = np.array(ad["boxlib", "VF"])
    # The absent phase is stored as 0 in pure cells, so this is TL or TG there
    T = VF*np.array(ad["boxlib", "TL"])+(1.0-VF)*np.array(ad["boxlib", "TG"])-S
    L = float(ds.domain_right_edge[0]); n = int(ds.domain_dimensions[0])*int(ds.refine_by)**ds.index.max_level
    pl = np.isclose(z, 0.5*h)
    snaps.append(dict(t=tt, r=np.sqrt(x*x+y*y+z*z), T=T, L=L, n=n, h=h,
                      img=paint(x[pl], y[pl], h[pl], T[pl], L/n, n), vf=paint(x[pl], y[pl], h[pl], VF[pl], L/n, n)))

# Mixture temperature on the z=0 plane
ns = len(snaps)
fig, ax = plt.subplots(1, ns, figsize=(3.3*ns+0.8, 3.6), constrained_layout=True)
for a, s in zip(np.atleast_1d(ax), snaps):
    xc = (np.arange(s["n"])+0.5)*s["L"]/s["n"]*1e6
    im = a.pcolormesh(xc, xc, s["img"].T, cmap="inferno", vmin=Td0-20, vmax=Te, shading="nearest")
    a.contour(xc, xc, s["vf"].T, levels=[0.5], colors="w", linewidths=1)
    Rq = model(s["t"])[1]*1e6; th = np.linspace(0, np.pi/2, 100)
    a.plot(Rq*np.cos(th), Rq*np.sin(th), color="c", lw=1, ls="--")
    a.set(xlabel=r"x [$\mu$m]", ylabel=r"y [$\mu$m]", aspect="equal", title=f"t = {s['t']/TU:.3g} {TUN}")
fig.colorbar(im, ax=ax, label="T [K]", shrink=0.9)
fig.suptitle(r"Mixture temperature on the z = 0 plane (white: VF = 0.5, cyan dashed: model R)", fontsize=10)
out1 = HERE/(CASE+"_Tfield.pdf"); fig.savefig(out1); fig.savefig(out1.with_suffix(".png"), dpi=150)

# T(r) of all cells vs the model, PR Fig. 5 layout
nc = 2 if ns > 2 else ns; nrow = (ns+nc-1)//nc
fig, ax = plt.subplots(nrow, nc, figsize=(5*nc, 3.6*nrow), constrained_layout=True, squeeze=False)
for a, s in zip(ax.flat, snaps):
    Tmod, Rq = model(s["t"])
    a.axvspan(0, Rq*1e6, color="#c9c9f5", alpha=0.6, lw=0)
    ra, Ta = shell_avg(s["r"], s["T"], s["h"]**3, s["L"]/s["n"], re)
    a.plot(ra*1e6, Ta, color=SIM, lw=2, label="simulation (shell average)")
    a.plot(rr*1e6, Tmod, color=EXA, lw=1.5, ls="--", label="model")
    a.text(0.03, 0.9, f"t = {s['t']/TU:.3g} {TUN}", transform=a.transAxes)
    a.text(0.5*Rq*1e6, Td0-12, "drop", ha="center", color="#555")
    a.set(xlabel=r"r [$\mu$m]", ylabel="T [K]", xlim=(0, re*1e6), ylim=(Td0-20, Te+5))
for a in ax.flat[ns:]: a.set_visible(False)
ax.flat[0].legend(frameon=False, loc="lower right")
out2 = HERE/(CASE+"_Tr.pdf"); fig.savefig(out2); fig.savefig(out2.with_suffix(".png"), dpi=150)

for s in snaps:
    Tmod, Rq = model(s["t"]); dev = s["T"]-np.interp(s["r"], rr, Tmod)
    far = s["r"] > Rq+3*s["L"]/s["n"]
    print(f"t={s['t']:.4f}  R_model={Rq*1e6:.1f} um  drop core T {np.median(s['T'][s['r'] < 0.5*Rq]):.2f} (model {np.interp(0, rr, Tmod):.2f})"
          f"  gas r>R+3dx: mean dev {dev[far].mean():+.2f} K, max |dev| {abs(dev[far]).max():.2f} K")
print(out1, out2)
