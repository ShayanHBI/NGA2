"""Evaporating drop: (d/d0)^2, interface temperature, T(r) and Y_v(r) of several grids against the reference model (table of the input file).
Usage: python -I plot_d2.py [cases, default drp_b16_l2 drp_b24_l2 drp_b32_l2] [--times profile times in s] [--root dir with monitor/ and amrviz/]  ->  <root>/d2.pdf, errors on stdout."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("cases", nargs="*", default=["drp_b16_l2", "drp_b24_l2", "drp_b32_l2"])
ap.add_argument("--times", nargs="+", type=float, default=[2e-5, 7e-5, 1.4e-4])
ap.add_argument("--root", type=Path, default=HERE)
args = ap.parse_args()
yt.set_log_level("error")

INK = "#333333"; MUTED = "#8a8a8a"
MARKERS = ["o", "s", "^", "D", "v"]; NMARK = 15

# Reference table: line 2 nt nr R0 re X Te Td0 S, line 3 radii, rows t R T_I+S Y_I T(r)+S Y(r)
table = next(l.split("#")[0].split(":", 1)[1].strip() for l in open(HERE/"input") if l.startswith("Reference table"))
with open(HERE/table) as f:
    f.readline(); h = f.readline().split(); rr = np.array(f.readline().split(), dtype=float)
    nr = int(h[1]); R0, S = float(h[2]), float(h[7]); tab = np.fromfile(f, sep=" ").reshape(-1, 4+2*nr)
tm, Rm, TIm, Tm, Ym = tab[:, 0], tab[:, 1], tab[:, 2]-S, tab[:, 4:4+nr]-S, tab[:, 4+nr:]
d2m = (Rm/R0)**2


def model(f, t):
    """Reference profile at time t, linear between the table rows."""
    j = min(max(np.searchsorted(tm, t), 1), len(tm)-1); w = (t-tm[j-1])/(tm[j]-tm[j-1])
    return (1.0-w)*f[j-1]+w*f[j]


def shells(r, val, h):
    """Volume means of radius and value over radial shells one finest cell wide."""
    k = (r/h.min()).astype(int); w = h**3; sw = np.bincount(k, weights=w); m = sw > 0
    return np.bincount(k, weights=w*r)[m]/sw[m], np.bincount(k, weights=w*val)[m]/sw[m]


def load(case):
    """Drop monitor and the profiles at the plot files closest to the profile times (None if the run is missing)."""
    mon = args.root/"monitor"/f"{case}_drop"
    if not mon.exists():
        print(f"{case}: no {mon.name}, skipped"); return None
    d = np.loadtxt(mon, skiprows=2, ndmin=2); d = d[d[:, 2] > 0.0]
    # T_I: at the interface plane if written (coupled step), otherwise the mean over the interfacial cells
    r = dict(case=case, t=d[:, 1], d2=d[:, 2], TI=d[:, 23 if d.shape[1] > 23 else 5], prof={})
    ms = args.root/"monitor"/f"{case}_massstep"
    r["nfail"] = np.loadtxt(ms, skiprows=2, ndmin=2)[-1, 4] if ms.exists() else np.nan
    files = sorted((args.root/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
    ds = [yt.load(str(f)) for f in files]; tf = np.array([float(x.current_time) for x in ds])
    for tq in args.times:
        if not len(tf) or np.abs(tf-tq).min() > 0.01*tq: continue
        ad = ds[int(np.argmin(np.abs(tf-tq)))].all_data()
        x, y, z, h = (np.array(ad["index", c]) for c in ("x", "y", "z", "dx")); VF, TL, TG, Yv = (np.array(ad["boxlib", c]) for c in ("VF", "TL", "TG", "Yv"))
        # One-phase cells only, the interfacial cells hold two temperatures
        rc = np.sqrt(x*x+y*y+z*z); liq = VF > 1.0-1.0e-9; gas = VF < 1.0e-9
        r["prof"][tq] = (tf[np.argmin(np.abs(tf-tq))], *(shells(rc[liq], TL[liq]-S, h[liq]) if liq.any() else ([], [])), *shells(rc[gas], TG[gas]-S, h[gas]), shells(rc[gas], Yv[gas], h[gas])[1])
    n, l = (int(s[1:]) for s in case.split("_")[1:3]); L = float(ds[0].domain_width[0]) if ds else np.nan
    r["label"] = rf"$R_0/\Delta x={R0*n*2**l/L:.0f}$" if ds else case.replace("_", " ")
    return r


runs = [r for r in map(load, args.cases) if r is not None]
if not runs:
    raise SystemExit("no run found")

# Errors in (d/d0)^2 at common times, and the time to reach fixed values of (d/d0)^2
print(f"{'case':>18} {'t us':>7} {'d2':>8} {'d2 ref':>8} {'diff':>9} | failed cells")
for r in runs:
    for t in np.arange(2.0e-5, 2.2e-4, 2.0e-5):
        if r["t"][0] <= t <= min(r["t"][-1], tm[-1]):
            a, b = np.interp(t, r["t"], r["d2"]), np.interp(t, tm, d2m); print(f"{r['case']:>18} {t*1e6:7.1f} {a:8.4f} {b:8.4f} {a-b:+9.4f} | {r['nfail']:.0f}")
    for q in (0.5, 0.1, 0.01):
        if r["d2"].min() < q < r["d2"][0]:
            a, b = np.interp(-q, -r["d2"], r["t"]), np.interp(-q, -d2m, tm); print(f"{r['case']:>18} time to d2={q:g}: {a*1e6:.2f} us, reference {b*1e6:.2f} us ({100*(a/b-1):+.2f} %)")

# Figure
plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.2)); ax = axs.ravel()
REF = dict(color=INK, lw=1.0, zorder=1); tend = max(r["t"][-1] for r in runs)
m = tm <= tend
ax[0].plot(tm[m]*1e6, d2m[m], label="reference", **REF); ax[1].plot(tm[m]*1e6, TIm[m], **REF)
for tq in args.times:
    if not any(tq in r["prof"] for r in runs): continue
    ax[2].plot(rr*1e6, model(Tm, tq), **REF)
    g = rr >= np.interp(tq, tm, Rm); ax[3].plot(rr[g]*1e6, model(Ym, tq)[g], **REF)
for i, r in enumerate(runs):
    st = dict(ls="none", marker=MARKERS[i % len(MARKERS)], ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](0.88*i/max(len(runs)-1, 1)), zorder=2)
    # Markers evenly spaced in time and in radius, staggered between the grids
    k = np.unique(np.searchsorted(r["t"], (np.arange(NMARK)+(i+0.5)/len(runs))*tend/NMARK)); k = k[k < len(r["t"])]
    ax[0].plot(r["t"][k]*1e6, r["d2"][k], label=r["label"], **st); ax[1].plot(r["t"][k]*1e6, r["TI"][k], **st)
    for tq, (tf, rl, Tl, rg, Tg, Yg) in r["prof"].items():
        rs = np.concatenate([rl, rg]); T = np.concatenate([Tl, Tg]); xs = (np.arange(NMARK)+(i+0.5)/len(runs))*rr[-1]/NMARK
        k = np.unique(np.clip(np.searchsorted(rs, xs), 0, len(rs)-1)); ax[2].plot(rs[k]*1e6, T[k], **st)
        k = np.unique(np.clip(np.searchsorted(rg, xs[xs >= rg[0]]), 0, len(rg)-1)); ax[3].plot(rg[k]*1e6, Yg[k], **st)
ax[0].set(xlabel=r"$t$ [$\mu$s]", ylabel=r"$(d/d_0)^2$"); ax[1].set(xlabel=r"$t$ [$\mu$s]", ylabel=r"$T_I$ [K]")
c = np.median(TIm[m]); ax[1].set_ylim(c-5.0, c+5.0)
ax[2].set(xlabel=r"$r$ [$\mu$m]", ylabel=r"$T$ [K]"); ax[3].set(xlabel=r"$r$ [$\mu$m]", ylabel=r"$Y_v$")
for a, l in zip(ax, "abcd"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=1.2, rect=(0.0, 0.0, 1.0, 0.94))
fig.legend(*ax[0].get_legend_handles_labels(), loc="upper center", ncol=len(runs)+1, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = args.root/"d2.pdf"; fig.savefig(out); print("wrote", out)
