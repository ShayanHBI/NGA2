"""Evaporating drop: (d/d0)^2, interface temperature, T(r) and Y_v(r) of several grids against the reference model (table of the input file, constant gas density)
and, dashed on top of it if drp_fast_eos.npz is next to the script, the same 1D model with the EOS gas density (eos_ref.py).
Dotted: d2 law, steady gas layer without outer boundary, constant properties.
Usage: python -I plot_d2.py [cases, default drp_b16_l2 drp_b24_l2 drp_b32_l2] [--times profile times in s] [--root dir with monitor/ and amrviz/] [--input input file] [--eos EOS reference] [--out figure name]  ->  <root>/d2.pdf, errors on stdout."""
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
ap.add_argument("--input", type=Path, default=HERE/"input")
ap.add_argument("--eos", type=Path, default=HERE/"drp_fast_eos.npz")
ap.add_argument("--out", default="d2.pdf")
args = ap.parse_args()
yt.set_log_level("error")

INK = "#333333"; MUTED = "#8a8a8a"
MARKERS = ["o", "s", "^", "D", "v"]; NMARK = 15

# Reference table: line 2 nt nr R0 re X Te Td0 S, line 3 radii, rows t R T_I+S Y_I T(r)+S Y(r)
table = next(l.split("#")[0].split(":", 1)[1].strip() for l in open(args.input) if l.startswith("Reference table"))
with open(args.input.parent/table) as f:
    f.readline(); h = f.readline().split(); rr = np.array(f.readline().split(), dtype=float)
    nr = int(h[1]); R0, S = float(h[2]), float(h[7]); tab = np.fromfile(f, sep=" ").reshape(-1, 4+2*nr)
tm, Rm, TIm, Tm, Ym = tab[:, 0], tab[:, 1], tab[:, 2]-S, tab[:, 4:4+nr]-S, tab[:, 4+nr:]
d2m = (Rm/R0)**2
# d2 law: (d/d0)^2 = 1-K*t, K = 8*rho_g*D_v*ln(1/(1-Y_I))/(rho_l*d0^2), NASG/SG liquid density at the drop temperature
inp = dict((x.strip() for x in l.split("#")[0].split(":", 1)) for l in open(args.input) if ":" in l.split("#")[0]); g = lambda k: float(inp[k])
rhol = (g("Pressure")+g("Liquid pinf"))/((g("Liquid gamma")-1)*g("Liquid cv")*(g("Drop temperature")+S)); Klaw = 8*g("Gas rhoD")*np.log(1/(1-np.median(tab[:, 3])))/(rhol*4*R0**2)
print(f"d2 law: rho_l {rhol:.4f}, K {Klaw:.1f} 1/s, life {1/Klaw:.3e} s")
# 1D reference with the EOS gas density, added to the conventional one if present
eos = np.load(args.eos) if args.eos.exists() else None
# Time unit of the output, scaled to the life of the drop
ts, tu, tl_ = (1e3, "ms", "ms") if tm[-1] > 1.0e-3 else (1e6, "us", r"$\mu$s"); dt0 = 2.0e-5 if ts == 1e6 else 5.0e-4
refs = [("reference", tm, d2m, TIm)] + ([("EOS reference", eos["t"], eos["d2"], eos["TI"])] if eos is not None else [])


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
print(f"{'case':>18} {'t '+tu:>7} {'d2':>8} {'d2 ref':>8} {'diff':>9} | failed cells")
for r in runs:
    for t in np.arange(1, 11)*dt0:
        if r["t"][0] <= t <= min(r["t"][-1], tm[-1]):
            a, b = np.interp(t, r["t"], r["d2"]), np.interp(t, tm, d2m); print(f"{r['case']:>18} {t*ts:7.2f} {a:8.4f} {b:8.4f} {a-b:+9.4f} | {r['nfail']:.0f}")
    for name, tr, d2r, TIr in refs:
        for q in (0.7, 0.5, 0.1, 0.05, 0.02, 0.01):
            if max(r["d2"].min(), d2r.min()) < q < r["d2"][0]:
                a, b = np.interp(-q, -r["d2"], r["t"]), np.interp(-q, -d2r, tr); print(f"{r['case']:>18} time to d2={q:g}: {a*ts:.3f} {tu}, {name} {b*ts:.3f} {tu} ({100*(a/b-1):+.2f} %)")
        w = (r["t"] > 0.5*dt0) & (r["t"] < 10.0*dt0) & (r["t"] <= tr[-1])
        if w.any():
            dT = np.abs(r["TI"][w]-np.interp(r["t"][w], tr, TIr)); print(f"{r['case']:>18} max |T_I - {name}| = {dT.max():.4f} K at {r['t'][w][dT.argmax()]*ts:.3f} {tu}")

# Figure
plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.2)); ax = axs.ravel()
REF = dict(color=INK, lw=1.0, zorder=1); DASH = dict(color=MUTED, lw=1.2, ls="--", zorder=1.5); tend = max(r["t"][-1] for r in runs)
m = tm <= tend
ax[0].plot(tm[m]*ts, d2m[m], label=r"reference, $\rho_g$ constant", **REF); ax[1].plot(tm[m]*ts, TIm[m], **REF)
if eos is not None:
    w = eos["t"] <= tend
    ax[0].plot(eos["t"][w]*ts, eos["d2"][w], label=r"reference, $\rho_g(p,T,Y_v)$", **DASH); ax[1].plot(eos["t"][w]*ts, eos["TI"][w], **DASH)
tl = np.array([0.0, min(tend, 1/Klaw)]); ax[0].plot(tl*ts, 1-Klaw*tl, label=r"$d^2$ law", color=INK, lw=0.9, ls=":", zorder=1)
for tq in args.times:
    if not any(tq in r["prof"] for r in runs): continue
    ax[2].plot(rr*1e6, model(Tm, tq), **REF)
    g = rr >= np.interp(tq, tm, Rm); ax[3].plot(rr[g]*1e6, model(Ym, tq)[g], **REF)
    if eos is not None:
        for j in np.flatnonzero(np.isclose(eos["tp"], tq, rtol=1.0e-6, atol=0.0)):
            ax[2].plot(eos["r"][j]*1e6, eos["T"][j], **DASH); ax[3].plot(eos["r"][j]*1e6, eos["Y"][j], **DASH)
for i, r in enumerate(runs):
    st = dict(ls="none", marker=MARKERS[i % len(MARKERS)], ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](0.88*i/max(len(runs)-1, 1)), zorder=2)
    # Markers evenly spaced in time and in radius, staggered between the grids
    k = np.unique(np.searchsorted(r["t"], (np.arange(NMARK)+(i+0.5)/len(runs))*tend/NMARK)); k = k[k < len(r["t"])]
    ax[0].plot(r["t"][k]*ts, r["d2"][k], label=r["label"], **st); ax[1].plot(r["t"][k]*ts, r["TI"][k], **st)
    for tq, (tf, rl, Tl, rg, Tg, Yg) in r["prof"].items():
        rs = np.concatenate([rl, rg]); T = np.concatenate([Tl, Tg]); xs = (np.arange(NMARK)+(i+0.5)/len(runs))*rr[-1]/NMARK
        k = np.unique(np.clip(np.searchsorted(rs, xs), 0, len(rs)-1)); ax[2].plot(rs[k]*1e6, T[k], **st)
        k = np.unique(np.clip(np.searchsorted(rg, xs[xs >= rg[0]]), 0, len(rg)-1)); ax[3].plot(rg[k]*1e6, Yg[k], **st)
ax[0].set(xlabel=rf"$t$ [{tl_}]", ylabel=r"$(d/d_0)^2$"); ax[1].set(xlabel=rf"$t$ [{tl_}]", ylabel=r"$T_I$ [K]")
c = np.median(TIm[m]); ax[1].set_ylim(c-5.0, c+5.0)
ax[2].set(xlabel=r"$r$ [$\mu$m]", ylabel=r"$T$ [K]"); ax[3].set(xlabel=r"$r$ [$\mu$m]", ylabel=r"$Y_v$")
for a, l in zip(ax, "abcd"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
# Legend filled row by row, three entries per row
hl, ll = ax[0].get_legend_handles_labels(); ncol = 2 if len(hl) == 4 else min(len(hl), 3); order = [i for c in range(ncol) for i in range(c, len(hl), ncol)]
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=1.2, rect=(0.0, 0.0, 1.0, 0.94 if len(hl) <= 3 else 0.90))
fig.legend([hl[i] for i in order], [ll[i] for i in order], loc="upper center", ncol=ncol, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = args.root/args.out; fig.savefig(out); print("wrote", out)
