"""Stefan problem (Welch & Wilson 2000 Sec. 4): stefan_stag monitors and final vapor temperature profiles vs the exact solution.
Usage: python plot_stefan.py [grids, default 25 50 100] [run label, e.g. dist]  ->  stefan_validation[_label].pdf next to this file, error table on stdout."""
import sys
from math import erf, exp, sqrt, pi
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
GRIDS = [int(a) for a in sys.argv[1:] if a.isdigit()] or [25, 50, 100]
LABEL = "".join("_"+a for a in sys.argv[1:] if not a.isdigit())
RAMP = ["#86b6ef", "#2a78d6", "#104281"] if len(GRIDS) <= 3 else ["#b7d3f6", "#6da7ec", "#2a78d6", "#1c5cab", "#0d366b"]
COLORS = {n: RAMP[i] for i, n in enumerate(sorted(GRIDS))}   # ordinal blue ramp: coarse -> fine
LX = 1.2e-3
# Exact-solution data (must match input: Tsat, superheat, rho_v, cp_v, k_v, h_lg)
TSAT, DTW, RHOV, CPV, KV, HLG = 500.0, 5.0, 5.0, 200.0, 1.0, 1.0e4
ALPHA = KV/(RHOV*CPV)


def solve_lambda(st):
    a, b = 0.0, 2.0
    for _ in range(200):
        lam = 0.5*(a+b)
        if lam*exp(lam**2)*erf(lam) > st/sqrt(pi):
            b = lam
        else:
            a = lam
    return lam


LAM = solve_lambda(CPV*DTW/HLG)


def monitor(name):
    f = HERE/"monitor"/name
    if not f.exists():
        return None
    d = np.loadtxt(f, skiprows=2)
    return {"t": d[:, 1], "xI": d[:, 2], "xIex": d[:, 3], "uL": d[:, 5], "uLex": d[:, 6], "PI": d[:, 7], "Qw": d[:, 8], "Qwex": d[:, 9]}


def final_profile(case):
    yt.set_log_level(40)
    files = sorted((HERE/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
    ds = yt.load(str(files[-1])); n = int(ds.domain_dimensions[0])
    cg = ds.covering_grid(level=0, left_edge=ds.domain_left_edge, dims=ds.domain_dimensions)
    VF = np.array(cg["boxlib", "VF"])[:, 0, 0]; TG = np.array(cg["boxlib", "TG"])[:, 0, 0]
    x = (np.arange(n)+0.5)*LX/n
    return x, np.where(VF < 1.0-1.0e-12, TG, np.nan), float(ds.current_time)


def displacement_error(m):
    with np.errstate(invalid="ignore"):
        return (m["xI"]-m["xI"][0])/(m["xIex"]-m["xIex"][0])-1.0


fig, ax = plt.subplots(2, 2, figsize=(10, 7.5), constrained_layout=True)
for a in ax.flat:
    a.grid(color="#e4e3df", lw=0.6); a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

rows = []
ctrl = monitor("stefan_stefan_nx25_nocm") if LABEL in ("", "_dist") else None
N10 = "N10" in LABEL
for n in GRIDS:
    m = monitor(f"stefan_stefan_nx{n}{LABEL}")
    if m is None:
        continue
    c = COLORS[n]
    ax[0, 0].plot(m["t"]*1e3, m["xI"]*1e3, color=c, lw=2, label=f"{n} cells")
    err = 100*(m["xI"]/m["xIex"]-1) if m["xI"][0] == 0.0 else 100*displacement_error(m)
    ax[0, 1].plot(m["t"]*1e3, err, color=c, lw=2, label=f"{n} cells")
    ax[1, 0].plot(m["t"]*1e3, m["uL"], color=c, lw=1.5, label=f"{n} cells")
    x, TG, tf = final_profile(f"stefan_nx{n}{LABEL}")
    ax[1, 1].plot(x*1e3, TG, "o-", color=c, ms=4, lw=1.2, label=f"{n} cells")
    rows.append((n, m["t"][-1], 100*(m["xI"][-1]/m["xIex"][-1]-1), 100*displacement_error(m)[-1], 100*(m["uL"][-1]/m["uLex"][-1]-1), 100*(m["Qw"][-1]/m["Qwex"][-1]-1), m["PI"].min()-m["PI"][0], m["PI"].max()-m["PI"][0]))
    m_last = m

# Exact solution (wall reference at the first cell centre of each grid; drawn for the finest grid run)
t = m_last["t"]
ax[0, 0].plot(t*1e3, m_last["xIex"]*1e3, color="black", lw=1.2, ls="--", label="exact")
ax[1, 0].plot(t*1e3, m_last["uLex"], color="black", lw=1.2, ls="--", label="exact")
if ctrl is not None:
    ax[0, 0].plot(ctrl["t"]*1e3, ctrl["xI"]*1e3, color="#8a8984", lw=1.5, ls=":", label="25 cells, no mixed-cell conduction")
ax[0, 1].axhline(0.0, color="black", lw=1.0, ls="--")
xw = 0.5*LX/GRIDS[-1]
xs = np.linspace(xw, xw+2*LAM*sqrt(ALPHA*tf), 200)
ax[1, 1].plot(xs*1e3, TSAT+DTW-DTW*np.array([erf((xx-xw)/(2*sqrt(ALPHA*tf))) for xx in xs])/erf(LAM), color="black", lw=1.2, ls="--", label="exact")
ax[1, 1].axhline(TSAT, color="#8a8984", lw=0.8)

ax[0, 0].set(xlabel="t [ms]", ylabel="interface position x$_I$ [mm]", title="Interface position")
ax[0, 1].set(xlabel="t [ms]", ylabel="error [%]", title="x$_I$ / exact − 1" if m_last["xI"][0] == 0.0 else "(x$_I$ − x$_I$(t$_0$)) / exact − 1")
ax[1, 0].set(xlabel="t [ms]", ylabel="u$_l$ [m/s]", title="Liquid velocity (outlet cell)")
ax[1, 1].set(xlabel="x [mm]", ylabel="T$_v$ [K]", title=f"Vapor temperature at t = {tf*1e3:.2f} ms")
ax[1, 1].set_ylim(TSAT-0.5, TSAT+DTW+0.5)
for a in ax.flat:
    a.legend(frameon=False, fontsize=8)
fig.suptitle(("1D Stefan problem from scratch (nucleation at the wall), " if m_last["xI"][0] == 0.0 else "1D Stefan problem, ")+("refitted fluid (h$_{lg}$, c$_{p,v}$, k$_v$ ×10): " if N10 else "Welch & Wilson fluid: ")+f" St = {CPV*DTW/HLG:.2f}, λ = {LAM:.4f}, α$_v$ = {ALPHA:.0e} m²/s", fontsize=11)
fig.savefig(HERE/f"stefan_validation{LABEL}.pdf")

print(f"{'nx':>4} {'t_end':>9} {'xI err%':>9} {'disp err%':>10} {'uL err%':>9} {'Qwall err%':>11} {'PI-psat min/max [Pa]':>22}")
for r in rows:
    print(f"{r[0]:4d} {r[1]:9.3e} {r[2]:9.3f} {r[3]:10.3f} {r[4]:9.3f} {r[5]:11.3f} {r[6]:10.1f} {r[7]:10.1f}")
if len(rows) >= 2:
    d = [r[3] for r in rows]
    for i in range(len(d)-1):
        print(f"observed order (displacement) {rows[i][0]}->{rows[i+1][0]}: {np.log(abs(d[i]/d[i+1]))/np.log(rows[i+1][0]/rows[i][0]):.2f}")
