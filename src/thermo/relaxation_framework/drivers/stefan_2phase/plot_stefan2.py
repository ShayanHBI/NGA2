"""Two-phase Stefan problem with a conducting liquid: interface, heat of the two sides, T of vapor and liquid against two similarity solutions.
Conventional (constant densities, error functions) and EOS density of both phases (columns of the monitor and profile files, module stefan_ref).
Usage: python plot_stefan2.py [grids, default 64 128] [--root dir with the monitor files]  ->  stefan_2phase.pdf next to this script."""
import argparse
from math import sqrt
from pathlib import Path
import numpy as np
from scipy.special import erf, erfc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from design import conv, eos

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("grids", nargs="*", type=int, default=[64, 128])
ap.add_argument("--root", type=Path, default=here/"runs/monitor")
args = ap.parse_args()
TI, L, CP, KV, KL, R0, RL, DTW, A0 = 500.0, 1.0e5, 2000.0, 1.0, 5.0, 5.0, 50.0, 60.0, 1.0e-4
T0, TEND = 6.25e-4, 2.5e-3; AL = KL/(RL*CP); NMARK = 14
INK = "#333333"; MUTED = "#8a8a8a"; MARKERS = ["o", "s", "^", "D"]
LC = dict(color=INK, lw=1.0, zorder=1); LV = dict(color=MUTED, lw=1.2, ls="--", zorder=1.5)
plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.2)); ax = axs.ravel()
t = np.linspace(T0, TEND, 300); ds = 2*sqrt(A0)*(np.sqrt(t)-sqrt(T0)); z = 2*sqrt(A0*TEND)


def load(name):
    f = args.root/name
    return np.loadtxt(f if f.exists() else f.with_name(f.name+".gz"), skiprows=2)


for c, dTl in (("hot", 3.0), ("cold", -3.0)):
    lc, llc = conv(TI, DTW, dTl, L, CP, CP, KV, KL, R0, RL); lam, mI, thv, thl = eos(TI, DTW, dTl, L, CP, CP, KV, KL, R0, RL)
    first = c == "hot"
    fv, fl = KV*DTW*2/sqrt(np.pi)*np.exp(-lc**2)/erf(lc), KL*dTl*2/sqrt(np.pi)*np.exp(-llc**2)/erfc(llc)*sqrt(A0/AL)
    ax[0].plot(t*1e3, lc*ds*1e3, label="constant densities" if first else None, **LC)
    ax[0].plot(t*1e3, lam*ds*1e3, label=r"$\rho_k(p,T_k)$" if first else None, **LV)
    for a, b in ((fv, -KV*thv), (fl, KL*thl)):
        ax[1].plot(t*1e3, a*ds/(2*A0)*1e-3, **LC); ax[1].plot(t*1e3, b*ds/(2*A0)*1e-3, **LV)
    for i, n in enumerate(args.grids):
        st = dict(ls="none", marker=MARKERS[i], ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](0.88*i/max(len(args.grids)-1, 1)), zorder=2)
        d = load(f"st2_{c}_nx{n}_interface"); tm = d[:, 1]
        if np.abs(d[:, 3]-d[0, 3]-lam*2*sqrt(A0)*(np.sqrt(tm)-sqrt(T0))).max() > 1e-8:
            raise SystemExit("reference of the monitor differs from the problem data of this script")
        k = np.searchsorted(tm, T0+(np.arange(NMARK)+(i+0.5)/len(args.grids))*(TEND-T0)/NMARK)
        ax[0].plot(tm[k]*1e3, (d[k, 2]-d[0, 2])*1e3, label=f"{n} cells" if first else None, **st)
        ax[1].plot(tm[k]*1e3, d[k, 8]*1e-3, **st); ax[1].plot(tm[k]*1e3, d[k, 11]*1e-3, **st)
        a = np.loadtxt(args.root/f"st2_{c}_nx{n}_profile_6.txt"); s = d[-1, 2]
        if i == len(args.grids)-1:
            r = load(f"st2_{c}_nx{n}_interface")[-1]; g = a[a[:, 3] < 1]; l = a[a[:, 3] > 0]
            # Curves against the distance to the interface of each solution
            xv = np.linspace(0, lc, 200); ax[2].plot((lc-xv)*z*1e3, TI+DTW*(1-erf(xv)/erf(lc)), **LC)
            y = np.linspace(0, 3, 300); ax[3].plot(y*z*1e3, TI+dTl*(1-erfc(llc+y*sqrt(A0/AL))/erfc(llc)), **LC)
            ax[2].plot((r[3]-g[:, 1])*1e3, g[:, 11], **LV); ax[3].plot((l[:, 2]-r[3])*1e3, l[:, 12], **LV)
        g = a[a[:, 3] <= 0]; l = a[a[:, 3] >= 1]; l = l[l[:, 2] < s+2.1e-3]
        for q, m, x, T in ((2, g, s-g[:, 1], g[:, 4]), (3, l, l[:, 2]-s, l[:, 5])):
            w = max(1, round(len(x)/NMARK)); ax[q].plot(x[(i*w)//len(args.grids)::w]*1e3, T[(i*w)//len(args.grids)::w], **st)
ax[0].set(xlabel=r"$t$ [ms]", ylabel=r"$x_I-x_{I,0}$ [mm]"); ax[1].set(xlabel=r"$t$ [ms]", ylabel=r"heat to the interface [kJ/m$^2$]")
ax[2].set(xlabel=r"$x_I-x$ [mm]", ylabel=r"$T_g$ [K]"); ax[3].set(xlabel=r"$x-x_I$ [mm]", ylabel=r"$T_l$ [K]", xlim=(0, 2))
ax[0].text(1.6, 0.27, "hot", ha="right"); ax[0].text(2.1, 0.17, "cold"); ax[1].text(1.75, 0.185, "vapor, cold", ha="right"); ax[1].text(2.24, 0.132, "vapor, hot", ha="center")
ax[1].text(1.9, 0.012, "liquid, hot"); ax[1].text(1.9, -0.035, "liquid, cold")
ax[2].text(0.62, 535, "hot"); ax[2].text(0.32, 545, "cold", ha="right"); ax[3].text(1.0, 502.2, "hot"); ax[3].text(1.0, 497.6, "cold")
for a, l in zip(ax, "abcd"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=1.2, rect=(0.0, 0.0, 1.0, 0.94))
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
fig.savefig(here/"stefan_2phase.pdf"); print("wrote", here/"stefan_2phase.pdf")
