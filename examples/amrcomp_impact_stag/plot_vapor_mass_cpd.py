"""Mesh study of the shock-drop case: vapor mass over initial drop mass vs time for several cells per diameter (CPD).
Usage: python plot_vapor_mass_cpd.py [model] [cpd ...]  (default MTC 50 100 200)  ->  vapor_mass_<model>_cpd.pdf"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
MODEL = sys.argv[1] if len(sys.argv) > 1 else "MTC"
CPD = [int(c) for c in sys.argv[2:]] if len(sys.argv) > 2 else [50, 100, 200]
OUT = f"vapor_mass_{MODEL}_cpd"
# Per-frame metrics of runs that predate the per-case monitors
FRAMES = {100: HERE/"exp_comparison"/f"m_{MODEL}.npz"}
# Mesh study end time, from the per-CPD inputs
TMAX = max(float(l.split(":")[1]) for f in HERE.glob("input_cpd*") for l in open(f) if l.split(":")[0].strip() == "Max time")
YSCALE = 1.0e4
NMARK = 20
COLW = 14
STYLES = {50:  dict(marker="^", color="red", ms=6.5, mew=1.3, mfc="none"),
          100: dict(marker="s", color="blue", ms=6.0, mew=1.3, mfc="none"),
          200: dict(marker="o", color="fuchsia", ms=4.5, mew=0)}

AXES_LABEL_FONTSIZE = 15
NUMBER_FONTSIZE     = 12
LEGEND_FONTSIZE     = 12
plt.rcParams.update({
    "text.usetex":         True,
    "font.family":         "serif",
    "font.size":           12.0,
    "axes.labelsize":      AXES_LABEL_FONTSIZE,
    "xtick.labelsize":     NUMBER_FONTSIZE,
    "ytick.labelsize":     NUMBER_FONTSIZE,
    "axes.linewidth":      1.3,
    "xtick.major.width":   1.2,
    "ytick.major.width":   1.2,
    "xtick.minor.width":   0.9,
    "ytick.minor.width":   0.9,
    "xtick.major.size":    4.5,
    "ytick.major.size":    4.5,
    "xtick.minor.size":    2.6,
    "ytick.minor.size":    2.6,
    "xtick.direction":     "in",
    "ytick.direction":     "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})


def read_monitor(path):
    """Columns of an NGA2 monitor file by header name, one row per step (last occurrence kept)."""
    lines = path.read_text().splitlines()
    head = [l for l in lines if l.split() and not l.split()[0].isdigit()]
    ncol = max(len(l) for l in head)//COLW+1
    names = [" ".join(h[i*COLW:(i+1)*COLW].strip() for h in head).strip() for i in range(ncol)]
    rows = {}
    for l in lines:
        tok = l.split()
        if not tok or not tok[0].isdigit():
            continue
        try:
            rows[int(tok[0])] = [float(v) for v in tok]
        except ValueError:
            continue   # partial last line of a running case
    data = np.array([rows[k] for k in sorted(rows) if len(rows[k]) == len(rows[min(rows)])])
    return {n: data[:, i] for i, n in enumerate(names) if n and i < data.shape[1]}


fig, ax = plt.subplots(figsize=(5.0, 3.8))
for cpd in CPD:
    mon = HERE/"monitor"/f"impact_{MODEL}_cpd{cpd}_conservation"
    if mon.exists():
        # Monitor masses are per slab of thickness dz = finest dx: normalize by the run's own initial liquid mass
        d = read_monitor(mon)
        t, y = d["Time"], d["Vapor Mass"]/d["Liquid Mass"][0]
    elif cpd in FRAMES and FRAMES[cpd].exists():
        d = np.load(FRAMES[cpd])
        t, y = d["t"], d["mV"]/d["mL"][0]
        print(f"cpd{cpd}: no monitor, using frame metrics {FRAMES[cpd]}")
    else:
        print(f"skip cpd{cpd}: {mon} not found")
        continue
    m = t <= TMAX
    t, y = t[m], y[m]
    # About NMARK markers evenly spaced in time
    idx = np.unique(np.searchsorted(t, np.linspace(t[0], t[-1], NMARK)))
    ax.plot(t[idx], y[idx]*YSCALE, ls="none", label=rf"${cpd}$ CPD", **STYLES[cpd])
    print(f"cpd{cpd}: t_end = {t[-1]:.3f}, m_v/m_l0 = {y[-1]:.4e}")
ax.set_xlabel(r"$t$", labelpad=2.5)
ax.set_ylabel(r"$m_v/m_{l,0}\;\left(\times 10^{-4}\right)$")
ax.set_xlim(0.0, TMAX)
ax.set_ylim(bottom=0.0)
ax.tick_params(which="both", top=True, right=True, pad=2.5)
ax.legend(fontsize=LEGEND_FONTSIZE, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(HERE/(OUT+".pdf"))
print(HERE/(OUT+".pdf"))
