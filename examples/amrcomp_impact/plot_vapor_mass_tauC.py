"""Vapor mass over initial liquid mass vs time for several chemical relaxation times tau_C at one resolution.
Data from monitor/impact_<case>_cpd<CPD>_conservation. Styles, markers, legend and size match plot_liquid_heat_tauT.py.
Usage: python -I plot_vapor_mass_tauC.py [cpd, default 100]  ->  vapor_mass_tauC_cpd<CPD>.pdf"""
import re
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CPD = int(sys.argv[1]) if len(sys.argv) > 1 else 100
OUT = f"vapor_mass_tauC_cpd{CPD}"
T_END = 9.0
# (case, legend label), slowest to fastest; missing cases are skipped
CASES = [("MT",          r"$\tau_C=\infty$"),
         ("MTCtauC10",   r"$\tau_C=10.0$"),
         ("MTCtauC1",    r"$\tau_C=1.00$"),
         ("MTCtauC0.3",  r"$\tau_C=0.30$"),
         ("MTCtauC0.1",  r"$\tau_C=0.10$"),
         ("MTCtauC0.05", r"$\tau_C=0.05$"),
         ("MTCtauC0.03", r"$\tau_C=0.03$"),
         ("MTCtauC0.01", r"$\tau_C=0.01$"),
         ("MTC",         r"$\tau_C=0.00$")]
# Same marker per tau as plot_liquid_heat_tauT.py
STYLES = {"MT":          dict(marker="D", ms=5.5),
          "MTCtauC10":   dict(marker="^", ms=6.5),
          "MTCtauC1":    dict(marker="v", ms=6.5),
          "MTCtauC0.3":  dict(marker="<", ms=6.5),
          "MTCtauC0.1":  dict(marker=">", ms=6.5),
          "MTCtauC0.05": dict(marker="p", ms=6.5),
          "MTCtauC0.03": dict(marker="h", ms=6.5),
          "MTCtauC0.01": dict(marker="o", ms=5.5),
          "MTC":         dict(marker="s", ms=6.0)}
COLW = 14
LOGY = True        # False shows a linear axis
NMARK = 20         # markers per case, evenly spaced in time and staggered between cases
LEGEND_NCOL = 3
FIGSIZE = (3.4, 3.15)
LINE = dict(ls="-", lw=1.1, mew=1.3, mfc="none")   # line through every sample, open markers on it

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


COLORMAP = "plasma"          # any matplotlib colormap name
CMAP_RANGE = (0.0, 0.88)      # part of the colormap used (slow end, fast end); trims the pale yellow end of viridis
TAU_RANGE = (10.0, 0.01)      # log10(tau) mapped inside CMAP_RANGE; Inst M sits at the slow end, Inst MT/MTC at the fast end
TAU_PAD = 0.12                # fraction of CMAP_RANGE kept free at each end for the instantaneous cases


def color_of(case):
    """Colormap color of a case from log10(tau): same tau, same color in both tau plots."""
    m = re.search(r"tau[TC]([\d.]+)$", case)
    if m:
        s = np.log10(TAU_RANGE[0]/float(m.group(1)))/np.log10(TAU_RANGE[0]/TAU_RANGE[1])
        s = TAU_PAD + (1.0 - 2.0*TAU_PAD)*min(max(s, 0.0), 1.0)
    else:
        s = 0.0 if case in ("M", "MT") else 1.0   # MT (tau_C=inf) is the slow end here
    s = CMAP_RANGE[0] + (CMAP_RANGE[1] - CMAP_RANGE[0])*min(max(s, 0.0), 1.0)
    return matplotlib.colormaps[COLORMAP](s)


ARROW_T = 7.0                 # time of the decreasing-tau arrow, drawn from the slowest to the fastest finite-tau curve
ARROW_SHRINK = 0.08           # fraction of the arrow span (in log y) trimmed at each end, off the curves
ARROW_LABEL = r"${sym}\to 0$"  # label along the arrow, {sym} is tau_T or tau_C; e.g. r"decreasing ${sym}$"


def tau_arrow(ax, curves, sym):
    """Arrow across the finite-tau curves at ARROW_T pointing toward decreasing tau, labeled on its left."""
    fin = [(float(re.search(r"tau[TC]([\d.]+)$", c).group(1)), np.interp(ARROW_T, t, y)) for c, t, y in curves if re.search(r"tau[TC]", c)]
    if len(fin) < 2:
        return
    y0, y1 = max(fin)[1], min(fin)[1]
    l0, l1 = (np.log10(y0), np.log10(y1)) if LOGY else (y0, y1)
    l0, l1 = l0 + ARROW_SHRINK*(l1 - l0), l1 - ARROW_SHRINK*(l1 - l0)
    y0, y1 = (10.0**l0, 10.0**l1) if LOGY else (l0, l1)
    ax.annotate("", xy=(ARROW_T, y1), xytext=(ARROW_T, y0), arrowprops=dict(arrowstyle="-|>", lw=1.3, color="k", mutation_scale=12), zorder=5)
    ym = 10.0**(0.5*(l0 + l1)) if LOGY else 0.5*(l0 + l1)
    ax.text(ARROW_T - 0.12, ym, ARROW_LABEL.format(sym=sym), rotation=90, ha="right", va="center", fontsize=LEGEND_FONTSIZE, zorder=5,
            bbox=dict(fc="white", ec="none", pad=0.5))


def marker_index(t, i, n):
    """Indices of the NMARK marker times of case i of n, offset by a fraction of the spacing so symbols do not overlap."""
    dt = T_END/NMARK
    tm = np.arange(NMARK)*dt + (i + 0.5)*dt/n
    return np.unique(np.clip(np.searchsorted(t, tm[tm <= t[-1]]), 0, len(t) - 1))


def finish(fig, ax, ylabel, out):
    """Axes, row-major legend above the axes and save; identical in both tau plots."""
    ax.set_xlabel(r"$t$", labelpad=2.5)
    ax.set_ylabel(ylabel)
    ax.set_xlim(0.0, T_END)
    ax.set_xticks(np.arange(0.0, T_END + 1.0e-9, 2.0))
    if LOGY:
        ax.set_yscale("log")
    else:
        ax.set_ylim(bottom=0.0)
    ax.tick_params(which="both", top=True, right=True, pad=2.5)
    h, l = ax.get_legend_handles_labels()
    ncol = min(LEGEND_NCOL, len(h))
    nrow = -(-len(h)//ncol)
    # Matplotlib fills legend columns first: reorder so entries read row by row
    order = [r*ncol + c for c in range(ncol) for r in range(nrow) if r*ncol + c < len(h)]
    fig.legend([h[k] for k in order], [l[k] for k in order], loc="upper center", ncol=ncol, frameon=False, fontsize=LEGEND_FONTSIZE,
               handlelength=1.4, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.1)
    fig.tight_layout(pad=0.6, rect=(0.0, 0.0, 1.0, 1.0 - 0.078*nrow))
    fig.savefig(HERE/(out+".pdf"))
    print(HERE/(out+".pdf"))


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


# MT carries no vapor and has no monitor file at this resolution: its m_v=0 curve is synthesized on another run's time samples
ZERO_CASES = ("MT",)
ZERO_PAD = 0.04     # fraction of the log axis height left below the m_v=0 curve, keeps its markers off the tick labels
present = [(c, lab) for c, lab in CASES if c in ZERO_CASES or (HERE/"monitor"/f"impact_{c}_cpd{CPD}_conservation").exists()]
t_ref = read_monitor(HERE/"monitor"/f"impact_{next(c for c, _ in present if c not in ZERO_CASES)}_cpd{CPD}_conservation")["Time"]
fig, ax = plt.subplots(figsize=FIGSIZE)
curves = []
zero_lines = []
for i, (case, lab) in enumerate(present):
    if case in ZERO_CASES:
        t = t_ref[t_ref <= T_END]
        line, = ax.plot(t, np.full_like(t, np.nan if LOGY else 0.0), markevery=list(marker_index(t, i, len(present))), label=lab,
                        color=color_of(case), clip_on=False, zorder=4, **LINE, **STYLES[case])
        zero_lines.append(line)
        print(f"{case:12s} t_end = {t[-1]:.3f}, m_v/m_l0 = 0 (synthesized)")
        continue
    # Monitor masses are per slab of thickness dz = finest dx: normalize by the run's own initial liquid mass
    d = read_monitor(HERE/"monitor"/f"impact_{case}_cpd{CPD}_conservation")
    t, y = d["Time"], d["Vapor Mass"]/d["Liquid Mass"][0]
    m = (t <= T_END) & ((y > 0.0) if LOGY else True)
    t, y = t[m], y[m]
    ax.plot(t, y, markevery=list(marker_index(t, i, len(present))), label=lab, color=color_of(case), **LINE, **STYLES[case])
    curves.append((case, t, y))
    print(f"{case:12s} t_end = {t[-1]:.3f}, m_v/m_l0 = {y[-1]:.4e}")
tau_arrow(ax, curves, r"\tau_C")
if LOGY and zero_lines:
    # A log axis has no zero: the m_v=0 curves run just above the bottom edge
    ax.set_yscale("log")
    ybot, ytop = ax.get_ylim()
    ax.set_ylim(ybot*(ybot/ytop)**ZERO_PAD, ytop)
    for line in zero_lines:
        line.set_ydata(np.full_like(line.get_xdata(), ybot))
finish(fig, ax, r"$m_v/m_{l,0}$", OUT)
