"""(a) Equivalent mean liquid temperature rise over T_r-T_l0 for the tau_T series (as plot_liquid_heat_tauT.py) and
(b) vapor mass over initial liquid mass for the tau_C series (as plot_vapor_mass_tauC.py), side by side. Usage: python -I plot_heat_vapor_tau.py [cpd]"""
import re
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

yt.set_log_level("error")

HERE = Path(__file__).resolve().parent
CACHE = HERE/"exp_comparison"
OUTDIR = HERE
CPD = int(sys.argv[1]) if len(sys.argv) > 1 else 100
OUT = "heat_vapor"
T_END = 9.0
# (case, legend label, marker, marker size) per panel, slowest to fastest; same marker and color per tau value, missing cases are skipped
HEAT = [("M",          r"$\tau_T=\infty$", "D", 4.3),
        ("MTtauT10",   r"$\tau_T=10$",     "^", 5.0),
        ("MTtauT1",    r"$\tau_T=1$",      "v", 5.0),
        ("MTtauT0.3",  r"$\tau_T=0.3$",    "<", 5.0),
        ("MTtauT0.1",  r"$\tau_T=0.1$",    ">", 5.0),
        ("MTtauT0.05", r"$\tau_T=0.05$",   "p", 5.0),
        ("MTtauT0.03", r"$\tau_T=0.03$",   "h", 5.0),
        ("MTtauT0.01", r"$\tau_T=0.01$",   "o", 4.3),
        ("MT",         r"$\tau_T=0$",      "s", 4.6)]
VAPOR = [("MT",          r"$\tau_C=\infty$", "D", 4.3),
         ("MTCtauC10",   r"$\tau_C=10$",     "^", 5.0),
         ("MTCtauC1",    r"$\tau_C=1$",      "v", 5.0),
         ("MTCtauC0.3",  r"$\tau_C=0.3$",    "<", 5.0),
         ("MTCtauC0.1",  r"$\tau_C=0.1$",    ">", 5.0),
         ("MTCtauC0.05", r"$\tau_C=0.05$",   "p", 5.0),
         ("MTCtauC0.03", r"$\tau_C=0.03$",   "h", 5.0),
         ("MTCtauC0.01", r"$\tau_C=0.01$",   "o", 4.3),
         ("MTC",         r"$\tau_C=0$",      "s", 4.6)]
ZERO_CASES = ("MT",)   # no vapor and no monitor file in panel (b): its m_v=0 curve runs just above the bottom edge
ZERO_PAD = 0.04        # fraction of the log axis height left below the m_v=0 curve
COLW = 14              # column width of the NGA2 monitor files
NMARK = 20             # markers per case, evenly spaced in time and staggered between cases
LEGEND_NCOL = 3
FIGSIZE = (6.5, 3.3)
TOP = 0.79            # top of the axes area (figure fraction): room for the panel labels and the legends above
LINE = dict(ls="-", lw=1.0, mew=0.9, mfc="none")   # line through every sample, open markers on it

AXES_LABEL_FONTSIZE = 11
NUMBER_FONTSIZE     = 9.5
LEGEND_FONTSIZE     = 9.5
PANEL_FONTSIZE      = 11
plt.rcParams.update({
    "text.usetex":         True,
    "font.family":         "serif",
    "font.size":           9.5,
    "axes.labelsize":      AXES_LABEL_FONTSIZE,
    "xtick.labelsize":     NUMBER_FONTSIZE,
    "ytick.labelsize":     NUMBER_FONTSIZE,
    "axes.linewidth":      0.9,
    "xtick.major.width":   0.8,
    "ytick.major.width":   0.8,
    "xtick.minor.width":   0.6,
    "ytick.minor.width":   0.6,
    "xtick.major.size":    3.5,
    "ytick.major.size":    3.5,
    "xtick.minor.size":    2.0,
    "ytick.minor.size":    2.0,
    "xtick.direction":     "in",
    "ytick.direction":     "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})

COLORMAP = "plasma"
CMAP_RANGE = (0.0, 0.88)      # part of the colormap used (slow end, fast end)
TAU_RANGE = (10.0, 0.01)      # log10(tau) mapped inside CMAP_RANGE; the instantaneous cases sit at the ends
TAU_PAD = 0.12                # fraction of CMAP_RANGE kept free at each end for the instantaneous cases
ARROW_T = 7.0                 # time of the decreasing-tau arrow, drawn from the slowest to the fastest finite-tau curve
ARROW_SHRINK = 0.08           # fraction of the arrow span (in log y) trimmed at each end, off the curves
ARROW_LABEL = r"${sym}\to 0$"


def color_of(case, slow):
    """Colormap color from log10(tau), same tau same color in both panels; slow is the panel's tau=inf case."""
    m = re.search(r"tau[TC]([\d.]+)$", case)
    if m:
        s = np.log10(TAU_RANGE[0]/float(m.group(1)))/np.log10(TAU_RANGE[0]/TAU_RANGE[1])
        s = TAU_PAD + (1.0 - 2.0*TAU_PAD)*min(max(s, 0.0), 1.0)
    else:
        s = 0.0 if case == slow else 1.0
    s = CMAP_RANGE[0] + (CMAP_RANGE[1] - CMAP_RANGE[0])*min(max(s, 0.0), 1.0)
    return matplotlib.colormaps[COLORMAP](s)


def tau_arrow(ax, curves, sym):
    """Arrow across the finite-tau curves at ARROW_T pointing toward decreasing tau, labeled on its left."""
    fin = [(float(re.search(r"tau[TC]([\d.]+)$", c).group(1)), np.interp(ARROW_T, t, y)) for c, t, y in curves if re.search(r"tau[TC]", c)]
    if len(fin) < 2:
        return
    l0, l1 = np.log10(max(fin)[1]), np.log10(min(fin)[1])
    l0, l1 = l0 + ARROW_SHRINK*(l1 - l0), l1 - ARROW_SHRINK*(l1 - l0)
    ax.annotate("", xy=(ARROW_T, 10.0**l1), xytext=(ARROW_T, 10.0**l0), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="k", mutation_scale=9), zorder=5)
    ax.text(ARROW_T - 0.12, 10.0**(0.5*(l0 + l1)), ARROW_LABEL.format(sym=sym), rotation=90, ha="right", va="center", fontsize=LEGEND_FONTSIZE, zorder=5,
            bbox=dict(fc="white", ec="none", pad=0.5))


def marker_index(t, i, n):
    """Indices of the NMARK marker times of case i of n, offset by a fraction of the spacing so symbols do not overlap."""
    dt = T_END/NMARK
    tm = np.arange(NMARK)*dt + (i + 0.5)*dt/n
    return np.unique(np.clip(np.searchsorted(t, tm[tm <= t[-1]]), 0, len(t) - 1))


def read_input(path, keys):
    """Values of 'Key : Value' lines of an NGA2 input file."""
    vals = {}
    for l in path.read_text().splitlines():
        if ":" in l and not l.lstrip().startswith("#"):
            k, v = l.split(":", 1)
            if k.strip() in keys:
                vals[k.strip()] = float(v.split()[0])
    return vals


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


def frames_of(case):
    return sorted((HERE/"amrviz"/f"impact_{case}_cpd{CPD}").glob("plt.nga2.cell.*"), key=lambda p: int(re.findall(r"\d+$", p.name)[0]))


# Liquid NASG constants of this resolution's input (q=0 in simulation.f90)
EOS = read_input(HERE/f"input_cpd{CPD}", ["Liquid cv", "Liquid pinf", "Liquid covolume", "GammaL", "GammaA", "Gas Mach number"])
CV, PINF, B = EOS["Liquid cv"], EOS["Liquid pinf"], EOS["Liquid covolume"]
CP = EOS["GammaL"]*CV
T2 = 1.0           # post-shock gas temperature (normalization of simulation.f90)
TR = T2*(1.0 + 0.5*(EOS["GammaA"] - 1.0)*EOS["Gas Mach number"]**2)   # recovery temperature at the stagnation point = post-shock stagnation temperature


def initial_liquid(case="M"):
    """Initial liquid mass and mass-averaged temperature from the first frame (same initial condition in all runs)."""
    ad = yt.load(str(frames_of(case)[0])).all_data()
    m = ad["VF"].v*ad["RHOL"].v*(ad["dx"]*ad["dy"]).v
    return m.sum(), (m*ad["TL"].v).sum()/m.sum()


def frame_sums(case):
    """Time and liquid internal energy of every amrviz frame of a case, cached (same cache as plot_liquid_heat_tauT.py)."""
    frames = frames_of(case)
    if not frames:
        return None
    cache = CACHE/f"heat_{case}_cpd{CPD}.npz"
    if cache.exists():
        c = np.load(cache)
        if int(c["nframes"]) == len(frames) and str(c["last"]) == frames[-1].name:
            return c["t"], c["E"]
    t, E = np.zeros(len(frames)), np.zeros(len(frames))
    for n, f in enumerate(frames):
        ds = yt.load(str(f))
        ad = ds.all_data()
        VF, rho, T = ad["VF"].v, ad["RHOL"].v, ad["TL"].v
        dA = (ad["dx"]*ad["dy"]).v
        ok = (VF > 0.0) & (rho > 0.0)
        t[n] = float(ds.current_time)
        E[n] = np.sum((VF*rho*dA*(CV*T + PINF*(1.0/np.where(ok, rho, 1.0) - B)))[ok])
    np.savez(cache, t=t, E=E, nframes=len(frames), last=frames[-1].name)
    print(f"{case}: {len(frames)} frames summed -> {cache}")
    return t, E


def heat_panel(ax):
    """Panel (a): dE_l/(m_l0*cp_l*(T_r-T_l0)) vs t for the tau_T series."""
    M0, TL0 = initial_liquid()
    print(f"m_l0 = {M0:.4f}, T_l0 = {TL0:.5f}, cp_l = {CP:.5f}, T_r = {TR:.5f}, T_r - T_l0 = {TR - TL0:.5f}")
    present = [c for c in HEAT if (HERE/"amrviz"/f"impact_{c[0]}_cpd{CPD}").is_dir()]
    curves = []
    for i, (case, lab, mk, ms) in enumerate(present):
        res = frame_sums(case)
        if res is None:
            print(f"skip {case}: no frames")
            continue
        t, E = res
        y = (E - E[0])/(M0*CP*(TR - TL0))
        m = (t <= T_END + 0.05) & (y > 0.0)
        t, y = t[m], y[m]
        ax.plot(t, y, markevery=list(marker_index(t, i, len(present))), label=lab, color=color_of(case, "M"), marker=mk, ms=ms, **LINE)
        curves.append((case, t, y))
        print(f"(a) {case:12s} t_end = {t[-1]:.3f}, dTbar_l/(T_r-T_l0) = {y[-1]:.4e}")
    tau_arrow(ax, curves, r"\tau_T")
    ax.set_yscale("log")
    ax.set_ylabel(r"$\Delta\bar{T}_l/(T_r-T_{l,0})$")


def vapor_panel(ax):
    """Panel (b): m_v/m_l0 vs t for the tau_C series, from the monitor files."""
    present = [c for c in VAPOR if c[0] in ZERO_CASES or (HERE/"monitor"/f"impact_{c[0]}_cpd{CPD}_conservation").exists()]
    t_ref = read_monitor(HERE/"monitor"/f"impact_{next(c[0] for c in present if c[0] not in ZERO_CASES)}_cpd{CPD}_conservation")["Time"]
    curves, zero_lines = [], []
    for i, (case, lab, mk, ms) in enumerate(present):
        if case in ZERO_CASES:
            t = t_ref[t_ref <= T_END]
            line, = ax.plot(t, np.full_like(t, np.nan), markevery=list(marker_index(t, i, len(present))), label=lab, color=color_of(case, "MT"),
                            marker=mk, ms=ms, clip_on=False, zorder=4, **LINE)
            zero_lines.append(line)
            print(f"(b) {case:12s} t_end = {t[-1]:.3f}, m_v/m_l0 = 0 (synthesized)")
            continue
        # Monitor masses are per slab of thickness dz = finest dx: normalize by the run's own initial liquid mass
        d = read_monitor(HERE/"monitor"/f"impact_{case}_cpd{CPD}_conservation")
        t, y = d["Time"], d["Vapor Mass"]/d["Liquid Mass"][0]
        m = (t <= T_END) & (y > 0.0)
        t, y = t[m], y[m]
        ax.plot(t, y, markevery=list(marker_index(t, i, len(present))), label=lab, color=color_of(case, "MT"), marker=mk, ms=ms, **LINE)
        curves.append((case, t, y))
        print(f"(b) {case:12s} t_end = {t[-1]:.3f}, m_v/m_l0 = {y[-1]:.4e}")
    tau_arrow(ax, curves, r"\tau_C")
    ax.set_yscale("log")
    ybot, ytop = ax.get_ylim()
    ax.set_ylim(ybot*(ybot/ytop)**ZERO_PAD, ytop)
    for line in zero_lines:
        line.set_ydata(np.full_like(line.get_xdata(), ybot))
    ax.set_ylabel(r"$m_v/m_{l,0}$")


fig, ax = plt.subplots(1, 2, figsize=FIGSIZE)
heat_panel(ax[0])
vapor_panel(ax[1])
for a in ax:
    a.set_xlabel(r"$t$", labelpad=2.5)
    a.set_xlim(0.0, T_END)
    a.set_xticks(np.arange(0.0, T_END + 1.0e-9, 2.0))
    a.tick_params(which="both", top=True, right=True, pad=2.5)
fig.tight_layout(pad=0.6, w_pad=2.0, rect=(0.0, 0.0, 1.0, TOP))
# Panel label at the top left of each column, its legend below it spanning the axes width, entries row by row
rend = fig.canvas.get_renderer()
for a, s in zip(ax, "ab"):
    x0 = a.get_tightbbox(rend).transformed(fig.transFigure.inverted()).x0
    pos = a.get_position()
    fig.text(x0, 0.995, rf"$\mathrm{{({s})}}$", fontsize=PANEL_FONTSIZE, ha="left", va="top")
    h, l = a.get_legend_handles_labels()
    ncol = min(LEGEND_NCOL, len(h))
    nrow = -(-len(h)//ncol)
    order = [r*ncol + c for c in range(ncol) for r in range(nrow) if r*ncol + c < len(h)]
    fig.legend([h[k] for k in order], [l[k] for k in order], loc="upper left", bbox_to_anchor=(pos.x0, 0.94, pos.width, 0.0), mode="expand", ncol=ncol,
               frameon=False, fontsize=LEGEND_FONTSIZE, handlelength=1.4, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.0, borderpad=0.0)
fig.savefig(OUTDIR/(OUT + ".pdf"))
print(OUTDIR/(OUT + ".pdf"))
