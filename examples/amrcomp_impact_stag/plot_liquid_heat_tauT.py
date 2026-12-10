"""Equivalent mean liquid temperature rise dE_l/(m_l0*cp_l), over T_r-T_l0 (T_r = recovery temperature at the windward stagnation point), vs time for several thermal relaxation times tau_T at one resolution.
calE_l = int VF*rhoL*e_l dA (2D, per unit depth) with the solver's NASG e_l = cv*T_l + pinf*(1/rho_l - b) + q (q=0 here), from the amrviz frames.
Per-case frame sums are cached in exp_comparison/heat_<case>_cpd<CPD>.npz and rebuilt when the case has new frames.
Styles, markers, legend and size match plot_vapor_mass_tauC.py. Usage: python -I plot_liquid_heat_tauT.py [cpd, default 100]  ->  liquid_heat_tauT_cpd<CPD>.pdf"""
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
CPD = int(sys.argv[1]) if len(sys.argv) > 1 else 100
OUT = f"liquid_heat_tauT_cpd{CPD}"
CACHE = HERE/"exp_comparison"
T_END = 9.0
# (case, legend label), slowest to fastest; missing cases are skipped
CASES = [("M",          r"$\tau_T=\infty$"),
         ("MTtauT10",   r"$\tau_T=10$"),
         ("MTtauT1",    r"$\tau_T=1$"),
         ("MTtauT0.3",  r"$\tau_T=0.3$"),
         ("MTtauT0.1",  r"$\tau_T=0.1$"),
         ("MTtauT0.05", r"$\tau_T=0.05$"),
         ("MTtauT0.03", r"$\tau_T=0.03$"),
         ("MTtauT0.01", r"$\tau_T=0.01$"),
         ("MT",         r"$\tau_T=0$")]
# Same marker per tau as plot_vapor_mass_tauC.py
STYLES = {"M":          dict(marker="D", ms=5.5),
          "MTtauT10":   dict(marker="^", ms=6.5),
          "MTtauT1":    dict(marker="v", ms=6.5),
          "MTtauT0.3":  dict(marker="<", ms=6.5),
          "MTtauT0.1":  dict(marker=">", ms=6.5),
          "MTtauT0.05": dict(marker="p", ms=6.5),
          "MTtauT0.03": dict(marker="h", ms=6.5),
          "MTtauT0.01": dict(marker="o", ms=5.5),
          "MT":         dict(marker="s", ms=6.0)}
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
        s = 0.0 if case == "M" else 1.0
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


def read_input(path, keys):
    """Values of 'Key : Value' lines of an NGA2 input file."""
    vals = {}
    for l in path.read_text().splitlines():
        if ":" in l and not l.lstrip().startswith("#"):
            k, v = l.split(":", 1)
            if k.strip() in keys:
                vals[k.strip()] = float(v.split()[0])
    return vals


# Liquid NASG constants of this resolution's input (q=0 in simulation.f90)
EOS = read_input(HERE/f"input_cpd{CPD}", ["Liquid cv", "Liquid pinf", "Liquid covolume", "GammaL", "GammaA", "Gas Mach number"])
CV, PINF, B = EOS["Liquid cv"], EOS["Liquid pinf"], EOS["Liquid covolume"]
CP = EOS["GammaL"]*CV
T2 = 1.0           # post-shock gas temperature (normalization of simulation.f90)
TR = T2*(1.0 + 0.5*(EOS["GammaA"] - 1.0)*EOS["Gas Mach number"]**2)   # recovery temperature at the stagnation point = post-shock stagnation temperature


def initial_liquid(case="M"):
    """Initial liquid mass and mass-averaged temperature from the first frame (same initial condition in all runs)."""
    f = sorted((HERE/"amrviz"/f"impact_{case}_cpd{CPD}").glob("plt.nga2.cell.*"), key=lambda p: int(re.findall(r"\d+$", p.name)[0]))[0]
    ad = yt.load(str(f)).all_data()
    m = ad["VF"].v*ad["RHOL"].v*(ad["dx"]*ad["dy"]).v
    return m.sum(), (m*ad["TL"].v).sum()/m.sum()


def frame_sums(case):
    """Time and liquid internal energy of every amrviz frame of a case, cached."""
    frames = sorted((HERE/"amrviz"/f"impact_{case}_cpd{CPD}").glob("plt.nga2.cell.*"), key=lambda p: int(re.findall(r"\d+$", p.name)[0]))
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


M0, TL0 = initial_liquid()
print(f"m_l0 = {M0:.4f}, T_l0 = {TL0:.5f}, cp_l = {CP:.5f}, T2 - T_l0 = {T2 - TL0:.5f}, T_r = {TR:.5f}, T_r - T_l0 = {TR - TL0:.5f}")
present = [(c, lab) for c, lab in CASES if (HERE/"amrviz"/f"impact_{c}_cpd{CPD}").is_dir()]
fig, ax = plt.subplots(figsize=FIGSIZE)
curves = []
for i, (case, lab) in enumerate(present):
    res = frame_sums(case)
    if res is None:
        print(f"skip {case}: no frames")
        continue
    t, E = res
    if abs(t[0]) > 1.0e-12:
        print(f"warning {case}: first frame at t = {t[0]:.3f}, its calE_l is the reference")
    y = (E - E[0])/(M0*CP*(TR - TL0))
    m = (t <= T_END + 0.05) & ((y > 0.0) if LOGY else True)
    t, y = t[m], y[m]
    ax.plot(t, y, markevery=list(marker_index(t, i, len(present))), label=lab, color=color_of(case), **LINE, **STYLES[case])
    curves.append((case, t, y))
    print(f"{case:12s} t_end = {t[-1]:.3f}, dTbar_l/(T_r-T_l0) = {y[-1]:.4e}")
tau_arrow(ax, curves, r"\tau_T")
finish(fig, ax, r"$\Delta\bar{T}_l/(T_r-T_{l,0})$", OUT)
