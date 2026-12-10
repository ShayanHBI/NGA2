"""2D drop in its own superheated vapor: R(t) and vapor T(r) of several resolutions against the quasi-steady solution.
Usage: python plot_mesh_study.py [--height-cm H] [cases, default dropvap_nx16 dropvap_nx32 dropvap_nx64; AMR cases e.g. dropvap_nx32_lvl2]  ->  mesh_study[_Hcm].pdf/.png
--height-cm H: figure drawn H cm tall (same aspect); text, lines and markers scale by sqrt(H/9.65) to stay legible"""
import sys
from math import log, sqrt
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
ARGS = sys.argv[1:]
HCM = None
if "--height-cm" in ARGS:
    i = ARGS.index("--height-cm"); HCM = float(ARGS[i+1]); del ARGS[i:i+2]
CASES = ARGS or ["dropvap_nx16", "dropvap_nx32", "dropvap_nx64"]
OUT = "mesh_study"+(f"_{HCM:g}cm" if HCM else "")
# Figure scale G (height / 3.8 in) and text/line/marker scale S
G = HCM/(3.8*2.54) if HCM else 1.0
S = sqrt(G)
# Markers a bit smaller than text in the compact figure
M = 0.85*S if HCM else 1.0
# Must match input: Tsat, far-field superheat, cp_v, h_lg (N10), domain length
TSAT, DT, CPV, HLG, L = 500.0, 20.0, 2000.0, 1.0e5, 2.0e-3
B, RE = CPV*DT/HLG, sqrt(2.0)*L
STYLES = {16: dict(marker="^", color="red", ms=6.5*M, mew=1.3*M, mfc="none"), 32: dict(marker="s", color="blue", ms=6*M, mew=1.3*M, mfc="none"),
          64: dict(marker="o", color="fuchsia", ms=4.5*M, mew=0), 128: dict(marker="D", color="green", ms=4.5*M, mew=1.2*M, mfc="none"),
          256: dict(marker="v", color="darkorange", ms=5*M, mew=1.2*M, mfc="none"), 512: dict(marker="o", color="black", ms=2.5*M, mew=0)}
# Cases with the same finest grid (e.g. a base-mesh check) take these instead
FALLBACK = [dict(marker="x", color="teal", ms=6*M, mew=1.3*M), dict(marker="+", color="brown", ms=7*M, mew=1.3*M),
            dict(marker="*", color="gray", ms=6*M, mew=0)]

AXES_LABEL_FONTSIZE = 15*S
NUMBER_FONTSIZE     = 12*S
LEGEND_FONTSIZE     = 12*S
plt.rcParams.update({
    "text.usetex":         True,
    "font.family":         "serif",
    "font.size":           12.0*S,
    "axes.labelsize":      AXES_LABEL_FONTSIZE,
    "xtick.labelsize":     NUMBER_FONTSIZE,
    "ytick.labelsize":     NUMBER_FONTSIZE,
    "axes.linewidth":      1.3*S,
    "xtick.major.width":   1.2*S,
    "ytick.major.width":   1.2*S,
    "xtick.minor.width":   0.9*S,
    "ytick.minor.width":   0.9*S,
    "xtick.major.size":    4.5*S,
    "ytick.major.size":    4.5*S,
    "xtick.minor.size":    2.6*S,
    "ytick.minor.size":    2.6*S,
    "xtick.direction":     "in",
    "ytick.direction":     "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})


def T_qs(r, R):
    A = log(1.0+B)/log(RE/R)
    return TSAT+(HLG/CPV)*((r/R)**A-1.0)


def leaf_cells(ds, fields):
    """Centres, sizes and fields of the uncovered cells of every AMR level (single level: all cells)."""
    ad = ds.all_data()
    return (np.array(ad["index", "x"]), np.array(ad["index", "y"]), np.array(ad["index", "dx"]),
            [np.array(ad["boxlib", f]) for f in fields])


yt.set_log_level(40)
fig, ax = plt.subplots(1, 2, figsize=(9.0*G, 3.8*G))
used = set()
for ic, case in enumerate(CASES):
    d = np.loadtxt(HERE/"monitor"/("drop_"+case), skiprows=2)
    files = sorted((HERE/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
    ds = yt.load(str(files[-1])); tp = float(ds.current_time)
    # Base grid, finest level present and its equivalent uniform grid n x n
    nb, lvl = int(ds.domain_dimensions[0]), ds.index.max_level
    n = nb*int(ds.refine_by)**lvl
    xl, yl, hl, (VFl, TGl) = leaf_cells(ds, ["VF", "TG"])
    lab = rf"${n}^2$ cells" if HCM else rf"NGA2, ${n}^2$"
    if lvl > 0:
        lab = rf"${nb}^2$+{lvl} lvl (${n}^2$)"
    st = STYLES[n] if n in STYLES and n not in used else FALLBACK[ic % len(FALLBACK)]
    used.add(n)
    every = max(1, len(d)//(13 if HCM else 20))
    ax[0].plot(d[::every, 1]*1e3, (d[::every, 2]/d[0, 2])**2, ls="none", label=lab, **st)
    # Pure-vapor cells of the row next to the x-axis, on whichever level holds them
    gas = np.isclose(yl, 0.5*hl) & (VFl < 1.0e-6)
    ax[1].plot(np.sqrt(xl**2+yl**2)[gas]*1e3, TGl[gas], ls="none", label=lab, **st)
# Analytical: quasi-steady R(t) and T(r) at the exact radius at the plotfile time
ax[0].plot(d[:, 1]*1e3, (d[:, 3]/d[0, 3])**2, "-", color="black", lw=2.0*S, label="Analytical", zorder=0)
Rex = np.interp(tp, d[:, 1], d[:, 3])
rf = np.linspace(Rex, L, 400)
ax[1].plot(rf*1e3, T_qs(rf, Rex), "-", color="black", lw=2.0*S, label="Analytical", zorder=0)
ax[0].set_xlabel(r"$t\;\left(\mathrm{ms}\right)$", labelpad=2.5*S); ax[0].set_ylabel(r"$\left(R/R_0\right)^2$")
ax[0].set_xlim(0.0, 5.0*np.ceil(d[-1, 1]*1e3/5.0))
ax[1].set_xlabel(r"$r\;\left(\mathrm{mm}\right)$", labelpad=2.5*S); ax[1].set_ylabel(r"$T\;\left(\mathrm{K}\right)$")
ax[1].set_xlim(0.0, L*1e3)
for a in ax:
    a.tick_params(which="both", top=True, right=True, pad=2.5*S)
if HCM:
    # Compact: one legend row above the panels
    fig.legend(*ax[0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False, fontsize=LEGEND_FONTSIZE,
               handlelength=1.6, columnspacing=1.2, handletextpad=0.4, borderaxespad=0.1)
    fig.tight_layout(pad=0.6*S, w_pad=3.0, rect=(0.0, 0.0, 1.0, 0.86))
else:
    ax[1].set_title(rf"$t={tp*1e3:.0f}\,\mathrm{{ms}}$", fontsize=AXES_LABEL_FONTSIZE)
    for a in ax:
        a.legend(fontsize=LEGEND_FONTSIZE, frameon=False, loc="upper right" if a is ax[0] else "lower right")
    fig.tight_layout()
fig.savefig(HERE/(OUT+".pdf")); fig.savefig(HERE/(OUT+".png"), dpi=600 if HCM else 150)
print(HERE/(OUT+".pdf"), f"plotfile t={tp:.4e} s, R_exact={Rex:.6e} m")
