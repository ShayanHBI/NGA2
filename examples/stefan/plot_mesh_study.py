"""1D Stefan problem (Welch & Wilson 2000 Sec. 4): interface position, liquid velocity and vapor T of several resolutions
against the exact solution; runs start from the exact solution at t0.
Usage: python plot_mesh_study.py [--no-u] [--height-cm H] [cases, default stefan_nx16_ms ... stefan_nx64_ms]  ->  mesh_study[_no_u][_Hcm].pdf/.png, error table
--height-cm H: figure drawn H cm tall (same aspect); text, lines and markers scale by sqrt(H/9.65) to stay legible"""
import sys
from math import erf, exp, sqrt, pi
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
ARGS = sys.argv[1:]
NO_U = "--no-u" in ARGS
HCM = None
if "--height-cm" in ARGS:
    i = ARGS.index("--height-cm"); HCM = float(ARGS[i+1]); del ARGS[i:i+2]
CASES = [a for a in ARGS if a != "--no-u"] or ["stefan_nx16_ms", "stefan_nx32_ms", "stefan_nx64_ms"]
OUT = ("mesh_study_no_u" if NO_U else "mesh_study")+(f"_{HCM:g}cm" if HCM else "")
# Figure scale G (height / 3.8 in) and text/line/marker scale S
G = HCM/(3.8*2.54) if HCM else 1.0
S = sqrt(G)
# Markers a bit smaller than text in the compact figure
M = 0.85*S if HCM else 1.0
# Must match input: Tsat, wall superheat, rho_l, rho_v, cp_v, k_v, h_lg, domain length
TSAT, DTW, RHOL, RHOV, CPV, KV, HLG, L = 500.0, 5.0, 200.0, 5.0, 200.0, 1.0, 1.0e4, 1.6e-3
TW, ALPHA = TSAT+DTW, KV/(RHOV*CPV)
STYLES = {8: dict(marker="D", color="green", ms=5.5*M, mew=1.3*M, mfc="none"), 16: dict(marker="^", color="red", ms=6.5*M, mew=1.3*M, mfc="none"),
          32: dict(marker="s", color="blue", ms=6*M, mew=1.3*M, mfc="none"), 64: dict(marker="o", color="fuchsia", ms=4.5*M, mew=0)}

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
delta_ex = lambda t: 2.0*LAM*np.sqrt(ALPHA*t)
u_ex = lambda t: (1.0-RHOV/RHOL)*LAM*np.sqrt(ALPHA/t)
T_ex = lambda xi, t: TW+(TSAT-TW)*np.array([erf(v/(2.0*sqrt(ALPHA*t))) for v in xi])/erf(LAM)

yt.set_log_level(40)
fig, axs = plt.subplots(1, 2 if NO_U else 3, figsize=((9.0 if NO_U else 13.5)*G, 3.8*G))
# Velocity panel goes to a hidden figure when skipped
ax = [axs[0], plt.figure().add_subplot() if NO_U else axs[1], axs[-1]]
print(f"{'case':16s} {'delta err % (t_end)':>19s} {'mean |delta err| % (3-5 ms)':>27s} {'mean |u_l err| % (3-5 ms)':>25s} {'T rms err (K)':>13s}")
for case in CASES:
    d = np.loadtxt(HERE/"monitor"/("stefan_"+case), skiprows=2)
    files = sorted((HERE/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
    ds = yt.load(str(files[-1])); n = int(ds.domain_dimensions[0]); tp = float(ds.current_time)
    cg = ds.covering_grid(level=0, left_edge=ds.domain_left_edge, dims=ds.domain_dimensions)
    VF = np.array(cg["boxlib", "VF"])[:, 0, 0]; TG = np.array(cg["boxlib", "TG"])[:, 0, 0]
    dx = L/n; xw = 0.5*dx; xc = (np.arange(n)+0.5)*dx
    t, delta, uL = d[:, 1], d[:, 2]-xw, d[:, 5]
    lab = rf"${n}$ cells" if HCM else rf"NGA2, ${n}$ cells"
    every = max(1, len(d)//(13 if HCM else 20))
    ax[0].plot(t[::every]*1e3, delta[::every]*1e3, ls="none", label=lab, **STYLES[n])
    ax[1].plot(t[::every]*1e3, uL[::every], ls="none", label=lab, **STYLES[n])
    # Pure-vapor cells, distance from the held wall reference xw (first cell centre)
    gas = VF < 1.0e-6
    ax[2].plot((xc[gas]-xw)*1e3, TG[gas], ls="none", label=lab, **STYLES[n])
    late = t > 3.0e-3
    print(f"{case:16s} {100*(delta[-1]/delta_ex(t[-1])-1):19.3f} {100*np.mean(np.abs(delta[late]/delta_ex(t[late])-1)):27.3f} "
          f"{100*np.mean(np.abs(uL[late]/u_ex(t[late])-1)):25.2f} {np.sqrt(np.mean((TG[gas]-T_ex(xc[gas]-xw, tp))**2)):13.4f}")
# Analytical
te = np.linspace(d[0, 1], d[-1, 1], 400)
ax[0].plot(te*1e3, delta_ex(te)*1e3, "-", color="black", lw=2.0*S, label="Analytical", zorder=0)
ax[1].plot(te*1e3, u_ex(te), "-", color="black", lw=2.0*S, label="Analytical", zorder=0)
xf = np.linspace(0.0, delta_ex(tp), 400)
ax[2].plot(xf*1e3, T_ex(xf, tp), "-", color="black", lw=2.0*S, label="Analytical", zorder=0)
ax[0].set_xlabel(r"$t\;\left(\mathrm{ms}\right)$", labelpad=2.5*S); ax[0].set_ylabel(r"$\delta\;\left(\mathrm{mm}\right)$")
ax[1].set_xlabel(r"$t\;\left(\mathrm{ms}\right)$", labelpad=2.5*S); ax[1].set_ylabel(r"$u_l\;\left(\mathrm{m/s}\right)$")
for a in ax[:2]:
    a.set_xlim(0.0, d[-1, 1]*1e3)
ax[2].set_xlabel(r"$x-x_w\;\left(\mathrm{mm}\right)$", labelpad=2.5*S); ax[2].set_ylabel(r"$T_v\;\left(\mathrm{K}\right)$")
ax[2].set_xlim(0.0, 1.05*delta_ex(tp)*1e3)
shown = [ax[0], ax[2]] if NO_U else ax
for a in shown:
    a.tick_params(which="both", top=True, right=True, pad=2.5*S)
if HCM:
    # Compact: one legend row above the panels
    fig.legend(*ax[0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False, fontsize=LEGEND_FONTSIZE,
               handlelength=1.6, columnspacing=1.2, handletextpad=0.4, borderaxespad=0.1)
    fig.tight_layout(pad=0.6*S, w_pad=3.0, rect=(0.0, 0.0, 1.0, 0.86))
else:
    ax[2].set_title(rf"$t={tp*1e3:.0f}\,\mathrm{{ms}}$", fontsize=AXES_LABEL_FONTSIZE)
    for a, loc in zip(shown, ["lower right", "upper right"] if NO_U else ["lower right", "upper right", "upper right"]):
        a.legend(fontsize=LEGEND_FONTSIZE, frameon=False, loc=loc)
    fig.tight_layout()
fig.savefig(HERE/(OUT+".pdf")); fig.savefig(HERE/(OUT+".png"), dpi=600 if HCM else 150)
print(HERE/(OUT+".pdf"), f"plotfile t={tp:.4e} s")
