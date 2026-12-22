"""2x2 figure: (a) measurement schematic, (b) d/d0, (c) windward-face displacement and (d) drop-centre displacement vs t for the relaxation models.
Experimental data of Dworzanczyk et al. (2025) Fig. 12, drops 3 and 4, from exp_comparison/paper_data.json (as exp_comparison/make_figs.py).
Schematic from amrviz/impact_M_cpd100 frames 1 and 71 (as exp_comparison/make_schematic.py), curves from exp_comparison/mesh_<model>_cpd<CPD>.npz (as exp_comparison/make_model_kinematics.py).
Line and marker style follow plot_vapor_mass_tauC.py / plot_liquid_heat_tauT.py.
Usage: python -I plot_kinematics.py [cpd, default 100]  ->  kinematics.pdf"""
import sys, re, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import yt

yt.set_log_level("error")

HERE = Path(__file__).resolve().parent
CPD = int(sys.argv[1]) if len(sys.argv) > 1 else 100
OUT = "kinematics"
DATA = HERE/"exp_comparison"
T_END = 9.0                                        # last frame common to all runs (wall impact at t~10)
CASES = [("M",          r"M"),
         ("MTtauT10",   r"MT, $\tau_T=10$"),
         ("MTtauT1",    r"MT, $\tau_T=1$"),
         ("MTtauT0.3",  r"MT, $\tau_T=0.3$"),
         ("MTtauT0.1",  r"MT, $\tau_T=0.1$"),
         ("MTtauT0.01", r"MT, $\tau_T=0.01$"),
         ("MT",         r"MT, $\tau_T=0$"),
         ("MTC",        r"MTC, $\tau_T=\tau_C=0$")]
# Same marker and colormap color per tau as plot_liquid_heat_tauT.py; MTC in teal, outside the colormap
STYLES = {"M":          dict(marker="D", ms=4.4),
          "MTtauT10":   dict(marker="^", ms=5.0),
          "MTtauT1":    dict(marker="v", ms=5.0),
          "MTtauT0.3":  dict(marker="<", ms=5.0),
          "MTtauT0.1":  dict(marker=">", ms=5.0),
          "MTtauT0.01": dict(marker="o", ms=4.4),
          "MT":         dict(marker="s", ms=4.7),
          "MTC":        dict(marker="x", ms=5.0, color="#21918c")}
COLORMAP = "plasma"
CMAP_RANGE = (0.0, 0.88)      # as plot_liquid_heat_tauT.py
TAU_RANGE = (10.0, 0.01)
TAU_PAD = 0.12
NMARK = 12         # markers per case, evenly spaced in time and staggered between cases
LINE = dict(ls="none", mew=0.9, mfc="none")        # open symbols only


def color_of(case):
    """Colormap color of a case from log10(tau), as plot_liquid_heat_tauT.py."""
    m = re.search(r"tau[TC]([\d.]+)$", case)
    if m:
        s = np.log10(TAU_RANGE[0]/float(m.group(1)))/np.log10(TAU_RANGE[0]/TAU_RANGE[1])
        s = TAU_PAD + (1.0 - 2.0*TAU_PAD)*min(max(s, 0.0), 1.0)
    else:
        s = 0.0 if case == "M" else 1.0
    s = CMAP_RANGE[0] + (CMAP_RANGE[1] - CMAP_RANGE[0])*min(max(s, 0.0), 1.0)
    return matplotlib.colormaps[COLORMAP](s)
FIGSIZE = (6.5, 5.67)
EXP = dict(ls="none", marker="o", ms=3.2, color="0.55", mec="none", zorder=1.5)   # experiment: gray filled circles
BAND = dict(color="0.88", lw=0, zorder=0.5)
# Experimental time scale of Dworzanczyk et al. (rho_l/rho_2=137.144) and shock arrival time at the windward face
TC2 = np.sqrt(137.144); T0 = 0.1*(1 - 0.163502)
CD, CD_STD = 2.32, 0.76                            # constant-drag fit to the experiments, Dx/d0 = 3/8 C_D tau^2
YPAD = 0.04                                        # y margin below the data, fraction of the range (clears the corner tick labels)
YTOP = 0.7                                         # upper y limit of panel (c): room for the legends
YTOP_D = 0.4                                       # upper y limit of panel (d)

AXES_LABEL_FONTSIZE = 11
NUMBER_FONTSIZE     = 9.5
LEGEND_FONTSIZE     = 9.5
SCHEMATIC_FONTSIZE  = 9.5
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

# Schematic (make_schematic.py, sd=True)
BASE = str(HERE/"amrviz"/"impact_M_cpd100"/"plt.nga2.cell.")
DX = 20/32/2**6
INK = "#333333"; MUTED = "#8a8a8a"; LIQ = "#2a78d6"


def vf(frame, xlo, xhi, H=3.0):
    """VF on a uniform finest-level raster of the z=0 slice."""
    ds = yt.load(f"{BASE}{frame:06d}")
    t = float(ds.current_time); W = xhi - xlo
    nx = int(round(W/DX)); ny = int(round(H/DX))
    a = np.array(ds.slice("z", 0.0).to_frb((W, "code_length"), (nx, ny), center=[xlo + W/2, 0, 0], height=(H, "code_length"))["boxlib", "VF"])
    x = xlo + (np.arange(nx) + 0.5)*DX; y = -H/2 + (np.arange(ny) + 0.5)*DX
    return t, x, y, a


def schematic(ax):
    """Initial (gray, dashed) and deformed drop with the windward-face displacement and diameter measures."""
    fs = SCHEMATIC_FONTSIZE
    # simulation frame -> lab frame: x_lab = x_sim + t
    t_a, xa, ya, va = vf(1, 9.0, 11.0)
    t_b, xb, yb, vb = vf(71, 9.82 - 7.0 - 3.2, 9.82 - 7.0 + 1.6)
    xb = xb + t_b
    ax.contourf(xb, yb, vb, levels=[0.01, 0.5, 1.01], colors=["#cfe0f6", LIQ], zorder=1)
    ax.contour(xa, ya, va, levels=[0.5], colors=[MUTED], linewidths=0.65, linestyles="--", zorder=2)
    # windward face (most upstream liquid, VF > 0.01) at both times
    x0w = xa[np.nonzero((va > 0.01).any(axis=0))[0].min()] - DX/2
    x1w = xb[np.nonzero((vb > 0.01).any(axis=0))[0].min()] - DX/2
    ax.plot([x0w, x0w], [-1.05, 1.15], "--", color=MUTED, lw=0.5, zorder=3)
    ax.plot([x1w, x1w], [-1.05, 1.15], "-", color=INK, lw=0.5, zorder=3)
    ax.add_patch(FancyArrowPatch((x0w, 1.1), (x1w, 1.1), arrowstyle="<|-|>", mutation_scale=6, color=INK, lw=0.6, zorder=4))
    ax.text(x1w + 0.05, 1.1, r"windward-face" "\n" r"displacement $\Delta x$", ha="left", va="center", fontsize=fs)
    # cross-stream diameter at both times
    rows_b = np.nonzero((vb > 0.01).any(axis=1))[0]; yb0, yb1 = yb[rows_b.min()], yb[rows_b.max()]
    xd = x1w + 0.88
    ax.add_patch(FancyArrowPatch((xd, yb0), (xd, yb1), arrowstyle="<|-|>", mutation_scale=6, color=INK, lw=0.6, zorder=4))
    ax.text(xd + 0.05, 0.0, r"drop diameter $d$", fontsize=fs, ha="left", va="center", rotation=90)
    ax.add_patch(FancyArrowPatch((11.0, -0.5), (11.0, 0.5), arrowstyle="<|-|>", mutation_scale=6, color=MUTED, lw=0.6))
    ax.text(11.05, 0.0, r"initial diameter $D$", fontsize=fs, color=MUTED, ha="left", va="center", rotation=90)
    # drop centre (volume-weighted centroid of the liquid) at both times
    xc0 = (va.sum(axis=0)*xa).sum()/va.sum(); xc1 = (vb.sum(axis=0)*xb).sum()/vb.sum()
    ax.plot([xc0], [0.0], marker="+", ms=6, mew=0.85, color=MUTED, zorder=4)
    ax.plot([xc1], [0.0], marker="+", ms=6, mew=0.85, color="w", zorder=4)
    ax.add_patch(FancyArrowPatch((xc0, -0.12), (xc1, -0.12), arrowstyle="<|-|>", mutation_scale=4.5, color="w", lw=0.6, zorder=4))
    ax.text(0.5*(xc0 + xc1), -0.17, r"$\Delta x_c$", ha="center", va="top", fontsize=fs, color="w", zorder=4)
    ax.text(x0w - 0.05, -1.05, r"$t=0$", ha="right", fontsize=fs, color=MUTED)
    ax.text(x1w + 0.05, -1.05, r"$t$", ha="left", fontsize=fs, color=INK)
    ax.set(xlim=(x0w - 0.4, 11.25), ylim=(-1.12, 1.25), aspect="equal")
    ax.set_axis_off()


def marker_index(t, i, n):
    """Indices of the NMARK marker times of case i of n, offset by a fraction of the spacing so symbols do not overlap."""
    dt = T_END/NMARK
    tm = np.arange(NMARK)*dt + (i + 0.5)*dt/n
    return np.unique(np.clip(np.searchsorted(t, tm[tm <= t[-1]]), 0, len(t) - 1))


P = json.load(open(DATA/"paper_data.json"))


def exp_pts(panel):
    """Digitized experimental points of drops 3 and 4 (red, orange) in t = tau*t_C2 + t_0, as make_figs.py exp_pts."""
    keep = (lambda s: s > 1.5) if panel == "fig12b" else (lambda s: s < 1.1)
    p = np.array([q[:2] for col in ("red", "orange") for q in P[panel]["dots"][col] if keep(q[2])])
    p = np.unique(np.round(p, 4), axis=0)          # each point is drawn 2-4 times in the vector figure
    p[:, 0] = p[:, 0]*TC2 + T0
    return p[p[:, 0] <= T_END]


fig, axs = plt.subplots(2, 2, figsize=FIGSIZE)
ax = axs.ravel()
schematic(ax[0])
pe = exp_pts("fig12b"); ax[1].plot(pe[:, 0], pe[:, 1], label="Dworzanczyk et al. (exp.)", **EXP)
pe = exp_pts("fig12a"); ax[2].plot(pe[:, 0], pe[:, 1], label="Dworzanczyk et al. (exp.)", **EXP)
tt = np.linspace(T0, T_END, 200); tau = (tt - T0)/TC2
ax[2].fill_between(tt, 3/8*(CD - CD_STD)*tau**2, 3/8*(CD + CD_STD)*tau**2, label=rf"$C_D={CD}\pm{CD_STD}$", **BAND)
for i, (c, lab) in enumerate(CASES):
    d = dict(np.load(DATA/f"mesh_{c}_cpd{CPD}.npz"))
    k = d["t"] <= T_END + 0.05
    t = d["t"][k]
    # Windward-face displacement with the frame shift +t, as in make_figs.py Fig. 1
    dx = d["xmin_0.01"][k] + t - d["xmin_0.01"][0]
    dxc = d["xbody_0.01"][k] + t - d["xbody_0.01"][0]   # mass-weighted centroid of the main body
    w = d["w_0.01"][k]
    mk = list(marker_index(t, i, len(CASES)))
    st = {**LINE, "color": color_of(c), **STYLES[c]}
    ax[1].plot(t[mk], w[mk], label=lab, **st)
    ax[2].plot(t[mk], dx[mk], label=lab, **st)
    ax[3].plot(t[mk], dxc[mk], label=lab, **st)
    print(f"{c:10s} t_end={t[-1]:.2f}  d/d0={w[-1]:.4f}  dx/d0={dx[-1]:.4f}  dxc/d0={dxc[-1]:.4f}")
ax[1].set_ylabel(r"$d/D$"); ax[1].set_ylim(bottom=1.0 - YPAD*(ax[1].get_ylim()[1] - 1.0))
ax[2].set_ylabel(r"$\Delta x/D$")
ax[3].set_ylabel(r"$\Delta x_c/D$")
ytop = max(ax[2].get_ylim()[1], YTOP)
ax[2].set_ylim(-YPAD*ytop, ytop)                  # same range: windward face vs centroid
ytop = max(ax[3].get_ylim()[1], YTOP_D)
ax[3].set_ylim(-YPAD*ytop, ytop)
for a in ax[1:]:
    a.set_xlabel(r"$t$", labelpad=2.5)
    a.set_xlim(0.0, T_END)
    a.tick_params(which="both", top=True, right=True, pad=2.5)
ax[2].legend(handles=ax[2].get_legend_handles_labels()[0][:2], loc="upper left", frameon=False, fontsize=LEGEND_FONTSIZE,
             handlelength=0.7, handletextpad=0.4, borderaxespad=0.2)
fig.tight_layout(pad=0.6, w_pad=2.5, h_pad=1.5, rect=(0.0, 0.0, 1.0, 0.90))
# schematic centred in the left column, between the panel-c label and the right edge of panel c
rend = fig.canvas.get_renderer()
ax[0].set_anchor("W")
p0, p2 = ax[0].get_position(), ax[2].get_position()
xl = ax[2].get_tightbbox(rend).transformed(fig.transFigure.inverted()).x0
pos = [xl, p0.y0, p2.x1 - xl, p0.height]
for _ in range(5):
    ax[0].set_position(pos); ax[0].apply_aspect()
    bb = ax[0].get_tightbbox(rend).transformed(fig.transFigure.inverted())
    pos[0] += 0.5*(xl + p2.x1) - 0.5*(bb.x0 + bb.x1)
# simulation legend in two rows above the panels, filled row by row
hl = list(zip(*ax[3].get_legend_handles_labels()))
hl = [hl[k] for k in np.arange(len(hl)).reshape(2, -1).T.ravel()]
fig.legend(*zip(*hl), loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=4, frameon=False, fontsize=LEGEND_FONTSIZE,
           handlelength=1.0, handletextpad=0.4, columnspacing=1.6, labelspacing=0.3, borderaxespad=0.0)
# panel labels at the top left of each panel
rend = fig.canvas.get_renderer()
for a, s in zip(ax, "abcd"):
    x0 = xl if s == "a" else a.get_tightbbox(rend).transformed(fig.transFigure.inverted()).x0   # (a) aligned with (c)
    fig.text(x0, a.get_position().y1 + 0.012, rf"$\mathrm{{({s})}}$", fontsize=PANEL_FONTSIZE, ha="left", va="bottom")
fig.savefig(HERE/(OUT + ".pdf"))
print(HERE/(OUT + ".pdf"))
