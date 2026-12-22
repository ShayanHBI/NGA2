"""
n x m grid of the vapor mass fraction Yv: one row per case in CASES, one column per time in TIMES,
one shared logarithmic color range for all panels (one colorbar under the grid). Output: Yv_RC.pdf.
Frame selection, view windows and PLIC overlay follow compare_models.py.
"""
import re
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, label
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter, FixedLocator, MaxNLocator, NullFormatter, NullLocator
import pyvista as pv
import yt

yt.set_log_level("error")

# ============================================================================
# USER CONFIGURATION -- edit these and just run `python3 plot_Yv.py`
# ============================================================================

# Rows: (model, row label) -> amrviz/impact_<model>_cpd<CPD>, or (model, cpd, label) to set the resolution per row
CPD = 100
CASES = [
    ("MT",         r"$\tau_C = \infty$"),
    ("MTCtauC10",  r"$\tau_C = 10$"),
    ("MTCtauC1",   r"$\tau_C = 1.0$"),
    ("MTCtauC0.3", r"$\tau_C = 0.3$"),
    ("MTCtauC0.1", r"$\tau_C = 0.1$"),
    ("MTC",        r"$\tau_C = 0.0$"),
]

# Columns: simulation times. A case without a frame within half an output interval shows "not reached".
TIMES = [1.0, 3.5, 6.0, 8.5]

OUTPUT = "Yv_RC.pdf"

# Shared log range: None -> VMAX the largest Yv rounded up to a power of ten,
# VMIN the smallest panel maximum divided by 10**PANEL_DECADES, rounded down to a power of ten
VMIN = None
VMAX = None
PANEL_DECADES = 2

CMAP = "viridis"
LIQUID_COLOR = "white"   # pure liquid (VF > 1-VF_EPS, no gas phase): flat color; None -> plotted like the gas
VF_EPS = 1.0e-6
# Gas with Yv below VMIN (including Yv = 0) takes the lowest color of CMAP

# Transport undershoots (Q_v < 0, written as Yv = 0): connected gas regions with Yv <= 0 of at most FILL_MAX_PIXELS
# finest-level pixels take the geometric mean of the positive gas pixels around them (cosmetic, state it in the caption)
FILL_UNDERSHOOT = True
FILL_MAX_PIXELS = 16

SHOW_INTERFACE = True
INTERFACE_COLOR = "black"
INTERFACE_LINEWIDTH = 0.5

# View window: box around the PLIC interface of each time's frames (FIT_MODE "time") or of all frames ("all")
#   FIT_TARGET "interface"  interface only
#              "vapor"      interface and the gas with Yv > FIT_YV
FIT_TARGET = "vapor"
FIT_YV = 1.0e-6
FIT_COARSEN = 4       # "vapor": Yv searched on a full-domain grid this many times coarser than the finest
FIT_MODE = "time"
FIT_TRIM = 0.02       # fraction of the interface length (vapor area) left outside the box on each side
FIT_PAD = 0.1         # margin around the box, fraction of its larger side
XLIM = None           # manual limits override the fitted ones, e.g. XLIM = (0, 4)
YLIM = None

# --- layout [in] and fonts [pt] ---
# One panel height for all rows; each time column is as wide as its window's aspect ratio gives, the columns filling FIG_W_IN
FIG_W_IN = 9.0
COL_GAP_IN = 0.50          # room for each column's y tick numbers
ROW_GAP_IN = 0.08
LEFT_IN = 0.75             # room for the y label and the first column's y ticks
RIGHT_IN = 0.85            # room for the case labels
TOP_IN = 0.35              # column titles
X_AXIS_IN = 0.55           # x tick numbers and label under the last row
X_LABEL_IN = 0.22          # bottom of the grid to the top of the x label
Y_LABEL_IN = 0.45          # left of the grid to the right end of the y label
CASE_LABEL_IN = 0.10       # right of the grid to the case labels
CBAR_H_IN = 0.13           # horizontal colorbar thickness
CBAR_BOTTOM_IN = 0.55      # horizontal colorbar numbers and label
CBAR_LENGTH_FRAC = 1.0 / 3.0   # colorbar length as a fraction of the grid width, centred under it
CBAR_TICK_SPACING_IN = 0.45

TICK_FONTSIZE = 13.0
LABEL_FONTSIZE = 15.5
TITLE_FONTSIZE = 14.0
TIME_FONTSIZE = 14.0

# ============================================================================
# End of user configuration
# ============================================================================

CASE_KEYS = [f"{c[0]}_cpd{c[1] if len(c) == 3 else CPD}" for c in CASES]
CASE_TITLES = [c[-1] for c in CASES]
if FIT_TARGET not in ("interface", "vapor"):
    raise ValueError(f"Unknown FIT_TARGET {FIT_TARGET!r}; choose 'interface' or 'vapor'")
if FIT_MODE not in ("time", "all"):
    raise ValueError(f"Unknown FIT_MODE {FIT_MODE!r}; choose 'time' or 'all'")

plt.rcParams.update({
    "text.usetex":       True,
    "font.family":       "serif",
    "font.size":         TICK_FONTSIZE,
    "axes.labelsize":    LABEL_FONTSIZE,
    "xtick.labelsize":   TICK_FONTSIZE,
    "ytick.labelsize":   TICK_FONTSIZE,
    "axes.linewidth":    1.0,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "xtick.major.size":  3.5,
    "ytick.major.size":  3.5,
    "xtick.direction":   "in",
    "ytick.direction":   "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})


def tick_formatter(value, _):
    return rf"${float(f'{value:.6g}'):g}$"


def axis_ticks(lim, length_in, spacing_in):
    """At most 5 round ticks inside lim, thinned to every other one until the numbers are spacing_in apart."""
    nbins = max(1, min(5, int(length_in / spacing_in)))
    ticks = [t for t in MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10]).tick_values(*lim) if lim[0] <= t <= lim[1]]
    while len(ticks) > 2 and (ticks[1] - ticks[0]) / (lim[1] - lim[0]) * length_in < spacing_in:
        ticks = ticks[::2]
    return ticks


def time_text(t):
    return rf"$t = {f'{t:.2f}'.rstrip('0').rstrip('.')}$"


def frame_number(path: Path):
    return int(re.search(r"(\d+)(?:\.vtp)?$", path.name).group(1))


def header_time(plt_path: Path):
    """Simulation time from the plotfile Header (avoids a yt.load per frame)."""
    lines = (plt_path / "Header").read_text().split("\n")
    nvars = int(lines[1])
    return float(lines[2 + nvars + 1])


def gather_frames(case):
    """Sorted list of (t, plt_path, vtp_path) for a case."""
    amrviz_dir = Path("amrviz") / f"impact_{case}"
    plt_files = sorted(amrviz_dir.glob("plt.nga2.cell.*"), key=frame_number)
    vtp_files = {frame_number(p): p for p in amrviz_dir.glob("plic_*.vtp")}
    frames = [(header_time(p), p, vtp_files[frame_number(p)]) for p in plt_files if frame_number(p) in vtp_files]
    if not frames:
        raise SystemExit(f"No frames found in {amrviz_dir}")
    frames.sort(key=lambda f: f[0])
    return frames


def extract_plic_segments(vtp_path: Path):
    """Reduce the extruded PLIC quads (2D interface segments extruded in z) back down to 2D line segments in the x-y plane."""
    mesh = pv.read(str(vtp_path))
    if mesh.n_cells == 0:
        return np.empty((0, 2, 2))
    pts = mesh.points
    faces = mesh.faces
    segments = []
    idx = 0
    while idx < len(faces):
        n = faces[idx]
        cell_pts = pts[faces[idx + 1: idx + 1 + n]]
        idx += 1 + n
        zmin = cell_pts[:, 2].min()
        bottom_xy = cell_pts[np.isclose(cell_pts[:, 2], zmin, atol=1.0e-9)][:, :2]
        if len(bottom_xy) >= 2:
            segments.append(bottom_xy[:2])
    return np.array(segments) if segments else np.empty((0, 2, 2))


def trimmed_box(pts, w):
    """Weighted FIT_TRIM / 1-FIT_TRIM quantiles of points in x and y."""
    lo, hi = np.empty(2), np.empty(2)
    for k in range(2):
        order = np.argsort(pts[:, k])
        cw = np.cumsum(w[order]) / w.sum()
        lo[k] = pts[order[min(np.searchsorted(cw, FIT_TRIM), len(cw) - 1)], k]
        hi[k] = pts[order[min(np.searchsorted(cw, 1.0 - FIT_TRIM), len(cw) - 1)], k]
    return lo, hi


def vapor_points(plt_path: Path):
    """Centres of the gas pixels with Yv > FIT_YV on a coarse full-domain grid."""
    ds = yt.load(str(plt_path))
    n = np.array(ds.domain_dimensions[:2]) * 2**ds.index.max_level // FIT_COARSEN
    span = DOM_HI - DOM_LO
    frb = ds.slice("z", 0.0).to_frb((span[0], "code_length"), (int(n[0]), int(n[1])), center=[*(0.5 * (DOM_LO + DOM_HI)), 0.0],
                                    height=(span[1], "code_length"))
    vapor = (np.array(frb["boxlib", "Yv"]) > FIT_YV) & (np.array(frb["boxlib", "VF"]) < 1.0 - VF_EPS)
    iy, ix = np.nonzero(vapor)
    return np.column_stack([DOM_LO[0] + (ix + 0.5) * span[0] / n[0], DOM_LO[1] + (iy + 0.5) * span[1] / n[1]])


def fit_window(group):
    """Interface (and vapor) box of the frames in group plus FIT_PAD, clipped to the domain."""
    boxes = []
    segs = [f[2] for f in group if len(f[2])]
    if segs:
        # Length-weighted segment midpoints: isolated small fragments do not stretch the window
        segs = np.concatenate(segs)
        w = np.maximum(np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1), np.finfo(float).tiny)
        boxes.append(trimmed_box(segs.mean(axis=1), w))
    if FIT_TARGET == "vapor":
        pts = np.concatenate([f[3] for f in group])
        if len(pts):
            boxes.append(trimmed_box(pts, np.ones(len(pts))))
    if not boxes:
        return (float(DOM_LO[0]), float(DOM_HI[0])), (float(DOM_LO[1]), float(DOM_HI[1]))
    lo = np.min([b[0] for b in boxes], axis=0)
    hi = np.max([b[1] for b in boxes], axis=0)
    pad = FIT_PAD * (hi - lo).max()
    lo, hi = np.maximum(lo - pad, DOM_LO), np.minimum(hi + pad, DOM_HI)
    return (float(lo[0]), float(hi[0])), (float(lo[1]), float(hi[1]))


def finest_dx(ds):
    """Finest-level cell size in x and y."""
    span = (ds.domain_right_edge - ds.domain_left_edge).to_value("code_length")[:2]
    return span / (np.array(ds.domain_dimensions[:2]) * ds.refine_by**ds.index.max_level)


def snap_window(lim, k):
    """Window limits moved outward to the nearest faces of the DX_SNAP grid in direction k."""
    lo = DOM_LO[k] + np.floor((lim[0] - DOM_LO[k]) / DX_SNAP[k] + 1.0e-9) * DX_SNAP[k]
    hi = DOM_LO[k] + np.ceil((lim[1] - DOM_LO[k]) / DX_SNAP[k] - 1.0e-9) * DX_SNAP[k]
    return float(max(lo, DOM_LO[k])), float(min(hi, DOM_HI[k]))


def load_panel(t, plt_path: Path, segs, xlim, ylim):
    """Yv over the window xlim x ylim at finest-level resolution (NaN in pure liquid), plus the PLIC segments."""
    ds = yt.load(str(plt_path))
    d = finest_dx(ds)
    x_span = xlim[1] - xlim[0]
    y_span = ylim[1] - ylim[0]
    res = (max(1, int(round(x_span / d[0]))), max(1, int(round(y_span / d[1]))))
    center = [0.5 * (xlim[0] + xlim[1]), 0.5 * (ylim[0] + ylim[1]), 0.0]
    frb = ds.slice("z", 0.0).to_frb((x_span, "code_length"), res, center=center, height=(y_span, "code_length"))
    yv = np.array(frb["boxlib", "Yv"])
    vf = np.array(frb["boxlib", "VF"])
    gas = vf < 1.0 - VF_EPS
    if LIQUID_COLOR is not None:
        yv = np.where(gas, yv, np.nan)
    return dict(t=t, data=yv, gas=gas, segs=segs if SHOW_INTERFACE else np.empty((0, 2, 2)))


def fill_undershoot(p):
    """Small connected gas regions with Yv <= 0 set to the geometric mean of their positive gas neighbours; returns (regions, pixels) filled."""
    yv, gas = p["data"], p["gas"]
    positive = gas & (yv > 0.0)
    regions, n = label(gas & ~(yv > 0.0), structure=np.ones((3, 3)))
    sizes = np.bincount(regions.ravel())
    filled = [0, 0]
    for k in np.nonzero((sizes <= FILL_MAX_PIXELS) & (np.arange(len(sizes)) > 0))[0]:
        hole = regions == k
        ring = binary_dilation(hole, structure=np.ones((3, 3))) & positive
        if ring.any():
            yv[hole] = np.exp(np.mean(np.log(yv[ring])))
            filled[0] += 1
            filled[1] += int(hole.sum())
    return filled


def log_range(shown):
    """Shared (vmin, vmax): powers of ten around the panels' gas Yv (see VMIN/VMAX/PANEL_DECADES)."""
    peaks = [float(np.nanmax(np.where(p["gas"], p["data"], np.nan))) for p in shown if p["gas"].any()]
    peaks = [v for v in peaks if v > 0.0]
    if not peaks:
        raise SystemExit("No panel has Yv > 0 in the gas")
    vmax = VMAX if VMAX is not None else 10.0**np.ceil(np.log10(max(peaks)))
    vmin = VMIN if VMIN is not None else 10.0**np.floor(np.log10(min(peaks)) - PANEL_DECADES)
    return vmin, vmax


def style_cbar(cbar, vmin, vmax, length_in):
    """Ticks at powers of ten, every n-th labelled so the numbers are CBAR_TICK_SPACING_IN apart."""
    exps = np.arange(np.ceil(np.log10(vmin) - 1.0e-9), np.floor(np.log10(vmax) + 1.0e-9) + 1).astype(int)
    step = 1
    while len(exps) > 1 and length_in * step / (len(exps) - 1) < CBAR_TICK_SPACING_IN:
        step += 1
    major = exps[::-1][::step][::-1]
    cbar.ax.xaxis.set_major_locator(FixedLocator(10.0**major))
    cbar.ax.xaxis.set_minor_locator(FixedLocator(10.0**np.setdiff1d(exps, major)) if step > 1 else NullLocator())
    cbar.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: rf"$10^{{{int(round(np.log10(v)))}}}$"))
    cbar.ax.xaxis.set_minor_formatter(NullFormatter())
    cbar.ax.tick_params(pad=2.5)
    cbar.set_label(r"$Y_v$", fontsize=LABEL_FONTSIZE, labelpad=2.0)


# ---------------------------------------------------------------------------- panels

NT, NC = len(TIMES), len(CASES)
# Frame (t, plotfile, PLIC segments) of each panel; the segments set the view windows
picked = [[None] * NC for _ in range(NT)]
for c, case in enumerate(CASE_KEYS):
    frames = gather_frames(case)
    times = np.array([f[0] for f in frames])
    tol = 0.5 * (np.median(np.diff(times)) if len(times) > 1 else np.inf)
    for r, target in enumerate(TIMES):
        j = int(np.argmin(np.abs(times - target)))
        if abs(times[j] - target) <= tol:
            picked[r][c] = (frames[j][0], frames[j][1], extract_plic_segments(frames[j][2]))
    print(f"{case}: last t = {times[-1]:.3f}; shown " + " ".join(
        f"{T:g}:{f[0]:.3f}" if f else f"{T:g}:--" for T, f in zip(TIMES, (picked[r][c] for r in range(NT)))))
if not any(f for row in picked for f in row):
    raise SystemExit("No case reaches any of TIMES")

ds0 = yt.load(str(next(f for row in picked for f in row if f)[1]))
DOM_LO = ds0.domain_left_edge.to_value("code_length")[:2]
DOM_HI = ds0.domain_right_edge.to_value("code_length")[:2]
if FIT_TARGET == "vapor":
    picked = [[(*f, vapor_points(f[1])) if f else None for f in row] for row in picked]
if FIT_MODE == "all":
    WINDOWS = [fit_window([f for row in picked for f in row if f])] * NT
else:
    WINDOWS = [fit_window([f for f in row if f]) for row in picked]
WINDOWS = [(XLIM or xl, YLIM or yl) for xl, yl in WINDOWS]
# Windows on the faces of the coarsest finest-level grid among the cases: each pixel is one finest cell (misaligned pixels get wrong AMR levels)
DX_SNAP = np.max([finest_dx(yt.load(str(next(f for f in col if f)[1]))) for col in zip(*picked) if any(col)], axis=0)
WINDOWS = [(snap_window(xl, 0), snap_window(yl, 1)) for xl, yl in WINDOWS]
for T, (xl, yl) in zip(TIMES, WINDOWS):
    print(f"t = {T:g}: x {xl[0]:.3f} .. {xl[1]:.3f}, y {yl[0]:.3f} .. {yl[1]:.3f}")

panels = [[load_panel(*f[:3], *WINDOWS[r]) if f else None for f in picked[r]] for r in range(NT)]
shown = [p for row in panels for p in row if p is not None]
if FILL_UNDERSHOOT:
    for r in range(NT):
        print(f"t = {TIMES[r]:g}: filled regions/pixels " + " ".join(
            "{}/{}".format(*fill_undershoot(p)) if p is not None else "--" for p in panels[r]))
for r in range(NT):
    print(f"t = {TIMES[r]:g}: max Yv " + " ".join(
        f"{np.nanmax(p['data']):.2e}" if p is not None else "--" for p in panels[r]))
VMIN_P, VMAX_P = log_range(shown)
print(f"colorbar: {VMIN_P:.1e} .. {VMAX_P:.1e}")

cmap = plt.get_cmap(CMAP).copy()
cmap.set_under(cmap(0.0))
cmap.set_bad(LIQUID_COLOR or cmap(0.0))
NORM = LogNorm(vmin=VMIN_P, vmax=VMAX_P)

# ---------------------------------------------------------------------------- figure

# One panel height for all rows; column widths follow the window aspect ratios and fill FIG_W_IN
GRID_W_IN = FIG_W_IN - LEFT_IN - RIGHT_IN
ASPECT = [(xl[1] - xl[0]) / (yl[1] - yl[0]) for xl, yl in WINDOWS]
PANEL_H_IN = (GRID_W_IN - (NT - 1) * COL_GAP_IN) / sum(ASPECT)
PANEL_W_IN = [a * PANEL_H_IN for a in ASPECT]
GRID_H_IN = NC * PANEL_H_IN + (NC - 1) * ROW_GAP_IN
bottom_in = X_AXIS_IN + CBAR_H_IN + CBAR_BOTTOM_IN
fig_w = FIG_W_IN
fig_h = bottom_in + GRID_H_IN + TOP_IN
fig = plt.figure(figsize=(fig_w, fig_h))
print(f"figure {fig_w:.2f} x {fig_h:.2f} in, panel height {PANEL_H_IN:.2f} in, widths " + " ".join(f"{w:.2f}" for w in PANEL_W_IN))


def add_axes_in(x_in, y_in, w_in, h_in):
    return fig.add_axes([x_in / fig_w, y_in / fig_h, w_in / fig_w, h_in / fig_h])


COL_X_IN = [LEFT_IN + sum(PANEL_W_IN[:t]) + t * COL_GAP_IN for t in range(NT)]
ROW_Y_IN = [bottom_in + (NC - 1 - c) * (PANEL_H_IN + ROW_GAP_IN) for c in range(NC)]

image = None
for t in range(NT):
    xlim, ylim = WINDOWS[t]
    extent = [xlim[0], xlim[1], ylim[0], ylim[1]]
    x_ticks = axis_ticks(xlim, PANEL_W_IN[t], 0.45)
    y_ticks = axis_ticks(ylim, PANEL_H_IN, 0.3)
    for c in range(NC):
        ax = add_axes_in(COL_X_IN[t], ROW_Y_IN[c], PANEL_W_IN[t], PANEL_H_IN)
        p = panels[t][c]
        if p is None:
            ax.set_facecolor("0.85")
            ax.text(0.5, 0.5, r"not reached", transform=ax.transAxes, ha="center", va="center", fontsize=TITLE_FONTSIZE)
        else:
            # Yv <= 0 sent below vmin so it takes the under color, not the bad (liquid) color
            data = np.where(p["data"] > 0.0, p["data"], 0.5 * VMIN_P)
            data = np.where(np.isnan(p["data"]), np.nan, data)
            image = ax.imshow(data, origin="lower", extent=extent, cmap=cmap, norm=NORM, interpolation="none")
            ax.add_collection(LineCollection(p["segs"], colors=INTERFACE_COLOR, linewidths=INTERFACE_LINEWIDTH))
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_aspect("equal")
        ax.set_xticks(x_ticks)
        ax.set_yticks(y_ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))
        ax.yaxis.set_major_formatter(FuncFormatter(tick_formatter))
        ax.tick_params(top=True, right=True)
        if c == 0:
            ax.set_title(time_text(TIMES[t]), fontsize=TIME_FONTSIZE, pad=4.0)
        if c < NC - 1:
            ax.tick_params(labelbottom=False)
        if t == NT - 1:
            ax.text(1.0 + CASE_LABEL_IN / PANEL_W_IN[t], 0.5, CASE_TITLES[c], transform=ax.transAxes,
                    ha="left", va="center", multialignment="center", fontsize=TITLE_FONTSIZE)

# One x label centred under the grid, one y label centred on its left side
fig.text((LEFT_IN + 0.5 * GRID_W_IN) / fig_w, (bottom_in - X_LABEL_IN) / fig_h, r"$x$",
         ha="center", va="top", fontsize=LABEL_FONTSIZE)
fig.text((LEFT_IN - Y_LABEL_IN) / fig_w, (bottom_in + 0.5 * GRID_H_IN) / fig_h, r"$y$",
         ha="right", va="center", fontsize=LABEL_FONTSIZE)

# One shared horizontal log colorbar under the grid; the triangle marks Yv < vmin
CBAR_W_IN = CBAR_LENGTH_FRAC * GRID_W_IN
cax = add_axes_in(LEFT_IN + 0.5 * (GRID_W_IN - CBAR_W_IN), bottom_in - X_AXIS_IN - CBAR_H_IN, CBAR_W_IN, CBAR_H_IN)
mappable = image or plt.cm.ScalarMappable(norm=NORM, cmap=cmap)
cbar = fig.colorbar(mappable, cax=cax, orientation="horizontal", extend="min")
style_cbar(cbar, VMIN_P, VMAX_P, CBAR_W_IN)

fig.savefig(OUTPUT)
plt.close(fig)
print(f"Saved {OUTPUT}")
