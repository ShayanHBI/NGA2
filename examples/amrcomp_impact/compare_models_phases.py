"""
(2 x len(QUANTITIES)) x n grid of phasic quantities q at one time: for each q in QUANTITIES a q_l row then a q_g row,
one column per relaxation model in CASES, one colorbar per row. Frames, masks and PLIC overlay follow compare_models.py.
"""
import re
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import FuncFormatter, MaxNLocator, ScalarFormatter
import pyvista as pv
import yt

yt.set_log_level("error")

# ============================================================================
# USER CONFIGURATION -- edit these and just run `python3 compare_models_phases.py`
# ============================================================================

# Columns: (model, column title) -> amrviz/impact_<model>_cpd<CPD>, or (model, cpd, title) to set the resolution per column
CPD = 100
CASES = [
    ("M",         r"Inst M"),
    ("MTtauT10",  r"MT, $\tau_T = 10$"),
    ("MTtauT1",  r"MT, $\tau_T = 1$"),
    ("MTtauT0.3",  r"MT, $\tau_T = 0.3$"),
    ("MTtauT0.1",  r"MT, $\tau_T = 0.1$"),
    ("MT",        r"Inst MT"),
]

# Simulation time. A case without a frame within half an output interval shows "not reached".
TIME = 8.5

# Phasic quantities q, top to bottom, each a q_l row then a q_g row. Any of:
#   "RHO"  density      RHOL, RHOG
#   "T"    temperature  TL,   TG
#   "P"    pressure     PL,   PG
QUANTITIES = ["T", "RHO"]

SHOW_INTERFACE = True
INTERFACE_COLOR = "black"
INTERFACE_LINEWIDTH = 0.5

# View window (clipped to the domain), shared by all rows:
#   FIT_TARGET "interface"  box around the PLIC interface
#              "field"      box around the interface and wherever q_l or q_g has structure (gas waves)
#              "domain"     whole domain
FIT_TARGET = "interface"
FIT_TRIM = 0.02       # fraction of the interface length / structure area left outside the box on each side
FIT_PAD = 0.1         # margin around the box, fraction of its larger side
FIT_ACTIVITY = 0.05   # "field": |grad| above this fraction of the phase's FIT_NORM_PERCENTILE counts as structure
FIT_NORM_PERCENTILE = 99.9
FIT_COARSEN = 4       # "field": structure searched on a full-domain grid this many times coarser than the finest
FIT_PLANAR = 0.5      # "field": columns with structure over this fraction of the height (planar waves) set x limits only
XLIM = None           # manual limits override the fitted ones, e.g. XLIM = (0, 4)
YLIM = None

# Range overrides per row, keyed by plotfile field; rows not listed -> auto min/max over the row's panels, e.g. VMAX_OVERRIDE = {"RHOG": 5.0}
VMIN_OVERRIDE = {}
VMAX_OVERRIDE = {}

CMAP = "jet"

# --- layout [in] and fonts [pt] ---
CM_TO_IN = 1.0 / 2.54
PANEL_W_IN = 3.6 * CM_TO_IN
COL_GAP_IN = 0.22
ROW_GAP_IN = 0.10
LEFT_IN = 0.95             # room for the time label and y ticks
TOP_IN = 0.35              # column titles
X_AXIS_IN = 0.55           # x tick numbers and label under the bottom row
X_LABEL_IN = 0.22          # bottom of the grid to the top of the x label
Y_LABEL_IN = 0.30          # left of the grid to the right end of the y label
TIME_LABEL_IN = 0.70       # left of the grid to the centre of the time label
CBAR_V_GAP_IN = 0.10       # panel to vertical colorbar
CBAR_V_W_IN = 0.12         # vertical colorbar thickness
CBAR_V_RIGHT_IN = 0.85     # room for the colorbar numbers and label

TICK_FONTSIZE = 10.0
LABEL_FONTSIZE = 12.0
TITLE_FONTSIZE = 11.0
TIME_FONTSIZE = 11.0

# ============================================================================
# End of user configuration
# ============================================================================

PHASIC = {
    "RHO": (("RHOL", r"$\rho_l$"), ("RHOG", r"$\rho_g$")),
    "P":   (("PL",   r"$p_l$"),    ("PG",   r"$p_g$")),
    "T":   (("TL",   r"$T_l$"),    ("TG",   r"$T_g$")),
}
for q in QUANTITIES:
    if q not in PHASIC:
        raise ValueError(f"Unknown quantity {q!r} in QUANTITIES; choose from {sorted(PHASIC)}")
if FIT_TARGET not in ("interface", "field", "domain"):
    raise ValueError(f"Unknown FIT_TARGET {FIT_TARGET!r}; choose 'interface', 'field' or 'domain'")
# Rows: (plotfile field, colorbar label, phase kept)
ROWS = [row for q in QUANTITIES for row in ((*PHASIC[q][0], "liquid"), (*PHASIC[q][1], "gas"))]

CASE_KEYS = [f"{c[0]}_cpd{c[1] if len(c) == 3 else CPD}" for c in CASES]
CASE_TITLES = [c[-1] for c in CASES]
OUTPUT = "".join(QUANTITIES) + "lg_plic_" + "_".join(CASE_KEYS) + f"_t{TIME:.2f}.pdf"

# VF~0/VF~1 cells carry placeholder thermo values of the absent phase; masked to NaN
VF_EPS = 1.0e-6
VF_MASK_THRESHOLD = 1.0e-3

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


def masked_field(frb, field, phase):
    """Phasic field on an FRB, NaN where its phase is absent."""
    vf = np.array(frb["boxlib", "VF"])
    keep = (vf < 1.0 - VF_EPS) if phase == "gas" else (vf > VF_EPS)
    return np.where(keep, np.array(frb["boxlib", field]), np.nan)


def field_activity(plt_path: Path):
    """|grad| of q_l and q_g on a coarse full-domain grid, zero near the interface (its jump would dominate)."""
    ds = yt.load(str(plt_path))
    n = np.array(ds.domain_dimensions[:2]) * 2**ds.index.max_level // FIT_COARSEN
    span = DOM_HI - DOM_LO
    center = [*(0.5 * (DOM_LO + DOM_HI)), 0.0]
    frb = ds.slice("z", 0.0).to_frb((span[0], "code_length"), (int(n[0]), int(n[1])), center=center, height=(span[1], "code_length"))
    vf = np.array(frb["boxlib", "VF"])
    gas = vf < VF_MASK_THRESHOLD
    liq = vf > 1.0 - VF_MASK_THRESHOLD
    near = binary_dilation((~gas & ~liq) | (binary_dilation(gas) & binary_dilation(liq)), iterations=2)
    xc = DOM_LO[0] + (np.arange(n[0]) + 0.5) * span[0] / n[0]
    yc = DOM_LO[1] + (np.arange(n[1]) + 0.5) * span[1] / n[1]
    out = []
    for field, _, phase in ROWS:
        gy, gx = np.gradient(np.where(near, np.nan, masked_field(frb, field, phase)), span[1] / n[1], span[0] / n[0])
        out.append(dict(g=np.nan_to_num(np.hypot(gx, gy)), xc=xc, yc=yc))
    return out


def trimmed_box(pts, w):
    """Weighted FIT_TRIM / 1-FIT_TRIM quantiles of points in x and y."""
    lo, hi = np.empty(2), np.empty(2)
    for k in range(2):
        order = np.argsort(pts[:, k])
        cw = np.cumsum(w[order]) / w.sum()
        lo[k] = pts[order[min(np.searchsorted(cw, FIT_TRIM), len(cw) - 1)], k]
        hi[k] = pts[order[min(np.searchsorted(cw, 1.0 - FIT_TRIM), len(cw) - 1)], k]
    return lo, hi


def activity_box(acts):
    """Box around the structure of one phase's activity maps; planar-wave columns set the x limits only."""
    vals = np.concatenate([a["g"][a["g"] > 0.0] for a in acts])
    if not vals.size:
        return None
    thr = FIT_ACTIVITY * np.percentile(vals, FIT_NORM_PERCENTILE)
    pts, planar = [], []
    for a in acts:
        active = a["g"] > thr
        cols = binary_dilation(active.mean(axis=0) > FIT_PLANAR, iterations=2)
        iy, ix = np.nonzero(active)
        pts.append(np.column_stack([a["xc"][ix], a["yc"][iy]]))
        planar.append(cols[ix])
    pts, planar = np.concatenate(pts), np.concatenate(planar)
    if not len(pts):
        return None
    lo, hi = trimmed_box(pts, np.ones(len(pts)))
    if (~planar).any():
        lo_y, hi_y = trimmed_box(pts[~planar], np.ones(int((~planar).sum())))
        lo[1], hi[1] = lo_y[1], hi_y[1]
    else:
        lo[1], hi[1] = np.nan, np.nan
    return lo, hi


def fit_window(frames):
    """View window of the frames: interface (and q_l, q_g structure) box plus FIT_PAD, clipped to the domain."""
    if FIT_TARGET == "domain":
        return (float(DOM_LO[0]), float(DOM_HI[0])), (float(DOM_LO[1]), float(DOM_HI[1]))
    boxes = []
    segs = [f[2] for f in frames if len(f[2])]
    if segs:
        # Length-weighted segment midpoints: isolated small fragments do not stretch the window
        segs = np.concatenate(segs)
        w = np.maximum(np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1), np.finfo(float).tiny)
        boxes.append(trimmed_box(segs.mean(axis=1), w))
    if FIT_TARGET == "field":
        # Each phase thresholded on its own scale, so the liquid structure is not lost under the gas waves
        for k in range(len(ROWS)):
            box = activity_box([f[3][k] for f in frames])
            if box is None:
                continue
            lo, hi = box
            # Only planar waves: the y limits come from the interface box
            if np.isnan(lo[1]):
                if not boxes:
                    lo[1], hi[1] = DOM_LO[1], DOM_HI[1]
                else:
                    lo[1], hi[1] = boxes[0][0][1], boxes[0][1][1]
            boxes.append((lo, hi))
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


def load_panels(plt_path: Path, segs, xlim, ylim):
    """q_l and q_g over the window xlim x ylim at finest-level resolution, plus the PLIC segments."""
    ds = yt.load(str(plt_path))
    d = finest_dx(ds)
    x_span = xlim[1] - xlim[0]
    y_span = ylim[1] - ylim[0]
    res = (max(1, int(round(x_span / d[0]))), max(1, int(round(y_span / d[1]))))
    center = [0.5 * (xlim[0] + xlim[1]), 0.5 * (ylim[0] + ylim[1]), 0.0]
    frb = ds.slice("z", 0.0).to_frb((x_span, "code_length"), res, center=center, height=(y_span, "code_length"))
    if not SHOW_INTERFACE:
        segs = np.empty((0, 2, 2))
    return [dict(data=masked_field(frb, field, phase), segs=segs) for field, _, phase in ROWS]


def color_range(group, k):
    """Color range of row k covering its panels."""
    if group and any(np.isfinite(p["data"]).any() for p in group):
        vmin = min(float(np.nanmin(p["data"])) for p in group if np.isfinite(p["data"]).any())
        vmax = max(float(np.nanmax(p["data"])) for p in group if np.isfinite(p["data"]).any())
    else:
        vmin, vmax = 0.0, 1.0
    vmin = VMIN_OVERRIDE.get(ROWS[k][0], vmin)
    vmax = VMAX_OVERRIDE.get(ROWS[k][0], vmax)
    # A uniform field: widen the range so the colorbar stays valid
    if vmax <= vmin:
        vmax = vmin + (abs(vmin) if vmin != 0.0 else 1.0)
    return vmin, vmax


def style_cbar(cbar, vmin, vmax, base_label, length_in):
    """Ticks, tick numbers and label of a vertical colorbar spanning vmin..vmax (power of ten moved into the label)."""
    axis = cbar.ax.yaxis
    label = base_label
    nbins = max(2, min(6, int(length_in / 0.45)))
    ticks = MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10], min_n_ticks=2).tick_values(vmin, vmax)
    ticks = [t for t in ticks if vmin <= t <= vmax]
    cbar.set_ticks(ticks)
    fmt = ScalarFormatter(useMathText=True)
    fmt.set_powerlimits((-2, 3))
    axis.set_major_formatter(fmt)
    fmt.set_locs(ticks)
    if fmt.get_offset():
        label = rf"{base_label} [{fmt.get_offset()}]"
    # Shortest tick numbers (no trailing zeros) in units of the power of ten put in the label
    scale = 10.0**fmt.orderOfMagnitude
    axis.set_major_formatter(FuncFormatter(lambda v, _: rf"${float(f'{v / scale:.3g}'):g}$"))
    cbar.ax.tick_params(pad=2.5)
    cbar.set_label(label, rotation=90, fontsize=LABEL_FONTSIZE, labelpad=4.0)


# ---------------------------------------------------------------------------- panels

NROWS, NCOLS = len(ROWS), len(CASES)
# Frame (t, plotfile, PLIC segments) of each column; the segments set the view window
picked = [None] * NCOLS
for c, case in enumerate(CASE_KEYS):
    frames = gather_frames(case)
    times = np.array([f[0] for f in frames])
    tol = 0.5 * (np.median(np.diff(times)) if len(times) > 1 else np.inf)
    j = int(np.argmin(np.abs(times - TIME)))
    if abs(times[j] - TIME) <= tol:
        picked[c] = (frames[j][0], frames[j][1], extract_plic_segments(frames[j][2]))
    print(f"{case}: last t = {times[-1]:.3f}; shown " + (f"{picked[c][0]:.3f}" if picked[c] else "--"))
if not any(picked):
    raise SystemExit(f"No case reaches t = {TIME:g}")

ds0 = yt.load(str(next(f for f in picked if f)[1]))
DOM_LO = ds0.domain_left_edge.to_value("code_length")[:2]
DOM_HI = ds0.domain_right_edge.to_value("code_length")[:2]
if FIT_TARGET == "field":
    picked = [(*f, field_activity(f[1])) if f else None for f in picked]
xlim, ylim = fit_window([f for f in picked if f])
xlim, ylim = XLIM or xlim, YLIM or ylim
# Window on the faces of the coarsest finest-level grid among the cases: each pixel is one finest cell
DX_SNAP = np.max([finest_dx(yt.load(str(f[1]))) for f in picked if f], axis=0)
xlim, ylim = snap_window(xlim, 0), snap_window(ylim, 1)
print(f"t = {TIME:g}: x {xlim[0]:.3f} .. {xlim[1]:.3f}, y {ylim[0]:.3f} .. {ylim[1]:.3f}")

# panels[r][c]: row r = phase (liquid, gas), column c = model
cols = [load_panels(f[1], f[2], xlim, ylim) if f else None for f in picked]
panels = [[col[r] if col else None for col in cols] for r in range(NROWS)]
RANGES = [color_range([p for p in panels[r] if p is not None], r) for r in range(NROWS)]
for (field, _, _), (vmin, vmax) in zip(ROWS, RANGES):
    print(f"{field}: {vmin:.4e} .. {vmax:.4e}")

# ---------------------------------------------------------------------------- figure

# Fixed panel width; the panel height follows the window aspect ratio
PANEL_H_IN = PANEL_W_IN * (ylim[1] - ylim[0]) / (xlim[1] - xlim[0])
GRID_W_IN = NCOLS * PANEL_W_IN + (NCOLS - 1) * COL_GAP_IN
GRID_H_IN = NROWS * PANEL_H_IN + (NROWS - 1) * ROW_GAP_IN
right_in = CBAR_V_GAP_IN + CBAR_V_W_IN + CBAR_V_RIGHT_IN
bottom_in = X_AXIS_IN
fig_w = LEFT_IN + GRID_W_IN + right_in
fig_h = bottom_in + GRID_H_IN + TOP_IN
fig = plt.figure(figsize=(fig_w, fig_h))


def add_axes_in(x_in, y_in, w_in, h_in):
    return fig.add_axes([x_in / fig_w, y_in / fig_h, w_in / fig_w, h_in / fig_h])


ROW_Y_IN = [bottom_in + (NROWS - 1 - r) * (PANEL_H_IN + ROW_GAP_IN) for r in range(NROWS)]
extent = [xlim[0], xlim[1], ylim[0], ylim[1]]
x_ticks = axis_ticks(xlim, PANEL_W_IN, 0.45)
y_ticks = axis_ticks(ylim, PANEL_H_IN, 0.3)

images = [None] * NROWS
for r in range(NROWS):
    vmin, vmax = RANGES[r]
    for c in range(NCOLS):
        x_in = LEFT_IN + c * (PANEL_W_IN + COL_GAP_IN)
        ax = add_axes_in(x_in, ROW_Y_IN[r], PANEL_W_IN, PANEL_H_IN)
        p = panels[r][c]
        if p is None:
            ax.set_facecolor("0.85")
            ax.text(0.5, 0.5, r"not reached", transform=ax.transAxes, ha="center", va="center", fontsize=TITLE_FONTSIZE)
        else:
            images[r] = ax.imshow(p["data"], origin="lower", extent=extent, cmap=CMAP, vmin=vmin, vmax=vmax, interpolation="none")
            ax.add_collection(LineCollection(p["segs"], colors=INTERFACE_COLOR, linewidths=INTERFACE_LINEWIDTH))
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_aspect("equal")
        ax.set_xticks(x_ticks)
        ax.set_yticks(y_ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))
        ax.yaxis.set_major_formatter(FuncFormatter(tick_formatter))
        ax.tick_params(top=True, right=True)
        if r == 0:
            ax.set_title(CASE_TITLES[c], fontsize=TITLE_FONTSIZE, pad=4.0)
        if r < NROWS - 1:
            ax.tick_params(labelbottom=False)
        if c > 0:
            ax.tick_params(labelleft=False)

# Time label centred on the left of the grid, one x label under it, one y label on its left side
fig.text((LEFT_IN - TIME_LABEL_IN) / fig_w, (bottom_in + 0.5 * GRID_H_IN) / fig_h, time_text(TIME),
         rotation=90, ha="center", va="center", fontsize=TIME_FONTSIZE)
fig.text((LEFT_IN + 0.5 * GRID_W_IN) / fig_w, (bottom_in - X_LABEL_IN) / fig_h, r"$x$",
         ha="center", va="top", fontsize=LABEL_FONTSIZE)
fig.text((LEFT_IN - Y_LABEL_IN) / fig_w, (bottom_in + 0.5 * GRID_H_IN) / fig_h, r"$y$",
         ha="right", va="center", fontsize=LABEL_FONTSIZE)

# One vertical colorbar right of each row
for r, (vmin, vmax) in enumerate(RANGES):
    cax = add_axes_in(LEFT_IN + GRID_W_IN + CBAR_V_GAP_IN, ROW_Y_IN[r], CBAR_V_W_IN, PANEL_H_IN)
    mappable = images[r] or plt.cm.ScalarMappable(norm=plt.Normalize(vmin, vmax), cmap=CMAP)
    cbar = fig.colorbar(mappable, cax=cax, orientation="vertical")
    style_cbar(cbar, vmin, vmax, ROWS[r][1], PANEL_H_IN)

fig.savefig(OUTPUT)
plt.close(fig)
print(f"Saved {OUTPUT}")
