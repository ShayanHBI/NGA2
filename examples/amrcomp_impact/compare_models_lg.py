"""
(len(TIMES) x len(QUANTITIES)) x n grid of phasic quantities q: for each time in TIMES one row per q; each panel shows q_l on
the liquid side (VF > SPLIT_VF) and q_g on the gas side, each with its own colormap and colorbar; one column per relaxation
model in CASES, two colorbars per row. Frames, window fit and PLIC overlay follow compare_models.py and compare_models_phases.py.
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
# USER CONFIGURATION -- edit these and just run `python3 compare_models_lg.py`
# ============================================================================

# Columns: (model, column title) -> amrviz/impact_<model>_cpd<CPD>, or (model, cpd, title) to set the resolution per column
CPD = 100
CASES = [
    ("M",         r"Inst M"),
    ("MTtauT10",  r"MT, $\tau_T = 10$"),
    ("MTtauT1",  r"MT, $\tau_T = 1$"),
    ("MTtauT0.3",  r"MT, $\tau_T = 0.3$"),
    ("MTtauT0.1",  r"MT, $\tau_T = 0.1$"),
    ("MTtauT0.01",  r"MT, $\tau_T = 0.01$"),
    ("MT",        r"Inst MT"),
]

# Simulation times, top to bottom. A case without a frame within half an output interval shows "not reached".
# TIMES = [8.5]
TIMES = [1.0, 3.5, 6.0, 8.5]

# Phasic quantities q, one row each per time (q_l inside the liquid, q_g outside). Any of:
#   "RHO"  density      RHOL, RHOG
#   "T"    temperature  TL,   TG
#   "P"    pressure     PL,   PG
QUANTITIES = ["RHO"]

# Pixels with VF > SPLIT_VF show q_l, the others q_g
SPLIT_VF = 0.5

SHOW_INTERFACE = True
INTERFACE_COLOR = "magenta"
INTERFACE_LINEWIDTH = 0.6

# View window (clipped to the domain):
#   FIT_TARGET "interface"  box around the PLIC interface
#              "field"      box around the interface and wherever q_l or q_g has structure (gas waves)
#              "domain"     whole domain
#   FIT_MODE   "time" one window per time, shared by its rows and columns (own x tick numbers per time); "all" one window for all
FIT_TARGET = "interface"
FIT_MODE = "time"
FIT_TRIM = 0.02       # fraction of the interface length / structure area left outside the box on each side
FIT_PAD = 0.1         # margin around the box, fraction of its larger side
FIT_ACTIVITY = 0.05   # "field": |grad| above this fraction of the phase's FIT_NORM_PERCENTILE counts as structure
FIT_NORM_PERCENTILE = 99.9
FIT_COARSEN = 4       # "field": structure searched on a full-domain grid this many times coarser than the finest
FIT_PLANAR = 0.5      # "field": columns with structure over this fraction of the height (planar waves) set x limits only
XLIM = None           # manual limits override the fitted ones, e.g. XLIM = (0, 4)
YLIM = None

# Colorbar ranges (every row keeps its own pair of colorbars):
#   "row"       min/max over the row's shown pixels
#   "quantity"  min/max of q over all times, so the colors of one quantity compare across times
RANGE_MODE = "row"

# Range overrides keyed by plotfile field; fields not listed -> auto min/max as set by RANGE_MODE, e.g. VMAX_OVERRIDE = {"TG": 900.0}
VMIN_OVERRIDE = {}
VMAX_OVERRIDE = {}

# One colormap per phase; they should not share colors so the two sides of the interface cannot be confused
CMAP_LIQUID = "gray"
CMAP_GAS = "jet"

# --- layout [in] and fonts [pt] ---
CM_TO_IN = 1.0 / 2.54
PANEL_W_IN = 3.6 * CM_TO_IN
COL_GAP_IN = 0.22
ROW_GAP_IN = 0.10
ROW_GAP_TICKS_IN = 0.30    # FIT_MODE "time": room for the x tick numbers under the last row of every time
LEFT_IN = 0.95             # room for the time labels and y ticks
TOP_IN = 0.35              # column titles
X_AXIS_IN = 0.55           # x tick numbers and label under the bottom row
X_LABEL_IN = 0.22          # bottom of the grid to the top of the x label
Y_LABEL_IN = 0.30          # left of the grid to the right end of the y label
TIME_LABEL_IN = 0.70       # left of the grid to the centre of the time labels
CBAR_V_GAP_IN = 0.10       # panel to the first vertical colorbar
CBAR_V_W_IN = 0.12         # vertical colorbar thickness
CBAR_V_RIGHT_IN = 0.85     # room for the colorbar numbers and label, after each colorbar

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
if FIT_MODE not in ("time", "all"):
    raise ValueError(f"Unknown FIT_MODE {FIT_MODE!r}; choose 'time' or 'all'")
if RANGE_MODE not in ("row", "quantity"):
    raise ValueError(f"Unknown RANGE_MODE {RANGE_MODE!r}; choose 'row' or 'quantity'")
PHASES = ("liquid", "gas")
CMAPS = {"liquid": CMAP_LIQUID, "gas": CMAP_GAS}
# FIELDS[iq][k]: (plotfile field, colorbar label) of quantity iq, phase k in PHASES
FIELDS = [PHASIC[q] for q in QUANTITIES]

CASE_KEYS = [f"{c[0]}_cpd{c[1] if len(c) == 3 else CPD}" for c in CASES]
CASE_TITLES = [c[-1] for c in CASES]
OUTPUT = "".join(QUANTITIES) + "_lgcb_plic_" + "_".join(CASE_KEYS) + ("_times.pdf" if len(TIMES) > 1 else f"_t{TIMES[0]:.2f}.pdf")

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
    """|grad| of every q_l and q_g on a coarse full-domain grid, zero near the interface (its jump would dominate)."""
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
    for row in FIELDS:
        for (field, _), phase in zip(row, PHASES):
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
        for k in range(len(FIELDS) * len(PHASES)):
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
    """Per row: q_l where VF > SPLIT_VF and q_g elsewhere over the window at finest-level resolution, plus the PLIC segments."""
    ds = yt.load(str(plt_path))
    d = finest_dx(ds)
    x_span = xlim[1] - xlim[0]
    y_span = ylim[1] - ylim[0]
    res = (max(1, int(round(x_span / d[0]))), max(1, int(round(y_span / d[1]))))
    center = [0.5 * (xlim[0] + xlim[1]), 0.5 * (ylim[0] + ylim[1]), 0.0]
    frb = ds.slice("z", 0.0).to_frb((x_span, "code_length"), res, center=center, height=(y_span, "code_length"))
    if not SHOW_INTERFACE:
        segs = np.empty((0, 2, 2))
    liq = np.array(frb["boxlib", "VF"]) > SPLIT_VF
    out = []
    for (fl, _), (fg, _) in FIELDS:
        data = dict(liquid=np.where(liq, np.array(frb["boxlib", fl]), np.nan),
                    gas=np.where(~liq, np.array(frb["boxlib", fg]), np.nan))
        out.append(dict(data=data, segs=segs))
    return out


def color_range(group, iq, phase):
    """Color range of one phase of quantity iq covering its shown pixels in the panels of group."""
    field = FIELDS[iq][PHASES.index(phase)][0]
    arrs = [p["data"][phase] for p in group if np.isfinite(p["data"][phase]).any()]
    if arrs:
        vmin = min(float(np.nanmin(a)) for a in arrs)
        vmax = max(float(np.nanmax(a)) for a in arrs)
    else:
        vmin, vmax = 0.0, 1.0
    vmin = VMIN_OVERRIDE.get(field, vmin)
    vmax = VMAX_OVERRIDE.get(field, vmax)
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

NT, NQ, NCOLS = len(TIMES), len(FIELDS), len(CASES)
NROWS = NT * NQ
# Row r shows time ROW_T[r] and quantity ROW_Q[r]
ROW_T = [r // NQ for r in range(NROWS)]
ROW_Q = [r % NQ for r in range(NROWS)]
# Frame (t, plotfile, PLIC segments) of each time and column; the segments set the view windows
picked = [[None] * NCOLS for _ in range(NT)]
for c, case in enumerate(CASE_KEYS):
    frames = gather_frames(case)
    times = np.array([f[0] for f in frames])
    tol = 0.5 * (np.median(np.diff(times)) if len(times) > 1 else np.inf)
    for it, target in enumerate(TIMES):
        j = int(np.argmin(np.abs(times - target)))
        if abs(times[j] - target) <= tol:
            picked[it][c] = (frames[j][0], frames[j][1], extract_plic_segments(frames[j][2]))
    print(f"{case}: last t = {times[-1]:.3f}; shown " + " ".join(
        f"{T:g}:{f[0]:.3f}" if f else f"{T:g}:--" for T, f in zip(TIMES, (picked[it][c] for it in range(NT)))))
if not any(f for row in picked for f in row):
    raise SystemExit("No case reaches any of TIMES")

ds0 = yt.load(str(next(f for row in picked for f in row if f)[1]))
DOM_LO = ds0.domain_left_edge.to_value("code_length")[:2]
DOM_HI = ds0.domain_right_edge.to_value("code_length")[:2]
if FIT_TARGET == "field":
    picked = [[(*f, field_activity(f[1])) if f else None for f in row] for row in picked]
if FIT_MODE == "all":
    WINDOWS = [fit_window([f for row in picked for f in row if f])] * NT
else:
    WINDOWS = [fit_window([f for f in row if f]) for row in picked]
WINDOWS = [(XLIM or xl, YLIM or yl) for xl, yl in WINDOWS]
# Windows on the faces of the coarsest finest-level grid among the cases: each pixel is one finest cell
DX_SNAP = np.max([finest_dx(yt.load(str(f[1]))) for row in picked for f in row if f], axis=0)
WINDOWS = [(snap_window(xl, 0), snap_window(yl, 1)) for xl, yl in WINDOWS]
for T, (xl, yl) in zip(TIMES, WINDOWS):
    print(f"t = {T:g}: x {xl[0]:.3f} .. {xl[1]:.3f}, y {yl[0]:.3f} .. {yl[1]:.3f}")

# panels[r][c]: row r = (time, quantity), column c = model
panels = [[None] * NCOLS for _ in range(NROWS)]
for it in range(NT):
    for c, f in enumerate(picked[it]):
        if f:
            for iq, p in enumerate(load_panels(f[1], f[2], *WINDOWS[it])):
                panels[it * NQ + iq][c] = p
# RANGES[r][phase]: color range of the colorbar of row r, phase
if RANGE_MODE == "quantity":
    q_ranges = [{ph: color_range([p for r in range(NROWS) if ROW_Q[r] == iq for p in panels[r] if p is not None], iq, ph)
                 for ph in PHASES} for iq in range(NQ)]
    RANGES = [q_ranges[ROW_Q[r]] for r in range(NROWS)]
else:
    RANGES = [{ph: color_range([p for p in panels[r] if p is not None], ROW_Q[r], ph) for ph in PHASES} for r in range(NROWS)]
for r in range(NROWS):
    for k, ph in enumerate(PHASES):
        print(f"t = {TIMES[ROW_T[r]]:g} {FIELDS[ROW_Q[r]][k][0]}: {RANGES[r][ph][0]:.4e} .. {RANGES[r][ph][1]:.4e}")

# ---------------------------------------------------------------------------- figure

# Fixed panel width; each time's row height follows its window aspect ratio
PANEL_H_IN = [PANEL_W_IN * (WINDOWS[ROW_T[r]][1][1] - WINDOWS[ROW_T[r]][1][0]) / (WINDOWS[ROW_T[r]][0][1] - WINDOWS[ROW_T[r]][0][0])
              for r in range(NROWS)]
# Gap under row r: larger between times when each time has its own x tick numbers
time_gap = ROW_GAP_TICKS_IN if FIT_MODE == "time" else ROW_GAP_IN
GAP_BELOW_IN = [time_gap if ROW_Q[r] == NQ - 1 else ROW_GAP_IN for r in range(NROWS - 1)] + [0.0]
GRID_W_IN = NCOLS * PANEL_W_IN + (NCOLS - 1) * COL_GAP_IN
GRID_H_IN = sum(PANEL_H_IN) + sum(GAP_BELOW_IN)
CBAR_PITCH_IN = CBAR_V_W_IN + CBAR_V_RIGHT_IN
right_in = CBAR_V_GAP_IN + len(PHASES) * CBAR_PITCH_IN
bottom_in = X_AXIS_IN
fig_w = LEFT_IN + GRID_W_IN + right_in
fig_h = bottom_in + GRID_H_IN + TOP_IN
fig = plt.figure(figsize=(fig_w, fig_h))


def add_axes_in(x_in, y_in, w_in, h_in):
    return fig.add_axes([x_in / fig_w, y_in / fig_h, w_in / fig_w, h_in / fig_h])


ROW_Y_IN = [bottom_in + sum(PANEL_H_IN[r + 1:]) + sum(GAP_BELOW_IN[r:]) for r in range(NROWS)]

images = [dict.fromkeys(PHASES) for _ in range(NROWS)]
for r in range(NROWS):
    xlim, ylim = WINDOWS[ROW_T[r]]
    extent = [xlim[0], xlim[1], ylim[0], ylim[1]]
    x_ticks = axis_ticks(xlim, PANEL_W_IN, 0.45)
    y_ticks = axis_ticks(ylim, PANEL_H_IN[r], 0.3)
    # x tick numbers under the last row of each time (FIT_MODE "time") or of the grid only
    x_numbers = r == NROWS - 1 or (FIT_MODE == "time" and ROW_Q[r] == NQ - 1)
    for c in range(NCOLS):
        x_in = LEFT_IN + c * (PANEL_W_IN + COL_GAP_IN)
        ax = add_axes_in(x_in, ROW_Y_IN[r], PANEL_W_IN, PANEL_H_IN[r])
        p = panels[r][c]
        if p is None:
            ax.set_facecolor("0.85")
            ax.text(0.5, 0.5, r"not reached", transform=ax.transAxes, ha="center", va="center", fontsize=TITLE_FONTSIZE)
        else:
            # NaN pixels of each phase image are transparent, so the two images tile the panel
            for ph in PHASES:
                vmin, vmax = RANGES[r][ph]
                images[r][ph] = ax.imshow(p["data"][ph], origin="lower", extent=extent, cmap=CMAPS[ph], vmin=vmin, vmax=vmax,
                                          interpolation="none")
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
        if not x_numbers:
            ax.tick_params(labelbottom=False)
        if c > 0:
            ax.tick_params(labelleft=False)

# Time labels centred on each time's rows, one x label under the grid, one y label on its left side
for it in range(NT):
    r0, r1 = it * NQ, it * NQ + NQ - 1
    y_mid = 0.5 * (ROW_Y_IN[r1] + ROW_Y_IN[r0] + PANEL_H_IN[r0])
    fig.text((LEFT_IN - TIME_LABEL_IN) / fig_w, y_mid / fig_h, time_text(TIMES[it]),
             rotation=90, ha="center", va="center", fontsize=TIME_FONTSIZE)
fig.text((LEFT_IN + 0.5 * GRID_W_IN) / fig_w, (bottom_in - X_LABEL_IN) / fig_h, r"$x$",
         ha="center", va="top", fontsize=LABEL_FONTSIZE)
fig.text((LEFT_IN - Y_LABEL_IN) / fig_w, (bottom_in + 0.5 * GRID_H_IN) / fig_h, r"$y$",
         ha="right", va="center", fontsize=LABEL_FONTSIZE)

# Two vertical colorbars right of each row: q_l then q_g
for r in range(NROWS):
    for k, ph in enumerate(PHASES):
        vmin, vmax = RANGES[r][ph]
        cax = add_axes_in(LEFT_IN + GRID_W_IN + CBAR_V_GAP_IN + k * CBAR_PITCH_IN, ROW_Y_IN[r], CBAR_V_W_IN, PANEL_H_IN[r])
        mappable = images[r][ph] or plt.cm.ScalarMappable(norm=plt.Normalize(vmin, vmax), cmap=CMAPS[ph])
        cbar = fig.colorbar(mappable, cax=cax, orientation="vertical")
        style_cbar(cbar, vmin, vmax, FIELDS[ROW_Q[r]][k][1], PANEL_H_IN[r])

fig.savefig(OUTPUT)
plt.close(fig)
print(f"Saved {OUTPUT}")
