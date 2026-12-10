"""
One figure per phasic quantity q in QUANTITIES: one row per case in CASES, one column per time in TIMES; each panel shows
q_l on the liquid side (VF > SPLIT_VF) and q_g on the gas side, each with its own colormap. One pair of horizontal colorbars
(q_l, q_g) under each time column (RANGE_MODE "time") or one under the grid ("all"). Outputs: OUTPUTS[q].
Frames, window fit and PLIC overlay follow compare_models_lg.py and plot_Yv.py.
"""
import re
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, MaxNLocator, NullFormatter, ScalarFormatter
import pyvista as pv
import yt

yt.set_log_level("error")

# ============================================================================
# USER CONFIGURATION -- edit these and just run `python3 plot_TRHO.py`
# ============================================================================

# Rows: (model, row label) -> amrviz/impact_<model>_cpd<CPD>, or (model, cpd, label) to set the resolution per row
CPD = 100
CASES = [
    ("M",          r"$\tau_T = \infty$"),
    ("MTtauT10",   r"$\tau_T = 10.0$"),
    ("MTtauT1",    r"$\tau_T = 1.00$"),
    ("MTtauT0.3",  r"$\tau_T = 0.30$"),
    ("MTtauT0.1",  r"$\tau_T = 0.10$"),
    ("MTtauT0.01", r"$\tau_T = 0.01$"),
    ("MT",         r"$\tau_T = 0.00$"),
]

# Columns: simulation times. A case without a frame within half an output interval shows "not reached".
TIMES = [1.0, 3.5, 6.0, 8.5]

# Phasic quantities q, one figure each (q_l inside the liquid, q_g outside). Any of:
#   "RHO"  density      RHOL, RHOG
#   "T"    temperature  TL,   TG
#   "P"    pressure     PL,   PG
QUANTITIES = ["T", "RHO"]

OUTPUTS = {"T": "T_RT.pdf", "RHO": "RHO_RT.pdf", "P": "P_RT.pdf"}

# Plotfile fields shown on a log color scale (ranges over many decades, e.g. the gas density)
LOG_FIELDS = {"RHOG"}

# Pixels with VF > SPLIT_VF show q_l, the others q_g
SPLIT_VF = 0.5

SHOW_INTERFACE = True
INTERFACE_COLOR = "#00d5ff"   # cyan: a hue in neither colormap, visible under deuteranopia
INTERFACE_LINEWIDTH = 0.2

# View window (clipped to the domain), one per time (FIT_MODE "time") or one for all ("all"):
#   FIT_TARGET "interface"  box around the PLIC interface
#              "vapor"      box around the interface and the gas with Yv > FIT_YV
#              "field"      box around the interface and wherever q_l or q_g has structure (gas waves)
#              "domain"     whole domain
#   FIT_CASES  models whose frames set the windows (same form as CASES, labels unused); None -> CASES.
#              M/MT runs carry no vapor, so "vapor" takes the MTC runs: the windows then match plot_Yv.py
FIT_TARGET = "vapor"
FIT_CASES = [("MTCtauC10", ""), ("MTCtauC1", ""), ("MTCtauC0.3", ""), ("MTCtauC0.1", ""), ("MTC", "")]
FIT_YV = 1.0e-6
FIT_MODE = "time"
FIT_TRIM = 0.02       # fraction of the interface length / structure area left outside the box on each side
FIT_PAD = 0.1         # margin around the box, fraction of its larger side
FIT_ACTIVITY = 0.05   # "field": |grad| above this fraction of the phase's FIT_NORM_PERCENTILE counts as structure
FIT_NORM_PERCENTILE = 99.9
FIT_COARSEN = 4       # "vapor"/"field": searched on a full-domain grid this many times coarser than the finest
FIT_PLANAR = 0.5      # "field": columns with structure over this fraction of the height (planar waves) set x limits only
XLIM = None           # manual limits override the fitted ones, e.g. XLIM = (0, 4)
YLIM = None

# Colorbar ranges:
#   "time"  min/max over each time's panels (all cases): one pair of colorbars (q_l above q_g) under each time column
#   "all"   min/max over all panels: one centred pair of colorbars under the grid
RANGE_MODE = "time"

# Range overrides keyed by plotfile field (applied to every colorbar of that field); fields not listed -> min/max as set by
# RANGE_MODE, e.g. VMAX_OVERRIDE = {"TG": 900.0}
VMIN_OVERRIDE = {}
VMAX_OVERRIDE = {}

# One colormap per phase; they should not share colors so the two sides of the interface cannot be confused.
# A name, or (name, lo, hi) to use only that part of it: gray kept off black/white, inferno kept off black
CMAP_LIQUID = ("gray", 0.15, 0.9)
CMAP_GAS = ("inferno", 0.1, 1.0)

# --- layout [in] and fonts [pt] ---
# One panel height for all rows; each time column is as wide as its window's aspect ratio gives, the columns filling FIG_W_IN
FIG_W_IN = 9.0
COL_GAP_IN = 0.50          # room for each column's y tick numbers
ROW_GAP_IN = 0.08
LEFT_IN = 0.75             # room for the y label and the first column's y ticks
RIGHT_IN = 1.10            # room for the case labels
TOP_IN = 0.35              # column titles
X_AXIS_IN = 0.55           # x tick numbers and label under the last row
X_LABEL_IN = 0.22          # bottom of the grid to the top of the x label
Y_LABEL_IN = 0.45          # left of the grid to the right end of the y label
CASE_LABEL_IN = 0.10       # right of the grid to the case labels
CBAR_LENGTH_FRAC = 1.0 / 3.0   # "all": each colorbar's length as a fraction of the grid width; the pair is centred under it
CBAR_PAIR_GAP_IN = 0.50    # "all": between the q_l and q_g colorbars of the pair
CBAR_COL_FRAC = 0.9        # "time": each colorbar's length as a fraction of its column's width, centred under it
CBAR_H_IN = 0.13           # horizontal colorbar thickness
CBAR_BOTTOM_IN = 0.55      # colorbar numbers and label under each bar
CBAR_TICK_SPACING_IN = 0.45

TICK_FONTSIZE = 13.0
LABEL_FONTSIZE = 15.5
TITLE_FONTSIZE = 14.0
TIME_FONTSIZE = 14.0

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
if FIT_TARGET not in ("interface", "vapor", "field", "domain"):
    raise ValueError(f"Unknown FIT_TARGET {FIT_TARGET!r}; choose 'interface', 'vapor', 'field' or 'domain'")
if FIT_MODE not in ("time", "all"):
    raise ValueError(f"Unknown FIT_MODE {FIT_MODE!r}; choose 'time' or 'all'")
if RANGE_MODE not in ("time", "all"):
    raise ValueError(f"Unknown RANGE_MODE {RANGE_MODE!r}; choose 'time' or 'all'")
PHASES = ("liquid", "gas")


def make_cmap(spec):
    """Colormap from a name or (name, lo, hi): the lo..hi part of the named map."""
    if isinstance(spec, str):
        return plt.get_cmap(spec)
    name, lo, hi = spec
    return ListedColormap(plt.get_cmap(name)(np.linspace(lo, hi, 256)), name=f"{name}_{lo:g}_{hi:g}")


CMAPS = {"liquid": make_cmap(CMAP_LIQUID), "gas": make_cmap(CMAP_GAS)}
# FIELDS[iq][k]: (plotfile field, colorbar label) of quantity iq, phase k in PHASES
FIELDS = [PHASIC[q] for q in QUANTITIES]


def case_keys(cases):
    return [f"{c[0]}_cpd{c[1] if len(c) == 3 else CPD}" for c in cases]


CASE_KEYS = case_keys(CASES)
CASE_TITLES = [c[-1] for c in CASES]
FIT_KEYS = case_keys(FIT_CASES) if FIT_CASES is not None else CASE_KEYS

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


def pick_frames(keys):
    """picked[it][c]: (t, plotfile, PLIC segments) of case keys[c] nearest to TIMES[it], None if not within half an output interval."""
    picked = [[None] * len(keys) for _ in range(len(TIMES))]
    for c, case in enumerate(keys):
        frames = gather_frames(case)
        times = np.array([f[0] for f in frames])
        tol = 0.5 * (np.median(np.diff(times)) if len(times) > 1 else np.inf)
        for it, target in enumerate(TIMES):
            j = int(np.argmin(np.abs(times - target)))
            if abs(times[j] - target) <= tol:
                picked[it][c] = (frames[j][0], frames[j][1], extract_plic_segments(frames[j][2]))
        print(f"{case}: last t = {times[-1]:.3f}; shown " + " ".join(
            f"{T:g}:{f[0]:.3f}" if f else f"{T:g}:--" for T, f in zip(TIMES, (picked[it][c] for it in range(len(TIMES))))))
    return picked


def masked_field(frb, field, phase):
    """Phasic field on an FRB, NaN where its phase is absent."""
    vf = np.array(frb["boxlib", "VF"])
    keep = (vf < 1.0 - VF_EPS) if phase == "gas" else (vf > VF_EPS)
    return np.where(keep, np.array(frb["boxlib", field]), np.nan)


def coarse_frb(plt_path: Path):
    """Full-domain FRB FIT_COARSEN times coarser than the finest level, with its pixel centres."""
    ds = yt.load(str(plt_path))
    n = np.array(ds.domain_dimensions[:2]) * 2**ds.index.max_level // FIT_COARSEN
    span = DOM_HI - DOM_LO
    center = [*(0.5 * (DOM_LO + DOM_HI)), 0.0]
    frb = ds.slice("z", 0.0).to_frb((span[0], "code_length"), (int(n[0]), int(n[1])), center=center, height=(span[1], "code_length"))
    xc = DOM_LO[0] + (np.arange(n[0]) + 0.5) * span[0] / n[0]
    yc = DOM_LO[1] + (np.arange(n[1]) + 0.5) * span[1] / n[1]
    return frb, xc, yc, span / n


def vapor_points(plt_path: Path):
    """Centres of the gas pixels with Yv > FIT_YV on a coarse full-domain grid."""
    frb, xc, yc, _ = coarse_frb(plt_path)
    vapor = (np.array(frb["boxlib", "Yv"]) > FIT_YV) & (np.array(frb["boxlib", "VF"]) < 1.0 - VF_EPS)
    iy, ix = np.nonzero(vapor)
    return np.column_stack([xc[ix], yc[iy]])


def field_activity(plt_path: Path):
    """|grad| of every q_l and q_g on a coarse full-domain grid, zero near the interface (its jump would dominate)."""
    frb, xc, yc, d = coarse_frb(plt_path)
    vf = np.array(frb["boxlib", "VF"])
    gas = vf < VF_MASK_THRESHOLD
    liq = vf > 1.0 - VF_MASK_THRESHOLD
    near = binary_dilation((~gas & ~liq) | (binary_dilation(gas) & binary_dilation(liq)), iterations=2)
    out = []
    for row in FIELDS:
        for (field, _), phase in zip(row, PHASES):
            gy, gx = np.gradient(np.where(near, np.nan, masked_field(frb, field, phase)), d[1], d[0])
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
    """View window of the frames: interface (and vapor or q_l, q_g structure) box plus FIT_PAD, clipped to the domain."""
    if FIT_TARGET == "domain":
        return (float(DOM_LO[0]), float(DOM_HI[0])), (float(DOM_LO[1]), float(DOM_HI[1]))
    boxes = []
    segs = [f[2] for f in frames if len(f[2])]
    if segs:
        # Length-weighted segment midpoints: isolated small fragments do not stretch the window
        segs = np.concatenate(segs)
        w = np.maximum(np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1), np.finfo(float).tiny)
        boxes.append(trimmed_box(segs.mean(axis=1), w))
    if FIT_TARGET == "vapor":
        pts = np.concatenate([f[3] for f in frames])
        if len(pts):
            boxes.append(trimmed_box(pts, np.ones(len(pts))))
        else:
            print("warning: no gas with Yv > FIT_YV in the FIT_CASES frames; window from the interface only")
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
    """Per quantity: q_l where VF > SPLIT_VF and q_g elsewhere over the window at finest-level resolution, plus the PLIC segments."""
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


def color_range(arrs, field):
    """Color range of one phasic field over the arrays shown with it."""
    arrs = [a for a in arrs if np.isfinite(a).any()]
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
    """Ticks, tick numbers and label of a horizontal colorbar spanning vmin..vmax (power of ten moved into the label)."""
    axis = cbar.ax.xaxis
    label = base_label
    nbins = max(2, min(6, int(length_in / CBAR_TICK_SPACING_IN)))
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
    cbar.set_label(label, fontsize=LABEL_FONTSIZE, labelpad=2.0)


# ---------------------------------------------------------------------------- panels

NT, NQ, NC = len(TIMES), len(FIELDS), len(CASES)
picked = pick_frames(CASE_KEYS)
if not any(f for row in picked for f in row):
    raise SystemExit("No case reaches any of TIMES")
fit_picked = pick_frames(FIT_KEYS) if FIT_KEYS != CASE_KEYS else picked

ds0 = yt.load(str(next(f for row in picked for f in row if f)[1]))
DOM_LO = ds0.domain_left_edge.to_value("code_length")[:2]
DOM_HI = ds0.domain_right_edge.to_value("code_length")[:2]
if FIT_TARGET == "vapor":
    fit_picked = [[(*f, vapor_points(f[1])) if f else None for f in row] for row in fit_picked]
elif FIT_TARGET == "field":
    fit_picked = [[(*f, field_activity(f[1])) if f else None for f in row] for row in fit_picked]
if FIT_MODE == "all":
    WINDOWS = [fit_window([f for row in fit_picked for f in row if f])] * NT
else:
    WINDOWS = [fit_window([f for f in row if f]) for row in fit_picked]
WINDOWS = [(XLIM or xl, YLIM or yl) for xl, yl in WINDOWS]
# Windows on the faces of the coarsest finest-level grid among the shown cases: each pixel is one finest cell
DX_SNAP = np.max([finest_dx(yt.load(str(f[1]))) for row in picked for f in row if f], axis=0)
WINDOWS = [(snap_window(xl, 0), snap_window(yl, 1)) for xl, yl in WINDOWS]
for T, (xl, yl) in zip(TIMES, WINDOWS):
    print(f"t = {T:g}: x {xl[0]:.3f} .. {xl[1]:.3f}, y {yl[0]:.3f} .. {yl[1]:.3f}")

# panels[it][c][iq]: time it, case c, quantity iq
panels = [[load_panels(f[1], f[2], *WINDOWS[it]) if f else None for f in picked[it]] for it in range(NT)]
# RANGES[iq][it][phase]: range of quantity iq, phase, at time it (the same for all times in RANGE_MODE "all")
RANGE_GROUPS = [[it] for it in range(NT)] if RANGE_MODE == "time" else [list(range(NT))]
RANGES = [[None] * NT for _ in range(NQ)]
for iq in range(NQ):
    for group in RANGE_GROUPS:
        rng = {ph: color_range([p[iq]["data"][ph] for it in group for p in panels[it] if p is not None], FIELDS[iq][k][0])
               for k, ph in enumerate(PHASES)}
        for it in group:
            RANGES[iq][it] = rng
        for k, ph in enumerate(PHASES):
            print(f"{FIELDS[iq][k][0]} t = " + ",".join(f"{TIMES[it]:g}" for it in group) + f": {rng[ph][0]:.4e} .. {rng[ph][1]:.4e}")

# ---------------------------------------------------------------------------- figures

# One panel height for all rows; column widths follow the window aspect ratios and fill FIG_W_IN
GRID_W_IN = FIG_W_IN - LEFT_IN - RIGHT_IN
ASPECT = [(xl[1] - xl[0]) / (yl[1] - yl[0]) for xl, yl in WINDOWS]
PANEL_H_IN = (GRID_W_IN - (NT - 1) * COL_GAP_IN) / sum(ASPECT)
PANEL_W_IN = [a * PANEL_H_IN for a in ASPECT]
GRID_H_IN = NC * PANEL_H_IN + (NC - 1) * ROW_GAP_IN
# Colorbar lines under the grid: one pair side by side ("all") or q_l above q_g under each column ("time")
CBAR_LINES = len(PHASES) if RANGE_MODE == "time" else 1
BOTTOM_IN = X_AXIS_IN + CBAR_LINES * (CBAR_H_IN + CBAR_BOTTOM_IN)
FIG_H_IN = BOTTOM_IN + GRID_H_IN + TOP_IN
COL_X_IN = [LEFT_IN + sum(PANEL_W_IN[:t]) + t * COL_GAP_IN for t in range(NT)]
ROW_Y_IN = [BOTTOM_IN + (NC - 1 - c) * (PANEL_H_IN + ROW_GAP_IN) for c in range(NC)]
print(f"figures {FIG_W_IN:.2f} x {FIG_H_IN:.2f} in, panel height {PANEL_H_IN:.2f} in, widths " + " ".join(f"{w:.2f}" for w in PANEL_W_IN))


def field_norm(field, vmin, vmax):
    return LogNorm(vmin=vmin, vmax=vmax) if field in LOG_FIELDS else plt.Normalize(vmin, vmax)


def style_log_cbar(cbar, vmin, vmax, base_label, length_in):
    """Log colorbar: numbers at the powers of ten, or at round values when the range spans less than one decade."""
    if np.log10(vmax / vmin) < 1.0:
        nbins = max(2, min(6, int(length_in / CBAR_TICK_SPACING_IN)))
        ticks = [t for t in MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10]).tick_values(vmin, vmax) if vmin <= t <= vmax]
        cbar.ax.xaxis.set_major_locator(FixedLocator(ticks))
        cbar.ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))
    else:
        cbar.ax.xaxis.set_major_locator(LogLocator(base=10.0))
        cbar.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: rf"$10^{{{int(round(np.log10(v)))}}}$"))
    cbar.ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10)))
    cbar.ax.xaxis.set_minor_formatter(NullFormatter())
    cbar.ax.tick_params(pad=2.5)
    cbar.set_label(base_label, fontsize=LABEL_FONTSIZE, labelpad=2.0)


def make_figure(iq):
    """Figure of quantity iq: rows cases, columns times, colorbars (q_l, q_g) under each column or one pair under the grid."""
    fig = plt.figure(figsize=(FIG_W_IN, FIG_H_IN))

    def add_axes_in(x_in, y_in, w_in, h_in):
        return fig.add_axes([x_in / FIG_W_IN, y_in / FIG_H_IN, w_in / FIG_W_IN, h_in / FIG_H_IN])

    images = [dict.fromkeys(PHASES) for _ in range(NT)]
    for it in range(NT):
        xlim, ylim = WINDOWS[it]
        extent = [xlim[0], xlim[1], ylim[0], ylim[1]]
        x_ticks = axis_ticks(xlim, PANEL_W_IN[it], 0.45)
        y_ticks = axis_ticks(ylim, PANEL_H_IN, 0.3)
        for c in range(NC):
            ax = add_axes_in(COL_X_IN[it], ROW_Y_IN[c], PANEL_W_IN[it], PANEL_H_IN)
            p = panels[it][c]
            if p is None:
                ax.set_facecolor("0.85")
                ax.text(0.5, 0.5, r"not reached", transform=ax.transAxes, ha="center", va="center", fontsize=TITLE_FONTSIZE)
            else:
                # NaN pixels of each phase image are transparent, so the two images tile the panel
                for ph in PHASES:
                    vmin, vmax = RANGES[iq][it][ph]
                    images[it][ph] = ax.imshow(p[iq]["data"][ph], origin="lower", extent=extent, cmap=CMAPS[ph],
                                               norm=field_norm(FIELDS[iq][PHASES.index(ph)][0], vmin, vmax), interpolation="none")
                ax.add_collection(LineCollection(p[iq]["segs"], colors=INTERFACE_COLOR, linewidths=INTERFACE_LINEWIDTH))
            ax.set_xlim(*xlim)
            ax.set_ylim(*ylim)
            ax.set_aspect("equal")
            ax.set_xticks(x_ticks)
            ax.set_yticks(y_ticks)
            ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))
            ax.yaxis.set_major_formatter(FuncFormatter(tick_formatter))
            ax.tick_params(top=True, right=True)
            if c == 0:
                ax.set_title(time_text(TIMES[it]), fontsize=TIME_FONTSIZE, pad=4.0)
            if c < NC - 1:
                ax.tick_params(labelbottom=False)
            if it == NT - 1:
                ax.text(1.0 + CASE_LABEL_IN / PANEL_W_IN[it], 0.5, CASE_TITLES[c], transform=ax.transAxes,
                        ha="left", va="center", multialignment="center", fontsize=TITLE_FONTSIZE)

    # One x label centred under the grid, one y label centred on its left side
    fig.text((LEFT_IN + 0.5 * GRID_W_IN) / FIG_W_IN, (BOTTOM_IN - X_LABEL_IN) / FIG_H_IN, r"$x$",
             ha="center", va="top", fontsize=LABEL_FONTSIZE)
    fig.text((LEFT_IN - Y_LABEL_IN) / FIG_W_IN, (BOTTOM_IN + 0.5 * GRID_H_IN) / FIG_H_IN, r"$y$",
             ha="right", va="center", fontsize=LABEL_FONTSIZE)

    # Colorbars (x, y, length, time of the range) of each phase: under each column, q_l above q_g, or one centred pair under the grid
    top_y_in = BOTTOM_IN - X_AXIS_IN - CBAR_H_IN
    if RANGE_MODE == "time":
        bars = [(COL_X_IN[it] + 0.5 * (1.0 - CBAR_COL_FRAC) * PANEL_W_IN[it], top_y_in - k * (CBAR_H_IN + CBAR_BOTTOM_IN),
                 CBAR_COL_FRAC * PANEL_W_IN[it], it, k) for it in range(NT) for k in range(len(PHASES))]
    else:
        cbar_w_in = CBAR_LENGTH_FRAC * GRID_W_IN
        pair_x_in = LEFT_IN + 0.5 * (GRID_W_IN - 2.0 * cbar_w_in - CBAR_PAIR_GAP_IN)
        bars = [(pair_x_in + k * (cbar_w_in + CBAR_PAIR_GAP_IN), top_y_in, cbar_w_in, 0, k) for k in range(len(PHASES))]
    for x_in, y_in, w_in, it, k in bars:
        ph = PHASES[k]
        vmin, vmax = RANGES[iq][it][ph]
        cax = add_axes_in(x_in, y_in, w_in, CBAR_H_IN)
        field = FIELDS[iq][k][0]
        mappable = images[it][ph] or plt.cm.ScalarMappable(norm=field_norm(field, vmin, vmax), cmap=CMAPS[ph])
        cbar = fig.colorbar(mappable, cax=cax, orientation="horizontal")
        if field in LOG_FIELDS:
            style_log_cbar(cbar, vmin, vmax, FIELDS[iq][k][1], w_in)
        else:
            style_cbar(cbar, vmin, vmax, FIELDS[iq][k][1], w_in)

    output = OUTPUTS[QUANTITIES[iq]]
    fig.savefig(output)
    plt.close(fig)
    print(f"Saved {output}")


for iq in range(NQ):
    make_figure(iq)
