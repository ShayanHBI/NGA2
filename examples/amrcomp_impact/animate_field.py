import re
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
import matplotlib
# Non-interactive backend: the macosx window resizes the figure, giving odd frame heights that libx264 rejects
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import FuncFormatter, MaxNLocator, ScalarFormatter
from matplotlib.animation import FuncAnimation
import pyvista as pv
import yt

# ============================================================================
# USER CONFIGURATION -- edit these and just run `python animate_field.py`
# ============================================================================

# case label -> reads amrviz/impact_<INPUT>: stage letters M, T, C, each followed by its rate
# if finite, e.g. "MTC" (all instantaneous), "MT1.34e-5" (finite T), "MTC9.4636e3" (finite C)
INPUT = "MTC"

# Row-by-row comparison: COMPARE = True stacks COMPARE_CASES top to bottom with a
# shared colorbar (INPUT is then ignored). Frames are paired at common simulation
# times, so a case still running limits the comparison to the times both have.
COMPARE = True
COMPARE_CASES = [
    ("M",         r"Inst M"),
    # ("MT",         r"Inst MT"),
    ("MTCtauC10",   r"MTC, $\tau_C = 10$"),
    ("MTC",         r"Inst MTC"),
]

# Field to animate. One of:
#   "VF"        volume fraction                   (whole domain, range fixed 0-1)
#   "Yv"        vapor mass fraction               (whole domain, range fixed 0-1)
#   "RHOG"      gas density                       (gas-only,    blank where liquid)
#   "RHOL"      liquid density                    (liquid-only, blank where gas)
#   "TG"        gas temperature                   (gas-only,    blank where liquid)
#   "TL"        liquid temperature                (liquid-only, blank where gas)
#   "PG"        gas pressure                      (gas-only,    blank where liquid)
#   "PL"        liquid pressure                   (liquid-only, blank where gas)
#   "RHO"       mixture density     VF*RHOL+(1-VF)*RHOG  (whole domain)
#   "P"         mixture pressure    VF*PL  +(1-VF)*PG    (whole domain)
#   "T"         mixture temperature VF*TL  +(1-VF)*TG    (whole domain)
#   "schlieren" numerical schlieren of mixture density (gas-phase wave structure only)
FIELD = "Yv"

SHOW_INTERFACE = True   # overlay the interface contour
INTERFACE_COLOR = "white"

# View preset: panel layout, view limits, time window and interface line width together.
#   layout   "column" stacks the compared cases top to bottom, "row" places them left to right
#   t_start  skip frames before this simulation time (animation mode only; ignored for a snapshot)
#   t_end    skip frames after this simulation time, None for no limit (animation mode only)
#   panel_width  optional panel width in inches (default: the single-column width of the base canvas)
# Case is non-dimensional -- plotted coordinates and time are used as-is.
VIEW = "full"
VIEW_PRESETS = {
    "approach": dict(layout="row", xlim=(0, 11), ylim=(-1.5, 1.5), t_start=0.0,  t_end=10.0, linewidth=0.75),
    "impact":   dict(layout="row", xlim=(0, 2),  ylim=(-2.5, 2.5), t_start=10.0, t_end=None, linewidth=0.2),
    "full":     dict(layout="column", xlim=(0, 11), ylim=(-2.5, 2.5), t_start=0.0,  t_end=11.1, linewidth=0.4, panel_width=4.5),
}

# Set to a simulation time to render a single PDF of the nearest available
# frame instead of the full animation. Set to None for the full animation.
SNAPSHOT_TIME = None   # e.g. 15.0

# Colorbar range. Leave as None to auto-compute: fixed 0-1 for VF/Yv/schlieren,
# or the global min/max over the unmasked region across all frames otherwise.
# Override manually if the auto range is not what you want, e.g. VMAX_OVERRIDE = 30.0
# With SEPARATE_CBARS an override is one value for all panels or a per-case list, e.g. [None, 0.01]
VMIN_OVERRIDE = [0.0,0.0,0.0] #None
VMAX_OVERRIDE = [0.0,0.006,0.7] #None

# Compare mode: give each case its own color range (auto over that case's frames, fixed ranges ignored) and colorbar
SEPARATE_CBARS = True

# Color range from each frame's own min/max inside the view (fixed ranges ignored); colorbar numbers change per frame
PER_FRAME_RANGE = False

# Fixed color range from the min/max inside the view of the frame nearest this time (overrides PER_FRAME_RANGE), None to disable
RANGE_TIME = 10.0

CMAP_OVERRIDE = None    # None -> "jet", except "gray" for schlieren

FPS = 12
ANIMATION_DPI = 200     # minimum; raised automatically so each panel gets at least one pixel per finest cell

# --- schlieren-only options (ignored unless FIELD == "schlieren") ---------
# phi = exp(-CONTRAST*[KL_REL*VF + (1-VF)] * |grad(rho)| / NORM), rho the
# mixture density. NORM is set per frame to a high percentile of |grad(rho)|
# over the gas region so contrast adapts to whatever density/length scales
# and shock strength are present (this case is non-dimensional, so a fixed
# dimensional reference would not scale correctly).
KL = 120.0
KG = 30.0
KL_REL = KL / KG
CONTRAST = 10.0
GRAD_NORM_PERCENTILE = 99.9
# The liquid/gas density jump at the interface is orders of magnitude larger
# than any gas-phase shock gradient and would dominate the normalization if
# included. Cells with any liquid presence are excluded from the percentile
# and masked to phi=1 (blank) in the final image.
VF_MASK_THRESHOLD = 1.0e-3
# yt's to_frb pixelizes AMR data by replicating each cell's value at the
# finest level present (nearest-neighbor upsampling, not interpolation).
# Differentiating that directly picks up spurious AMR patch-boundary jumps,
# so rho is blurred first (normalized convolution restricted to gas-phase
# values, so the liquid's much larger density never leaks into the kernel
# average near the interface).
# Maximum resolution: finest-level pixels unsmoothed, level-L pixels blurred by
# SMOOTH_CELLS of their own cell size (just enough to remove the staircase)
SMOOTH_CELLS = 0.5

# ============================================================================
# End of user configuration
# ============================================================================

CASES = COMPARE_CASES if COMPARE else [(INPUT, None)]
NPANELS = len(CASES)

if VIEW not in VIEW_PRESETS:
    raise ValueError(f"Unknown VIEW {VIEW!r}; choose one of {sorted(VIEW_PRESETS)}")
PRESET = VIEW_PRESETS[VIEW]
LAYOUT = PRESET["layout"]
VIEW_XLIM = PRESET["xlim"]
VIEW_YLIM = PRESET["ylim"]
START_TIME = PRESET["t_start"]
END_TIME = PRESET["t_end"]
INTERFACE_LINEWIDTH = PRESET["linewidth"]
if LAYOUT == "column":
    NROWS, NCOLS = NPANELS, 1
elif LAYOUT == "row":
    NROWS, NCOLS = 1, NPANELS
else:
    raise ValueError(f"Unknown layout {LAYOUT!r} in VIEW_PRESETS[{VIEW!r}]; choose 'column' or 'row'")

# VF~0/VF~1 cells carry placeholder thermo values (PL/TL/RHOL where VF~0,
# PG/TG/RHOG where VF~1); mask them to NaN so they render blank instead of
# polluting the color scale.
VF_EPS = 1.0e-6

# Frames of compared cases are paired by simulation time within this fraction of the
# output interval (outputs land on the first step past each multiple, so times can differ by ~dt).
TIME_MATCH_FRAC = 0.25

# Mixture fields: (liquid, gas) phasic fields weighted by VF and 1-VF
MIXTURE = {"RHO": ("RHOL", "RHOG"), "P": ("PL", "PG"), "T": ("TL", "TG")}

FIELD_INFO = {
    "VF":        dict(label=r"$\alpha$",    mask=None,    fixed_range=(0.0, 1.0)),
    "Yv":        dict(label=r"$Y_v$",       mask=None,    fixed_range=(0.0, 1.0)),
    "RHOG":      dict(label=r"$\rho_g$",    mask="gas",   fixed_range=None),
    "RHOL":      dict(label=r"$\rho_l$",    mask="liquid",fixed_range=None),
    "TG":        dict(label=r"$T_g$",       mask="gas",   fixed_range=None),
    "TL":        dict(label=r"$T_l$",       mask="liquid",fixed_range=None),
    "PG":        dict(label=r"$p_g$",       mask="gas",   fixed_range=None),
    "PL":        dict(label=r"$p_l$",       mask="liquid",fixed_range=None),
    "RHO":       dict(label=r"$\rho$",      mask=None,    fixed_range=None),
    "P":         dict(label=r"$p$",         mask=None,    fixed_range=None),
    "T":         dict(label=r"$T$",         mask=None,    fixed_range=None),
    "schlieren": dict(label=r"$\phi$",      mask=None,    fixed_range=(0.0, 1.0)),
}
if FIELD not in FIELD_INFO:
    raise ValueError(f"Unknown FIELD {FIELD!r}; choose one of {sorted(FIELD_INFO)}")
INFO = FIELD_INFO[FIELD]

CMAP = CMAP_OVERRIDE or ("gray" if FIELD == "schlieren" else "jet")
OUTPUT_TAG = "compare_" + "_".join(c for c, _ in CASES) if COMPARE else INPUT
OUTPUT = f"{FIELD}_plic_{OUTPUT_TAG}_{VIEW}.mp4"

# Paper-style figure geometry (inches). Canvas sized to ~9.5 x 7.0 cm --
# smaller physical size, so fonts/lines are scaled up to stay legible and
# margins are generous enough that the rotated y-label always fits.
CM_TO_IN         = 1.0 / 2.54
FIG_WIDTH_IN     = 9.5 * CM_TO_IN
LEFT_MARGIN_IN   = 0.78
RIGHT_MARGIN_IN  = 0.75
BOTTOM_MARGIN_IN = 0.62
TOP_MARGIN_IN    = 0.62 if COMPARE else 0.40   # compare: room for the time label above the row labels
ROW_GAP_IN       = 0.30
COL_GAP_IN       = 0.25   # row layout: room for the neighbouring panels' edge x tick numbers
MIN_TICK_SPACING_IN = 0.3 # closer tick numbers overlap on short panel sides
CBAR_GAP_IN      = 0.13
CBAR_WIDTH_IN    = 0.17
TICK_PAD_PT      = 7.0

AXES_LABEL_FONTSIZE = 16.0
NUMBER_FONTSIZE     = 13.0
CBAR_LABEL_FONTSIZE = 14.0
TITLE_FONTSIZE      = 15.0
ROW_TITLE_FONTSIZE  = 11.0
TIME_FONTSIZE       = 13.0

plt.rcParams.update({
    "text.usetex":         True,
    "font.family":         "serif",
    "font.size":           14.0,
    "axes.labelsize":      AXES_LABEL_FONTSIZE,
    "xtick.labelsize":     NUMBER_FONTSIZE,
    "ytick.labelsize":     NUMBER_FONTSIZE,
    "axes.linewidth":      1.5,
    "xtick.major.width":   1.35,
    "ytick.major.width":   1.35,
    "xtick.minor.width":   1.0,
    "ytick.minor.width":   1.0,
    "xtick.major.size":    5.0,
    "ytick.major.size":    5.0,
    "xtick.minor.size":    3.0,
    "ytick.minor.size":    3.0,
    "xtick.direction":     "in",
    "ytick.direction":     "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})


def tick_formatter(value, _):
    if abs(value - round(value)) < 1.0e-8:
        return rf"${int(round(value))}$"
    return rf"${value:.2f}$"


def cbar_tick_formatter(value, _):
    if abs(value - round(value)) < 1.0e-8:
        return rf"${int(round(value))}$"
    return rf"${value:.2f}$"


def time_text(t):
    return rf"$t = {f'{t:.2f}'.rstrip('0').rstrip('.')}$"


def add_axes_in_inches(fig, left, bottom, width, height):
    fig_w, fig_h = fig.get_size_inches()
    return fig.add_axes([left / fig_w, bottom / fig_h, width / fig_w, height / fig_h])


def frame_number(path: Path):
    return int(re.search(r"(\d+)(?:\.vtp)?$", path.name).group(1))


def header_time(plt_path: Path):
    """Simulation time from the plotfile Header (avoids a yt.load per frame)."""
    lines = (plt_path / "Header").read_text().split("\n")
    nvars = int(lines[1])
    return float(lines[2 + nvars + 1])


def extract_plic_segments(vtp_path: Path):
    """Reduce the extruded PLIC quads (2D interface segments extruded in z)
    back down to 2D line segments in the x-y plane."""
    mesh = pv.read(str(vtp_path))
    if mesh.n_cells == 0:
        return np.empty((0, 2, 2))

    pts = mesh.points
    faces = mesh.faces
    segments = []
    idx = 0
    while idx < len(faces):
        n = faces[idx]
        cell_pt_idx = faces[idx + 1: idx + 1 + n]
        idx += 1 + n
        cell_pts = pts[cell_pt_idx]
        zmin = cell_pts[:, 2].min()
        bottom_xy = cell_pts[np.isclose(cell_pts[:, 2], zmin, atol=1.0e-9)][:, :2]
        if len(bottom_xy) >= 2:
            segments.append(bottom_xy[:2])
    segments = np.array(segments) if segments else np.empty((0, 2, 2))
    return segments


def gather_frames(case_input):
    """Sorted list of (t, plt_path, vtp_path) for a case."""
    amrviz_dir = Path("amrviz") / f"impact_{case_input}"
    plt_files = sorted(amrviz_dir.glob("plt.nga2.cell.*"), key=frame_number)
    vtp_files = {frame_number(p): p for p in amrviz_dir.glob("plic_*.vtp")}
    frames = [(header_time(p), p, vtp_files[frame_number(p)]) for p in plt_files if frame_number(p) in vtp_files]
    if not frames:
        raise SystemExit(f"No frames found in {amrviz_dir}")
    frames.sort(key=lambda f: f[0])
    return frames


def get_field(src, field):
    """Field from a yt data container or FRB; mixture fields are VF-weighted phasic values."""
    if field in MIXTURE:
        vf = np.array(src["boxlib", "VF"])
        liq = np.array(src["boxlib", MIXTURE[field][0]])
        gas = np.array(src["boxlib", MIXTURE[field][1]])
        # The placeholder value of an absent phase gets zero weight
        return np.where(vf > VF_EPS, vf * liq, 0.0) + np.where(vf < 1.0 - VF_EPS, (1.0 - vf) * gas, 0.0)
    return np.array(src["boxlib", field])


def field_range(steps, field, mask_side):
    """Global min/max of `field` over the masked (physically meaningful)
    region across the whole series and all compared cases, so the colorbar
    stays fixed across frames instead of rescaling every timestep."""
    vmin, vmax = np.inf, -np.inf
    for row in steps:
        for _, plt_path, _ in row:
            ds = yt.load(str(plt_path))
            ad = ds.all_data()
            vf = np.array(ad["boxlib", "VF"])
            data = get_field(ad, field)
            if mask_side == "gas":
                mask = vf < 1.0 - VF_EPS
            elif mask_side == "liquid":
                mask = vf > VF_EPS
            else:
                mask = np.ones_like(vf, dtype=bool)
            # Only cells inside the plotted view set the range
            x = np.array(ad["index", "x"])
            y = np.array(ad["index", "y"])
            mask &= (x >= VIEW_XLIM[0]) & (x <= VIEW_XLIM[1]) & (y >= VIEW_YLIM[0]) & (y <= VIEW_YLIM[1])
            if not np.any(mask):
                continue
            vmin = min(vmin, float(data[mask].min()))
            vmax = max(vmax, float(data[mask].max()))
    return vmin, vmax


def view_pixels(data, extent):
    """Pixels of an image with the given extent whose centres lie inside the plotted view."""
    ny, nx = data.shape
    xc = extent[0] + (np.arange(nx) + 0.5) * (extent[1] - extent[0]) / nx
    yc = extent[2] + (np.arange(ny) + 0.5) * (extent[3] - extent[2]) / ny
    ix = (xc >= VIEW_XLIM[0]) & (xc <= VIEW_XLIM[1])
    iy = (yc >= VIEW_YLIM[0]) & (yc <= VIEW_YLIM[1])
    return data[np.ix_(iy, ix)]


def gas_smooth(rho, gas, sigma):
    """Gaussian blur restricted to gas pixels (normalized convolution), so the
    liquid's much larger density never leaks into the average."""
    if sigma <= 0.0:
        # Keep gas pixels as they are; liquid pixels take the nearby gas average so the gradient never sees the liquid
        return np.where(gas, rho, gas_smooth(rho, gas, 1.0))
    weighted = gaussian_filter(np.where(gas, rho, 0.0), sigma=sigma)
    weight = gaussian_filter(gas.astype(rho.dtype), sigma=sigma)
    return weighted / np.maximum(weight, np.finfo(rho.dtype).tiny)


def compute_schlieren(VF, RHOL, RHOG, dx, dy, level, max_level):
    rho = VF * RHOL + (1.0 - VF) * RHOG
    gas = VF < VF_MASK_THRESHOLD

    rho_smooth = np.empty_like(rho)
    for lev in np.unique(level):
        sigma = SMOOTH_CELLS * 2.0**(max_level - lev) if lev < max_level else 0.0
        sel = level == lev
        rho_smooth[sel] = gas_smooth(rho, gas, sigma)[sel]

    drho_dy, drho_dx = np.gradient(rho_smooth, dy, dx)
    grad_mag = np.sqrt(drho_dx**2 + drho_dy**2)

    reference = grad_mag[gas] if gas.any() else grad_mag
    norm = max(np.percentile(reference, GRAD_NORM_PERCENTILE), np.finfo(grad_mag.dtype).tiny)

    K = KL_REL * VF + (1.0 - VF)
    phi = np.exp(-CONTRAST * K * grad_mag / norm)
    return np.where(gas, phi, 1.0)


def load_frame(plt_path: Path, vtp_path: Path):
    ds = yt.load(str(plt_path))
    t = float(ds.current_time.to_value())

    if FIELD == "schlieren":
        # Cropped to VIEW_XLIM/VIEW_YLIM at native finest-level resolution so
        # the plotted array's extent matches the axes exactly -- matplotlib's
        # PDF backend then embeds it losslessly regardless of savefig dpi.
        max_level = ds.index.max_level
        domain_le = ds.domain_left_edge.to_value("code_length")
        dcell = (ds.domain_right_edge.to_value("code_length")[0] - domain_le[0]) / (
            int(ds.domain_dimensions[0]) * 2**max_level
        )
        x_span = VIEW_XLIM[1] - VIEW_XLIM[0]
        y_span = VIEW_YLIM[1] - VIEW_YLIM[0]
        res_x = int(round(x_span / dcell))
        res_y = int(round(y_span / dcell))
        center = [0.5 * (VIEW_XLIM[0] + VIEW_XLIM[1]), 0.5 * (VIEW_YLIM[0] + VIEW_YLIM[1]), 0.0]

        slc = ds.slice("z", 0.0)
        frb = slc.to_frb((x_span, "code_length"), (res_x, res_y), center=center, height=(y_span, "code_length"))
        VF = np.array(frb["boxlib", "VF"])
        RHOL = np.array(frb["boxlib", "RHOL"])
        RHOG = np.array(frb["boxlib", "RHOG"])
        level = np.array(frb["index", "grid_level"]).astype(int)
        data = compute_schlieren(VF, RHOL, RHOG, dcell, dcell, level=level, max_level=max_level)
        extent = [VIEW_XLIM[0], VIEW_XLIM[1], VIEW_YLIM[0], VIEW_YLIM[1]]
    else:
        max_level = ds.index.max_level
        res = int(ds.domain_dimensions[0]) * 2**max_level
        le = ds.domain_left_edge.to_value("code_length")
        re = ds.domain_right_edge.to_value("code_length")

        slc = ds.slice("z", 0.0)
        frb = slc.to_frb((re[0] - le[0], "code_length"), res, height=(re[1] - le[1], "code_length"))
        data = get_field(frb, FIELD)
        if INFO["mask"] is not None:
            vf = np.array(frb["boxlib", "VF"])
            keep = (vf < 1.0 - VF_EPS) if INFO["mask"] == "gas" else (vf > VF_EPS)
            data = np.where(keep, data, np.nan)
        extent = [le[0], re[0], le[1], re[1]]

    segments = extract_plic_segments(vtp_path) if SHOW_INTERFACE else np.empty((0, 2, 2))
    return t, data, segments, extent


# One step = one frame per case at a common simulation time (the first case drives the pairing)
case_frames = [gather_frames(case) for case, _ in CASES]
first_times = np.array([f[0] for f in case_frames[0]])
time_match_tol = TIME_MATCH_FRAC * (np.median(np.diff(first_times)) if len(first_times) > 1 else np.inf)
steps = []
for first in case_frames[0]:
    row = [first]
    for frames in case_frames[1:]:
        times = np.array([f[0] for f in frames])
        j = int(np.argmin(np.abs(times - first[0])))
        if abs(times[j] - first[0]) > time_match_tol:
            break
        row.append(frames[j])
    if len(row) == NPANELS:
        steps.append(row)
if not steps:
    raise SystemExit("No common frame times between " + ", ".join(c for c, _ in CASES))
if COMPARE:
    print(f"{len(steps)} common frames, t = {steps[0][0][0]:.2f} .. {steps[-1][0][0]:.2f}")
all_steps = steps

if SNAPSHOT_TIME is not None:
    # START_TIME only matters for trimming the animation loop, so it is skipped here.
    steps = [min(steps, key=lambda row: abs(row[0][0] - SNAPSHOT_TIME))]
else:
    steps = [row for row in steps if row[0][0] >= START_TIME and (END_TIME is None or row[0][0] <= END_TIME)]
    if not steps:
        raise SystemExit(f"No frames between t = {START_TIME} and {END_TIME}")

loaded0 = [load_frame(plt_path, vtp_path) for _, plt_path, vtp_path in steps[0]]
t0 = loaded0[0][0]

SEPARATE = COMPARE and SEPARATE_CBARS


def color_range(ks, loaded):
    """Color range shared by the panels ks; loaded holds the displayed frames."""
    pick = lambda v: v[ks[0]] if isinstance(v, (list, tuple)) else v
    vmin_o, vmax_o = pick(VMIN_OVERRIDE), pick(VMAX_OVERRIDE)
    if vmin_o is not None and vmax_o is not None:
        vmin, vmax = vmin_o, vmax_o
    elif INFO["fixed_range"] is not None and not SEPARATE and not PER_FRAME_RANGE and RANGE_TIME is None:
        return INFO["fixed_range"]
    elif SNAPSHOT_TIME is not None or PER_FRAME_RANGE or RANGE_TIME is not None:
        # Snapshot mode: range the colorbar off the displayed frames
        # (already masked by load_frame) rather than scanning the whole series.
        vmin = min(float(np.nanmin(view_pixels(loaded[k][1], loaded[k][3]))) for k in ks)
        vmax = max(float(np.nanmax(view_pixels(loaded[k][1], loaded[k][3]))) for k in ks)
    else:
        vmin, vmax = field_range([[row[k] for k in ks] for row in steps], FIELD, INFO["mask"])
    vmin, vmax = (vmin if vmin_o is None else vmin_o), (vmax if vmax_o is None else vmax_o)
    # A uniform field in view: widen the range so the colorbar stays valid
    if vmax <= vmin:
        vmax = vmin + (abs(vmin) if vmin != 0.0 else 1.0)
    return vmin, vmax


def frame_ranges(loaded):
    """One color range per panel: its own with SEPARATE_CBARS, else one shared by all panels."""
    if SEPARATE:
        return [color_range([k], loaded) for k in range(NPANELS)]
    return [color_range(list(range(NPANELS)), loaded)] * NPANELS


if RANGE_TIME is not None:
    range_row = min(all_steps, key=lambda row: abs(row[0][0] - RANGE_TIME))
    RANGES = frame_ranges([load_frame(plt_path, vtp_path) for _, plt_path, vtp_path in range_row])
    print(f"Color range from t = {range_row[0][0]:.2f}: " + ", ".join(f"[{lo:.4g}, {hi:.4g}]" for lo, hi in RANGES))
else:
    RANGES = frame_ranges(loaded0)

x_span = VIEW_XLIM[1] - VIEW_XLIM[0]
y_span = VIEW_YLIM[1] - VIEW_YLIM[0]
data_height_over_width = y_span / x_span

# Panel width is the single-column plot width of the base canvas; a row layout widens the figure instead of shrinking panels
PANEL_WIDTH_IN = PRESET.get("panel_width") or (FIG_WIDTH_IN - LEFT_MARGIN_IN - RIGHT_MARGIN_IN - CBAR_GAP_IN - CBAR_WIDTH_IN)
PANEL_HEIGHT_IN = PANEL_WIDTH_IN * data_height_over_width


def axis_ticks(lim, length_in):
    """At most 5 ticks inside lim, thinned to every other one until the numbers are MIN_TICK_SPACING_IN apart."""
    nbins = max(1, min(5, int(length_in / MIN_TICK_SPACING_IN)))
    ticks = [t for t in MaxNLocator(nbins=nbins, steps=[1, 2, 5, 10]).tick_values(*lim) if lim[0] <= t <= lim[1]]
    while len(ticks) > 2 and (ticks[1] - ticks[0]) / (lim[1] - lim[0]) * length_in < MIN_TICK_SPACING_IN:
        ticks = ticks[::2]
    return ticks


x_ticks = axis_ticks(VIEW_XLIM, PANEL_WIDTH_IN)
y_ticks = axis_ticks(VIEW_YLIM, PANEL_HEIGHT_IN)
# Row layout with separate colorbars: each panel's colorbar and its numbers/label sit between it and the next panel
COL_STEP_IN = PANEL_WIDTH_IN + (CBAR_GAP_IN + CBAR_WIDTH_IN + RIGHT_MARGIN_IN if SEPARATE else COL_GAP_IN)
PLOT_WIDTH_IN = (NCOLS - 1) * COL_STEP_IN + PANEL_WIDTH_IN
STACK_HEIGHT_IN = NROWS * PANEL_HEIGHT_IN + (NROWS - 1) * ROW_GAP_IN
FIG_WIDTH_IN = LEFT_MARGIN_IN + PLOT_WIDTH_IN + CBAR_GAP_IN + CBAR_WIDTH_IN + RIGHT_MARGIN_IN
FIG_HEIGHT_IN = BOTTOM_MARGIN_IN + STACK_HEIGHT_IN + TOP_MARGIN_IN
CONTENT_WIDTH_IN = PLOT_WIDTH_IN + CBAR_GAP_IN + CBAR_WIDTH_IN
LEFT_IN = 0.5 * (FIG_WIDTH_IN - CONTENT_WIDTH_IN)

fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
# Panel k sits at grid row/column: "column" fills rows top to bottom, "row" fills columns left to right
grid_pos = [(k, 0) if LAYOUT == "column" else (0, k) for k in range(NPANELS)]
panel_lb = [(LEFT_IN + c * COL_STEP_IN, BOTTOM_MARGIN_IN + (NROWS - 1 - r) * (PANEL_HEIGHT_IN + ROW_GAP_IN)) for r, c in grid_pos]
axes = [add_axes_in_inches(fig, left, bottom, PANEL_WIDTH_IN, PANEL_HEIGHT_IN) for left, bottom in panel_lb]
if SEPARATE:
    caxes = [add_axes_in_inches(fig, left + PANEL_WIDTH_IN + CBAR_GAP_IN, bottom, CBAR_WIDTH_IN, PANEL_HEIGHT_IN) for left, bottom in panel_lb]
else:
    caxes = [add_axes_in_inches(fig, LEFT_IN + PLOT_WIDTH_IN + CBAR_GAP_IN, BOTTOM_MARGIN_IN, CBAR_WIDTH_IN, STACK_HEIGHT_IN)]

images, lines = [], []
for (r, c), ax, (_, label), (_, data0, segs0, extent), (vmin, vmax) in zip(grid_pos, axes, CASES, loaded0, RANGES):
    im = ax.imshow(data0, origin="lower", extent=extent, cmap=CMAP, vmin=vmin, vmax=vmax, interpolation="none")
    lc = LineCollection(segs0, colors=INTERFACE_COLOR, linewidths=INTERFACE_LINEWIDTH)
    ax.add_collection(lc)
    images.append(im)
    lines.append(lc)

    ax.set_xlim(*VIEW_XLIM)
    ax.set_ylim(*VIEW_YLIM)
    ax.set_aspect("equal", adjustable="box")

    ax.set_xticks(x_ticks)
    ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))
    ax.set_yticks(y_ticks)
    ax.yaxis.set_major_formatter(FuncFormatter(tick_formatter))
    ax.tick_params(which="both", top=True, right=True, pad=TICK_PAD_PT)

    # Horizontal tick numbers and axis label on the bottom row only
    if r == NROWS - 1:
        # One x label for the whole bottom row, centred under the row (axes-fraction x of the row centre)
        if c == (NCOLS - 1) // 2:
            ax.set_xlabel(r"$x$", labelpad=5.0)
            ax.xaxis.label.set_x((0.5 * PLOT_WIDTH_IN - c * COL_STEP_IN) / PANEL_WIDTH_IN)
    else:
        ax.tick_params(axis="x", labelbottom=False)
    # Vertical tick numbers and axis label on the left column only
    if c == 0:
        ax.set_ylabel(r"$y$", labelpad=-5.0)
    else:
        ax.tick_params(axis="y", labelleft=False)
    if COMPARE:
        ax.set_title(label, fontsize=ROW_TITLE_FONTSIZE, pad=5.0)

if COMPARE:
    # Paired frames share the simulation time: one time label above all rows
    time_label = fig.text((LEFT_IN + 0.5 * PLOT_WIDTH_IN) / FIG_WIDTH_IN, 1.0 - 0.12 / FIG_HEIGHT_IN, time_text(t0),
                          ha="center", va="top", fontsize=TIME_FONTSIZE)
else:
    time_label = axes[0].set_title(time_text(t0), fontsize=TITLE_FONTSIZE, pad=6.0)

def style_cbar(cbar, vmin, vmax):
    """Ticks, tick numbers and label of a colorbar spanning vmin..vmax."""
    cbar_label = INFO["label"]
    if INFO["fixed_range"] is not None and (vmin, vmax) == tuple(INFO["fixed_range"]):
        cbar.set_ticks(np.linspace(vmin, vmax, 5))
        cbar.ax.yaxis.set_major_formatter(FuncFormatter(cbar_tick_formatter))
    else:
        # Round tick values; a common power of ten goes into the label instead of above the bar (where titles sit)
        cbar_ticks = MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10], min_n_ticks=4).tick_values(vmin, vmax)
        cbar_ticks = [t for t in cbar_ticks if vmin <= t <= vmax]
        cbar.set_ticks(cbar_ticks)
        cbar_formatter = ScalarFormatter(useMathText=True)
        cbar_formatter.set_powerlimits((-2, 3))
        cbar.ax.yaxis.set_major_formatter(cbar_formatter)
        cbar_formatter.set_locs(cbar_ticks)
        if cbar_formatter.get_offset():
            cbar_label = rf"{INFO['label']} [{cbar_formatter.get_offset()}]"
        cbar.ax.yaxis.offsetText.set_visible(False)
    cbar.ax.tick_params(pad=3.5)
    cbar.set_label(cbar_label, rotation=90, labelpad=5.0, fontsize=CBAR_LABEL_FONTSIZE)


cbars = []
for im, cax, (vmin, vmax) in zip(images, caxes, RANGES):
    cbar = fig.colorbar(im, cax=cax, orientation="vertical")
    style_cbar(cbar, vmin, vmax)
    cbars.append(cbar)


def update(i):
    loaded = [load_frame(plt_path, vtp_path) for _, plt_path, vtp_path in steps[i]]
    for im, lc, (_, data, segments, _) in zip(images, lines, loaded):
        im.set_data(data)
        lc.set_segments(segments)
    if PER_FRAME_RANGE and RANGE_TIME is None:
        for im, cbar, (vmin, vmax) in zip(images, cbars, frame_ranges(loaded)):
            im.set_clim(vmin, vmax)
            style_cbar(cbar, vmin, vmax)
    time_label.set_text(time_text(loaded[0][0]))
    return (*images, *lines, time_label)


if SNAPSHOT_TIME is not None:
    snapshot_output = f"{FIELD}_plic_{OUTPUT_TAG}_{VIEW}_t{t0:.2f}.pdf"
    fig.savefig(snapshot_output)
    print(f"Saved snapshot: {snapshot_output}  (t={t0:.4f})")
else:
    # Video resolution: at least one pixel per finest cell across each panel
    ds0 = yt.load(str(steps[0][0][1]))
    dcell0 = (ds0.domain_right_edge - ds0.domain_left_edge).to_value("code_length")[0] / (
        int(ds0.domain_dimensions[0]) * 2**ds0.index.max_level
    )
    video_dpi = max(ANIMATION_DPI, int(np.ceil(x_span / dcell0 / PANEL_WIDTH_IN)))
    print(f"Video: {video_dpi} dpi, {int(round(PANEL_WIDTH_IN * video_dpi))} px per panel width for {int(round(x_span / dcell0))} finest cells")
    # Whole, even pixel dimensions: otherwise ffmpeg receives frames of a different size than declared (sheared video)
    fig.set_size_inches(2 * int(np.ceil(FIG_WIDTH_IN * video_dpi / 2)) / video_dpi,
                        2 * int(np.ceil(FIG_HEIGHT_IN * video_dpi / 2)) / video_dpi)
    anim = FuncAnimation(fig, update, frames=len(steps), blit=False)
    anim.save(OUTPUT, fps=FPS, dpi=video_dpi, writer="ffmpeg")
    print(f"Saved: {OUTPUT}  ({len(steps)} frames)")
