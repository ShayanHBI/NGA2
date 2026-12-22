"""
n x 4 grid of one field: one row per time in TIMES, one column per relaxation model in CASES
(M, MT, MTC, MTC with tau_C = 10). Fields, masks, schlieren and PLIC overlay follow animate_field.py.
"""
import re
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, binary_erosion, gaussian_filter
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import FuncFormatter, MaxNLocator, ScalarFormatter
import pyvista as pv
import yt

yt.set_log_level("error")

# ============================================================================
# USER CONFIGURATION -- edit these and just run `python3 compare_models.py`
# ============================================================================

# Columns: (model, column title) -> amrviz/impact_<model>_cpd<CPD>, or (model, cpd, title) to set the resolution per column
CPD = 100
# CASES = [
#     ("M",         r"Inst M"),
#     ("MT",        r"Inst MT"),
#     ("MTCtauC10", r"MTC, $\tau_C = 10$"),
#     ("MTC",       r"Inst MTC"),
# ]

CASES = [
    # ("M",         r"Inst M"),
    # ("MTtauT10",  r"MT, $\tau_T = 10$"),
    # ("MT",        r"Inst MT"),
    ("MTCtauC10", r"MTC, $\tau_C = 10$"),
    ("MTCtauC1", r"MTC, $\tau_C = 1$"),
    ("MTCtauC0.3", r"MTC, $\tau_C = 0.3$"),
    ("MTCtauC0.1", r"MTC, $\tau_C = 0.1$"),
    ("MTC",       r"Inst MTC"),
]

# Rows: simulation times. A case without a frame within half an output interval shows "not reached".
TIMES = [1.0, 3.5, 6.0, 8.5]
# TIMES = [6.0]
# TIMES = [10.5, 11.0, 11.5, 12.0]
# TIMES = [11.5, 12.0]

# Field to plot. One of:
#   "VF"        volume fraction                   (whole domain)
#   "Yv"        vapor mass fraction               (whole domain)
#   "RHOG"      gas density                       (gas-only,    blank where liquid)
#   "RHOL"      liquid density                    (liquid-only, blank where gas)
#   "TG"        gas temperature                   (gas-only,    blank where liquid)
#   "TL"        liquid temperature                (liquid-only, blank where gas)
#   "PG"        gas pressure                      (gas-only,    blank where liquid)
#   "PL"        liquid pressure                   (liquid-only, blank where gas)
#   "RHO"       mixture density     VF*RHOL+(1-VF)*RHOG  (whole domain)
#   "P"         mixture pressure    VF*PL  +(1-VF)*PG    (whole domain)
#   "T"         mixture temperature VF*TL  +(1-VF)*TG    (whole domain)
#   "schlieren" numerical schlieren of mixture density, per phase (SCHLIEREN_PHASES, range fixed 0-1)
FIELD = "Yv"

SHOW_INTERFACE = True
INTERFACE_COLOR = "black"
INTERFACE_LINEWIDTH = 0.5

# View window (clipped to the domain):
#   FIT_TARGET "interface"  box around the PLIC interface: tight to the droplet, for liquid quantities
#              "field"      box around the interface and wherever the plotted field has structure (gas waves, vapor)
#              "domain"     whole domain
#   FIT_MODE   "row" one window per time, shared by its columns (own x tick numbers per row); "all" one window for all
FIT_TARGET = "interface"
FIT_MODE = "row"
FIT_TRIM = 0.02       # fraction of the interface length / structure area left outside the box on each side
FIT_PAD = 0.1         # margin around the box, fraction of its larger side
FIT_ACTIVITY = 0.05   # "field": |grad| above this fraction of the group's FIT_NORM_PERCENTILE counts as structure
FIT_NORM_PERCENTILE = 99.9
FIT_COARSEN = 4       # "field": structure searched on a full-domain grid this many times coarser than the finest
FIT_PLANAR = 0.5      # "field": columns with structure over this fraction of the height (planar waves) set x limits only
XLIM = None           # manual limits override the fitted ones, e.g. XLIM = (0, 4)
YLIM = None

# Colorbars:
#   "shared"  one horizontal colorbar under the grid, one range for all panels
#   "column"  one horizontal colorbar under each column, range over that model's panels
#   "row"     one vertical colorbar right of each row, range over that time's panels
#   "individual"  one vertical colorbar right of each panel, range over that panel only
#   "none"    no colorbar, one range for all panels
CBAR_MODE = "individual"

# Fixed 0-1 range for VF/Yv (schlieren is always 0-1); False -> auto min/max over the panels a colorbar covers
USE_FIXED_RANGE = False

# Range overrides: one value for all colorbars or a per-colorbar list (columns/rows/panels row by row), e.g. [None, None, None, 0.01]
VMIN_OVERRIDE = None
VMAX_OVERRIDE = None

CMAP_OVERRIDE = None    # None -> "jet", except "gray" for schlieren

# --- schlieren style ---
#   "density"  phi = exp(-CONTRAST*|grad(rho)|/NORM) everywhere, rho the stored mixture density VF*RHOL+(1-VF)*RHOG, |grad| by central
#              differences on each cell's own AMR level (no masks, smoothing or per-phase scaling);
#              NORM = GRAD_NORM_PERCENTILE of |grad(rho)| over the panels sharing it (SCHLIEREN_NORM), pixels within
#              NORM_EXCLUDE_CELLS of a mixed cell left out (the interface jump saturates, like a drop edge in an experiment)
#   "phase"    per-phase enhanced schlieren, options below
SCHLIEREN_STYLE = "phase"
CONTRAST = 2.5
GRAD_NORM_PERCENTILE = 99.0

# --- schlieren "phase" options (gas part as in animate_field.py, liquid part built the same way) ---
# gas    (VF < thr):   phi = exp(-CONTRAST_G*[KL_REL*VF+(1-VF)]*|grad(rho)|/NORM_g), rho smoothed over gas pixels only
# liquid (VF > 1-thr): phi = exp(-CONTRAST_L*|grad(rho)|/NORM_l), rho smoothed over liquid pixels only
# rho the mixture density; NORM_k = GRAD_NORM_PERCENTILE_k of |grad(rho)| over the phase-k pixels of the panels sharing it
SCHLIEREN_PHASES = "both"      # "both", "gas" or "liquid"
SCHLIEREN_NORM = "row"         # panels sharing NORM_k: "row" (same time), "all" (whole figure) or "panel" (each its own)
KL = 120.0
KG = 30.0
KL_REL = KL / KG
CONTRAST_G = 2.5
CONTRAST_L = 0.3
GRAD_NORM_PERCENTILE_G = 99.0
GRAD_NORM_PERCENTILE_L = 50.0  # median: steep layers behind the liquid front (up to ~20 % of the liquid) would set any high percentile
NORM_EXCLUDE_CELLS = 4         # pixels this close to the other phase (steep interface layers) are left out of NORM_k
VF_MASK_THRESHOLD = 1.0e-3
SMOOTH_CELLS = 0.5             # coarse-level pixels blurred by this many of their own cells (removes the AMR staircase)

# --- layout [in] and fonts [pt] ---
CM_TO_IN = 1.0 / 2.54
PANEL_W_IN = 3.6 * CM_TO_IN
COL_GAP_IN = 0.22
ROW_GAP_IN = 0.10
ROW_GAP_TICKS_IN = 0.30    # FIT_MODE "row": room for the x tick numbers under every row
LEFT_IN = 0.95             # room for the row time labels and y ticks
RIGHT_IN = 0.15
TOP_IN = 0.35              # column titles
X_AXIS_IN = 0.55           # x tick numbers and label under the last row
X_LABEL_IN = 0.22          # bottom of the grid to the top of the x label
Y_LABEL_IN = 0.30          # left of the grid to the right end of the y label
CBAR_H_IN = 0.13           # horizontal colorbar thickness
CBAR_V_GAP_IN = 0.10       # row/individual mode: panel to vertical colorbar
CBAR_V_W_IN = 0.12         # row/individual mode: vertical colorbar thickness
CBAR_V_RIGHT_IN = 0.85     # row/individual mode: room for the colorbar numbers and label
CBAR_BOTTOM_IN = 0.50      # horizontal colorbar numbers and label

TICK_FONTSIZE = 10.0
LABEL_FONTSIZE = 12.0
TITLE_FONTSIZE = 11.0
TIME_FONTSIZE = 11.0

# ============================================================================
# End of user configuration
# ============================================================================

# Case keys <model>_cpd<N> (the amrviz folder is impact_<key>) and column titles
CASE_KEYS = [f"{c[0]}_cpd{c[1] if len(c) == 3 else CPD}" for c in CASES]
CASE_TITLES = [c[-1] for c in CASES]
OUTPUT = f"{FIELD}_plic_" + "_".join(CASE_KEYS) + "_times.pdf"

if FIT_TARGET not in ("interface", "field", "domain"):
    raise ValueError(f"Unknown FIT_TARGET {FIT_TARGET!r}; choose 'interface', 'field' or 'domain'")
if SCHLIEREN_STYLE not in ("density", "phase"):
    raise ValueError(f"Unknown SCHLIEREN_STYLE {SCHLIEREN_STYLE!r}; choose 'density' or 'phase'")
if SCHLIEREN_NORM not in ("row", "all", "panel"):
    raise ValueError(f"Unknown SCHLIEREN_NORM {SCHLIEREN_NORM!r}; choose 'row', 'all' or 'panel'")
if FIT_MODE not in ("row", "all"):
    raise ValueError(f"Unknown FIT_MODE {FIT_MODE!r}; choose 'row' or 'all'")
if CBAR_MODE not in ("shared", "column", "row", "individual", "none"):
    raise ValueError(f"Unknown CBAR_MODE {CBAR_MODE!r}; choose 'shared', 'column', 'row', 'individual' or 'none'")

# VF~0/VF~1 cells carry placeholder thermo values of the absent phase; masked to NaN
VF_EPS = 1.0e-6
MIXTURE = {"RHO": ("RHOL", "RHOG"), "P": ("PL", "PG"), "T": ("TL", "TG")}
FIELD_INFO = {
    "VF":        dict(label=r"$\alpha$",  mask=None,     fixed_range=(0.0, 1.0)),
    "Yv":        dict(label=r"$Y_v$",     mask=None,     fixed_range=(0.0, 1.0)),
    "RHOG":      dict(label=r"$\rho_g$",  mask="gas",    fixed_range=None),
    "RHOL":      dict(label=r"$\rho_l$",  mask="liquid", fixed_range=None),
    "TG":        dict(label=r"$T_g$",     mask="gas",    fixed_range=None),
    "TL":        dict(label=r"$T_l$",     mask="liquid", fixed_range=None),
    "PG":        dict(label=r"$p_g$",     mask="gas",    fixed_range=None),
    "PL":        dict(label=r"$p_l$",     mask="liquid", fixed_range=None),
    "RHO":       dict(label=r"$\rho$",    mask=None,     fixed_range=None),
    "P":         dict(label=r"$p$",       mask=None,     fixed_range=None),
    "T":         dict(label=r"$T$",       mask=None,     fixed_range=None),
    "schlieren": dict(label=r"$\phi$",    mask=None,     fixed_range=(0.0, 1.0)),
}
if FIELD not in FIELD_INFO:
    raise ValueError(f"Unknown FIELD {FIELD!r}; choose one of {sorted(FIELD_INFO)}")
INFO = FIELD_INFO[FIELD]
CMAP = CMAP_OVERRIDE or ("gray" if FIELD == "schlieren" else "jet")
FIXED = INFO["fixed_range"] if (FIELD == "schlieren" or USE_FIXED_RANGE) else None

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


def get_field(src, field):
    """Field from a yt FRB; mixture fields are VF-weighted phasic values."""
    if field in MIXTURE:
        vf = np.array(src["boxlib", "VF"])
        liq = np.array(src["boxlib", MIXTURE[field][0]])
        gas = np.array(src["boxlib", MIXTURE[field][1]])
        return np.where(vf > VF_EPS, vf * liq, 0.0) + np.where(vf < 1.0 - VF_EPS, (1.0 - vf) * gas, 0.0)
    return np.array(src["boxlib", field])


def phase_smooth(rho, keep, sigma):
    """Gaussian blur restricted to the pixels of one phase (normalized convolution), so the
    other phase's density never leaks into the average."""
    if sigma <= 0.0:
        # Keep the phase's pixels as they are; others take the nearby phase average so the gradient never sees the other phase
        return np.where(keep, rho, phase_smooth(rho, keep, 1.0))
    weighted = gaussian_filter(np.where(keep, rho, 0.0), sigma=sigma)
    weight = gaussian_filter(keep.astype(rho.dtype), sigma=sigma)
    return weighted / np.maximum(weight, np.finfo(rho.dtype).tiny)


def phase_grad(rho, keep, dx, dy, level, max_level):
    """|grad(rho)| with rho smoothed within one phase per AMR level."""
    rho_smooth = np.empty_like(rho)
    for lev in np.unique(level):
        sigma = SMOOTH_CELLS * 2.0**(max_level - lev) if lev < max_level else 0.0
        sel = level == lev
        rho_smooth[sel] = phase_smooth(rho, keep, sigma)[sel]

    drho_dy, drho_dx = np.gradient(rho_smooth, dy, dx)
    return np.sqrt(drho_dx**2 + drho_dy**2)


def schlieren_inputs(VF, RHOL, RHOG, dx, dy, level, max_level):
    """Per-phase |grad(rho)| and masks of one panel; phi is built once the shared norms are known."""
    rho = VF * RHOL + (1.0 - VF) * RHOG
    gas = VF < VF_MASK_THRESHOLD
    liq = VF > 1.0 - VF_MASK_THRESHOLD
    out = dict(gas=gas, liq=liq, K=KL_REL * VF + (1.0 - VF))
    # Norm reference pixels: each phase away from the interface
    if NORM_EXCLUDE_CELLS > 0:
        out["gas_ref"] = binary_erosion(gas, iterations=NORM_EXCLUDE_CELLS)
        out["liq_ref"] = binary_erosion(liq, iterations=NORM_EXCLUDE_CELLS)
    else:
        out["gas_ref"], out["liq_ref"] = gas, liq
    if SCHLIEREN_PHASES in ("both", "gas"):
        out["gG"] = phase_grad(rho, gas, dx, dy, level, max_level)
    if SCHLIEREN_PHASES in ("both", "liquid"):
        out["gL"] = phase_grad(rho, liq, dx, dy, level, max_level)
    return out


def schlieren_norm(group, key, mask_key, percentile):
    """percentile of one phase's |grad(rho)| over the phase pixels of the panels in group."""
    vals = [p[key][p[mask_key]] for p in group if p[mask_key].any()]
    if not vals:
        return 1.0
    return max(np.percentile(np.concatenate(vals), percentile), np.finfo(float).tiny)


def compute_schlieren(p, normG, normL):
    phi = np.ones_like(p["K"])
    if "gG" in p:
        phi = np.where(p["gas"], np.exp(-CONTRAST_G * p["K"] * p["gG"] / normG), phi)
    if "gL" in p:
        phi = np.where(p["liq"], np.exp(-CONTRAST_L * p["gL"] / normL), phi)
    return phi


def masked_field(frb):
    """Plotted (non-schlieren) field on an FRB, NaN where its phase is absent."""
    data = get_field(frb, FIELD)
    if INFO["mask"] is not None:
        vf = np.array(frb["boxlib", "VF"])
        keep = (vf < 1.0 - VF_EPS) if INFO["mask"] == "gas" else (vf > VF_EPS)
        data = np.where(keep, data, np.nan)
    return data


def field_activity(plt_path: Path):
    """|grad| of the plotted field on a coarse full-domain grid, zero near the interface (its jump would dominate)."""
    ds = yt.load(str(plt_path))
    n = np.array(ds.domain_dimensions[:2]) * 2**ds.index.max_level // FIT_COARSEN
    span = DOM_HI - DOM_LO
    center = [*(0.5 * (DOM_LO + DOM_HI)), 0.0]
    frb = ds.slice("z", 0.0).to_frb((span[0], "code_length"), (int(n[0]), int(n[1])), center=center, height=(span[1], "code_length"))
    vf = np.array(frb["boxlib", "VF"])
    gas = vf < VF_MASK_THRESHOLD
    liq = vf > 1.0 - VF_MASK_THRESHOLD
    f = np.where(gas, np.array(frb["boxlib", "RHOG"]), np.nan) if FIELD == "schlieren" else masked_field(frb)
    near = binary_dilation((~gas & ~liq) | (binary_dilation(gas) & binary_dilation(liq)), iterations=2)
    gy, gx = np.gradient(np.where(near, np.nan, f), span[1] / n[1], span[0] / n[0])
    xc = DOM_LO[0] + (np.arange(n[0]) + 0.5) * span[0] / n[0]
    yc = DOM_LO[1] + (np.arange(n[1]) + 0.5) * span[1] / n[1]
    return dict(g=np.nan_to_num(np.hypot(gx, gy)), xc=xc, yc=yc)


def trimmed_box(pts, w):
    """Weighted FIT_TRIM / 1-FIT_TRIM quantiles of points in x and y."""
    lo, hi = np.empty(2), np.empty(2)
    for k in range(2):
        order = np.argsort(pts[:, k])
        cw = np.cumsum(w[order]) / w.sum()
        lo[k] = pts[order[min(np.searchsorted(cw, FIT_TRIM), len(cw) - 1)], k]
        hi[k] = pts[order[min(np.searchsorted(cw, 1.0 - FIT_TRIM), len(cw) - 1)], k]
    return lo, hi


def fit_window(group):
    """View window of the frames in group: interface (and field structure) box plus FIT_PAD, clipped to the domain."""
    if FIT_TARGET == "domain":
        return (float(DOM_LO[0]), float(DOM_HI[0])), (float(DOM_LO[1]), float(DOM_HI[1]))
    boxes = []
    segs = [f[2] for f in group if len(f[2])]
    if segs:
        # Length-weighted segment midpoints: isolated small fragments do not stretch the window
        segs = np.concatenate(segs)
        w = np.maximum(np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1), np.finfo(float).tiny)
        boxes.append(trimmed_box(segs.mean(axis=1), w))
    if FIT_TARGET == "field":
        acts = [f[3] for f in group]
        vals = np.concatenate([a["g"][a["g"] > 0.0] for a in acts])
        if vals.size:
            thr = FIT_ACTIVITY * np.percentile(vals, FIT_NORM_PERCENTILE)
            pts, planar = [], []
            for a in acts:
                active = a["g"] > thr
                # Planar waves (e.g. the incident shock) span the whole height: their columns do not set the y limits
                cols = binary_dilation(active.mean(axis=0) > FIT_PLANAR, iterations=2)
                iy, ix = np.nonzero(active)
                pts.append(np.column_stack([a["xc"][ix], a["yc"][iy]]))
                planar.append(cols[ix])
            pts, planar = np.concatenate(pts), np.concatenate(planar)
            if len(pts):
                lo, hi = trimmed_box(pts, np.ones(len(pts)))
                if (~planar).any():
                    lo_y, hi_y = trimmed_box(pts[~planar], np.ones(int((~planar).sum())))
                    lo[1], hi[1] = lo_y[1], hi_y[1]
                elif boxes:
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


def level_density_grad(ds, xlim, ylim, level):
    """|grad(rho)| of the mixture density on the finest-cell pixels, each from central differences on its own AMR level's cells."""
    L = ds.index.max_level
    dF = finest_dx(ds)
    ny, nx = level.shape
    xc = xlim[0] + (np.arange(nx) + 0.5) * dF[0]
    yc = ylim[0] + (np.arange(ny) + 0.5) * dF[1]
    g = np.zeros(level.shape)
    for lev in np.unique(level):
        dl = dF * ds.refine_by**(L - lev)
        # Level cells covering the window plus one neighbour per side, clipped to the domain
        lo = np.maximum(np.floor((np.array([xlim[0], ylim[0]]) - DOM_LO) / dl).astype(int) - 1, 0)
        hi = np.minimum(np.ceil((np.array([xlim[1], ylim[1]]) - DOM_LO) / dl).astype(int) + 1,
                        np.array(ds.domain_dimensions[:2]) * ds.refine_by**lev)
        cg = ds.covering_grid(int(lev), left_edge=[*(DOM_LO + lo * dl), ds.domain_left_edge[2]], dims=[*(hi - lo), 1])
        gy, gx = np.gradient(get_field(cg, "RHO")[:, :, 0].T, dl[1], dl[0])
        ix = ((xc - DOM_LO[0]) / dl[0]).astype(int) - lo[0]
        iy = ((yc - DOM_LO[1]) / dl[1]).astype(int) - lo[1]
        g = np.where(level == lev, np.hypot(gx, gy)[np.ix_(iy, ix)], g)
    return g


def load_panel(t, plt_path: Path, segs, xlim, ylim):
    """Field over the window xlim x ylim at finest-level resolution, plus the PLIC segments."""
    ds = yt.load(str(plt_path))
    max_level = ds.index.max_level
    d = finest_dx(ds)
    x_span = xlim[1] - xlim[0]
    y_span = ylim[1] - ylim[0]
    res = (max(1, int(round(x_span / d[0]))), max(1, int(round(y_span / d[1]))))
    center = [0.5 * (xlim[0] + xlim[1]), 0.5 * (ylim[0] + ylim[1]), 0.0]
    frb = ds.slice("z", 0.0).to_frb((x_span, "code_length"), res, center=center, height=(y_span, "code_length"))
    if not SHOW_INTERFACE:
        segs = np.empty((0, 2, 2))
    if FIELD == "schlieren" and SCHLIEREN_STYLE == "density":
        level = np.array(frb["index", "grid_level"]).astype(int)
        vf = np.array(frb["boxlib", "VF"])
        mixed = (vf > VF_MASK_THRESHOLD) & (vf < 1.0 - VF_MASK_THRESHOLD)
        ref = ~binary_dilation(mixed, iterations=NORM_EXCLUDE_CELLS) if NORM_EXCLUDE_CELLS > 0 else ~mixed
        return dict(t=t, data=None, segs=segs, g=level_density_grad(ds, xlim, ylim, level), ref=ref)
    if FIELD == "schlieren":
        VF = np.array(frb["boxlib", "VF"])
        RHOL = np.array(frb["boxlib", "RHOL"])
        RHOG = np.array(frb["boxlib", "RHOG"])
        level = np.array(frb["index", "grid_level"]).astype(int)
        dx, dy = x_span / res[0], y_span / res[1]
        return dict(t=t, data=None, segs=segs, **schlieren_inputs(VF, RHOL, RHOG, dx, dy, level=level, max_level=max_level))
    return dict(t=t, data=masked_field(frb), segs=segs)


def color_range(group, k):
    """Color range of colorbar k covering the panels in group."""
    pick = lambda v: v[k] if isinstance(v, (list, tuple)) else v
    vmin_o, vmax_o = pick(VMIN_OVERRIDE), pick(VMAX_OVERRIDE)
    if FIXED is not None:
        vmin, vmax = FIXED
    elif group:
        vmin = min(float(np.nanmin(p["data"])) for p in group)
        vmax = max(float(np.nanmax(p["data"])) for p in group)
    else:
        vmin, vmax = 0.0, 1.0
    vmin, vmax = (vmin if vmin_o is None else vmin_o), (vmax if vmax_o is None else vmax_o)
    # A uniform field: widen the range so the colorbar stays valid
    if vmax <= vmin:
        vmax = vmin + (abs(vmin) if vmin != 0.0 else 1.0)
    return vmin, vmax


def style_cbar(cbar, vmin, vmax, horizontal, length_in):
    """Ticks, tick numbers and label of a colorbar spanning vmin..vmax (power of ten moved into the label)."""
    axis = cbar.ax.xaxis if horizontal else cbar.ax.yaxis
    label = INFO["label"]
    nbins = max(2, min(6, int(length_in / 0.45)))
    if FIXED is not None and (vmin, vmax) == tuple(FIXED):
        cbar.set_ticks(np.linspace(vmin, vmax, 3 if nbins < 4 else 5))
        axis.set_major_formatter(FuncFormatter(lambda v, _: rf"${v:g}$"))
    else:
        ticks = MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10], min_n_ticks=2).tick_values(vmin, vmax)
        ticks = [t for t in ticks if vmin <= t <= vmax]
        cbar.set_ticks(ticks)
        fmt = ScalarFormatter(useMathText=True)
        fmt.set_powerlimits((-2, 3))
        axis.set_major_formatter(fmt)
        fmt.set_locs(ticks)
        if fmt.get_offset():
            label = rf"{INFO['label']} [{fmt.get_offset()}]"
        # Shortest tick numbers (no trailing zeros) in units of the power of ten put in the label
        scale = 10.0**fmt.orderOfMagnitude
        axis.set_major_formatter(FuncFormatter(lambda v, _: rf"${float(f'{v / scale:.3g}'):g}$"))
    cbar.ax.tick_params(pad=2.5)
    if horizontal:
        cbar.set_label(label, fontsize=LABEL_FONTSIZE, labelpad=2.0)
    else:
        cbar.set_label(label, rotation=90, fontsize=LABEL_FONTSIZE, labelpad=4.0)


# ---------------------------------------------------------------------------- panels

NROWS, NCOLS = len(TIMES), len(CASES)
# Frame (t, plotfile, PLIC segments) of each panel; the segments set the view windows
picked = [[None] * NCOLS for _ in range(NROWS)]
for c, case in enumerate(CASE_KEYS):
    frames = gather_frames(case)
    times = np.array([f[0] for f in frames])
    tol = 0.5 * (np.median(np.diff(times)) if len(times) > 1 else np.inf)
    for r, target in enumerate(TIMES):
        j = int(np.argmin(np.abs(times - target)))
        if abs(times[j] - target) <= tol:
            picked[r][c] = (frames[j][0], frames[j][1], extract_plic_segments(frames[j][2]))
    print(f"{case}: last t = {times[-1]:.3f}; shown " + " ".join(
        f"{T:g}:{f[0]:.3f}" if f else f"{T:g}:--" for T, f in zip(TIMES, (picked[r][c] for r in range(NROWS)))))
if not any(f for row in picked for f in row):
    raise SystemExit("No case reaches any of TIMES")

ds0 = yt.load(str(next(f for row in picked for f in row if f)[1]))
DOM_LO = ds0.domain_left_edge.to_value("code_length")[:2]
DOM_HI = ds0.domain_right_edge.to_value("code_length")[:2]
if FIT_TARGET == "field":
    picked = [[(*f, field_activity(f[1])) if f else None for f in row] for row in picked]
if FIT_MODE == "all":
    WINDOWS = [fit_window([f for row in picked for f in row if f])] * NROWS
else:
    WINDOWS = [fit_window([f for f in row if f]) for row in picked]
WINDOWS = [(XLIM or xl, YLIM or yl) for xl, yl in WINDOWS]
# Windows on the faces of the coarsest finest-level grid among the cases: each pixel is one finest cell (misaligned pixels get wrong AMR levels)
DX_SNAP = np.max([finest_dx(yt.load(str(next(f for f in col if f)[1]))) for col in zip(*picked) if any(col)], axis=0)
WINDOWS = [(snap_window(xl, 0), snap_window(yl, 1)) for xl, yl in WINDOWS]
for T, (xl, yl) in zip(TIMES, WINDOWS):
    print(f"t = {T:g}: x {xl[0]:.3f} .. {xl[1]:.3f}, y {yl[0]:.3f} .. {yl[1]:.3f}")

panels = [[load_panel(*f[:3], *WINDOWS[r]) if f else None for f in picked[r]] for r in range(NROWS)]
shown = [p for row in panels for p in row if p is not None]
if FIELD == "schlieren":
    if SCHLIEREN_NORM == "all":
        norm_groups = [shown]
    elif SCHLIEREN_NORM == "row":
        norm_groups = [[p for p in row if p is not None] for row in panels]
    else:
        norm_groups = [[p] for p in shown]
    for group in norm_groups:
        if SCHLIEREN_STYLE == "density":
            norm = max(np.percentile(np.concatenate([p["g"][p["ref"]] for p in group]), GRAD_NORM_PERCENTILE), np.finfo(float).tiny)
            print(f"schlieren norm: {norm:.3e} ({len(group)} panels)")
            for p in group:
                p["data"] = np.exp(-CONTRAST * p["g"] / norm)
            continue
        normG =schlieren_norm(group, "gG", "gas_ref", GRAD_NORM_PERCENTILE_G) if SCHLIEREN_PHASES in ("both", "gas") else 1.0
        normL = schlieren_norm(group, "gL", "liq_ref", GRAD_NORM_PERCENTILE_L) if SCHLIEREN_PHASES in ("both", "liquid") else 1.0
        print(f"schlieren norms: gas {normG:.3e}, liquid {normL:.3e} ({len(group)} panels)")
        for p in group:
            p["data"] = compute_schlieren(p, normG, normL)

# One color range per colorbar; RANGE_OF[r][c] is the index of the colorbar of panel (r,c)
if CBAR_MODE in ("shared", "none"):
    groups = [shown]
    RANGE_OF = [[0] * NCOLS for _ in range(NROWS)]
elif CBAR_MODE == "column":
    groups = [[panels[r][c] for r in range(NROWS) if panels[r][c] is not None] for c in range(NCOLS)]
    RANGE_OF = [list(range(NCOLS)) for _ in range(NROWS)]
elif CBAR_MODE == "individual":
    groups = [[panels[r][c]] if panels[r][c] is not None else [] for r in range(NROWS) for c in range(NCOLS)]
    RANGE_OF = [[r * NCOLS + c for c in range(NCOLS)] for r in range(NROWS)]
else:
    groups = [[p for p in panels[r] if p is not None] for r in range(NROWS)]
    RANGE_OF = [[r] * NCOLS for r in range(NROWS)]
RANGES = [color_range(g, k) for k, g in enumerate(groups)]
for k, (vmin, vmax) in enumerate(RANGES):
    print(f"colorbar {k}: {vmin:.4e} .. {vmax:.4e}")

# ---------------------------------------------------------------------------- figure

# Fixed panel width; each row's height follows its window aspect ratio
row_gap = ROW_GAP_TICKS_IN if FIT_MODE == "row" else ROW_GAP_IN
PANEL_H_IN = [PANEL_W_IN * (yl[1] - yl[0]) / (xl[1] - xl[0]) for xl, yl in WINDOWS]
# Individual mode: each column gap holds the colorbar of the panel on its left
col_gap = CBAR_V_GAP_IN + CBAR_V_W_IN + CBAR_V_RIGHT_IN if CBAR_MODE == "individual" else COL_GAP_IN
GRID_W_IN = NCOLS * PANEL_W_IN + (NCOLS - 1) * col_gap
GRID_H_IN = sum(PANEL_H_IN) + (NROWS - 1) * row_gap
if CBAR_MODE in ("row", "individual"):
    right_in = CBAR_V_GAP_IN + CBAR_V_W_IN + CBAR_V_RIGHT_IN
    bottom_in = X_AXIS_IN
elif CBAR_MODE == "none":
    right_in = RIGHT_IN
    bottom_in = X_AXIS_IN
else:
    right_in = RIGHT_IN
    bottom_in = X_AXIS_IN + CBAR_H_IN + CBAR_BOTTOM_IN
fig_w = LEFT_IN + GRID_W_IN + right_in
fig_h = bottom_in + GRID_H_IN + TOP_IN
fig = plt.figure(figsize=(fig_w, fig_h))


def add_axes_in(x_in, y_in, w_in, h_in):
    return fig.add_axes([x_in / fig_w, y_in / fig_h, w_in / fig_w, h_in / fig_h])


ROW_Y_IN = [bottom_in + sum(PANEL_H_IN[r + 1:]) + (NROWS - 1 - r) * row_gap for r in range(NROWS)]

images = [None] * len(RANGES)
for r in range(NROWS):
    xlim, ylim = WINDOWS[r]
    extent = [xlim[0], xlim[1], ylim[0], ylim[1]]
    x_ticks = axis_ticks(xlim, PANEL_W_IN, 0.45)
    y_ticks = axis_ticks(ylim, PANEL_H_IN[r], 0.3)
    for c in range(NCOLS):
        x_in = LEFT_IN + c * (PANEL_W_IN + col_gap)
        ax = add_axes_in(x_in, ROW_Y_IN[r], PANEL_W_IN, PANEL_H_IN[r])
        p = panels[r][c]
        k = RANGE_OF[r][c]
        if p is None:
            ax.set_facecolor("0.85")
            ax.text(0.5, 0.5, r"not reached", transform=ax.transAxes, ha="center", va="center", fontsize=TITLE_FONTSIZE)
        else:
            vmin, vmax = RANGES[k]
            images[k] = ax.imshow(p["data"], origin="lower", extent=extent, cmap=CMAP, vmin=vmin, vmax=vmax, interpolation="none")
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
        if r < NROWS - 1 and FIT_MODE == "all":
            ax.tick_params(labelbottom=False)
        if c == 0:
            ax.text(-0.62, 0.5, time_text(TIMES[r]), transform=ax.transAxes, rotation=90,
                    ha="center", va="center", fontsize=TIME_FONTSIZE)
        else:
            ax.tick_params(labelleft=False)

# One x label centred under the grid, one y label centred on its left side
fig.text((LEFT_IN + 0.5 * GRID_W_IN) / fig_w, (bottom_in - X_LABEL_IN) / fig_h, r"$x$",
         ha="center", va="top", fontsize=LABEL_FONTSIZE)
fig.text((LEFT_IN - Y_LABEL_IN) / fig_w, (bottom_in + 0.5 * GRID_H_IN) / fig_h, r"$y$",
         ha="right", va="center", fontsize=LABEL_FONTSIZE)

# Colorbars: horizontal under the grid (shared or one per column), or vertical right of each row or panel
cbar_y_in = bottom_in - X_AXIS_IN - CBAR_H_IN
for k, (vmin, vmax) in enumerate(RANGES if CBAR_MODE != "none" else []):
    if CBAR_MODE == "shared":
        cax = add_axes_in(LEFT_IN, cbar_y_in, GRID_W_IN, CBAR_H_IN)
        horizontal, length_in = True, GRID_W_IN
    elif CBAR_MODE == "column":
        cax = add_axes_in(LEFT_IN + k * (PANEL_W_IN + col_gap), cbar_y_in, PANEL_W_IN, CBAR_H_IN)
        horizontal, length_in = True, PANEL_W_IN
    elif CBAR_MODE == "individual":
        r, c = divmod(k, NCOLS)
        if panels[r][c] is None:
            continue
        cax = add_axes_in(LEFT_IN + c * (PANEL_W_IN + col_gap) + PANEL_W_IN + CBAR_V_GAP_IN, ROW_Y_IN[r], CBAR_V_W_IN, PANEL_H_IN[r])
        horizontal, length_in = False, PANEL_H_IN[r]
    else:
        cax = add_axes_in(LEFT_IN + GRID_W_IN + CBAR_V_GAP_IN, ROW_Y_IN[k], CBAR_V_W_IN, PANEL_H_IN[k])
        horizontal, length_in = False, PANEL_H_IN[k]
    mappable = images[k] or plt.cm.ScalarMappable(norm=plt.Normalize(vmin, vmax), cmap=CMAP)
    cbar = fig.colorbar(mappable, cax=cax, orientation="horizontal" if horizontal else "vertical")
    style_cbar(cbar, vmin, vmax, horizontal, length_in)

fig.savefig(OUTPUT)
plt.close(fig)
print(f"Saved {OUTPUT}")
