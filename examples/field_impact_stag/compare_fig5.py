"""
Side-by-side schlieren of field_impact_stag runs and Field, Dear & Ogren (1989), J. Appl. Phys. 65, 533, Fig. 5
(10 mm drop, metal slider, 110 m/s, 1 us between frames a-j).

Both are shown in the paper's lab frame: slider at the bottom moving up, horizontal = distance along the slider
from the drop axis, vertical y = height above the undisturbed drop bottom. Frame n is t = t0 + n*1us, t0 = gap/V
the geometric contact time of the run (PAPER_T0 shifts frame a off the contact).
"""
import re
from pathlib import Path

import numpy as np
from scipy import ndimage as nd
from scipy.ndimage import gaussian_filter
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
import pyvista as pv
import yt
import fitz

yt.set_log_level("error")

# ============================================================================
# USER CONFIGURATION -- edit these and just run `python compare_fig5.py`
# ============================================================================

# Runs to compare, one column each: (relaxation type -> amrviz/field_impact_stag_relax_<type>, label)
CASES = [
    ("p_nasg", r"M relaxation"),
    ("pT_nasg", r"MT relaxation"),
    ("pTg_nasgf", r"MTC relaxation"),
]
INPUT_FILE = "input"     # Impact velocity is read from here; each run's wall gap is measured from its t=0 plotfile

PAPER_PDF = Path.home() / "Zotero/storage/XVNRPFFK/Field et al. - 1989 - The effects of target compliance on liquid drop impact.pdf"
PAPER_PAGE = 4                         # 0-based PDF page holding Fig. 5 (journal p. 536)
FIG5_BOX = (200, 120, 1110, 1620)      # Fig. 5 region of that page's scan (left, top, right, bottom) [px]
PAPER_DROP_DIAMETER = 10.0e-3          # [m], sets the photograph scale from the drop rim
PAPER_BLUR_PX = 1.5                    # Gaussian blur of the binary halftone scan [px] (0: raw scan)

FRAMES = "abcdefghij"
FRAME_DT = 1.0e-6                      # interframe time [s]
PAPER_T0 = -0.281e-6                   # time of frame a after contact [s], or "fit": least squares on the axis shock height
FIT_FRAMES = "cdef"                    # frames whose axis shock height sets the fit (b: shock hidden in the contact region)
SHOCK_PROMINENCE = 20.0                # minimum depth of the axis shock line in the blurred scan [gray levels]
FIT_SPACING = False                    # also fit the interframe time (else FRAME_DT)
FIT_CASE = None                        # run used for the fit (None: the first of CASES)

VIEW_X = (-8.0e-3, 8.0e-3)             # horizontal window [m]
VIEW_Y = (-1.5e-3, 11.0e-3)            # vertical window, y above the undisturbed drop bottom [m]

# --- schlieren (from amrcomp_impact/animate_field.py, extended to the liquid) ---
# phi = exp(-CONTRAST * |grad(rho_k)| / NORM_k) per phase k, rho_k the phasic density smoothed within phase k only.
# NORM_k is a high percentile of |grad(rho_k)| over all shown frames, so the contrast is the same in every frame.
CONTRAST_L = 2.5
GRAD_NORM_PERCENTILE = 99.5
VF_MASK_THRESHOLD = 1.0e-3     # pure gas: VF < thr, pure liquid: VF > 1-thr; mixed cells are left blank under the PLIC
SMOOTH_CELLS = 0.5             # coarse-level pixels blurred by this many of their own cells (removes the AMR staircase)

SHOW_INTERFACE = True
INTERFACE_LINEWIDTH = 0.6

# --- font sizes [pt]; the figure margins grow with them ---
TITLE_FONTSIZE = 16.0          # column titles (Field et al. / case labels)
TICK_FONTSIZE = 14.0           # axis tick numbers
LETTER_FONTSIZE = 28.0         # frame letters a-j

OUTPUT = "schlieren_fig5_" + "_".join(c for c, _ in CASES) + ".pdf"
FRAMES_PER_PDF = 5             # with several CASES, frames per PDF (OUTPUT gets a _a-e suffix); None: all in one PDF

# ============================================================================
# End of user configuration
# ============================================================================

CM_TO_IN = 1.0 / 2.54
plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "font.size": TITLE_FONTSIZE,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.labelsize": TICK_FONTSIZE,
    "ytick.labelsize": TICK_FONTSIZE,
})


def read_input(path):
    """Key : value pairs of an NGA2 input file."""
    out = {}
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0]
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
    return out


def frame_number(path: Path):
    return int(re.search(r"(\d+)(?:\.vtp)?$", path.name).group(1))


def header_time(plt_path: Path):
    """Simulation time from the plotfile Header (avoids a yt.load per frame)."""
    lines = (plt_path / "Header").read_text().split("\n")
    nvars = int(lines[1])
    return float(lines[2 + nvars + 1])


def gather_frames(case):
    """Sorted list of (t, plt_path, vtp_path) for a case."""
    amrviz_dir = Path("amrviz") / f"field_impact_stag_relax_{case}"
    plt_files = sorted(amrviz_dir.glob("plt.nga2.cell.*"), key=frame_number)
    vtp_files = {frame_number(p): p for p in amrviz_dir.glob("plic_*.vtp")}
    frames = [(header_time(p), p, vtp_files[frame_number(p)]) for p in plt_files if frame_number(p) in vtp_files]
    if not frames:
        raise SystemExit(f"No frames found in {amrviz_dir}")
    frames.sort(key=lambda f: f[0])
    return frames


# ---------------------------------------------------------------------------- paper

def paper_scan():
    """Largest embedded image of the Fig. 5 page, as a float grayscale array."""
    doc = fitz.open(str(PAPER_PDF))
    page = doc[PAPER_PAGE]
    xref = max(page.get_images(full=True), key=lambda im: im[2] * im[3])[0]
    pix = fitz.Pixmap(doc, xref)
    if pix.n != 1:
        pix = fitz.Pixmap(fitz.csGRAY, pix)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.stride)[:, :pix.width].astype(float)


def paper_frame_boxes(scan):
    """The ten frames of Fig. 5 (bright halftone panels between black bands), in reading order a-j."""
    l, t, r, b = FIG5_BOX
    region = nd.uniform_filter(scan[t:b, l:r], 15)
    lab, _ = nd.label(region > 80.0)
    boxes = []
    for sl in nd.find_objects(lab):
        w, h = sl[1].stop - sl[1].start, sl[0].stop - sl[0].start
        if 200 < w < 0.6 * (r - l) and h > 150:
            boxes.append((sl[1].start + l, sl[0].start + t, sl[1].stop + l, sl[0].stop + t))
    if len(boxes) != len(FRAMES):
        raise SystemExit(f"Found {len(boxes)} frames in Fig. 5, expected {len(FRAMES)}")
    rows = sorted(boxes, key=lambda bx: bx[1])
    rows = [sorted(rows[i:i + 2], key=lambda bx: bx[0]) for i in range(0, len(rows), 2)]
    return [bx for row in rows for bx in row]


def longest_run(mask, offset):
    """First and last index (plus offset) of the longest run of True in a 1D mask."""
    lab, n = nd.label(mask)
    k = 1 + int(np.argmax(nd.sum(mask, lab, range(1, n + 1))))
    idx = np.nonzero(lab == k)[0]
    return idx[0] + offset + 8, idx[-1] + offset - 8   # less half the 15 px smoothing window


def fit_rim(scan, box):
    """Drop rim of one frame: least-squares circle through the dark rim pixels of the upper part of the frame
    (the lower part is hidden by the slider and the impact). Returns centre (px) and outer rim radius (px)."""
    l, t, r, b = box
    m = 8
    sub = gaussian_filter(scan[t + m:b - m, l + m:r - m], 3.0)
    ys, xs = np.nonzero(sub < 70.0)
    keep = ys < 0.65 * sub.shape[0]
    x, y = xs[keep].astype(float), ys[keep].astype(float)
    sel = np.ones_like(x, dtype=bool)
    for _ in range(6):
        A = np.column_stack([x[sel], y[sel], np.ones(sel.sum())])
        cx, cy, c = np.linalg.lstsq(A, x[sel]**2 + y[sel]**2, rcond=None)[0]
        cx, cy = 0.5 * cx, 0.5 * cy
        rad = np.sqrt(c + cx**2 + cy**2)
        d = np.hypot(x - cx, y - cy)
        sel = np.abs(d - rad) < 15.0
    r_out = np.percentile(d[sel], 95.0)
    return cx + l + m, cy + t + m, r_out


def paper_registration():
    """Fig. 5 scan, per-frame rim (centre, radius) and the common scale [px/m]."""
    scan = paper_scan()
    boxes = paper_frame_boxes(scan)
    rims = [fit_rim(scan, bx) for bx in boxes]
    scale = np.median([r for _, _, r in rims]) / (0.5 * PAPER_DROP_DIAMETER)
    print(f"Fig. 5 scale {scale * 1e-3:.2f} px/mm; rim radii [px]: " + " ".join(f"{r:.1f}" for _, _, r in rims))
    return scan, rims, scale


def paper_shock_heights(scan, rims, scale, V):
    """Axis shock height above the undisturbed drop bottom in the FIT_FRAMES: most prominent interior minimum of the blurred
    scan in a +-0.8 mm band around the axis, between the slider (lab height V*n*FRAME_DT, +0.8 mm) and 9 mm.
    A frame whose best minimum is weaker than SHOCK_PROMINENCE (shock still inside the dark contact region) is skipped."""
    from scipy.signal import find_peaks
    img = gaussian_filter(scan, 3.0)
    out = {}
    for letter in FIT_FRAMES:
        n = FRAMES.index(letter)
        cx, cy, _ = rims[n]
        yb = cy + 0.5 * PAPER_DROP_DIAMETER * scale
        h = np.linspace(V * n * FRAME_DT + 0.8e-3, 9.0e-3, 600)
        rows = np.round(yb - h * scale).astype(int)
        cols = np.arange(int(cx - 0.8e-3 * scale), int(cx + 0.8e-3 * scale) + 1)
        prof = gaussian_filter(img[np.ix_(rows, cols)].mean(1), 4.0)
        pk, pr = find_peaks(-prof, prominence=0.0)
        if pk.size == 0 or pr["prominences"].max() < SHOCK_PROMINENCE:
            print(f"  frame {letter}: no axis shock above prominence {SHOCK_PROMINENCE:g}, skipped")
            continue
        out[letter] = h[pk[np.argmax(pr["prominences"])]]
    return out


def paper_panels(scan, rims, scale):
    """Fig. 5 frames cropped to the comparison window, with the common scale and per-frame rim registration."""
    img = gaussian_filter(scan, PAPER_BLUR_PX) if PAPER_BLUR_PX > 0 else scan
    # Outside the printed figure (white page) shows as black, like the frame borders
    l, t, r, b = FIG5_BOX
    sm = nd.uniform_filter(scan[t:b, l:r], 15)
    fig_rows, fig_cols = longest_run(sm.mean(1) < 200.0, t), longest_run(sm.mean(0) < 200.0, l)
    panels = []
    for cx, cy, _ in rims:
        y0 = cy + 0.5 * PAPER_DROP_DIAMETER * scale                       # undisturbed drop bottom
        cols = np.arange(int(round(cx + VIEW_X[0] * scale)), int(round(cx + VIEW_X[1] * scale)))
        rows = np.arange(int(round(y0 - VIEW_Y[1] * scale)), int(round(y0 - VIEW_Y[0] * scale)))
        ok_r = (rows >= fig_rows[0]) & (rows <= fig_rows[1])
        ok_c = (cols >= fig_cols[0]) & (cols <= fig_cols[1])
        crop = np.zeros((rows.size, cols.size))
        crop[np.ix_(ok_r, ok_c)] = img[np.ix_(rows[ok_r], cols[ok_c])]
        panels.append(crop / 255.0)
    return panels


# ---------------------------------------------------------------------------- simulation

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
        bottom_xy = cell_pts[np.isclose(cell_pts[:, 2], zmin, atol=1.0e-12)][:, :2]
        if len(bottom_xy) >= 2:
            segments.append(bottom_xy[:2])
    return np.array(segments) if segments else np.empty((0, 2, 2))


def phase_smooth(rho, keep, sigma):
    """Gaussian blur restricted to the pixels of one phase (normalized convolution), so the other phase's
    density never leaks into the average."""
    if sigma <= 0.0:
        return np.where(keep, rho, phase_smooth(rho, keep, 1.0))
    weighted = gaussian_filter(np.where(keep, rho, 0.0), sigma=sigma)
    weight = gaussian_filter(keep.astype(rho.dtype), sigma=sigma)
    return weighted / np.maximum(weight, np.finfo(rho.dtype).tiny)


def phase_gradient(rho, keep, level, max_level, d):
    """|grad(rho)| of one phase on its own pixels (zero elsewhere), smoothed per AMR level."""
    rho_s = np.empty_like(rho)
    for lev in np.unique(level):
        sigma = SMOOTH_CELLS * 2.0**(max_level - lev) if lev < max_level else 0.0
        sel = level == lev
        rho_s[sel] = phase_smooth(rho, keep, sigma)[sel]
    gy, gx = np.gradient(rho_s, d, d)
    return np.where(keep, np.hypot(gx, gy), 0.0)


def sim_panel(plt_path, vtp_path, gap, V):
    """Phasic density gradients of one plotfile over the comparison window, in the lab frame (solver y = lab y + shift)."""
    ds = yt.load(str(plt_path))
    t = float(ds.current_time.to_value())
    max_level = ds.index.max_level
    le = ds.domain_left_edge.to_value("code_length")
    d = (ds.domain_right_edge.to_value("code_length")[0] - le[0]) / (int(ds.domain_dimensions[0]) * 2**max_level)
    shift = gap - V * t                      # solver y = lab y + shift (wall at y=0)
    y_lo = max(VIEW_Y[0] + shift, le[1])
    y_hi = VIEW_Y[1] + shift
    res_x = int(round((VIEW_X[1] - VIEW_X[0]) / d))
    res_y = int(round((y_hi - y_lo) / d))
    center = [0.5 * (VIEW_X[0] + VIEW_X[1]), 0.5 * (y_lo + y_hi), 0.0]
    frb = ds.slice("z", 0.0).to_frb((VIEW_X[1] - VIEW_X[0], "code_length"), (res_x, res_y), center=center,
                                    height=(y_hi - y_lo, "code_length"))
    VF = np.array(frb["boxlib", "VF"])
    level = np.array(frb["index", "grid_level"]).astype(int)
    liq = VF > 1.0 - VF_MASK_THRESHOLD
    gas = VF < VF_MASK_THRESHOLD
    gL = phase_gradient(np.array(frb["boxlib", "RHOL"]), liq, level, max_level, d)
    segs = extract_plic_segments(vtp_path) if SHOW_INTERFACE else np.empty((0, 2, 2))
    segs = segs - np.array([0.0, shift])
    return dict(t=t, liq=liq, gas=gas, gL=gL, segs=segs,
                extent=[VIEW_X[0], VIEW_X[1], y_lo - shift, y_hi - shift], wall=-shift)


def axis_ray(plt_path):
    """Time and the y-sorted (y, dy, VF, RHOL) of the cells along the axis column x = d/2 (d the finest cell size)."""
    ds = yt.load(str(plt_path))
    le = ds.domain_left_edge.to_value("code_length")
    d = (ds.domain_right_edge.to_value("code_length")[0] - le[0]) / (int(ds.domain_dimensions[0]) * 2**ds.index.max_level)
    ray = ds.ortho_ray(1, (0.0, 0.5 * d))                    # along y; plane coordinates (z, x)
    y = np.array(ray["index", "y"])
    o = np.argsort(y)
    return (float(ds.current_time.to_value()), y[o], np.array(ray["index", "dy"])[o],
            np.array(ray["boxlib", "VF"])[o], np.array(ray["boxlib", "RHOL"])[o])


def contact_time(frames, V):
    """Geometric contact time gap/V of a run, the gap being the gas column below the drop on the axis at t=0:
    gap = Y - integral of VF dy over [0, Y], Y = 1 mm (the drop bottom is flat over one cell width)."""
    _, y, dy, vf, _ = axis_ray(frames[0][1])
    Y = 1.0e-3
    m = y + 0.5 * dy <= Y + 1.0e-12
    Y = (y + 0.5 * dy)[m].max()
    gap = Y - np.sum(vf[m] * dy[m])
    return gap / V, gap


def sim_shock_heights(frames, t0, gap, V):
    """Axis shock height above the undisturbed drop bottom vs t-t0: max |d rho_l/dy| in pure liquid between the wall (+0.5 mm)
    and 9.5 mm, kept while it rises (until the shock reaches the top of the drop)."""
    tt, hh = [], []
    for t, p, _ in frames:
        if t < t0 + 0.5e-6:
            continue
        t, y, _, vf, rho = axis_ray(p)
        hl = y - (gap - V * t)
        g = np.abs(np.gradient(rho, y))
        ok = (vf > 0.999) & (hl > V * (t - t0) + 0.5e-3) & (hl < 9.5e-3)
        if not ok.any():
            break
        h = hl[ok][np.argmax(g[ok])]
        if hh and h < hh[-1]:
            break
        tt.append(t - t0)
        hh.append(h)
    return np.array(tt), np.array(hh)


def fit_frame_times(paper_h, sim_t, sim_h):
    """Linear least squares tau_n = t_a + n*dt, tau_n the run's time after contact at which its axis shock reaches the
    paper's height in frame n; dt is FRAME_DT unless FIT_SPACING."""
    n = np.array([FRAMES.index(k) for k in paper_h])
    h = np.array(list(paper_h.values()))
    if h.min() < sim_h[0] or h.max() > sim_h[-1]:
        raise SystemExit("Paper shock heights outside the run's shock history; widen the run output or change FIT_FRAMES")
    tau = np.interp(h, sim_h, sim_t)
    if FIT_SPACING:
        dt, ta = np.polyfit(n, tau, 1)
    else:
        dt, ta = FRAME_DT, np.mean(tau - n * FRAME_DT)
    return ta, dt, n, h, tau


def schlieren(p, normL):
    """Liquid schlieren only; gas and mixed cells are white."""
    return np.where(p["liq"], np.exp(-CONTRAST_L * p["gL"] / normL), 1.0)


# ---------------------------------------------------------------------------- figure

V = float(read_input(INPUT_FILE)["Impact velocity"])
scan, rims, scale = paper_registration()
paper = paper_panels(scan, rims, scale)

# Each run's frames and contact time t0 = gap/V
runs = {}
for case, _ in CASES:
    frames = gather_frames(case)
    t0, gap = contact_time(frames, V)
    runs[case] = (frames, t0, gap)
    print(f"{case}: gap {gap * 1e3:.4f} mm, t0 = gap/V = {t0 * 1e6:.4f} us")

# Time of frame a after contact and the interframe time
if PAPER_T0 == "fit":
    fit_case = FIT_CASE or CASES[0][0]
    if fit_case in runs:
        frames, t0, gap = runs[fit_case]
    else:
        frames = gather_frames(fit_case)
        t0, gap = contact_time(frames, V)
    sim_t, sim_h = sim_shock_heights(frames, t0, gap, V)
    ta, dt, n, h, tau = fit_frame_times(paper_shock_heights(scan, rims, scale, V), sim_t, sim_h)
    print(f"Least-squares fit on frames {FIT_FRAMES} against {fit_case}: frame a at t-t0 = {ta * 1e6:+.3f} us, "
          f"interframe {dt * 1e6:.3f} us")
    for k, nn, hh, tt in zip(FIT_FRAMES, n, h, tau):
        print(f"  {k}: paper axis shock h = {hh * 1e3:.2f} mm, reached by the run at t-t0 = {tt * 1e6:.3f} us, "
              f"residual {(tt - ta - nn * dt) * 1e6:+.3f} us")
else:
    ta, dt = PAPER_T0, FRAME_DT

# Simulation frames nearest to t0+ta+n*dt; a frame farther than half an output interval is not available
columns = []
for case, label in CASES:
    frames, t0, gap = runs[case]
    times = np.array([f[0] for f in frames])
    tol = 0.5 * (np.median(np.diff(times)) if len(times) > 1 else np.inf)
    col = []
    for n in range(len(FRAMES)):
        target = t0 + ta + n * dt
        j = int(np.argmin(np.abs(times - target)))
        col.append(sim_panel(frames[j][1], frames[j][2], gap, V) if abs(times[j] - target) <= tol else None)
        if col[-1] is not None:
            col[-1]["t0"] = t0
    columns.append(col)
    print(f"{case}: frames (t-t0, offset from target) " + " ".join(
        f"{a}:{(p['t'] - p['t0']) * 1e6:.2f}({(p['t'] - p['t0'] - ta - k * dt) * 1e6:+.2f})" if p else f"{a}:--"
        for k, (a, p) in enumerate(zip(FRAMES, col))))

# Phasic norms over every shown frame of every case
allL = np.concatenate([p["gL"][p["liq"]] for col in columns for p in col if p is not None and p["liq"].any()])
normL = max(np.percentile(allL, GRAD_NORM_PERCENTILE), np.finfo(float).tiny)
print(f"Liquid gradient norm {normL:.3e} kg/m^4")

# Layout: one group per frame = paper + cases; a single case wraps into two groups per row like Fig. 5
ncol_group = 1 + len(CASES)
ngroups = 2 if len(CASES) == 1 else 1
PANEL_W = 3.9 * CM_TO_IN if ngroups == 2 else 4.2 * CM_TO_IN
PANEL_H = PANEL_W * (VIEW_Y[1] - VIEW_Y[0]) / (VIEW_X[1] - VIEW_X[0])
GAP_IN, GROUP_GAP_IN, ROW_GAP_IN = 0.04, 0.22, 0.30
LEFT_IN, BOTTOM_IN, TOP_IN = 0.12 + 1.4 * TICK_FONTSIZE / 72, 0.10 + 1.4 * TICK_FONTSIZE / 72, 0.15 + 1.6 * TITLE_FONTSIZE / 72
fig_w = LEFT_IN + ngroups * (ncol_group * PANEL_W + (ncol_group - 1) * GAP_IN) + (ngroups - 1) * GROUP_GAP_IN + 0.10
ext_mm = [1e3 * v for v in (*VIEW_X, *VIEW_Y)]
chunk = FRAMES_PER_PDF if (ngroups == 1 and FRAMES_PER_PDF) else len(FRAMES)
for k0 in range(0, len(FRAMES), chunk):
    frames_pdf = range(k0, min(k0 + chunk, len(FRAMES)))
    out = OUTPUT if chunk == len(FRAMES) else OUTPUT.replace(".pdf", f"_{FRAMES[frames_pdf[0]]}-{FRAMES[frames_pdf[-1]]}.pdf")
    nrows = int(np.ceil(len(frames_pdf) / ngroups))
    fig_h = BOTTOM_IN + nrows * PANEL_H + (nrows - 1) * ROW_GAP_IN + TOP_IN
    fig = plt.figure(figsize=(fig_w, fig_h))

    for n in frames_pdf:
        letter = FRAMES[n]
        row, grp = divmod(n - k0, ngroups)
        y_in = BOTTOM_IN + (nrows - 1 - row) * (PANEL_H + ROW_GAP_IN)
        x0_in = LEFT_IN + grp * (ncol_group * PANEL_W + (ncol_group - 1) * GAP_IN + GROUP_GAP_IN)
        for c in range(ncol_group):
            ax = fig.add_axes([(x0_in + c * (PANEL_W + GAP_IN)) / fig_w, y_in / fig_h, PANEL_W / fig_w, PANEL_H / fig_h])
            if c == 0:
                ax.imshow(paper[n], cmap="gray", vmin=0.0, vmax=1.0, extent=ext_mm, interpolation="antialiased")
                ax.text(0.04, 0.04, rf"\textbf{{{letter}}}", transform=ax.transAxes, color="white", fontsize=LETTER_FONTSIZE)
                if row == 0:
                    ax.set_title(r"Field \textit{et al.} (1989)", fontsize=TITLE_FONTSIZE, pad=3)
            else:
                p = columns[c - 1][n]
                ax.set_facecolor("0.5")
                if p is None:
                    ax.text(0.5, 0.5, r"not reached", transform=ax.transAxes, ha="center", va="center", fontsize=TICK_FONTSIZE)
                else:
                    ax.imshow(schlieren(p, normL), cmap="gray", vmin=0.0, vmax=1.0, origin="lower",
                              extent=[1e3 * v for v in p["extent"]], interpolation="none")
                    ax.add_collection(LineCollection(1e3 * p["segs"], colors="black", linewidths=INTERFACE_LINEWIDTH))
                    ax.add_patch(Rectangle((ext_mm[0], ext_mm[2]), ext_mm[1] - ext_mm[0], 1e3 * p["wall"] - ext_mm[2], color="black"))
                if row == 0:
                    ax.set_title(CASES[c - 1][1], fontsize=TITLE_FONTSIZE, pad=3)
            ax.set_xlim(ext_mm[0], ext_mm[1])
            ax.set_ylim(ext_mm[2], ext_mm[3])
            ax.set_aspect("equal")
            ax.set_xticks([-5, 0, 5])
            ax.set_yticks([0, 5, 10])
            if not (grp == 0 and c == 0):
                ax.tick_params(labelleft=False)
            if row != nrows - 1:
                ax.tick_params(labelbottom=False)

    fig.savefig(out, dpi=600)
    plt.close(fig)
    print(f"Saved {out}")
