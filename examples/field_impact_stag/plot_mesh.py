"""
Plot the interface and AMR mesh in the x-y plane using the auto-layout margin
measurement framework from plot_initial_auto_layout.py.

Default: VF field, VF=0.5 contour and the patch outlines of every level (colored by level).
--cells draws the cell edges where each level is the finest (use with --xlim/--ylim to zoom).
"""

import argparse

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator
import yt

parser = argparse.ArgumentParser(description="Interface and AMR mesh of a plotfile")
parser.add_argument("--case", default="field_impact_stag_relax_p_nasg", help="folder under amrviz/")
parser.add_argument("--plt", type=int, default=1, help="plotfile index")
parser.add_argument("--xlim", type=float, nargs=2, default=None, help="zoom window in x [mm]")
parser.add_argument("--ylim", type=float, nargs=2, default=None, help="zoom window in y [mm]")
parser.add_argument("--cells", action="store_true", help="draw cell edges instead of patch outlines")
parser.add_argument("--out", default="mesh.pdf")
args = parser.parse_args()

PLTFILE = f"amrviz/{args.case}/plt.nga2.cell.{args.plt:06d}"

CMAP = "Blues"
LEVEL_COLORS = ["tab:gray", "tab:green", "tab:orange", "tab:red", "tab:purple", "tab:brown"]

# ---- Layout Parameters ------------------------------------------------
FIG_WIDTH_IN        = 5.5
CBAR_GAP_IN         = 0.15
CBAR_WIDTH_IN       = 0.20
EDGE_PADDING_IN     = 0.06

AXES_LABEL_FONTSIZE = 17
NUMBER_FONTSIZE     = 15
CBAR_LABEL_FONTSIZE = 16
TITLE_FONTSIZE      = 18
LEGEND_FONTSIZE     = 10

plt.rcParams.update({
    "text.usetex":         True,
    "font.family":         "serif",
    "font.size":           12.0,
    "axes.labelsize":      AXES_LABEL_FONTSIZE,
    "xtick.labelsize":     NUMBER_FONTSIZE,
    "ytick.labelsize":     NUMBER_FONTSIZE,
    "axes.linewidth":      1.3,
    "xtick.major.width":   1.2,
    "ytick.major.width":   1.2,
    "xtick.minor.width":   0.9,
    "ytick.minor.width":   0.9,
    "xtick.major.size":    4.5,
    "ytick.major.size":    4.5,
    "xtick.minor.size":    2.6,
    "ytick.minor.size":    2.6,
    "xtick.direction":     "in",
    "ytick.direction":     "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})


def tick_formatter(value, _):
    if abs(value - round(value)) < 1.0e-8:
        return rf"${int(round(value))}$"
    return rf"${value:g}$"


def cbar_tick_formatter(value, _):
    if abs(value - round(value)) < 1.0e-8:
        return rf"${int(round(value))}$"
    return rf"${value:.1f}$"


def add_axes_in_inches(fig, left, bottom, width, height):
    fig_w, fig_h = fig.get_size_inches()
    return fig.add_axes([left / fig_w, bottom / fig_h, width / fig_w, height / fig_h])


def style_axes(ax):
    ax.set_xlim(view[0], view[1])
    ax.set_ylim(view[2], view[3])
    ax.set_aspect("equal", adjustable="box")

    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_formatter(FuncFormatter(tick_formatter))
    ax.tick_params(which="both", top=True, right=True, pad=2.5, labelleft=True)

    ax.set_ylabel(r"$y\;\left(\mathrm{mm}\right)$", labelpad=2.5)
    ax.set_xlabel(r"$x\;\left(\mathrm{mm}\right)$", labelpad=2.5)


def style_cbar(cbar, ticks):
    cbar.set_ticks(ticks)
    cbar.ax.yaxis.set_major_formatter(FuncFormatter(cbar_tick_formatter))
    cbar.ax.tick_params(pad=2.5)
    cbar.set_label(r"$\mathrm{VF}$", rotation=90, labelpad=4.0, fontsize=CBAR_LABEL_FONTSIZE)


ds = yt.load(PLTFILE)

le_m = ds.domain_left_edge.to_value("code_length")
re_m = ds.domain_right_edge.to_value("code_length")

max_level = ds.index.max_level
nx_fine = int(ds.domain_dimensions[0]) * 2**max_level
ny_fine = int(ds.domain_dimensions[1]) * 2**max_level

# Finest-level resolution in both directions: square pixels
slc = ds.slice("z", 0.0)
frb = slc.to_frb((re_m[0] - le_m[0], "code_length"), (nx_fine, ny_fine), height=(re_m[1] - le_m[1], "code_length"))

# Load volume fraction (interface field)
data_vf = np.array(frb["boxlib", "VF"])

VMIN_VF = 0.0
VMAX_VF = 1.0
VF_TICKS = [0.0, 1.0]

M_TO_MM = 1000.0
le = le_m * M_TO_MM
re = re_m * M_TO_MM
extent = [le[0], re[0], le[1], re[1]]

# Plotted window [mm]: full domain unless zoomed
view = [le[0], re[0], le[1], re[1]]
if args.xlim is not None:
    view[0:2] = args.xlim
if args.ylim is not None:
    view[2:4] = args.ylim

x_span = view[1] - view[0]
y_span = view[3] - view[2]
data_height_over_width = y_span / x_span


# =============================================================================
# Margin Measurement
# =============================================================================

def _overflow_in(artist, renderer, fig):
    full = artist.get_tightbbox(renderer)
    data_box = artist.get_window_extent(renderer)
    dpi = fig.dpi
    return {
        "left":   (data_box.x0 - full.x0) / dpi,
        "right":  (full.x1 - data_box.x1) / dpi,
        "bottom": (data_box.y0 - full.y0) / dpi,
        "top":    (full.y1 - data_box.y1) / dpi,
    }


def measure_required_margins():
    staging_fig = plt.figure(figsize=(4, 4))
    ax = staging_fig.add_axes([0.3, 0.3, 0.4, 0.4])
    ax.imshow(np.zeros((2, 2)), origin="lower", extent=extent, cmap=CMAP, vmin=VMIN_VF, vmax=VMAX_VF)
    style_axes(ax)
    ax.set_title(r"$\mathrm{Interface\,\&\,AMR\,Mesh}$", fontsize=TITLE_FONTSIZE, pad=5.0)

    cax = staging_fig.add_axes([0.8, 0.3, 0.05, 0.4])
    sm = plt.cm.ScalarMappable(cmap=CMAP)
    sm.set_array([])
    sm.set_clim(VMIN_VF, VMAX_VF)
    cbar = staging_fig.colorbar(sm, cax=cax, orientation="vertical")
    style_cbar(cbar, VF_TICKS)

    staging_fig.canvas.draw()
    renderer = staging_fig.canvas.get_renderer()

    panel = _overflow_in(ax, renderer, staging_fig)
    cbar_ov = _overflow_in(cax, renderer, staging_fig)
    plt.close(staging_fig)

    return {
        "left":   panel["left"] + EDGE_PADDING_IN,
        "bottom": panel["bottom"] + EDGE_PADDING_IN,
        "top":    panel["top"] + EDGE_PADDING_IN,
        "right":  cbar_ov["right"] + EDGE_PADDING_IN,
    }


margins = measure_required_margins()
LEFT_MARGIN_IN   = margins["left"]
RIGHT_MARGIN_IN  = margins["right"]
BOTTOM_MARGIN_IN = margins["bottom"]
TOP_MARGIN_IN    = margins["top"]


# =============================================================================
# Mesh Segments
# =============================================================================

def patch_outline(g_le, g_re):
    x0, y0, x1, y1 = g_le[0], g_le[1], g_re[0], g_re[1]
    return [((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))]


def uncovered_cell_edges(grid, g_le, g_re):
    # Edges of the cells not covered by a finer level (yt child_mask is True there)
    dims = grid.ActiveDimensions
    dx = (g_re[0] - g_le[0]) / dims[0]
    dy = (g_re[1] - g_le[1]) / dims[1]
    mask = np.asarray(grid.child_mask)[:, :, 0]
    segs = []
    for i, j in np.argwhere(mask):
        x0 = g_le[0] + i * dx
        y0 = g_le[1] + j * dy
        if x0 + dx < view[0] or x0 > view[1] or y0 + dy < view[2] or y0 > view[3]:
            continue
        # Left and bottom edges, plus right/top where the neighbor is covered or outside the grid
        segs += [((x0, y0), (x0, y0 + dy)), ((x0, y0), (x0 + dx, y0))]
        if i + 1 >= dims[0] or not mask[i + 1, j]:
            segs.append(((x0 + dx, y0), (x0 + dx, y0 + dy)))
        if j + 1 >= dims[1] or not mask[i, j + 1]:
            segs.append(((x0, y0 + dy), (x0 + dx, y0 + dy)))
    return segs


segments = [[] for _ in range(max_level + 1)]
for grid in ds.index.grids:
    g_le = grid.LeftEdge.to_value("code_length") * M_TO_MM
    g_re = grid.RightEdge.to_value("code_length") * M_TO_MM
    if args.cells:
        segments[grid.Level] += uncovered_cell_edges(grid, g_le, g_re)
    else:
        segments[grid.Level] += patch_outline(g_le, g_re)


# =============================================================================
# Plotting Figure Setup
# =============================================================================

PLOT_WIDTH_IN  = FIG_WIDTH_IN - LEFT_MARGIN_IN - RIGHT_MARGIN_IN - CBAR_GAP_IN - CBAR_WIDTH_IN
PANEL_HEIGHT_IN = PLOT_WIDTH_IN * data_height_over_width
FIG_HEIGHT_IN  = BOTTOM_MARGIN_IN + PANEL_HEIGHT_IN + TOP_MARGIN_IN

fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))

ax = add_axes_in_inches(fig, LEFT_MARGIN_IN, BOTTOM_MARGIN_IN, PLOT_WIDTH_IN, PANEL_HEIGHT_IN)
cax = add_axes_in_inches(fig, LEFT_MARGIN_IN + PLOT_WIDTH_IN + CBAR_GAP_IN, BOTTOM_MARGIN_IN, CBAR_WIDTH_IN, PANEL_HEIGHT_IN)

# Plot interface (volume fraction field)
im = ax.imshow(data_vf, origin="lower", extent=extent, cmap=CMAP, vmin=VMIN_VF, vmax=VMAX_VF, interpolation="none")
style_axes(ax)
# ax.set_title(r"$\mathrm{Interface\,\&\,AMR\,Mesh}$", fontsize=TITLE_FONTSIZE, pad=5.0)

# Overplot interface contour (e.g. VF = 0.5)
ax.contour(data_vf, levels=[0.5], extent=extent, colors="k", linewidths=0.8)

# Overplot the AMR mesh, one color per level
dx0_mm = (re[0] - le[0]) / int(ds.domain_dimensions[0])
handles = []
for lvl in range(max_level + 1):
    color = LEVEL_COLORS[lvl % len(LEVEL_COLORS)]
    lw = 0.3 if args.cells else 0.9
    ax.add_collection(LineCollection(segments[lvl], colors=color, linewidths=lw, alpha=0.8))
    dx_um = dx0_mm / 2**lvl * 1000.0
    handles.append(Line2D([], [], color=color, lw=1.5, label=rf"$\ell={lvl},\ \Delta x={dx_um:.0f}\,\mu\mathrm{{m}}$"))
ax.legend(handles=handles, loc="upper left", fontsize=LEGEND_FONTSIZE, frameon=True, framealpha=0.9, handlelength=1.2)

cbar = fig.colorbar(im, cax=cax, orientation="vertical")
style_cbar(cbar, VF_TICKS)

fig.savefig(args.out)
print(f"Saved: {args.out}")
