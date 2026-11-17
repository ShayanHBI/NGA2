"""Water cavitation tube, staggered solver: NGA2 final-time profiles against Pelanti (2022) Fig. 4 (p, u, alpha_v, Y_v)
and Fig. 5 (T, g_l, g_v), extracted from the vector paths of the paper's pages 13 and 14 (pdftocairo -svg).
Usage: python3 plot_pelanti_compare.py --pTg [--case amrviz dir] [--x0 5.12] [--paper pdf]
Reads amrviz/cavtube_stag_relax_<type> by default and writes cav_tube_stag_<type>_fig4.pdf and _fig5.pdf;
x is shifted so that the expansion location --x0 (default: domain center) sits at Pelanti's x=0.5"""
import argparse
import re
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import yt

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description="NGA2 water cavitation tube against Pelanti (2022) Figs. 4 and 5")
mode = ap.add_mutually_exclusive_group(required=True)
for r in ["p", "pTf", "pT", "pTgf", "pTg"]:
    mode.add_argument(f"--{r}", dest="ref", action="store_const", const=r, help=f"compare with Pelanti's {r} curve")
ap.add_argument("--case", type=Path, default=None, help="amrviz case dir (default: amrviz/cavtube_stag_relax_<type>)")
ap.add_argument("--x0", type=float, default=None, help="expansion location of the NGA2 run (default: domain center)")
ap.add_argument("--out", type=str, default=None, help="output basename (default cav_tube_stag_<type>)")
ap.add_argument("--paper", type=Path, default=Path.home()/"Zotero/storage/RNRA9IMX/Pelanti - 2022 - Arbitrary-rate relaxation techniques for the numer.pdf")
args = ap.parse_args()
REF = args.ref
RUN = {"pTf": "pT", "pTgf": "pTg"}.get(REF, REF)
CASE = args.case if args.case is not None else HERE/"amrviz"/f"cavtube_stag_relax_{RUN}"
if not any(CASE.glob("plt.nga2.cell.*")): ap.error(f"no plotfiles in {CASE}")
OUT = str(HERE/(args.out if args.out else f"cav_tube_stag_{REF}"))

plt.rcParams.update({
    "text.usetex": True, "font.family": "serif", "font.size": 12.0, "axes.labelsize": 15,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "axes.linewidth": 1.3,
    "xtick.major.width": 1.2, "ytick.major.width": 1.2, "xtick.minor.width": 0.9, "ytick.minor.width": 0.9,
    "xtick.major.size": 4.5, "ytick.major.size": 4.5, "xtick.minor.size": 2.6, "ytick.minor.size": 2.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{bm}",
})
PEL = dict(color="black", ls="-", lw=2.2)
NGA = dict(color="#0000FF", ls="--", lw=2.2)


def tick_formatter(value, _):
    if abs(value-round(value)) < 1.0e-8:
        return rf"${int(round(value))}$"
    return rf"${f'{value:.2f}'.rstrip('0').rstrip('.')}$"


# ---------------- Pelanti (2022): curve colours (rgb %) and dash style per relaxation level ----------------
STYLE = {"p": ((69.8, 0.0, 69.8), False), "pTf": ((0.0, 90.2, 50.2), True), "pT": ((0.0, 60.0, 0.0), False),
         "pTgf": ((0.0, 69.8, 100.0), True), "pTg": ((0.0, 0.0, 100.0), False)}
# Fig. 5 draws pTg(f) T solid; its g_v and every level's g_v are dashed, g_l solid
STYLE5 = {"pT": (0.0, 60.0, 0.0), "pTgf": (0.0, 69.8, 100.0), "pTg": (0.0, 0.0, 100.0)}
# Panel frames (page coordinates x0, x1, y_top, y_bottom) and y maps, calibrated on tick marks / frame edges
FIG4 = {"p":  (129.35, 290.00, 65.87, 192.63, lambda y: (192.63-y)/24.146*2.0e4),
        "u":  (309.65, 470.30, 65.87, 192.63, lambda y: 2.0-(y-68.87)/15.091*0.5),
        "a2": (134.03, 294.68, 365.21, 489.06, lambda y: (489.06-y)/17.697*0.05),
        "Y2": (310.37, 471.02, 364.70, 489.06, lambda y: (489.06-y)/19.137*0.2e-4)}
FIG5 = {"T": (135.09, 295.75, 65.91, 192.66, lambda y: 353.01-(y-65.91)/(192.66-65.91)*0.08),
        "g": (319.00, 479.65, 65.91, 192.66, lambda y: -3.55e6-(y-65.91)/(192.66-65.91)*0.35e6)}


def svg_paths(pdf, page):
    with tempfile.TemporaryDirectory() as tmp:
        svg = Path(tmp)/"p.svg"
        subprocess.run(["pdftocairo", "-svg", "-f", str(page), "-l", str(page), str(pdf), str(svg)], check=True)
        text = svg.read_text()
    out = []
    for m in re.finditer(r"<path ([^>]*)/>", text):
        a = m.group(1)
        st = re.search(r'stroke="rgb\(([^)]*)\)"', a); d = re.search(r' d="([^"]*)"', a)
        if not st or not d: continue
        col = tuple(round(float(c.strip(" %")), 1) for c in st.group(1).split(","))
        T = [float(v) for v in re.search(r'transform="matrix\(([^)]*)\)"', a).group(1).split(",")]
        pts = np.array([(T[0]*float(x)+T[2]*float(y)+T[4], T[1]*float(x)+T[3]*float(y)+T[5])
                        for x, y in re.findall(r"(-?[\d.]+)\s+(-?[\d.]+)", d.group(1))])
        out.append((col, "stroke-dasharray" in a, pts))
    return out


def curves(paths, frames, colour, dashed):
    res = {k: [] for k in frames}
    for col, dash, pts in paths:
        if col != colour or dash != dashed or len(pts) < 4: continue
        for k, (x0, x1, y0, y1, fy) in frames.items():
            inside = (pts[:, 0] >= x0-0.5) & (pts[:, 0] <= x1+0.5) & (pts[:, 1] >= y0-0.5) & (pts[:, 1] <= y1+0.5)
            if inside.mean() < 0.9: continue
            xs = (pts[:, 0]-x0)/(x1-x0)
            # Legend samples: short strokes in a panel corner
            if np.ptp(xs) < 0.15: continue
            res[k].append(np.c_[xs, fy(pts[:, 1])])
    # Dashed curves come as many short strokes: join them in x order
    for k in res:
        if len(res[k]) > 1:
            allp = np.vstack(res[k]); res[k] = [allp[np.argsort(allp[:, 0])]]
    return res


# ---------------- NGA2 final plotfile, x shifted to Pelanti's frame and cut to [0,1] ----------------
def nga2_profiles(case, x0):
    yt.set_log_level(40)
    f = sorted(Path(case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))[-1]
    ds = yt.load(str(f))
    lvl = ds.index.max_level
    dims = ds.domain_dimensions*ds.refine_by**lvl; dims[1:] = 1
    cg = ds.covering_grid(level=lvl, left_edge=ds.domain_left_edge, dims=dims)
    d = {k: np.array(cg["boxlib", k])[:, 0, 0] for k in ["VF", "RHOL", "RHOG", "P", "TL", "TG", "U", "Yv", "GL", "GG"]}
    le, re_ = ds.domain_left_edge.to_value(), ds.domain_right_edge.to_value()
    n = dims[0]
    if x0 is None: x0 = 0.5*(le[0]+re_[0])
    x = le[0]+(np.arange(n)+0.5)*(re_[0]-le[0])/n-(x0-0.5)
    VF = d["VF"]; aV = 1.0-VF
    rho = VF*d["RHOL"]+aV*d["RHOG"]
    q = {"p": d["P"], "u": d["U"], "a2": aV, "Y2": aV*d["RHOG"]*d["Yv"]/rho,
         "T": np.where(VF >= 0.5, d["TL"], d["TG"]),
         "gl": np.where(VF > 0.0, d["GL"], np.nan), "gv": np.where(VF < 1.0, d["GG"], np.nan)}
    keep = (x >= 0.0) & (x <= 1.0)
    return x[keep], {k: v[keep] for k, v in q.items()}, float(ds.current_time)


def finish(ax, ylabel, scale="linear"):
    ax.set_yscale(scale)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylabel(ylabel)
    ax.tick_params(which="both", top=True, right=True, pad=2.5)
    ax.xaxis.set_major_formatter(FuncFormatter(tick_formatter))


x, q, t = nga2_profiles(CASE, args.x0)
tlabel = rf"$t={t*1.0e3:.2f}\,\mathrm{{ms}}$"

# Fig. 4: p, u, alpha_v, Y_v (log axes keep Pelanti's 1e-2/1e-4 levels and NGA2's pure-vapor cells visible)
p13 = svg_paths(args.paper, 13)
ref4 = curves(p13, FIG4, *STYLE[REF])
panels = [("p", r"$p\;\left(\mathrm{Pa}\right)$", "linear"), ("u", r"$u\;\left(\mathrm{m\,s^{-1}}\right)$", "linear"),
          ("a2", r"$\alpha_v$", "linear"), ("Y2", r"$Y_v$", "linear")]
fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.0), sharex=True)
for ax, (k, ylabel, scale) in zip(axes.ravel(), panels):
    for i, seg in enumerate(ref4[k]):
        ax.plot(seg[:, 0], seg[:, 1], **PEL, label="Pelanti" if i == 0 else None)
    ax.plot(x, np.where(q[k] > 0, q[k], np.nan) if scale == "log" else q[k], **NGA, label="NGA2")
    finish(ax, ylabel, scale)
    if scale == "log": ax.set_ylim(1.0e-7, 1.5)
for ax in axes[-1]: ax.set_xlabel(r"$x\;\left(\mathrm{m}\right)$", labelpad=2.5)
axes[0, 1].legend(fontsize=12, frameon=False, loc="upper left")
fig.suptitle(rf"Water cavitation tube, ${REF}$ relaxation, {tlabel}", fontsize=15)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(OUT+"_fig4.pdf")
print(f"wrote {OUT}_fig4.pdf (t={t*1e3:.3f} ms), Pelanti segments:", {k: len(v) for k, v in ref4.items()})

# Fig. 5: T, g_l, g_v (temperature-equilibrium levels only)
if REF in STYLE5:
    p14 = svg_paths(args.paper, 14)
    T5 = curves(p14, {"T": FIG5["T"]}, STYLE5[REF], False)["T"]
    gl5 = curves(p14, {"g": FIG5["g"]}, STYLE5[REF], False)["g"]
    gv5 = curves(p14, {"g": FIG5["g"]}, STYLE5[REF], True)["g"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharex=True)
    for ax, ref, k, ylabel in zip(axes, [T5, gl5, gv5], ["T", "gl", "gv"],
                                  [r"$T\;\left(\mathrm{K}\right)$", r"$g_l\;\left(\mathrm{J\,kg^{-1}}\right)$", r"$g_v\;\left(\mathrm{J\,kg^{-1}}\right)$"]):
        for i, seg in enumerate(ref):
            ax.plot(seg[:, 0], seg[:, 1], **PEL, label="Pelanti" if i == 0 else None)
        ax.plot(x, q[k], **NGA, label="NGA2")
        finish(ax, ylabel)
        ax.set_xlabel(r"$x\;\left(\mathrm{m}\right)$", labelpad=2.5)
    axes[0].legend(fontsize=12, frameon=False, loc="lower left")
    fig.suptitle(rf"Water cavitation tube, ${REF}$ relaxation, {tlabel}", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT+"_fig5.pdf")
    print(f"wrote {OUT}_fig5.pdf, Pelanti segments: T {len(T5)} g_l {len(gl5)} g_v {len(gv5)}")
