"""Field snapshots (temperature, vapor mass fraction, velocity) of the stored validation runs.
Usage: python -I plot_fields.py [figure names, default all]  ->  ../../figures/fig_fld_<name>.pdf, times and field ranges on stdout."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, LogNorm, Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, MaxNLocator, NullFormatter
import yt

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT.parents[2]/"examples"
OUT = ROOT/"figures"
STREAM, DROP = EX/"gas_over_liq_drop", EX/"drop_vap"
yt.set_log_level("error")

# Paper style, fonts x1.385 for the 9 in image grids
F_SCALE = 1.385
plt.style.use("nga2paper")
for k in ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize"):
    plt.rcParams[k] = plt.rcParams[k]*F_SCALE
INK, MUTED, CYAN = "#333333", "#8a8a8a", "#00d5ff"
W = 9.0
CB_H, CB_IN, LAB_IN = 0.13, 0.55, 0.28  # bar thickness, colorbar block and panel-label line [in]


def cut(name, lo, hi):
    return ListedColormap(matplotlib.colormaps[name](np.linspace(lo, hi, 256)))


GAS, LIQ = cut("inferno", 0.1, 1.0), cut("gray", 0.15, 0.9)


# ---------------------------------------------------------------- data

def read_input(path):
    d = {}
    for l in open(path):
        l = l.split("#")[0]
        if ":" in l:
            k, v = l.split(":", 1); d[k.strip()] = v.strip()
    return d


def header_time(p):
    L = (p/"Header").read_text().split("\n")
    return float(L[2+int(L[1])+1])


def nearest(casedir, t=None):
    """Plot file nearest to time t (last one if None)."""
    F = sorted(casedir.glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
    T = np.array([header_time(p) for p in F])
    k = len(F)-1 if t is None else int(np.argmin(abs(T-t)))
    return F[k], T[k]


def plane(ds, box, names):
    """Cell edges and fields [ny,nx] of the first finest-level cell layer above z=0 covering box=(x0,x1,y0,y1)."""
    have = {f[1] for f in ds.field_list if f[0] == "boxlib"}
    assert set(names) <= have, f"missing fields {set(names)-have}"
    lv = ds.index.max_level; dx = float(ds.domain_width[0])/(ds.domain_dimensions[0]*2**lv); lo = np.array(ds.domain_left_edge)
    nd = ds.domain_dimensions*2**lv
    i0 = max(int(np.floor((box[0]-lo[0])/dx+1e-6)), 0); i1 = min(int(np.ceil((box[1]-lo[0])/dx-1e-6)), nd[0])
    j0 = max(int(np.floor((box[2]-lo[1])/dx+1e-6)), 0); j1 = min(int(np.ceil((box[3]-lo[1])/dx-1e-6)), nd[1])
    g = ds.covering_grid(lv, left_edge=[lo[0]+i0*dx, lo[1]+j0*dx, lo[2]], dims=[i1-i0, j1-j0, 1])
    xe = lo[0]+np.arange(i0, i1+1)*dx; ye = lo[1]+np.arange(j0, j1+1)*dx
    return xe, ye, {n: np.array(g["boxlib", n])[:, :, 0].T for n in names}


def mirror_y(a, s=1.0):
    return np.concatenate([s*a[::-1], a], axis=0)


def mirror_x(a, s=1.0):
    return np.concatenate([s*a[:, ::-1], a], axis=1)


def edges2(e):
    """Edges of a coordinate starting at 0, mirrored about 0."""
    return np.concatenate([-e[::-1], e[1:]])


def mid(e):
    return 0.5*(e[1:]+e[:-1])


def rng(a):
    return f"[{a.min():.6g}, {a.max():.6g}]" if a.size else "[--]"


# ---------------------------------------------------------------- layout

class Sheet:
    """Figure of width W and height H with axes placed in inches from the top-left corner."""

    def __init__(self, H):
        self.H, self.fig = H, plt.figure(figsize=(W, H))

    def ax(self, x, y, w, h):
        return self.fig.add_axes([x/W, 1.0-(y+h)/self.H, w/W, h/self.H])

    def cbar(self, x, y, w, norm, cmap, label, nbins=4):
        """Horizontal bar with top edge at y, ticks above and the label to its left."""
        cax = self.ax(x, y, w, CB_H); cb = self.fig.colorbar(ScalarMappable(norm, cmap), cax=cax, orientation="horizontal")
        cax.xaxis.set_ticks_position("top")
        if isinstance(norm, LogNorm) and norm.vmax < 30*norm.vmin:
            cax.xaxis.set_major_locator(FixedLocator([t for t in (0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7) if norm.vmin <= t <= norm.vmax]))
            cax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: rf"${v:g}$")); cax.xaxis.set_minor_formatter(NullFormatter())
        elif isinstance(norm, LogNorm):
            cax.xaxis.set_major_locator(LogLocator(base=10.0))
            cax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: rf"$10^{{{int(round(np.log10(v)))}}}$"))
            cax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10))); cax.xaxis.set_minor_formatter(NullFormatter())
        else:
            cb.set_ticks([t for t in MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10]).tick_values(norm.vmin, norm.vmax) if norm.vmin-1e-9 <= t <= norm.vmax+1e-9])
            cax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: rf"${v:.7g}$"))
        cax.annotate(label, (0.0, 0.5), xycoords="axes fraction", xytext=(-11, 0), textcoords="offset points", ha="right", va="center")
        return cb

    def save(self, name):
        out = OUT/f"fig_fld_{name}.pdf"; self.fig.savefig(out); plt.close(self.fig); print("wrote", out)


def panel_label(ax, k, note=None):
    ax.annotate(rf"$({'abcdefghijklmnop'[k]})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points", ha="left", va="bottom", fontsize=11*F_SCALE, color=INK)
    if note:
        ax.annotate(note, (1.0, 1.0), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points", ha="right", va="bottom", color=INK)


def show(ax, xe, ye, a, mask, norm, cmap):
    ax.pcolormesh(xe, ye, np.ma.masked_where(mask, a), norm=norm, cmap=cmap, rasterized=True)


def interface(ax, xe, ye, VF, color=CYAN, lw=0.8):
    if VF.min() < 0.5 < VF.max():
        ax.contour(mid(xe), mid(ye), VF, levels=[0.5], colors=color, linewidths=lw)


def finish(ax, xlim, ylim, left, bottom, xlabel, ylabel):
    ax.set(xlim=xlim, ylim=ylim)
    ax.tick_params(labelleft=left, labelbottom=bottom)
    if left:
        ax.set_ylabel(ylabel, labelpad=1.0)
    if bottom:
        ax.set_xlabel(xlabel)


# ---------------------------------------------------------------- 1. drop heated in still gas

def still():
    case = "Re0_cpd25_res_cf"; s = read_input(STREAM/f"input_{case}"); g = lambda k: float(s[k])
    D, p, T = g("Drop diameter"), g("Gas pressure"), g("Gas temperature")
    cp, cv = g("GammaA")*g("Air cv"), g("Air cv"); rho = p/((cp-cv)*T)
    mu = rho*g("Mach number")*np.sqrt(g("GammaA")*(cp-cv)*T)*D/g("Property Reynolds number")
    alpha = cp*mu/g("Prandtl number")/(rho*cp)
    R, data = 2.5, []
    for ts in (0.1, 0.5, 2.0):
        f, t = nearest(STREAM/"amrviz"/case, ts*D**2/alpha)
        xe, ye, q = plane(yt.load(str(f)), (0, R*D, 0, R*D), ("VF", "TG", "TL"))
        q = {k: mirror_x(mirror_y(a)) for k, a in q.items()}
        data.append((f, t, alpha*t/D**2, edges2(xe)/D, edges2(ye)/D, q))
    mg = [(d[5]["VF"] > 0.999999) | (d[5]["TG"] <= 0) for d in data]; ml = [~(d[5]["VF"] > 0.5) for d in data]
    ng = Normalize(min(d[5]["TG"][~m & (d[5]["VF"] <= 0.5)].min() for d, m in zip(data, mg)), max(d[5]["TG"][~m & (d[5]["VF"] <= 0.5)].max() for d, m in zip(data, mg)))
    nl = Normalize(min(d[5]["TL"][~m].min() for d, m in zip(data, ml)), max(d[5]["TL"][~m].max() for d, m in zip(data, ml)))
    L, G, Rm = 0.85, 0.15, 0.2; pw = (W-L-Rm-2*G)/3; top = CB_IN+LAB_IN; S = Sheet(top+pw+0.6)
    for i, (f, t, ts, xe, ye, q) in enumerate(data):
        ax = S.ax(L+i*(pw+G), top, pw, pw)
        show(ax, xe, ye, q["TG"], mg[i], ng, GAS); show(ax, xe, ye, q["TL"], ml[i], nl, LIQ); interface(ax, xe, ye, q["VF"])
        finish(ax, (-R, R), (-R, R), i == 0, True, r"$x/D$", r"$y/D$"); ax.set_aspect("equal"); ax.set_xticks(range(-2, 3)); ax.set_yticks(range(-2, 3))
        panel_label(ax, i, rf"$t^*={ts:.2g}$")
        print(f"still {case} {f.name} t={t:.5e} s t*={ts:.4f}: TG(VF<=0.5) {rng(q['TG'][~mg[i] & (q['VF'] <= 0.5)])} TG(mixed VF>0.5, hidden) {rng(q['TG'][~mg[i] & (q['VF'] > 0.5)])} TL(VF>0.5) {rng(q['TL'][~ml[i]])}")
    S.cbar(1.35, 0.3, 2.9, ng, GAS, r"$T_g$ [K]", 5); S.cbar(5.75, 0.3, 2.9, nl, LIQ, r"$T_l$ [K]", 3)
    S.save("still")


# ---------------------------------------------------------------- 2-4. one-dimensional runs as space-time strips

NS, SH, SG = 4, 1.0, 0.16  # strips per panel, strip height and gap in axis units


def strips(ax, rows, key, norm, cmap, iface, liquid=None):
    """One panel: each row (time, edges [mm], fields) is a horizontal strip, earliest on top."""
    for i, r in enumerate(rows):
        y0 = (NS-1-i)*(SH+SG); ye = np.array([y0, y0+SH]); xe = r["xeU"] if key == "U" else r["xe"]
        a, VF = r[key], r["VF"]
        if key == "U":
            show(ax, xe, ye, a[None, :], np.zeros((1, a.size), bool), norm, cmap)
        elif liquid is None:
            show(ax, xe, ye, a[None, :], (VF > 0.999999)[None, :], norm, cmap)
        else:
            show(ax, xe, ye, a[None, :], (VF > 0.5)[None, :], norm, cmap)
            show(ax, xe, ye, r[liquid[0]][None, :], ~(VF > 0.5)[None, :], liquid[1], LIQ)
        ax.add_patch(Rectangle((xe[0], y0), xe[-1]-xe[0], SH, fill=False, ec=MUTED, lw=0.5, zorder=3, clip_on=False))
        ax.plot([r["xI"]]*2, [y0, y0+SH], color=iface, lw=1.2, zorder=4)


def strip_axes(ax, rows, xmax, left, bottom, xticks):
    ax.set(xlim=(0, xmax), ylim=(0, NS*SH+(NS-1)*SG), xticks=xticks)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_yticks([(NS-1-i)*(SH+SG)+0.5*SH for i in range(NS)], [rf"${round(r['t']*1e3, 3):g}$" for r in rows])
    ax.tick_params(axis="y", length=0, labelleft=left, right=False); ax.tick_params(axis="x", direction="out", top=False, labelbottom=bottom)
    if left:
        ax.set_ylabel(r"$t$ [ms]", labelpad=2.0)
    if bottom:
        ax.set_xlabel(r"$x$ [mm]")


def profile(path, L, n=128):
    """Profile file as strip data; U is stored on the left face of each cell."""
    lines = open(path).read().split("\n")
    t = float(lines[0].split("=")[1].split()[0]); names = lines[1].split()[1:]
    d = np.array([l.split() for l in lines[2:] if l.strip()], float); assert len(d) == n
    r = dict(zip(names, d.T)); dx = L/n*1e3; r["t"] = t; r["xe"] = np.arange(n+1)*dx
    r["xeU"] = np.concatenate([[0.0], (np.arange(1, n)-0.5)*dx, [n*dx]]); r["xI"] = dx*np.sum(1.0-r["VF"]); r["file"] = path.name
    return r


def one_d_report(fig, case, rows, keys):
    for r in rows:
        gas, liq = r["VF"] <= 0.999999, r["VF"] > 0.5
        out = f"{fig} {case} {r['file']} t={r['t']*1e3:.4g} ms x_I={r['xI']:.4f} mm:"
        for k in keys:
            out += f" {k} {rng(r[k][liq] if k == 'TL' else r[k] if k == 'U' else r[k][gas])}"
        print(out)


def sym_norm(rows):
    u = max(abs(r["U"]).max() for r in rows)
    return Normalize(-u, u)


def stefan():
    casedir = EX/"stefan"/"amrviz"/"stefan_nx128"; L = float(read_input(EX/"stefan"/"input")["Domain length"])
    rows = []
    for tq in (0.826e-3, 2e-3, 3.5e-3, 5e-3):
        f, t = nearest(casedir, tq); ds = yt.load(str(f))
        g = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
        q = {k: np.array(g["boxlib", k])[:, :, 0].T for k in ("VF", "TG", "U")}
        n = q["VF"].shape[1]; dx = L/n*1e3
        r = {k: a[0] for k, a in q.items()}; r.update(t=t, xe=np.arange(n+1)*dx, xeU=np.arange(n+1)*dx, xI=dx*np.sum(1.0-q["VF"][0]), file=f.name)
        rows.append(r)
        du = np.ptp(q["U"], axis=0)
        print(f"stefan y-row spread at {f.name}: TG {np.ptp(q['TG'], axis=0).max():.3g} K, U {du.max():.3g} m/s at x={(np.argmax(du)+0.5)*dx:.3f} mm; V not stored")
    one_d_report("stefan", "stefan_nx128", rows, ("TG", "U"))
    gas = [r["TG"][r["VF"] <= 0.999999] for r in rows]; nt = Normalize(min(a.min() for a in gas), max(a.max() for a in gas)); nu = sym_norm(rows)
    Lm, G, Rm = 0.95, 0.35, 0.2; pw = (W-Lm-Rm-G)/2; ph = 1.5; top = CB_IN+LAB_IN; S = Sheet(top+ph+0.65)
    for i, (key, nrm, cm, lab, ic) in enumerate((("TG", nt, GAS, r"$T_g$ [K]", CYAN), ("U", nu, "RdBu_r", r"$u$ [m/s]", "black"))):
        x = Lm+i*(pw+G); ax = S.ax(x, top, pw, ph)
        strips(ax, rows, key, nrm, cm, ic); strip_axes(ax, rows, L*1e3, i == 0, True, np.arange(0, 1.21, 0.2))
        panel_label(ax, i); S.cbar(x+0.28*pw, 0.3, 0.68*pw, nrm, cm, lab, 5)
    S.save("stefan")


def grid_1d(name, sets, cols, L, xticks):
    """Rows: runs; columns: fields, each with one color range over both runs."""
    Lm, G, Rm = 0.95, 0.25, 0.2; nc = len(cols); pw = (W-Lm-Rm-(nc-1)*G)/nc; ph = 1.45; top = CB_IN+LAB_IN
    S = Sheet(top+len(sets)*ph+(len(sets)-1)*(LAB_IN+0.12)+0.65)
    for j, (label, rows) in enumerate(sets):
        y = top+j*(ph+LAB_IN+0.12)
        for i, c in enumerate(cols):
            ax = S.ax(Lm+i*(pw+G), y, pw, ph)
            strips(ax, rows, c["key"], c["norm"], c["cmap"], c["iface"], c.get("liquid"))
            strip_axes(ax, rows, L*1e3, i == 0, j == len(sets)-1, xticks)
            panel_label(ax, j*nc+i, label if i == 0 else None)
    for i, c in enumerate(cols):
        x = Lm+i*(pw+G)
        if c.get("liquid"):
            S.cbar(x+0.85, 0.3, 0.5*pw-0.9, c["norm"], c["cmap"], r"$T_g$ [K]", 2)
            S.cbar(x+0.5*pw+0.85, 0.3, 0.5*pw-0.9, c["liquid"][1], LIQ, r"$T_l$ [K]", 2)
        else:
            S.cbar(x+0.3*pw, 0.3, 0.66*pw, c["norm"], c["cmap"], c["label"], 3 if nc > 2 else 5)
    S.save(name)


def evap1d():
    L = float(read_input(EX/"evap_1d"/"input")["Domain length"])
    sets = []
    for tag, label in (("evap", "evaporation"), ("cond", "condensation")):
        rows = [profile(EX/"evap_1d"/"monitor"/f"{tag}_nx128_profile_{i}.txt", L) for i in range(4)]
        one_d_report("evap1d", tag, rows, ("TG", "Yv", "U")); sets.append((label, rows))
    all_rows = [r for _, rows in sets for r in rows]; gas = [r["TG"][r["VF"] <= 0.999999] for r in all_rows]
    cols = [dict(key="TG", norm=Normalize(min(a.min() for a in gas), max(a.max() for a in gas)), cmap=GAS, label=r"$T_g$ [K]", iface=CYAN),
            dict(key="Yv", norm=Normalize(0.0, 0.7), cmap="viridis", label=r"$Y_v$", iface=CYAN),
            dict(key="U", norm=sym_norm(all_rows), cmap="RdBu_r", label=r"$u$ [m/s]", iface="black")]
    print(f"evap1d max gas Yv {max(r['Yv'][r['VF'] <= 0.999999].max() for r in all_rows):.9f} (scale top 0.7)")
    grid_1d("evap1d", sets, cols, L, range(0, 6))


def stefan_cond():
    L = float(read_input(EX/"stefan_cond_liq"/"input")["Domain length"])
    sets = []
    for tag, label in (("hot", "hot"), ("cold", "cold")):
        rows = [profile(EX/"stefan_cond_liq"/"monitor"/f"{tag}_nx128_profile_{i}.txt", L) for i in (0, 2, 4, 6)]
        one_d_report("stefan_cond", tag, rows, ("TG", "TL", "U")); sets.append((label, rows))
    all_rows = [r for _, rows in sets for r in rows]
    tg = [r["TG"][r["VF"] <= 0.5] for r in all_rows]; tl = [r["TL"][r["VF"] > 0.5] for r in all_rows]
    nl = Normalize(min(a.min() for a in tl), max(a.max() for a in tl))
    cols = [dict(key="TG", norm=Normalize(min(a.min() for a in tg), max(a.max() for a in tg)), cmap=GAS, iface=CYAN, liquid=("TL", nl)),
            dict(key="U", norm=sym_norm(all_rows), cmap="RdBu_r", label=r"$u$ [m/s]", iface="black")]
    grid_1d("stefan_cond", sets, cols, L, range(0, 5))


# ---------------------------------------------------------------- 5-6. evaporating drop in quiescent gas

def d2fig(name, case, inputname, times, yvlim):
    s = read_input(DROP/inputname); R0, Tsh = float(s["Drop radius"]), float(s["Temperature shift"])
    data = []
    for tq in times:
        f, t = nearest(DROP/"amrviz"/case, tq); ds = yt.load(str(f))
        R = float(ds.domain_right_edge[0])
        xe, ye, q = plane(ds, (0, R, 0, R), ("VF", "TG", "TL", "Yv", "Umag", "U", "V", "W"))
        VF = q["VF"]; dx = xe[1]-xe[0]
        rx, rd = dx*VF[0].sum(), np.sqrt(2.0)*dx*np.diag(VF).sum()
        print(f"{name} {case} {f.name} t={t*1e6:.4g} us dx={dx*1e6:.3g} um: R along x {rx*1e6:.2f} um (R/R0 {rx/R0:.4f}), along diagonal {rd*1e6:.2f} um ({rd/R0:.4f}), diag/x {rd/rx if rx > 0 else np.nan:.4f}; max VF {VF.max():.3f}; "
              f"x-y swap asymmetry: VF {np.abs(VF-VF.T).max():.2g}, Umag {np.abs(q['Umag']-q['Umag'].T).max():.2g} m/s; max|Umag-|UVW|| {np.abs(q['Umag']-np.sqrt(q['U']**2+q['V']**2+q['W']**2)).max():.2g}")
        q = {k: mirror_x(mirror_y(a)) for k, a in q.items()}
        data.append((f, t, edges2(xe)/R0, edges2(ye)/R0, q))
    Rw = data[0][2][-1]
    gm = [(d[4]["VF"] > 0.999999) | (d[4]["TG"] <= 0) for d in data]; lm = [~(d[4]["VF"] > 0.5) for d in data]
    TG = [d[4]["TG"]-Tsh for d in data]; TL = [d[4]["TL"]-Tsh for d in data]; Y = [d[4]["Yv"] for d in data]
    ng = Normalize(min(a[~m & (d[4]["VF"] <= 0.5)].min() for a, m, d in zip(TG, gm, data)), max(a[~m & (d[4]["VF"] <= 0.5)].max() for a, m, d in zip(TG, gm, data)))
    has_l = [a[~m] for a, m in zip(TL, lm) if (~m).any()]
    nl = Normalize(min(a.min() for a in has_l), max(a.max() for a in has_l))
    ny = LogNorm(*yvlim); umax = max(d[4]["Umag"].max() for d in data); nu = Normalize(0.0, np.ceil(umax*20)/20)
    L, G, Rm = 0.85, 0.15, 0.2; pw = (W-L-Rm-2*G)/3; block = CB_IN+LAB_IN; step = block+pw+0.14; S = Sheet(block+2*step+pw+0.6)
    for i, (f, t, xe, ye, q) in enumerate(data):
        for j in range(3):
            ax = S.ax(L+i*(pw+G), j*step+block, pw, pw)
            if j == 0:
                show(ax, xe, ye, TG[i], gm[i], ng, GAS); show(ax, xe, ye, TL[i], lm[i], nl, LIQ)
            elif j == 1:
                show(ax, xe, ye, np.clip(Y[i], yvlim[0], None), gm[i], ny, "viridis")
            else:
                show(ax, xe, ye, q["Umag"], np.zeros(q["VF"].shape, bool), nu, "cividis")
            interface(ax, xe, ye, q["VF"])
            finish(ax, (-Rw, Rw), (-Rw, Rw), i == 0, j == 2, r"$x/R_0$", r"$y/R_0$"); ax.set_aspect("equal"); ax.set_xticks(range(-1, 2)); ax.set_yticks(range(-1, 2))
            tl = rf"$t={t*1e6:.3g}$ $\mu$s" if times[-1] < 1e-3 else rf"$t={t*1e3:.3g}$ ms"
            panel_label(ax, 3*j+i, tl if j == 0 else None)
        g = ~gm[i]
        print(f"   TG-shift(gas, VF<=0.5) {rng(TG[i][g & (q['VF'] <= 0.5)])} TL-shift(VF>0.5) {rng(TL[i][~lm[i]])} Yv(gas) {rng(Y[i][g])} Umag(all) {rng(q['Umag'])} Umag(gas) {rng(q['Umag'][g])}; gas cells below Yv floor {100*np.mean(Y[i][g] < yvlim[0]):.1f} %")
    assert max(a[~m].max() for a, m in zip(Y, gm)) <= yvlim[1], "Yv saturates"
    S.cbar(1.35, 0.3, 2.9, ng, GAS, r"$T_g$ [K]", 5); S.cbar(5.75, 0.3, 2.9, nl, LIQ, r"$T_l$ [K]", 4)
    S.cbar(2.2, step+0.3, 5.6, ny, "viridis", r"$Y_v$")
    S.cbar(2.2, 2*step+0.3, 5.6, nu, "cividis", r"$|\bm{u}|$ [m/s]", 8)
    S.save(name)


def d2():
    d2fig("d2", "drp_b16_l2", "input", (20e-6, 70e-6, 140e-6), (1e-3, 0.8))


def d2_X30():
    d2fig("d2_X30", "drp_b16_l1_X30", "input_X30", (0.5e-3, 2e-3, 3.5e-3), (0.08, 0.75))


# ---------------------------------------------------------------- 7-9. drop in a stream

XW, YW = (-1.5, 5.0), 2.0


def stream_load(case):
    s = read_input(STREAM/f"input_{case}"); g = lambda k: float(s[k]); D = g("Drop diameter")
    U = g("Mach number")*np.sqrt(g("GammaA")*(g("GammaA")-1)*g("Air cv")*g("Gas temperature"))
    f, t = nearest(STREAM/"amrviz"/case); ds = yt.load(str(f))
    names = ("VF", "TG", "U", "V", "W", "Umag")+(("Yv",) if ("boxlib", "Yv") in ds.field_list else ())
    xe, ye, q = plane(ds, (XW[0]*D, XW[1]*D, 0, YW*D), names)
    # Volume centroid of the liquid over all leaf cells
    ad = ds.all_data(); w = np.array(ad["boxlib", "VF"])*np.array(ad["index", "cell_volume"]); xc_drop = np.sum(w*np.array(ad["index", "x"]))/w.sum()/D
    # Axis row (first cells above y=z=0) over the whole domain length
    xa, _, a = plane(ds, (float(ds.domain_left_edge[0]), float(ds.domain_right_edge[0]), 0, float(xe[1]-xe[0])*0.999), ("VF", "U"))
    xa = mid(xa)/D; VF, u = a["VF"][0], a["U"][0]
    liq = np.nonzero(VF > 0.5)[0]; dxD = xa[1]-xa[0]; rear = xa[liq[-1]]+0.5*dxD
    rev = (u < 0) & (VF < 0.5) & (xa > rear)
    msg = "none"
    if rev.any():
        idx = np.nonzero(rev)[0]; k = idx[0]
        while k+1 < len(u) and rev[k+1]:
            k += 1
        msg = f"x/D {xa[idx[0]]-0.5*dxD:.2f} to {xa[k]+0.5*dxD:.2f}, i.e. ends {xa[k]+0.5*dxD-rear:.2f} D behind the rear; min U {u[rev].min()/U:.3f} U_inf; furthest reversed cell at {xa[idx[-1]]+0.5*dxD-rear:.2f} D"
    print(f"{case} {f.name} t={t:.5e} s tU/D={t*U/D:.2f} U_inf={U:.2f} m/s: drop centroid x/D={xc_drop:.4f}, rear on axis x/D={rear:.2f}; reversed flow on axis: {msg}")
    q = {k: mirror_y(v, -1.0 if k == "V" else 1.0) for k, v in q.items()}
    return dict(case=case, f=f, t=t, tU=t*U/D, U=U, Re=g("Reynolds number"), xe=xe/D, ye=edges2(ye)/D, q=q)


def stream_fig(name, cases, cols, yvlim=None):
    data = [stream_load(c) for c in cases]; nc, nr = len(cols), len(data)
    for d in data:
        q = d["q"]; d["gm"] = (q["VF"] > 0.999999) | (q["TG"] <= 0); d["s"] = q["Umag"]/d["U"]
    norms = {"U": Normalize(0.0, np.ceil(max(d["s"].max() for d in data)*10)/10),
             "TG": Normalize(min(d["q"]["TG"][~d["gm"]].min() for d in data), max(d["q"]["TG"][~d["gm"]].max() for d in data))}
    cmaps = {"U": "cividis", "TG": GAS, "Yv": "viridis"}; labels = {"U": r"$|\bm{u}|/U$", "TG": r"$T_g$ [K]", "Yv": r"$Y_v$"}
    if yvlim:
        norms["Yv"] = LogNorm(*yvlim)
        assert max(d["q"]["Yv"][~d["gm"]].max() for d in data) <= yvlim[1], "Yv saturates"
    L, G, Rm = 0.85, 0.15, 0.2; pw = (W-L-Rm-(nc-1)*G)/nc; ph = pw*2*YW/(XW[1]-XW[0]); top = CB_IN+LAB_IN
    rs = ph+LAB_IN+0.1; S = Sheet(top+(nr-1)*rs+ph+0.6)
    for j, d in enumerate(data):
        q, xe, ye = d["q"], d["xe"], d["ye"]; y = top+j*rs
        for i, c in enumerate(cols):
            ax = S.ax(L+i*(pw+G), y, pw, ph)
            if c == "U":
                show(ax, xe, ye, d["s"], np.zeros(q["VF"].shape, bool), norms[c], cmaps[c])
                xc, yc = mid(xe), mid(ye)
                ax.streamplot(np.linspace(xc[0], xc[-1], xc.size), np.linspace(yc[0], yc[-1], yc.size), q["U"], q["V"], color=(1, 1, 1, 0.65), linewidth=0.5, arrowsize=0.6, density=(1.9, 0.9) if nc == 2 else (1.0, 0.7), zorder=2)
            elif c == "TG":
                show(ax, xe, ye, q["TG"], d["gm"], norms[c], cmaps[c])
            else:
                show(ax, xe, ye, np.clip(q["Yv"], yvlim[0], None), d["gm"], norms[c], cmaps[c])
            interface(ax, xe, ye, q["VF"])
            finish(ax, XW, (-YW, YW), i == 0, j == nr-1, r"$x/D$", r"$y/D$"); ax.set_aspect("equal"); ax.set_xticks(range(-1, 6)); ax.set_yticks(range(-2, 3))
            panel_label(ax, j*nc+i, rf"$\mathrm{{Re}}={d['Re']:.0f}$" if i == 0 else None)
        g = ~d["gm"]; x = mid(xe)
        out = f"   {d['case']} {d['f'].name} window: |u|/U(all) {rng(d['s'])} |u|/U(gas) {rng(d['s'][g])} TG(gas, VF<=0.999999) {rng(q['TG'][g])} TG(gas, VF<1e-6) {rng(q['TG'][q['VF'] < 1e-6])}; max|Umag-|UVW|| {np.abs(q['Umag']-np.sqrt(q['U']**2+q['V']**2+q['W']**2)).max():.2g}"
        if "Yv" in q:
            out += f" Yv(gas) {rng(q['Yv'][g])}"
        print(out)
    for i, c in enumerate(cols):
        x = L+i*(pw+G)
        S.cbar(x+0.3*pw, 0.3, 0.66*pw, norms[c], cmaps[c], labels[c], 5 if nc == 2 else 3)
    S.save(name)


def stream_heat():
    stream_fig("stream_heat", ("Re100_cpd25_res_cf", "Re1000_cpd25_mod_cf"), ("U", "TG"))


def stream():
    stream_fig("stream", ("Re100_cpd25_res_cfm", "Re1000_cpd25_mod_cfm", "Re10000_cpd10_mod_cfm"), ("U", "TG"))


def hot():
    stream_fig("hot", ("Re100_cpd10_mod_cfm_hot", "Re1000_cpd10_mod_cfm_hot"), ("U", "TG", "Yv"), (1e-3, 0.16))


FIGS = dict(still=still, stefan=stefan, evap1d=evap1d, stefan_cond=stefan_cond, d2=d2, d2_X30=d2_X30, stream_heat=stream_heat, stream=stream, hot=hot)

if __name__ == "__main__":
    for n in sys.argv[1:] or FIGS:
        FIGS[n]()
