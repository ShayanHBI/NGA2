"""Evaporating drop in a stream: Sherwood number in time against Ranz-Marshall, and the vapor field on the symmetry plane.
Usage: python -I plot_Sh.py [cases of one Reynolds number, default Re1000_cpd10_mod_cfm]  ->  Sh_Re<Re>.pdf, window means on stdout. The field is that of the first case."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import LogNorm
from scipy.optimize import brentq
import yt

HERE = Path(__file__).resolve().parent
cases = sys.argv[1:] or ["Re1000_cpd10_mod_cfm"]
yt.set_log_level("error")
INK = "#333333"; MARKERS = {("mod", 10): "o", ("res", 10): "s", ("mod", 25): "D", ("res", 25): "^"}; NBIN = 14


def read_input(case):
    d = {}
    for l in open(HERE/f"input_{case}"):
        l = l.split("#")[0]
        if ":" in l:
            k, v = l.split(":", 1); d[k.strip()] = v.strip()
    return d


def setup(case):
    """Stream properties of simulation.f90, and the saturated vapor mass fraction (equal Gibbs energies of the NASG liquid and the vapor)."""
    s = read_input(case); g = lambda k: float(s[k]); p, T, D = g("Gas pressure"), g("Gas temperature"), g("Drop diameter")
    Ra, Rv = (g("GammaA")-1)*g("Air cv"), (g("GammaV")-1)*g("Vapor cv"); rho = p/(Ra*T); U = g("Mach number")*np.sqrt(g("GammaA")*Ra*T)
    gibbs = lambda ga, cv, pinf, b, q, qp, T, P: (ga*cv-qp)*T-cv*T*np.log(T**ga/(P+pinf)**(ga-1))+b*P+q
    gl = lambda T: gibbs(g("GammaL"), g("Liquid cv"), g("Liquid pinf"), g("Liquid covolume"), g("Liquid q"), g("Liquid qp"), T, p)

    def ys(T):
        x = brentq(lambda P: gibbs(g("GammaV"), g("Vapor cv"), 0.0, 0.0, g("Vapor q"), g("Vapor qp"), T, P)-gl(T), 1.0, 5e6)/p
        return x/Rv/(x/Rv+(1-x)/Ra)
    Re, Sc = g("Reynolds number"), g("Schmidt number")
    return dict(D=D, U=U, Re=Re, rhoD=rho*U*D/Re/Sc, ys=ys, ref=2+0.6*Re**0.5*Sc**(1/3))


def sherwood(case, s, edges):
    """Mean Sh between the edges (in D/U): evaporated mass of the quarter drop times 4, over pi*D*rho_g*D_v*ln(1+B), B at the mean liquid temperature."""
    m = np.loadtxt(HERE/"monitor"/f"{case}_massstep", skiprows=2); n = np.loadtxt(HERE/"monitor"/f"{case}_nusselt", skiprows=2)
    t = m[:, 0]*s["U"]/s["D"]; edges = edges[edges <= t[-1]*(1+1e-6)]; i = [np.argmin(abs(t-e)) for e in edges]
    TL = np.interp(m[:, 0], n[n[:, 12] > 0, 1], n[n[:, 12] > 0, 12]); out = []
    for a, b in zip(i[:-1], i[1:]):
        Y = s["ys"](TL[a:b+1].mean())
        out.append((0.5*(t[a]+t[b]), 4*(m[b, 3]-m[a, 3])/(m[b, 0]-m[a, 0])/(np.pi*s["D"]*s["rhoD"]*np.log(1/(1-Y)))))
    return np.array(out), t[-1]


S = {c: setup(c) for c in cases}; s0 = S[cases[0]]
if len({s["Re"] for s in S.values()}) > 1:
    raise SystemExit("cases of one Reynolds number only")
print(f"Re {s0['Re']:.0f}: Ranz-Marshall Sh {s0['ref']:.2f}, D/U {s0['D']/s0['U']:.4e} s")
plt.style.use("nga2paper")
fig, ax = plt.subplots(1, 2, figsize=(6.5, 3.2), gridspec_kw=dict(width_ratios=(1.0, 1.25)))

# (a) Sherwood number
tend = 0.0
for j, c in enumerate(cases):
    _, te = sherwood(c, S[c], np.array([0.0])); tend = max(tend, te)
for j, c in enumerate(cases):
    _, cpd, mode, _ = c.split("_"); n = int(cpd[3:]); w = tend/NBIN
    v, te = sherwood(c, S[c], np.append(0.25, (np.arange(1, NBIN+1)-(0.5*j/len(cases) if j else 0.0))*w))
    col = matplotlib.colormaps["plasma"](0.88*j/max(len(cases)-1, 1))
    ax[0].plot(v[:, 0], v[:, 1], ls="none", marker=MARKERS.get((mode, n), "v"), ms=4.4, mfc="none", mew=0.9, color=col, label=f"{'modeled' if mode == 'mod' else 'resolved'}, $D/\\Delta x={n}$")
    q, _ = sherwood(c, S[c], np.array([0, 2, 4, 6, 8, te]) if te > 8 else np.linspace(0, te, 5)); print(c, "ends at %.2f D/U; Sh" % te, " ".join("%.1f:%.2f" % tuple(x) for x in q), "| last/ref-1 = %+.1f %%" % (100*(q[-1, 1]/s0["ref"]-1)))
ax[0].axhline(s0["ref"], color=INK, lw=1.0, zorder=1, label="Ranz--Marshall")
ax[0].set(xlabel=r"$tU/D$", ylabel=r"$\mathrm{Sh}$", xlim=(0, None), ylim=(0, 2.5*s0["ref"])); ax[0].xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))

# (b) Vapor mass fraction in the first cell layer above z=0, last frame
f = sorted((HERE/"amrviz"/cases[0]).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))[-1]
ds = yt.load(str(f)); D = s0["D"]; lv = ds.index.max_level; dx = float(ds.domain_width[0])/(ds.domain_dimensions[0]*2**lv)
x0, x1, y1 = -1.5*D, 5.0*D, 2.0*D; lo = float(ds.domain_left_edge[0]); i0 = int(round((x0-lo)/dx)); nx = int(round((x1-x0)/dx)); ny = int(round(y1/dx))
g = ds.covering_grid(lv, left_edge=[lo+i0*dx, 0.0, 0.0], dims=[nx, ny, 1])
Y, VF = np.array(g["boxlib", "Yv"])[:, :, 0].T, np.array(g["boxlib", "VF"])[:, :, 0].T
xe = (lo+(i0+np.arange(nx+1))*dx)/D; ye = np.arange(ny+1)*dx/D; xc, yc = 0.5*(xe[1:]+xe[:-1]), 0.5*(ye[1:]+ye[:-1])
Y = np.ma.masked_where(VF > 0.999999, np.clip(Y, 1e-4, None)); m = lambda a: np.concatenate([a[::-1], a])
im = ax[1].pcolormesh(xe, np.concatenate([-ye[::-1], ye[1:]]), np.ma.concatenate([Y[::-1], Y]), norm=LogNorm(1e-4, 3e-2), cmap="viridis", rasterized=True)
ax[1].contour(xc, np.concatenate([-yc[::-1], yc]), m(VF), levels=[0.5], colors="#00d5ff", linewidths=0.8)
ax[1].set_facecolor("white"); ax[1].set(xlabel=r"$x/D$", ylabel=r"$y/D$", aspect="equal")
print("field: %s, t U/D = %.2f, max Yv %.4f, saturation %.4f" % (f.name, float(ds.current_time)*s0["U"]/D, Y.max(), s0["ys"](299.97)))
for a, l in zip(ax, "ab"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.6, rect=(0.0, 0.0, 1.0, 0.80))
p = ax[1].get_position(); cax = fig.add_axes([p.x0, p.y1+0.10, p.width, 0.13/3.2]); cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cax.xaxis.set_ticks_position("top"); cb.ax.text(-0.03, 0.5, r"$Y_v$", transform=cax.transAxes, ha="right", va="center")
h, l = ax[0].get_legend_handles_labels(); q = ax[0].get_position(); fig.legend(h, l, loc="lower center", ncol=1, bbox_to_anchor=(0.5*(q.x0+q.x1), q.y1+0.07), handletextpad=0.5, columnspacing=1.2)
out = HERE/f"Sh_Re{s0['Re']:.0f}.pdf"; fig.savefig(out); print("wrote", out)
