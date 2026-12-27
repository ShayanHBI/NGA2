"""Evaporating drop in a stream: Sherwood number in time against Ranz-Marshall and Whitaker, and the vapor field on the symmetry plane, one row per Reynolds number.
Usage: python -I plot_Sh.py [cases, default Re1000_cpd10_mod_cfm]  ->  Sh_Re<Re>.pdf (Sh.pdf for several Re), window means on stdout. The field of a row is that of its first case."""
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
INK = "#333333"; MUTED = "#8a8a8a"; MARKERS = {("mod", 10): "o", ("res", 10): "s", ("mod", 25): "D", ("res", 25): "^"}; NBIN = 14
COLORS = {("res", 10): 0.0, ("res", 25): 0.29, ("mod", 10): 0.58, ("mod", 25): 0.88}  # keys in legend order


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
    Re, Sc, Pr = g("Reynolds number"), g("Schmidt number"), g("Prandtl number")
    h = lambda T: g("Vapor q")-g("Liquid q")+(g("GammaV")*g("Vapor cv")-g("GammaL")*g("Liquid cv"))*T  # latent heat
    return dict(D=D, U=U, Re=Re, rhoD=rho*U*D/Re/Sc, ys=ys, ref=2+0.6*Re**0.5*Sc**(1/3), refPr=2+0.6*Re**0.5*Pr**(1/3), whit=2+(0.4*Re**0.5+0.06*Re**(2/3))*Sc**0.4, whitPr=2+(0.4*Re**0.5+0.06*Re**(2/3))*Pr**0.4,
                k=rho*U*D/Re*g("GammaA")*g("Air cv")/Pr, Tinf=T, cpl=g("GammaL")*g("Liquid cv"), h=h)


def sherwood(case, s, edges):
    """Mean Sh between the edges (in D/U): evaporated mass of the quarter drop times 4, over pi*D*rho_g*D_v*ln(1+B), B at the mean liquid temperature."""
    m = np.loadtxt(HERE/"monitor"/f"{case}_massstep", skiprows=2); n = np.loadtxt(HERE/"monitor"/f"{case}_nusselt", skiprows=2)
    t = m[:, 0]*s["U"]/s["D"]; edges = edges[edges <= t[-1]*(1+1e-6)]; i = [np.argmin(abs(t-e)) for e in edges]
    TL = np.interp(m[:, 0], n[n[:, 12] > 0, 1], n[n[:, 12] > 0, 12]); out = []
    for a, b in zip(i[:-1], i[1:]):
        Y = s["ys"](TL[a:b+1].mean())
        out.append((0.5*(t[a]+t[b]), 4*(m[b, 3]-m[a, 3])/(m[b, 0]-m[a, 0])/(np.pi*s["D"]*s["rhoD"]*np.log(1/(1-Y)))))
    return np.array(out), t[-1]


def liquid_frames(case, a, b):
    """Time and mean liquid temperature (mass-weighted) of the field outputs nearest the times a and b. The monitored mean is written to 0.001 K, as large as the warming."""
    F = sorted((HERE/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1])); DS = [yt.load(str(f)) for f in F]; tf = np.array([float(d.current_time) for d in DS]); out = []
    for e in (a, b):
        ds = DS[int(np.argmin(abs(tf-e)))]; M = MT = 0.0
        for gr in ds.index.grids:
            if gr.Level == ds.index.max_level:
                VF, TL, RL = (np.array(gr["boxlib", v]) for v in ("VF", "TL", "RHOL")); w = np.where(VF > 1e-9, VF*RL, 0.0); M += w.sum(); MT += (w*np.where(VF > 1e-9, TL-300.0, 0.0)).sum()
        out.append((float(ds.current_time), 300.0+MT/M))
    return out


def nusselt(case, s, a, b):
    """Mean Nu between a and b (in D/U) from the energy balance of the drop: latent heat of the evaporated mass plus the sensible heating of the liquid, between the field outputs nearest a and b."""
    m, c = (np.loadtxt(HERE/"monitor"/f"{case}_{k}", skiprows=2) for k in ("massstep", "conservation")); t = m[:, 0]; tau = t*s["U"]/s["D"]
    if tau[-1] < b*(1-1e-6):
        return np.nan
    (ta, Ta), (tb, Tb) = liquid_frames(case, a*s["D"]/s["U"], b*s["D"]/s["U"]); Tm = 0.5*(Ta+Tb); ml = np.interp(0.5*(ta+tb), c[:, 1], c[:, 3])
    Q = 4*(np.diff(np.interp([ta, tb], t, m[:, 3]))[0]*s["h"](Tm)+ml*s["cpl"]*(Tb-Ta))/(tb-ta)
    return Q/(np.pi*s["D"]*s["k"]*(s["Tinf"]-Tm))


S = {c: setup(c) for c in cases}; rows = [[c for c in cases if S[c]["Re"] == r] for r in sorted({s["Re"] for s in S.values()})]; nr = len(rows)
key = lambda c: (c.split("_")[2], int(c.split("_")[1][3:]))
plt.style.use("nga2paper")
# Height and legend/colorbar space in inches
nleg = len({key(c) for c in cases})+2; H, top = (3.2, 0.17*nleg+0.15) if nr == 1 else ((2.6 if nr == 2 else 2.2)*nr+0.95, 0.95)
fig, axs = plt.subplots(nr, 2, figsize=(6.5, H), squeeze=False, gridspec_kw=dict(width_ratios=(1.0, 1.25))); handles = {}
for ir, (row, ax) in enumerate(zip(rows, axs)):
    s0 = S[row[0]]
    print(f"Re {s0['Re']:.0f}: Ranz-Marshall Sh {s0['ref']:.2f} (with Pr {s0['refPr']:.2f}), Whitaker {s0['whit']:.2f}, D/U {s0['D']/s0['U']:.4e} s")

    # (a) Sherwood number
    tend = 0.0; vmax = 0.0
    for j, c in enumerate(row):
        _, te = sherwood(c, S[c], np.array([0.0])); tend = max(tend, te)
    for j, c in enumerate(row):
        mode, n = key(c); w = tend/NBIN
        v, te = sherwood(c, S[c], np.append(0.25, (np.arange(1, NBIN+1)-(0.5*j/len(row) if j else 0.0))*w))
        col = matplotlib.colormaps["plasma"](COLORS.get((mode, n), 0.45))
        handles[(mode, n)] = ax[0].plot(v[:, 0], v[:, 1], ls="none", marker=MARKERS.get((mode, n), "v"), ms=4.4, mfc="none", mew=0.9, color=col, label=f"{'modeled' if mode == 'mod' else 'resolved'}, $D/\\Delta x={n}$")[0]
        vmax = max(vmax, v[1:, 1].max())
        q, _ = sherwood(c, S[c], np.array([0, 2, 4, 6, 8, te]) if te > 8 else np.linspace(0, te, 5)); print(c, "ends at %.2f D/U; Sh" % te, " ".join("%.1f:%.2f" % tuple(x) for x in q), "| last/ref-1 = %+.1f %%" % (100*(q[-1, 1]/s0["ref"]-1)))
        sh = [sherwood(c, S[c], np.array([a, b]))[0][0, 1] if te >= b*(1-1e-6) else np.nan for a, b in ((12.0, 14.0), (8.0, 16.0))]; nu = nusselt(c, S[c], 8.0, 16.0)
        print("   Sh 12-14 %.2f, Sh 8-16 %.2f, Nu 8-16 %.2f" % (*sh, nu))
        print("   to R-M and Whitaker: Sh 12-14 %+.1f %+.1f %%, Nu 8-16 %+.1f %+.1f %%" % tuple(100*(x-1) for x in (sh[0]/s0["ref"], sh[0]/s0["whit"], nu/s0["refPr"], nu/s0["whitPr"])))
        print("   Sh/RM(Sc): 12-14 %.3f, 8-16 %.3f | Nu 8-16/RM(Pr) %.3f, Nu 8-16/RM(Sc) %.3f" % (sh[0]/s0["ref"], sh[1]/s0["ref"], nu/s0["refPr"], nu/s0["ref"]))
    handles["rm"] = ax[0].axhline(s0["ref"], color=INK, lw=1.0, zorder=1, label="Ranz--Marshall")
    handles["wh"] = ax[0].axhline(s0["whit"], color=MUTED, ls="--", lw=1.0, zorder=1, label="Whitaker")
    ax[0].set(xlabel=r"$tU/D$", ylabel=r"$\mathrm{Sh}$", xlim=(0, 20.5), ylim=(0, max(1.7*s0["ref"], 1.05*vmax))); ax[0].xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))
    ax[0].text(0.05, 0.07, rf"$\mathrm{{Re}}={s0['Re']:.0f}$", transform=ax[0].transAxes, ha="left", va="bottom")

    # (b) Vapor mass fraction in the first cell layer above z=0, last frame
    f = sorted((HERE/"amrviz"/row[0]).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))[-1]
    ds = yt.load(str(f)); D = s0["D"]; lv = ds.index.max_level; dx = float(ds.domain_width[0])/(ds.domain_dimensions[0]*2**lv)
    x0, x1, y1 = -1.5*D, 5.0*D, 2.0*D; lo = float(ds.domain_left_edge[0]); i0 = int(round((x0-lo)/dx)); nx = int(round((x1-x0)/dx)); ny = int(round(y1/dx))
    g = ds.covering_grid(lv, left_edge=[lo+i0*dx, 0.0, 0.0], dims=[nx, ny, 1])
    Y, VF = np.array(g["boxlib", "Yv"])[:, :, 0].T, np.array(g["boxlib", "VF"])[:, :, 0].T
    xe = (lo+(i0+np.arange(nx+1))*dx)/D; ye = np.arange(ny+1)*dx/D; xc, yc = 0.5*(xe[1:]+xe[:-1]), 0.5*(ye[1:]+ye[:-1])
    Y = np.ma.masked_where(VF > 0.999999, np.clip(Y, 1e-4, None)); m = lambda a: np.concatenate([a[::-1], a])
    im = ax[1].pcolormesh(xe, np.concatenate([-ye[::-1], ye[1:]]), np.ma.concatenate([Y[::-1], Y]), norm=LogNorm(1e-4, 3e-2), cmap="viridis", rasterized=True)
    ax[1].contour(xc, np.concatenate([-yc[::-1], yc]), m(VF), levels=[0.5], colors="#00d5ff", linewidths=0.8)
    ax[1].set_facecolor("white"); ax[1].set(xlabel=r"$x/D$", ylabel=r"$y/D$", aspect="equal")
    print("field: %s/%s, t U/D = %.2f, max Yv %.4f, saturation %.4f" % (row[0], f.name, float(ds.current_time)*s0["U"]/D, Y.max(), s0["ys"](299.97)))
    for a, l in zip(ax, "abcdefghij"[2*ir:2*ir+2]):
        a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.6, h_pad=1.4, rect=(0.0, 0.0, 1.0, 1.0-top/H))
# Sh panels at the height of the field panels
for ax in axs:
    ax[1].apply_aspect(); p, q = ax[1].get_position(), ax[0].get_position(); ax[0].set_position([q.x0, p.y0, q.width, p.height])
p, q = axs[0, 1].get_position(), axs[0, 0].get_position(); cax = fig.add_axes([p.x0, p.y1+0.32/H, p.width, 0.13/H]); cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cax.xaxis.set_ticks_position("top"); cb.ax.text(-0.03, 0.5, r"$Y_v$", transform=cax.transAxes, ha="right", va="center")
# One Re: one column; several: resolved and Ranz-Marshall in the first row, modeled and Whitaker in the second
order = (*COLORS, "rm", "wh") if nr == 1 else (("res", 10), ("res", 25), "rm", ("mod", 10), ("mod", 25), "wh")
h = [handles[k] for k in order if k in handles]
if nr == 1:
    fig.legend(handles=h, loc="lower center", ncol=1, bbox_to_anchor=(0.5*(q.x0+q.x1), q.y1+0.22/H), handletextpad=0.5, columnspacing=1.2)
else:
    nc = 3; h = [x for i in range(nc) for x in h[i::nc]]  # matplotlib fills by column
    fig.legend(handles=h, loc="upper center", ncol=nc, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = HERE/(f"Sh_Re{S[cases[0]]['Re']:.0f}.pdf" if nr == 1 else "Sh.pdf"); fig.savefig(out); print("wrote", out)
