"""Evaporating drop in an 800 K stream: film Nusselt and Sherwood numbers in time against Renksizbulut and Yuen 1983 (eq. 13) and Renksizbulut et al. 1991 (eq. 22), and the gas temperature and vapor on the symmetry plane.
Usage: python -I plot_hot.py  ->  hot.pdf, window means on stdout."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from scipy.optimize import brentq
import yt

HERE = Path(__file__).resolve().parent
CASES = ["Re100_cpd10_mod_cfm_hot", "Re1000_cpd10_mod_cfm_hot"]; FIELD = CASES[1]
INK = "#333333"; MUTED = "#8a8a8a"; COL = [matplotlib.colormaps["plasma"](x) for x in (0.0, 0.58)]; MARK = ["o", "D"]
yt.set_log_level("error")


def setup(case):
    """Stream properties of simulation.f90, saturated vapor mass fraction (equal Gibbs energies) and film state (r=1/2)."""
    s = {}
    for l in open(HERE/f"input_{case}"):
        l = l.split("#")[0]
        if ":" in l:
            k, v = l.split(":", 1); s[k.strip()] = v.strip()
    g = lambda k: float(s[k]); p, T, D = g("Gas pressure"), g("Gas temperature"), g("Drop diameter"); cpa, cpv = g("GammaA")*g("Air cv"), g("GammaV")*g("Vapor cv")
    Ra, Rv = (g("GammaA")-1)*g("Air cv"), (g("GammaV")-1)*g("Vapor cv"); rho = p/(Ra*T); U = g("Mach number")*np.sqrt(g("GammaA")*Ra*T)
    gibbs = lambda ga, cv, pinf, b, q, qp, T, P: (ga*cv-qp)*T-cv*T*np.log(T**ga/(P+pinf)**(ga-1))+b*P+q
    gl = lambda T: gibbs(g("GammaL"), g("Liquid cv"), g("Liquid pinf"), g("Liquid covolume"), g("Liquid q"), g("Liquid qp"), T, p)

    def ys(T):
        x = brentq(lambda P: gibbs(g("GammaV"), g("Vapor cv"), 0.0, 0.0, g("Vapor q"), g("Vapor qp"), T, P)-gl(T), 1.0, 5e6)/p
        return x/Rv/(x/Rv+(1-x)/Ra)
    n, Ts = g("Sutherland exponent"), g("Sutherland temperature"); mu = lambda t: (t/T)**n*(T+Ts)/(t+Ts)
    return dict(D=D, U=U, Re=g("Reynolds number"), Pr=g("Prandtl number"), Sc=g("Schmidt number"), T=T, mug=rho*U*D/g("Reynolds number"), mu=mu, cpa=cpa, cpv=cpv, ys=ys, cpl=g("GammaL")*g("Liquid cv"),
                h=lambda T: g("Vapor q")-g("Liquid q")+(cpv-g("GammaL")*g("Liquid cv"))*T)


def frames(case):
    return sorted((HERE/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))


def liquid(case):
    """Times and mean liquid temperatures (mass-weighted) of the field outputs."""
    out = []
    for f in frames(case):
        ds = yt.load(str(f)); M = MT = 0.0
        for gr in ds.index.grids:
            if gr.Level == ds.index.max_level:
                VF, TL, RL = (np.array(gr["boxlib", v]) for v in ("VF", "TL", "RHOL")); w = np.where(VF > 1e-9, VF*RL, 0.0); M += w.sum(); MT += (w*np.where(VF > 1e-9, TL-300.0, 0.0)).sum()
        out.append((float(ds.current_time), 300.0+MT/M))
    return np.array(out)


def exchange(case, s, F, a, b):
    """Film numbers between the times a and b: Nu_f from the latent heat of the evaporated mass and the heating of the liquid, Sh_f from the evaporated mass and B_M; and the correlations."""
    m, c = (np.loadtxt(HERE/"monitor"/f"{case}_{k}", skiprows=2) for k in ("massstep", "conservation")); i, j = (int(np.argmin(abs(F[:, 0]-e))) for e in (a, b)); (ta, Ta), (tb, Tb) = F[i], F[j]
    T = 0.5*(Ta+Tb); ev = 4*np.diff(np.interp([ta, tb], m[:, 0], m[:, 3]))[0]/(tb-ta); ml = 4*np.interp(0.5*(ta+tb), c[:, 1], c[:, 3]); Q = ev*s["h"](T)+ml*s["cpl"]*(Tb-Ta)/(tb-ta)
    Y = s["ys"](T); Yf = 0.5*Y; muf = s["mu"](0.5*(T+s["T"])); mf = s["mug"]*muf; ReM = s["Re"]/muf
    B = ((1-Yf)*s["cpa"]+Yf*s["cpv"])*(s["T"]-T)/s["h"](T); BM = Y/(1-Y); x = ReM**0.5
    # Heat conductivity of the solver: k = cp_air*mu/Pr
    Nu = Q/(np.pi*s["D"]*s["cpa"]*mf/s["Pr"]*(s["T"]-T)); Sh = ev/(np.pi*s["D"]*mf/s["Sc"]*BM)
    N0 = 2+0.57*x*s["Pr"]**(1/3); N = N0/(1+B)**0.7; dN = N*np.hypot(0.032*x*s["Pr"]**(1/3)/N0, 0.062*np.log(1+B)); S = (2+0.87*x*s["Sc"]**(1/3))/(1+BM)**0.7
    return dict(t=0.5*(ta+tb)*s["U"]/s["D"], Nu=Nu, Sh=Sh, N=N, dN=dN, N0=N0, S=S, S57=(2+0.57*x*s["Sc"]**(1/3))/(1+BM)**0.7, ReM=ReM, B=B, BM=BM, T=T, Ql=1-ev*s["h"](T)/Q)


plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.1)); (an, ash), bot = axs
for c, col, mk in zip(CASES, COL, MARK):
    s = setup(c); F = liquid(c); tq = s["D"]/s["U"]; e = np.arange(1, 21); r = [exchange(c, s, F, a*tq, (a+1)*tq) for a in e[:-1]]; q = exchange(c, s, F, 12*tq, 20*tq); t = [x["t"] for x in r]
    an.axhspan(q["N"]-q["dN"], q["N"]+q["dN"], color="0.88", lw=0, zorder=0); an.axhline(q["N"], color=INK, lw=1.0, zorder=1); an.axhline(q["N0"], color=MUTED, ls="--", lw=1.0, zorder=1)
    ash.axhline(q["S"], color=INK, lw=1.0, zorder=1)
    for ax, k in ((an, "Nu"), (ash, "Sh")):
        ax.plot(t, [x[k] for x in r], ls="none", marker=mk, ms=4.4, mfc="none", mew=0.9, color=col, label=rf"$\mathrm{{Re}}={s['Re']:.0f}$" if ax is an else None)
    print(f"{c}: 12-20 D/U Re_M {q['ReM']:.0f} T_l {q['T']:.2f} K B_f {q['B']:.3f} B_M {q['BM']:.3f} Ql/Q {q['Ql']:+.3f} | Nu_f {q['Nu']:.2f}, eq. 13 {q['N']:.2f} +- {q['dN']:.2f} ({100*(q['Nu']/q['N']-1):+.1f} %), without outflow {q['N0']:.2f} ({100*(q['Nu']/q['N0']-1):+.1f} %) | Sh_f {q['Sh']:.2f}, 1991 {q['S']:.2f} ({100*(q['Sh']/q['S']-1):+.1f} %)")
    print("   Nu_f windows", " ".join(f"{x['Nu']:.2f}" for x in r)); print("   Sh_f windows", " ".join(f"{x['Sh']:.2f}" for x in r))
for ax, yl, ym in ((an, r"$\mathrm{Nu}_f$", 28), (ash, r"$\mathrm{Sh}_f$", 28)):
    ax.set(xlabel=r"$tU/D$", ylabel=yl, xlim=(0, 20.5), ylim=(0, ym)); ax.set_xticks(range(0, 21, 4))

# Gas temperature and vapor mass fraction in the first cell layer above z=0, last frame
s = setup(FIELD); ds = yt.load(str(frames(FIELD)[-1])); D = s["D"]; lv = ds.index.max_level; dx = float(ds.domain_width[0])/(ds.domain_dimensions[0]*2**lv)
x0, x1, y1 = -1.5*D, 5.0*D, 2.0*D; lo = float(ds.domain_left_edge[0]); i0 = int(round((x0-lo)/dx)); nx = int(round((x1-x0)/dx)); ny = int(round(y1/dx))
g = ds.covering_grid(lv, left_edge=[lo+i0*dx, 0.0, 0.0], dims=[nx, ny, 1]); f = lambda k: np.array(g["boxlib", k])[:, :, 0].T
VF, TG, Y = f("VF"), f("TG"), f("Yv"); xe = (lo+(i0+np.arange(nx+1))*dx)/D; ye = np.arange(ny+1)*dx/D; xc, yc = 0.5*(xe[1:]+xe[:-1]), 0.5*(ye[1:]+ye[:-1]); mir = lambda a: np.concatenate([a[::-1], a]); liq = mir(VF) > 0.999999
ims = []
for ax, a, nrm, cm in ((bot[0], TG, Normalize(330, 800), matplotlib.colors.ListedColormap(matplotlib.colormaps["inferno"](np.linspace(0.1, 1.0, 256)))), (bot[1], np.clip(Y, 1e-3, None), LogNorm(1e-3, 0.15), "viridis")):
    ims.append(ax.pcolormesh(xe, np.concatenate([-ye[::-1], ye[1:]]), np.ma.masked_where(liq, mir(a)), norm=nrm, cmap=cm, rasterized=True))
    ax.contour(xc, np.concatenate([-yc[::-1], yc]), mir(VF), levels=[0.5], colors="#00d5ff", linewidths=0.8); ax.set_facecolor("white"); ax.set(xlabel=r"$x/D$", ylabel=r"$y/D$", aspect="equal")
G = VF < 0.999999; print("field t U/D = %.2f: T_g %.1f to %.1f K, max Y_v %.4f, saturation at T_l %.4f" % (float(ds.current_time)*s["U"]/D, TG[G & (TG > 0)].min(), TG[G].max(), Y[G].max(), s["ys"](331.4)))
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=3.6, rect=(0.0, 0.0, 1.0, 0.93))
for ax, im, l in zip(bot, ims, (r"$T_g$ [K]", r"$Y_v$")):
    ax.apply_aspect(); p = ax.get_position(); cax = fig.add_axes([p.x0+0.34*p.width, p.y1+0.10/5.1, 0.66*p.width, 0.13/5.1]); fig.colorbar(im, cax=cax, orientation="horizontal"); cax.xaxis.set_ticks_position("top"); cax.text(-0.04, 0.5, l, transform=cax.transAxes, ha="right", va="center")
for ax, l in zip(axs.flat, "abcd"):
    ax.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
h, _ = an.get_legend_handles_labels(); h += [plt.Line2D([], [], color=INK, lw=1.0, label="correlation"), plt.Line2D([], [], color=MUTED, ls="--", lw=1.0, label="without outflow")]
fig.legend(handles=h, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), frameon=False, handletextpad=0.5, columnspacing=1.8)
out = HERE/"hot.pdf"; fig.savefig(out); print("wrote", out)
