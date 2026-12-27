"""Drop in a stream: Nusselt and Sherwood numbers against the Reynolds number by mesh and gas layer, and their differences to Ranz-Marshall. NGA2 runs only.
Usage: python -I plot_NuRe.py [evaporating cases, default all finished *_cfm]  ->  NuRe.pdf, ShRe.pdf, values on stdout.
Evaporating runs: energy balance of the drop between the field outputs nearest 8 and 16 D/U, as in plot_Sh.py. Heat-only runs (_cf): exchanged heat over 1.6-2.0e-4 s, less that of the isothermal companion if it exists.
Sherwood number: evaporated mass over 12-14 D/U, as in plot_Sh.py."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from scipy.optimize import brentq
import yt

HERE = Path(__file__).resolve().parent; MON = HERE/"monitor"
yt.set_log_level("error")
INK = "#333333"; MUTED = "#8a8a8a"; PR = 0.7; SC = 0.6
# Same markers and colors as plot_Sh.py
STYLE = {("res", 10): ("s", 0.0), ("res", 25): ("^", 0.29), ("mod", 10): ("o", 0.58), ("mod", 25): ("D", 0.88)}
NAME = {"res": "resolved", "mod": "modeled"}
rm = lambda r, P: 2+0.6*r**0.5*P**(1/3)
wh = lambda r, P: 2+(0.4*r**0.5+0.06*r**(2/3))*P**0.4
load = lambda c, k: np.loadtxt(MON/f"{c}_{k}", skiprows=2)
key = lambda c: (c.split("_")[2], int(c.split("_")[1][3:]))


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


def nu_evap(case, a=8.0, b=16.0):
    """Latent heat of the evaporated mass plus the sensible heating of the liquid, over pi*D*k_g*(Tinf-<T_l>); quarter drop times 4."""
    s = dict((x.strip() for x in l.split("#")[0].split(":", 1)) for l in open(HERE/f"input_{case}") if ":" in l.split("#")[0]); g = lambda k: float(s[k])
    R, T, D = (g("GammaA")-1)*g("Air cv"), g("Gas temperature"), g("Drop diameter"); U = g("Mach number")*np.sqrt(g("GammaA")*R*T)
    kg = g("Gas pressure")/(R*T)*U*D/g("Reynolds number")*g("GammaA")*g("Air cv")/g("Prandtl number"); cpl = g("GammaL")*g("Liquid cv")
    m, c = load(case, "massstep"), load(case, "conservation"); t = m[:, 0]; tau = t*U/D
    if tau[-1] < b*(1-1e-6):
        return None
    (ta, Ta), (tb, Tb) = liquid_frames(case, a*D/U, b*D/U); Tm = 0.5*(Ta+Tb)
    h = g("Vapor q")-g("Liquid q")+(g("GammaV")*g("Vapor cv")-cpl)*Tm; ml = np.interp(0.5*(ta+tb), c[:, 1], c[:, 3])
    return g("Reynolds number"), 4*(np.diff(np.interp([ta, tb], t, m[:, 3]))[0]*h+ml*cpl*(Tb-Ta))/(tb-ta)/(np.pi*D*kg*(T-Tm))


def sh_evap(case, a=12.0, b=14.0):
    """Evaporated mass of the quarter drop times 4, over pi*D*rho_g*D_v*ln(1/(1-Y_s)), Y_s saturated at the mean liquid temperature (equal Gibbs energies of the NASG liquid and the vapor)."""
    s = dict((x.strip() for x in l.split("#")[0].split(":", 1)) for l in open(HERE/f"input_{case}") if ":" in l.split("#")[0]); g = lambda k: float(s[k])
    Ra, Rv, T, D, p = (g("GammaA")-1)*g("Air cv"), (g("GammaV")-1)*g("Vapor cv"), g("Gas temperature"), g("Drop diameter"), g("Gas pressure"); U = g("Mach number")*np.sqrt(g("GammaA")*Ra*T)
    assert g("Schmidt number") == SC and g("Prandtl number") == PR
    m, n = load(case, "massstep"), load(case, "nusselt"); tau = m[:, 0]*U/D
    if tau[-1] < b*(1-1e-6):
        return None
    i, j = (np.argmin(abs(tau-e)) for e in (a, b)); TL = np.interp(m[i:j+1, 0], n[n[:, 12] > 0, 1], n[n[:, 12] > 0, 12]).mean()
    gibbs = lambda ga, cv, pinf, b, q, qp, P: (ga*cv-qp)*TL-cv*TL*np.log(TL**ga/(P+pinf)**(ga-1))+b*P+q
    gl = gibbs(g("GammaL"), g("Liquid cv"), g("Liquid pinf"), g("Liquid covolume"), g("Liquid q"), g("Liquid qp"), p)
    x = brentq(lambda P: gibbs(g("GammaV"), g("Vapor cv"), 0.0, 0.0, g("Vapor q"), g("Vapor qp"), P)-gl, 1.0, 5e6)/p; Y = x/Rv/(x/Rv+(1-x)/Ra)
    return g("Reynolds number"), 4*(m[j, 3]-m[i, 3])/(m[j, 0]-m[i, 0])/(np.pi*p/(Ra*T)*U*D*D/g("Reynolds number")/SC*np.log(1/(1-Y)))


def nu_heat(case, t0=1.6e-4, t1=2.0e-4):
    a = load(case, "nusselt"); f = np.ones(len(a))
    if (MON/f"{case}_iso_nusselt").exists():
        b = load(f"{case}_iso", "nusselt"); n = min(len(a), len(b)); a, b = a[:n], b[:n]; f = 1-b[:, 11]/np.where(a[:, 11] == 0, np.inf, a[:, 11])
    m = (a[:, 1] >= t0) & (a[:, 1] <= t1) & (a[:, 11] != 0)
    return float(case.split("_")[0][2:]), np.mean((a[:, 13]*f)[m])


evap = sys.argv[1:] or sorted(p.name[:-9] for p in MON.glob("Re*_cfm_massstep")); heat = [c for c in ("Re100_cpd25_res_cf", "Re1000_cpd25_mod_cf") if (MON/f"{c}_nusselt").exists()]
plt.style.use("nga2paper")


def figure(name, P, pts):
    """Number `name` of the runs and the correlations with P = Pr or Sc."""
    fig, ax = plt.subplots(1, 2, figsize=(6.5, 3.25)); H = {}
    rmax = max(p[2][0] for p in pts if p[2]); r = np.logspace(np.log10(40), np.log10(2.5*rmax), 200)
    H["Ranz--Marshall"], = ax[0].plot(r, rm(r, P), color=INK, lw=1.0, zorder=1); H["Whitaker"], = ax[0].plot(r, wh(r, P), color=MUTED, lw=1.2, ls="--", zorder=1)
    ax[1].axhline(0.0, color=INK, lw=1.0, zorder=1); ax[1].plot(r, 100*(wh(r, P)/rm(r, P)-1), color=MUTED, lw=1.2, ls="--", zorder=1)
    for c, kind, v in sorted(pts, key=lambda p: (p[1], list(STYLE).index(key(p[0])))):
        if v is None:
            print(f"{c}: not finished, skipped"); continue
        Re, nu = v; k = key(c); mk, col = STYLE[k]; print(f"{c:24s} Re {Re:6.0f}  {name} {nu:6.2f}  R-M {100*(nu/rm(Re, P)-1):+6.1f} %  Whitaker {100*(nu/wh(Re, P)-1):+6.1f} %")
        st = dict(ls="none", marker=mk, ms=5.0, mfc="none", mew=1.0, color=matplotlib.colormaps["plasma"](col), zorder=3)
        if kind == "heat":
            # Without evaporation: same symbol in gray
            st.update(color=MUTED, zorder=2)
        lab = rf"{NAME[k[0]]}, $D/\Delta x={k[1]}$"+(", no evaporation" if kind == "heat" else "")
        H[lab], = ax[0].plot(Re, nu, **st); ax[1].plot(Re, 100*(nu/rm(Re, P)-1), **st)
    ax[0].set(xscale="log", yscale="log", xlim=(r[0], r[-1]), xlabel=r"$\mathrm{Re}$", ylabel=rf"$\mathrm{{{name}}}$")
    ax[1].set(xscale="log", xlim=(r[0], r[-1]), xlabel=r"$\mathrm{Re}$", ylabel=rf"$\mathrm{{{name}}}/\mathrm{{{name}}}_\text{{R--M}}-1$ (\%)")
    ax[0].yaxis.set_major_locator(matplotlib.ticker.FixedLocator([5, 10, 20, 50, 100])); ax[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g")); ax[0].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for a, l in zip(ax, "ab"):
        a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
    h, l = list(H.values()), list(H); nc = 2; nr = -(-len(h)//nc); o = [i*nc+j for j in range(nc) for i in range(nr) if i*nc+j < len(h)]
    fig.tight_layout(pad=0.6, w_pad=2.0, rect=(0.0, 0.0, 1.0, 1-(0.17*nr+0.1)/3.25))
    fig.legend([h[i] for i in o], [l[i] for i in o], loc="upper center", ncol=nc, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
    out = HERE/f"{name}Re.pdf"; fig.savefig(out); print("wrote", out)


figure("Nu", PR, [(c, "evap", nu_evap(c)) for c in evap]+[(c, "heat", nu_heat(c)) for c in heat])
figure("Sh", SC, [(c, "evap", sh_evap(c)) for c in evap])
