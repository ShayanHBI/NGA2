"""
NASG liquid water + ideal-gas vapor for field_impact_stag.

Liquid (gamma, pinf, b, cv): rho0, c0 and cp exact at (T0, P0) and the Hugoniot shock speed Us = c0 + S*up at the impact
particle velocity, S being the one free choice between wave dynamics and thermodynamics.
Saturation: q_l from h_l(T), vapor (cp, cv, q) from h_g(T) and v_g(T), and q'_g from p_sat(T) with q'_l = 0, all least squares
on the IAPWS-IF97 saturation curve (Le Metayer & Saurel 2016, Eqs. 50-51, 65, 69-72).
Prints the scores against IAPWS and the input-file lines of the S_FIT set.

Usage: source ~/venv/combustion/bin/activate && python fit_eos_impact.py
"""
import numpy as np
from scipy.optimize import brentq
from iapws import IAPWS95, IAPWS97

# ============================================================================
# USER CONFIGURATION
# ============================================================================

T0, P0 = 300.0, 101325.0       # reference state [K], [Pa]
RHO0 = 996.6                   # targets: IAPWS-95 at (T0, P0), rounded [kg/m^3]
C0 = 1501.5                    # [m/s]
CP = 4180.0                    # [J/(kg K)]
UP = 110.0                     # particle velocity behind the impact shock [m/s]
S_FIT = 2.2                    # Hugoniot slope of the fitted set (IAPWS: 1.91)
S_SWEEP = [1.906, 2.2, 2.6, 3.2]   # also scored to show the trade-off ([] to skip)
T_SAT = (280.0, 400.0)         # saturation fitting window [K]
N_SAT = 121
T_SCORE = [280.0, 300.0, 340.0, 373.15, 400.0]

MAKE_PLOTS = True              # writes fit_eos_impact_{saturation,liquid,shock}.pdf
T_PLOT_SAT = (275.0, 450.0)    # saturation plot range [K]
T_MAP = (275.0, 375.0)         # liquid error-map range [K]
P_MAP = (0.1e6, 300.0e6)       # liquid error-map range [Pa] (IAPWS-95 stable liquid)
T_ISO = [280.0, 300.0, 330.0, 360.0]   # isotherms of the liquid plot [K]
UP_PLOT = [10.0, 30.0, 60.0, 110.0, 160.0, 220.0, 300.0]   # Hugoniot particle velocities [m/s]

# ============================================================================
# End of user configuration
# ============================================================================


def v_pT(m, p, T):
    return (m["g"] - 1.0) * m["cv"] * T / (p + m["pinf"]) + m["b"]


def e_pv(m, p, v):
    return (p + m["g"] * m["pinf"]) * (v - m["b"]) / (m["g"] - 1.0) + m["q"]


def c_pv(m, p, v):
    return np.sqrt(m["g"] * (p + m["pinf"]) * v**2 / (v - m["b"]))


def gibbs(m, p, T):
    """g = h - T s with h = gamma cv T + b p + q, s = cv ln(T^gamma/(p+pinf)^(gamma-1)) + q' (NGA2 nasg/igmix convention)."""
    g, cv = m["g"], m["cv"]
    s = cv * np.log(T**g / (p + m["pinf"])**(g - 1.0)) + m["qp"]
    return g * cv * T + m["b"] * p + m["q"] - T * s


def hugoniot(m, p1, T1, up):
    """Shock speed and pressure of the NASG liquid at rest at (p1, T1) for particle velocity up (closed-form NASG Hugoniot)."""
    v1 = v_pT(m, p1, T1)
    e1 = e_pv(m, p1, v1)

    def p2_of(v2):
        a = (v2 - m["b"]) / (m["g"] - 1.0) - 0.5 * (v1 - v2)
        return (e1 - m["q"] - m["g"] * m["pinf"] * (v2 - m["b"]) / (m["g"] - 1.0) + 0.5 * p1 * (v1 - v2)) / a

    v_lim = (2.0 * m["b"] + (m["g"] - 1.0) * v1) / (m["g"] + 1.0)        # maximum shock compression (pole of p2_of)
    v_lo = v_lim + 1.0e-6 * (v1 - v_lim)
    v2 = brentq(lambda v2: (p2_of(v2) - p1) * (v1 - v2) - up**2, v_lo, v1 * (1.0 - 1.0e-9))
    p2 = p2_of(v2)
    return v1 * np.sqrt((p2 - p1) / (v1 - v2)), p2


def liquid_from_targets(rho0, c0, cp, Us):
    """(gamma, pinf, b, cv) with rho(T0,P0)=rho0, c=c0, gamma*cv=cp and the Hugoniot speed Us at UP.
    rho0, c0, cp give v0-b = v0*sqrt((gamma-1)*cp*T0)/c0 for any gamma; Us then fixes gamma."""
    v0 = 1.0 / rho0

    def build(g):
        vb = v0 * np.sqrt((g - 1.0) * cp * T0) / c0
        return dict(g=g, pinf=c0**2 * vb / (g * v0**2) - P0, b=v0 - vb, cv=cp / g, q=0.0, qp=0.0)

    f = lambda g: hugoniot(build(g), P0, T0, UP)[0] - Us
    grid = np.linspace(1.002, 3.0, 400)
    vals = []
    for g in grid:
        try:
            vals.append(f(g))
        except ValueError:
            vals.append(np.nan)
    vals = np.array(vals)
    k = np.nonzero(np.isfinite(vals[:-1]) & np.isfinite(vals[1:]) & (vals[:-1] * vals[1:] <= 0.0))[0]
    if k.size == 0:
        raise SystemExit(f"No NASG liquid reaches Us={Us:.1f} m/s with these rho0, c0, cp")
    return build(brentq(f, grid[k[0]], grid[k[0] + 1]))


def saturation_table():
    T = np.linspace(*T_SAT, N_SAT)
    liq = [IAPWS97(T=t, x=0) for t in T]
    vap = [IAPWS97(T=t, x=1) for t in T]
    p = np.array([s.P for s in liq]) * 1e6
    hl = np.array([s.h for s in liq]) * 1e3
    hg = np.array([s.h for s in vap]) * 1e3
    vg = np.array([s.v for s in vap])
    return T, p, hl, hg, vg


def fit_saturation(liq, sat):
    """q_l, then the ideal-gas vapor and q'_g (q'_l = 0) on the saturation curve."""
    T, p, hl, hg, vg = sat
    cp_l, cv_l = liq["g"] * liq["cv"], liq["cv"]
    liq["q"] = np.mean(hl - cp_l * T - liq["b"] * p)                        # h_l = cp_l T + b p + q_l (Eq. 65)
    cp_g = np.sum(T * (hg - hg.mean())) / np.sum(T * (T - T.mean()))        # h_g = cp_g T + q_g (Eq. 50)
    q_g = hg.mean() - cp_g * T.mean()
    r_g = np.sum(vg * T / p) / np.sum((T / p)**2)                           # v_g = (cp_g - cv_g) T / p_sat (Eq. 51)
    cv_g = cp_g - r_g
    B = (liq["q"] - q_g) / r_g                                              # p_sat(T) shape (Eqs. 69-72)
    C = (cp_g - cp_l) / r_g
    D = (cp_l - cv_l) / r_g
    E = liq["b"] / r_g
    A = np.mean(np.log(p) - (B + E * p) / T - C * np.log(T) - D * np.log(p + liq["pinf"]))
    vap = dict(g=cp_g / cv_g, pinf=0.0, b=0.0, cv=cv_g, q=q_g, qp=A * r_g - (cp_l - cp_g))
    return liq, vap


def psat(liq, vap, T):
    return brentq(lambda p: gibbs(liq, p, T) - gibbs(vap, p, T), 1.0, 1.0e8)


def iapws_hugoniot(up):
    """IAPWS-95 principal Hugoniot from (T0, P0) at particle velocity up: for a post-shock density, T2 closes the
    Rankine-Hugoniot energy jump e2-e1 = (p1+p2)(v1-v2)/2; the density is then set by up^2 = (p2-p1)(v1-v2)."""
    ref = IAPWS95(T=T0, P=P0 * 1e-6)
    v1, e1 = ref.v, ref.u * 1e3

    def state(rho2):
        def f(T):
            s = IAPWS95(rho=rho2, T=T)
            return s.u * 1e3 - e1 - 0.5 * (P0 + s.P * 1e6) * (v1 - 1.0 / rho2)
        T2 = brentq(f, T0 - 5.0, T0 + 200.0, xtol=1.0e-6)
        return IAPWS95(rho=rho2, T=T2).P * 1e6

    def up_of(rho2):
        return np.sqrt(max((state(rho2) - P0) * (v1 - 1.0 / rho2), 0.0))

    rho2 = brentq(lambda r: up_of(r) - up, ref.rho * (1.0 + 1.0e-7), ref.rho * 1.3, xtol=1.0e-9)
    p2 = state(rho2)
    return v1 * np.sqrt((p2 - P0) / (v1 - 1.0 / rho2)), p2


def iapws_reference():
    ref = IAPWS95(T=T0, P=P0 * 1e-6)
    Us, p2 = iapws_hugoniot(UP)
    T200 = IAPWS95(P=(P0 + 2.0e8) * 1e-6, s=ref.s).T
    Gam = ref.alfav * ref.w**2 / (ref.cp * 1e3)
    return dict(rho=ref.rho, c=ref.w, Us=Us, p2=p2, Gam=Gam, dT=T200 - T0, beta=ref.alfav, cp=ref.cp * 1e3)


def score(name, liq, vap):
    g, pinf, b, cv = liq["g"], liq["pinf"], liq["b"], liq["cv"]
    v0 = v_pT(liq, P0, T0)
    c = c_pv(liq, P0, v0)
    Us, p2 = hugoniot(liq, P0, T0, UP)
    r = v0 / (v0 - b)
    Gam = (g - 1.0) * r
    dT = T0 * ((P0 + 2.0e8 + pinf) / (P0 + pinf))**((g - 1.0) / g) - T0       # isentrope to +200 MPa
    beta = 1.0 / (T0 * r)                                                     # NASG: beta*T = (v-b)/v
    ident = c**2 / (g * cv * T0 * Gam * r)                                    # c0^2 = cp T Gamma r
    r_g = (vap["g"] - 1.0) * vap["cv"]
    errs = []
    for T in T_SCORE:
        ps = psat(liq, vap, T)
        sl, sv = IAPWS97(T=T, x=0), IAPWS97(T=T, x=1)
        L = vap["g"] * vap["cv"] * T + vap["q"] - (g * cv * T + b * ps + liq["q"])
        errs.append((100 * (ps / (sl.P * 1e6) - 1), 100 * (L / ((sv.h - sl.h) * 1e3) - 1),
                     100 * (ps / (r_g * T) * sv.v - 1), 100 * (sl.v / v_pT(liq, ps, T) - 1)))
    Tsat = brentq(lambda T: psat(liq, vap, T) - P0, 300.0, 450.0)
    print(f"{name:10s} {1/v0:6.1f} {c:6.1f} {Us:6.0f} {p2/1e6:6.1f} | {Gam:4.2f} {dT:5.1f} {beta*1e4:5.2f} {g*cv:5.0f} {ident:6.4f} | "
          + "  ".join(f"{a:+4.1f}/{b_:+4.1f}/{c_:+4.1f}/{d:+4.1f}" for a, b_, c_, d in errs) + f" | {Tsat:5.1f}")


def make_plots(fits, liq, vap):
    """Saturation, liquid (rho, c vs IAPWS-95 over T, p) and shock/isentrope figures; returns the liquid error maps."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    plt.rcParams.update({"text.usetex": True, "font.family": "serif", "font.size": 9.0, "axes.linewidth": 0.8,
                         "xtick.direction": "in", "ytick.direction": "in", "legend.fontsize": 7.5, "legend.frameon": False})
    INK, MUTED, WINDOW = "#0b0b0b", "#52514e", "#f0efec"
    S_COL = ["#86b6ef", "#3987e5", "#256abf", "#104281"]          # ordinal blue ramp for the S sweep
    CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]             # categorical slots 1-4
    DIV = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0efec", "#e34948"])
    lab = lambda S: (rf"NASG, $S={S:g}$" + (r" (input)" if S == S_FIT else ""))

    def style(ax):
        ax.tick_params(which="both", top=True, right=True)
        ax.grid(color="#e0dfdb", linewidth=0.5)
        ax.set_axisbelow(True)

    # Saturation curve: values (top) and errors vs IAPWS-IF97 (bottom)
    Tp = np.linspace(*T_PLOT_SAT, 120)
    sl = [IAPWS97(T=t, x=0) for t in Tp]
    sv = [IAPWS97(T=t, x=1) for t in Tp]
    ref = dict(p=np.array([s.P for s in sl]) * 1e6, L=np.array([(b.h - a.h) for a, b in zip(sl, sv)]) * 1e3,
               rl=np.array([s.rho for s in sl]), rv=np.array([s.rho for s in sv]))
    fig, axs = plt.subplots(2, 4, figsize=(17.0 / 2.54, 8.0 / 2.54), sharex=True, constrained_layout=True)
    keys = [("p", r"$p_\mathrm{sat}$ [kPa]", 1e-3, True), ("L", r"$L$ [MJ/kg]", 1e-6, False),
            ("rl", r"$\rho_{l,\mathrm{sat}}$ [kg/m$^3$]", 1.0, False), ("rv", r"$\rho_{v,\mathrm{sat}}$ [kg/m$^3$]", 1.0, True)]
    for (k, name, sc, logy), a0, a1 in zip(keys, axs[0], axs[1]):
        for ax in (a0, a1):
            ax.axvspan(*T_SAT, color=WINDOW, zorder=0)
            style(ax)
        a0.plot(Tp, ref[k] * sc, color=INK, lw=1.2, label="IAPWS-IF97")
        for (S, lq, vp), col in zip(fits, S_COL):
            ps = np.array([psat(lq, vp, t) for t in Tp])
            mod = dict(p=ps, L=vp["g"] * vp["cv"] * Tp + vp["q"] - (lq["g"] * lq["cv"] * Tp + lq["b"] * ps + lq["q"]),
                       rl=1.0 / v_pT(lq, ps, Tp), rv=ps / ((vp["g"] - 1.0) * vp["cv"] * Tp))
            a0.plot(Tp, mod[k] * sc, color=col, lw=1.0, ls="--", label=lab(S))
            a1.plot(Tp, 100.0 * (mod[k] / ref[k] - 1.0), color=col, lw=1.0)
        a1.axhline(0.0, color=MUTED, lw=0.6)
        a0.set_ylabel(name)
        a1.set_ylabel("error [\\%]")
        a1.set_xlabel(r"$T$ [K]")
        if logy:
            a0.set_yscale("log")
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="outside upper center", ncol=5)
    fig.savefig("fit_eos_impact_saturation.pdf")
    plt.close(fig)

    # Liquid rho and c vs p on isotherms, and error maps over (T, p), for the S_FIT set
    pp = np.linspace(*P_MAP, 40)
    fig, axs = plt.subplots(2, 2, figsize=(17.0 / 2.54, 13.0 / 2.54), constrained_layout=True)
    for T, col in zip(T_ISO, CAT):
        r95 = [IAPWS95(T=T, P=p * 1e-6) for p in pp]
        axs[0, 0].plot(pp * 1e-6, [s.rho for s in r95], color=col, lw=1.2, label=rf"$T={T:g}$ K")
        axs[0, 0].plot(pp * 1e-6, 1.0 / v_pT(liq, pp, T), color=col, lw=1.0, ls="--")
        axs[0, 1].plot(pp * 1e-6, [s.w for s in r95], color=col, lw=1.2)
        axs[0, 1].plot(pp * 1e-6, c_pv(liq, pp, v_pT(liq, pp, T)), color=col, lw=1.0, ls="--")
    axs[0, 0].plot([], [], color=MUTED, lw=1.2, label="IAPWS-95")
    axs[0, 0].plot([], [], color=MUTED, lw=1.0, ls="--", label=lab(S_FIT))
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="outside upper center", ncol=3)
    axs[0, 0].set_ylabel(r"$\rho_l$ [kg/m$^3$]")
    axs[0, 1].set_ylabel(r"$c_l$ [m/s]")
    TT, PP = np.meshgrid(np.linspace(*T_MAP, 21), np.linspace(*P_MAP, 31))
    er, ec = np.empty_like(TT), np.empty_like(TT)
    for i in np.ndindex(TT.shape):
        s = IAPWS95(T=TT[i], P=PP[i] * 1e-6)
        if s.rho < 500.0:                                                     # above T_sat(p): not liquid
            er[i] = ec[i] = np.nan
            continue
        v = v_pT(liq, PP[i], TT[i])
        er[i] = 100.0 * (1.0 / v / s.rho - 1.0)
        ec[i] = 100.0 * (c_pv(liq, PP[i], v) / s.w - 1.0)
    for ax, e, name in ((axs[1, 0], er, r"$\rho_l$ error [\%]"), (axs[1, 1], ec, r"$c_l$ error [\%]")):
        lim = np.ceil(np.nanmax(np.abs(e)))
        cf = ax.contourf(TT, PP * 1e-6, e, levels=np.linspace(-lim, lim, 21), cmap=DIV)
        cs = ax.contour(TT, PP * 1e-6, e, levels=[-5, -2, -1, 1, 2, 5], colors=INK, linewidths=0.5)
        ax.clabel(cs, fmt=lambda x: rf"${x:+g}$", fontsize=6.5)
        ax.plot(T0, P0 * 1e-6, marker="*", color=INK, ms=7, clip_on=False, zorder=5)
        ax.set_xlabel(r"$T$ [K]")
        fig.colorbar(cf, ax=ax, label=name, shrink=0.9)
    for ax in axs[0]:
        ax.set_xlabel(r"$p$ [MPa]")
    for ax in axs.flat:
        ax.set_ylabel(ax.get_ylabel() or r"$p$ [MPa]")
        style(ax)
    fig.savefig("fit_eos_impact_liquid.pdf")
    plt.close(fig)

    # Principal Hugoniot from (T0, P0) and the isentrope through it
    ref_h = np.array([iapws_hugoniot(u) for u in UP_PLOT])
    # IAPWS-95 isentrope parametrized by density: s(rho, T) = s0 solved for T (no (p, s) inversion)
    ref0 = IAPWS95(T=T0, P=P0 * 1e-6)
    pi, Ti = [P0], [T0]
    for rho in np.linspace(ref0.rho, 1160.0, 30)[1:]:
        T = brentq(lambda t: IAPWS95(rho=rho, T=t).s - ref0.s, T0 - 10.0, T0 + 100.0, xtol=1.0e-6)
        pi.append(IAPWS95(rho=rho, T=T).P * 1e6)
        Ti.append(T)
    pi, Ti = np.array(pi), np.array(Ti)
    fig, axs = plt.subplots(1, 3, figsize=(17.0 / 2.54, 5.6 / 2.54), constrained_layout=True)
    axs[0].plot(UP_PLOT, ref_h[:, 0], color=INK, lw=1.2, marker="o", ms=3, label="IAPWS-95")
    axs[1].plot(UP_PLOT, ref_h[:, 1] * 1e-6, color=INK, lw=1.2, marker="o", ms=3)
    axs[2].plot(pi * 1e-6, Ti - T0, color=INK, lw=1.2)
    for (S, lq, vp), col in zip(fits, S_COL):
        mh = np.array([hugoniot(lq, P0, T0, u) for u in UP_PLOT])
        axs[0].plot(UP_PLOT, mh[:, 0], color=col, lw=1.0, ls="--", label=lab(S))
        axs[1].plot(UP_PLOT, mh[:, 1] * 1e-6, color=col, lw=1.0, ls="--")
        axs[2].plot(pi * 1e-6, T0 * ((pi + lq["pinf"]) / (P0 + lq["pinf"]))**((lq["g"] - 1.0) / lq["g"]) - T0, color=col, lw=1.0, ls="--")
    for ax in axs[:2]:
        ax.axvline(UP, color=MUTED, lw=0.6, ls=":")
        ax.set_xlabel(r"$u_p$ [m/s]")
    axs[0].set_ylabel(r"$U_s$ [m/s]")
    axs[1].set_ylabel(r"$p_2$ [MPa]")
    axs[2].set_xlabel(r"$p$ [MPa]")
    axs[2].set_ylabel(r"$T-T_0$ on the isentrope [K]")
    axs[0].legend(loc="upper left")
    for ax in axs:
        style(ax)
    fig.savefig("fit_eos_impact_shock.pdf")
    plt.close(fig)
    return TT, PP, er, ec, ref_h


sat = saturation_table()
ref = iapws_reference()
print(f"Targets at T0={T0} K, P0={P0} Pa: rho0={RHO0}, c0={C0}, cp={CP}, up={UP} m/s; saturation fit {T_SAT[0]}-{T_SAT[1]} K")
print(f"{'':10s} {'rho0':>6s} {'c0':>6s} {'Us':>6s} {'p2MPa':>6s} | {'Gam':>4s} {'dT200':>5s} {'beta4':>5s} {'cp':>5s} {'c2/cpTGr':>6s} | "
      "p_sat / L / rho_v / rho_l errors % at " + ", ".join(f"{T:g}" for T in T_SCORE) + " K | Tsat(P0)")
print(f"{'IAPWS':10s} {ref['rho']:6.1f} {ref['c']:6.1f} {ref['Us']:6.0f} {ref['p2']/1e6:6.1f} | {ref['Gam']:4.2f} {ref['dT']:5.1f} "
      f"{ref['beta']*1e4:5.2f} {ref['cp']:5.0f} {'':6s} |")
fits = []
for S in S_SWEEP:
    lq, vp = fit_saturation(liquid_from_targets(RHO0, C0, CP, C0 + S * UP), sat)
    score(f"S={S:g}", lq, vp)
    fits.append((S, lq, vp))

liq, vap = fit_saturation(liquid_from_targets(RHO0, C0, CP, C0 + S_FIT * UP), sat)
if MAKE_PLOTS:
    TT, PP, er, ec, ref_h = make_plots(fits, liq, vap)
    print("\nLiquid errors of the S_FIT set vs IAPWS-95 (max |error| %):")
    for (tl, th), (pl, ph) in [((290, 310), (0.1e6, 200e6)), ((275, 375), (0.1e6, 1e6)), ((275, 375), (0.1e6, 100e6)),
                               ((275, 375), (0.1e6, 300e6))]:
        m = (TT >= tl) & (TT <= th) & (PP >= pl) & (PP <= ph)
        print(f"  T {tl}-{th} K, p {pl*1e-6:g}-{ph*1e-6:g} MPa: rho {np.nanmax(np.abs(er[m])):4.1f}, c {np.nanmax(np.abs(ec[m])):4.1f}")
    print("Hugoniot of the S_FIT set vs IAPWS-95 (Us error %, p2 error %):")
    for u, (Us_r, p2_r) in zip(UP_PLOT, ref_h):
        Us_m, p2_m = hugoniot(liq, P0, T0, u)
        print(f"  up={u:5.0f} m/s: p2={p2_r*1e-6:6.1f} MPa  Us {100*(Us_m/Us_r-1):+5.1f}  p2 {100*(p2_m/p2_r-1):+5.1f}")
print(f"\nInput lines for S={S_FIT:g}:")
print(f"Liquid gamma    : {liq['g']:.6g}\nLiquid pinf     : {liq['pinf']:.6g}\nLiquid covolume : {liq['b']:.6g}\n"
      f"Liquid cv       : {liq['cv']:.6g}\nLiquid q        : {liq['q']:.6g}\nLiquid qp       : 0\n"
      f"Vapor gamma     : {vap['g']:.6g}\nVapor cv        : {vap['cv']:.6g}\nVapor q         : {vap['q']:.6g}\n"
      f"Vapor qp        : {vap['qp']:.6g}")
