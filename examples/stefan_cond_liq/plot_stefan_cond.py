"""Stefan problem with a conducting liquid: interface position, heat of the two sides, T_g and T_l against two similarity solutions.
References: constant densities (error functions), and the density of the equations of state in both phases (shooting in the mass coordinate).
Usage: python -I plot_stefan_cond.py [grids, default 64 128] [--root dir with monitor/]  ->  <root>/stefan_cond_liq.pdf, errors on stdout."""
import argparse
from math import sqrt, pi, exp
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erf, erfc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("grids", nargs="*", type=int, default=[64, 128])
ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
args = ap.parse_args()

# Problem data (must match the input; checked against the reference columns of the monitor)
TI, L, CP, KV, KL, RHOV, RHOL, DTW = 500.0, 1.0e5, 2000.0, 1.0, 5.0, 5.0, 50.0, 60.0
AV = KV/(RHOV*CP); AL = KL/(RHOL*CP); ELL0, TEND = 5.0e-4, 2.5e-3; T0 = ELL0**2/(4.0*AV)
CASES = dict(hot=3.0, cold=-3.0)
INK = "#333333"; MUTED = "#8a8a8a"; MARKERS = ["o", "s", "^", "D"]; NMARK = 14


class Reference:
    """Both solutions of one far liquid superheat; eta=(x-xw)/(2*sqrt(AV*t)). Slopes are dT/deta at the interface."""
    def __init__(self, dTl):
        self.dTl = dTl; q = sqrt(AV/AL)
        slopes = lambda l: (-DTW*2/sqrt(pi)*exp(-l*l)/erf(l), dTl*2/sqrt(pi)*q*exp(-(RHOV/RHOL*l*q)**2)/erfc(RHOV/RHOL*l*q))
        self.lamc = brentq(lambda l: 2*KV*L/CP*l+KV*slopes(l)[0]-KL*slopes(l)[1], 1e-4, 4, xtol=1e-14)
        self.lamlc = RHOV/RHOL*self.lamc*q; self.slopec = slopes(self.lamc)
        self.mI = brentq(lambda m: self.liquid(m)[0].y[1, -1]-TI-dTl, 0.6*self.lamc, 1.3*self.lamc, xtol=1e-13)
        s, self.lam, sv, sl = self.liquid(self.mI); self.slope = (sv, sl)

    def integrate(self, m, z, A, r):
        """z=[eta,T,dT/deta] against the mass coordinate m; rho*T is constant in each phase."""
        f = lambda m, z: [z[1]/TI/r, z[2]*z[1]/TI/r, -2*A*m*z[2]*z[1]/TI/r]
        return solve_ivp(f, m, z, rtol=1e-11, atol=1e-12, method="DOP853")

    def liquid(self, m):
        end = lambda g: self.integrate((0, m), [0, TI+DTW, g], 1.0, 1.0).y[:, -1]
        z = end(brentq(lambda g: end(g)[1]-TI, -8*DTW/m, -0.05*DTW/m, xtol=1e-12)); sl = (2*KV*L/CP*m+KV*z[2])/KL
        return self.integrate((m, m+12*sqrt(RHOL/RHOV*KL/KV)), [z[0], TI, sl], KV/KL, RHOL/RHOV), z[0], z[2], sl

    def disp(self, t, const=False): return 2*(self.lamc if const else self.lam)*sqrt(AV)*(np.sqrt(t)-sqrt(T0))
    def mass(self, t, const=False): return 2*RHOV*(self.lamc if const else self.mI)*sqrt(AV)*(np.sqrt(t)-sqrt(T0))
    def heat(self, t, const=False):
        """Heat arriving at the interface from the vapor and from the liquid since T0."""
        sv, sl = self.slopec if const else self.slope; d = (np.sqrt(t)-sqrt(T0))/sqrt(AV)
        return -KV*sv*d, KL*sl*d


ref = {c: Reference(d) for c, d in CASES.items()}
plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.2)); ax = axs.ravel()
t = np.linspace(T0, TEND, 300); z = 2*sqrt(AV*TEND)
LC = dict(color=INK, lw=1.0, zorder=1); LV = dict(color=MUTED, lw=1.2, ls="--", zorder=1.5)
for c, r in ref.items():
    for const, st, lab in ((True, LC, r"$\rho_k$ constant"), (False, LV, r"$\rho_k(p,T_k)$")):
        ax[0].plot(t*1e3, r.disp(t, const)*1e3, label=lab if c == "hot" else None, **st)
        for h in r.heat(t, const): ax[1].plot(t*1e3, h*1e-3, **st)
    e = np.linspace(0, r.lamc, 200); ax[2].plot((r.lamc-e)*z*1e3, TI+DTW*(1-erf(e)/erf(r.lamc)), **LC)
    y = np.linspace(0, 2.0/(z*1e3), 300); ax[3].plot(y*z*1e3, TI+r.dTl*(1-erfc(r.lamlc+y*sqrt(AV/AL))/erfc(r.lamlc)), **LC)

print("errors at the end [%], each (const, eos): displacement, mass, heat from the vapor, heat from the liquid, rms of T_g and T_l over the pure cells")
for i, n in enumerate(args.grids):
    st = dict(ls="none", marker=MARKERS[i], ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](0.88*i/max(len(args.grids)-1, 1)), zorder=2)
    for c, r in ref.items():
        d = np.loadtxt(args.root/f"monitor/{c}_nx{n}_interface", skiprows=2); tm = d[:, 1]
        if np.abs(d[:, 3]-d[0, 3]-r.disp(tm)).max() > 1e-8 or np.abs(d[:, 4]-d[0, 4]-r.disp(tm, True)).max() > 1e-8:
            raise SystemExit(f"{c} nx {n}: reference of the monitor differs from the problem data of this script")
        k = np.searchsorted(tm, T0+(np.arange(NMARK)+(i+0.5)/len(args.grids))*(TEND-T0)/NMARK)
        ax[0].plot(tm[k]*1e3, (d[k, 2]-d[0, 2])*1e3, label=rf"{n} cells" if c == "hot" else None, **st)
        ax[1].plot(tm[k]*1e3, d[k, 8]*1e-3, **st); ax[1].plot(tm[k]*1e3, d[k, 11]*1e-3, **st)
        # Last profile; the liquid within three layers of the interface
        a = np.loadtxt(args.root/f"monitor/{c}_nx{n}_profile_6.txt"); s = d[-1, 2]
        g = a[a[:, 3] <= 0]; l = a[(a[:, 3] >= 1) & (a[:, 2] < s+3*z*sqrt(AL/AV))]
        e = []
        for k, f in ((2, r.disp), (5, r.mass), (8, lambda t, q: r.heat(t, q)[0]), (11, lambda t, q: r.heat(t, q)[1])):
            e += [100*((d[-1, k]-d[0, k])/f(tm[-1], q)-1) for q in (True, False)]
        for b, kT, kr, dT in ((g[1:], 4, (13, 11), DTW), (l, 5, (14, 12), r.dTl)):
            e += [100*np.sqrt(np.mean((b[:, kT]-b[:, q])**2))/abs(dT) for q in kr]
        print(f"{c:4s} nx {n:4d}: "+" ".join(f"{v:+7.2f}" for v in e))
        for q, x, T in ((2, s-g[:, 1], g[:, 4]), (3, l[:, 2]-s, l[:, 5])):
            w = max(1, round(len(x)/NMARK)); o = (i*w)//len(args.grids); ax[q].plot(x[o::w]*1e3, T[o::w], **st)
        # EOS-density profiles from the columns of the finest run
        if i == len(args.grids)-1:
            b = a[a[:, 3] < 1]; ax[2].plot((d[-1, 3]-b[:, 1])*1e3, b[:, 11], **LV)
            b = a[(a[:, 3] > 0) & (a[:, 2] < s+2.05e-3)]; ax[3].plot((b[:, 2]-d[-1, 3])*1e3, b[:, 12], **LV)
ax[0].set(xlabel=r"$t$ [ms]", ylabel=r"$x_I-x_{I,0}$ [mm]"); ax[1].set(xlabel=r"$t$ [ms]", ylabel=r"heat to the interface [kJ/m$^2$]")
ax[2].set(xlabel=r"$x_I-x$ [mm]", ylabel=r"$T_g$ [K]"); ax[3].set(xlabel=r"$x-x_I$ [mm]", ylabel=r"$T_l$ [K]", xlim=(0, 2))
ax[0].text(1.6, 0.27, "hot", ha="right"); ax[0].text(2.1, 0.17, "cold")
ax[1].text(1.75, 0.185, "vapor, cold", ha="right"); ax[1].text(2.24, 0.132, "vapor, hot", ha="center"); ax[1].text(1.9, 0.012, "liquid, hot"); ax[1].text(1.9, -0.035, "liquid, cold")
ax[2].text(0.62, 535, "hot"); ax[2].text(0.32, 545, "cold", ha="right"); ax[3].text(1.0, 502.2, "hot"); ax[3].text(1.0, 497.6, "cold")
for a, l in zip(ax, "abcd"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=1.2, rect=(0.0, 0.0, 1.0, 0.94))
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = args.root/"stefan_cond_liq.pdf"; fig.savefig(out); print("wrote", out)
