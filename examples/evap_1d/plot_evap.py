"""Planar evaporation into air and condensation from humid air: interface position, transferred mass, T_g and Y_v against two similarity solutions.
References: constant gas density (error functions), and the density of the ideal gas at constant pressure (shooting from the interface).
Usage: python -I plot_evap.py [grids, default 64 128] [--root dir with monitor/]  ->  <root>/evap_1d.pdf, errors on stdout."""
import argparse
from math import sqrt, pi
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("grids", nargs="*", type=int, default=[64, 128])
ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
args = ap.parse_args()

# Problem data (must match the input; checked against the reference columns of the monitor)
R, CP, L, P, K, LE = 40.0, 2000.0, 1.0e5, 1.0e5, 1.0, 0.85
TI, YI, S0, ELL0, TEND = 500.0, 0.4, 4.0e-3, 5.0e-4, 2.5e-3
RHO0 = P/(R*TI); A0 = K/(RHO0*CP); T0 = ELL0**2/(4.0*A0)
CASES = dict(evap=0.0, cond=0.7)
INK = "#333333"; MUTED = "#8a8a8a"; MARKERS = ["o", "s", "^", "D"]; NMARK = 14


def f(z): return sqrt(pi)*z*np.exp(z*z)*(1.0+erf(z))


class Reference:
    """Both solutions of one far vapor content; xi is the distance from the interface in units of 2*sqrt(A0*t), into the gas."""
    def __init__(self, Yinf, span=9.0):
        self.Yinf = Yinf
        self.lamc = brentq(lambda z: f(z)-(YI-Yinf)/(1.0-YI), -3.0, 3.0)/sqrt(LE); self.Tinfc = TI+f(self.lamc)*L/CP
        self.mI = brentq(lambda m: self.shoot(m, span).y[3, -1]-Yinf, 0.7*self.lamc, 1.3*self.lamc, xtol=1e-13)
        s = self.shoot(self.mI, span); z = s.y[:, -1]; self.sol = s.sol; self.span = span
        self.Tinf = z[1]; self.lam = z[0]*R*z[1]*RHO0/P+span

    def shoot(self, m, span):
        rhs = lambda x, z: [-P/(R*z[1])/RHO0, -z[2], 2.0*z[0]*z[2], -z[4], 2.0*LE*z[0]*z[4]]
        return solve_ivp(rhs, [0.0, span], [m, TI, -2.0*m*L/CP, YI, 2.0*LE*m*(1.0-YI)], rtol=1e-11, atol=1e-13, dense_output=True)

    def s(self, t, const=False): return S0+2.0*(self.lamc if const else self.lam)*sqrt(A0)*(np.sqrt(t)-sqrt(T0))
    def mass(self, t, const=False): return 2.0*RHO0*(self.lamc if const else self.mI)*sqrt(A0)*(np.sqrt(t)-sqrt(T0))

    def prof(self, x, t, const=False):
        """T and Y_v at the position x."""
        xi = (self.s(t, const)-x)/(2.0*sqrt(A0*t))
        if const:
            e = self.lamc-xi; q = sqrt(LE)
            return self.Tinfc+(TI-self.Tinfc)*(1+erf(e))/(1+erf(self.lamc)), self.Yinf+(YI-self.Yinf)*(1+erf(q*e))/(1+erf(q*self.lamc))
        z = self.sol(np.clip(xi, 0.0, self.span)); return z[1], z[3]


ref = {c: Reference(y) for c, y in CASES.items()}
plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.2)); ax = axs.ravel()
t = np.linspace(T0, TEND, 300); x = np.linspace(2.0e-3, 4.3e-3, 600)
LC = dict(color=INK, lw=1.0, zorder=1); LV = dict(color=MUTED, lw=1.2, ls="--", zorder=1.5)
for c, r in ref.items():
    for const, st, lab in ((True, LC, r"$\rho_g$ constant"), (False, LV, r"$\rho_g(p,T_g)$")):
        lab = lab if c == "evap" else None
        ax[0].plot(t*1e3, (r.s(t, const)-S0)*1e3, label=lab, **st); ax[1].plot(t*1e3, r.mass(t, const)*1e3, **st)
        xg = x[x <= r.s(TEND, const)]; T, Y = r.prof(xg, TEND, const); d = (r.s(TEND, const)-xg)*1e3
        ax[2].plot(d, T, **st); ax[3].plot(d, Y, **st)

print("errors at the end [%]: displacement and mass (const, eos), then rms of T_g and Y_v over the pure gas cells (const, eos)")
for i, n in enumerate(args.grids):
    st = dict(ls="none", marker=MARKERS[i], ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](0.88*i/max(len(args.grids)-1, 1)), zorder=2)
    for c, r in ref.items():
        d = np.loadtxt(args.root/f"monitor/{c}_nx{n}_interface", skiprows=2); tm = d[:, 1]
        if np.abs(d[:, 3]-r.s(tm)).max() > 1e-8 or np.abs(d[:, 4]-r.s(tm, True)).max() > 1e-8:
            raise SystemExit(f"{c} nx {n}: reference of the monitor differs from the problem data of this script")
        k = np.searchsorted(tm, T0+(np.arange(NMARK)+(i+0.5)/len(args.grids))*(TEND-T0)/NMARK)
        ax[0].plot(tm[k]*1e3, (d[k, 2]-S0)*1e3, label=rf"{n} cells" if c == "evap" else None, **st); ax[1].plot(tm[k]*1e3, d[k, 5]*1e3, **st)
        # Last profile, gas cells only; distance from the simulated interface
        a = np.loadtxt(args.root/f"monitor/{c}_nx{n}_profile_3.txt"); a = a[a[:, 2] < 1.0-1e-9]; te = tm[-1]; pure = a[:, 2] <= 0.0
        e = [100*((d[-1, 2]-S0)/(r.s(te, q)-S0)-1) for q in (True, False)]+[100*(d[-1, 5]/r.mass(te, q)-1) for q in (True, False)]
        for q, s in ((3, r.Tinf-TI), (4, r.Yinf-YI)):
            e += [100*np.sqrt(np.mean((a[pure, q]-r.prof(a[pure, 1], te, b)[q-3])**2))/abs(s) for b in (True, False)]
        print(f"{c} nx {n:4d}: "+" ".join(f"{v:+8.3f}" for v in e))
        dist = d[-1, 2]-a[:, 1]; w = dist <= 2.0e-3; q = max(1, round(w.sum()/NMARK)); k = np.where(w)[0][::-1][(i*q)//len(args.grids)::q]
        ax[2].plot(dist[k]*1e3, a[k, 3], **st); ax[3].plot(dist[k]*1e3, a[k, 4], **st)
ax[0].set(xlabel=r"$t$ [ms]", ylabel=r"$x_I-x_{I,0}$ [mm]"); ax[1].set(xlabel=r"$t$ [ms]", ylabel=r"$\int\dot{m}_I\,dt$ [g/m$^2$]")
ax[2].set(xlabel=r"$x_I-x$ [mm]", ylabel=r"$T_g$ [K]", xlim=(0, 2)); ax[3].set(xlabel=r"$x_I-x$ [mm]", ylabel=r"$Y_v$", xlim=(0, 2))
ax[0].text(1.35, 0.105, "evaporation", ha="right"); ax[0].text(1.35, -0.155, "condensation", ha="right")
ax[2].text(1.9, 524, "evaporation", ha="right"); ax[2].text(1.9, 482, "condensation", ha="right")
ax[3].text(1.9, 0.13, "evaporation", ha="right"); ax[3].text(1.9, 0.60, "condensation", ha="right")
for a, l in zip(ax, "abcd"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=1.2, rect=(0.0, 0.0, 1.0, 0.94))
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = args.root/"evap_1d.pdf"; fig.savefig(out); print("wrote", out)
