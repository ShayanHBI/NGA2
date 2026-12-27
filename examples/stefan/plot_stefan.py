"""Stefan problem: vapor thickness, wall heat, vapor temperature and interface velocity vs three references.
References: exact solution at constant vapor density (as coded in simulation.f90), and the same problem with rho_v*T constant (1D solution on a mass coordinate, same start),
and on top of it the plane at Tsat(p_I), p_I from the momentum of the decelerating incompressible liquid column (a prediction, no run data).
Usage: python -I plot_stefan.py [grids, default 16 32 64 128] [--label run label] [--root dir with monitor/ and amrviz/]  ->  <root>/stefan[_label].pdf, errors on stdout."""
import argparse
from math import sqrt, pi
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, newton
from scipy.special import erf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

ap = argparse.ArgumentParser()
ap.add_argument("grids", nargs="*", type=int, default=[16, 32, 64, 128])
ap.add_argument("--label", default="")
ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
args = ap.parse_args(); suffix = "_"+args.label if args.label else ""
yt.set_log_level("error")

# Problem data (must match the inputs; checked against the 'xI exact' monitor column)
LX, D0 = 1.2e-3, 4.0e-4
TSAT, DTW, RHOV, CPV, KV, HLG = 500.0, 5.0, 5.0, 200.0, 1.0, 1.0e4
P0, RHOL = 1.0135e5, 200.0
ALPHA = KV/(RHOV*CPV); SLOPE = TSAT*(1.0/RHOV-1.0/RHOL)/HLG   # dTsat/dp
LAM = brentq(lambda x: x*np.exp(x*x)*erf(x)-CPV*DTW/(HLG*sqrt(pi)), 1e-6, 2.0)
T0 = (D0/(2.0*LAM))**2/ALPHA

INK = "#333333"; MUTED = "#8a8a8a"
MARKERS = ["o", "s", "^", "D", "v"]; NMARK = 15
TFIT = 2.5e-5   # half width in time of the linear fit of x_I(t) that gives the interface velocity


# Exact solution at constant vapor density, distance measured from the center of the first cell
def delta_exact(t): return 2.0*LAM*np.sqrt(ALPHA*t)
def u_exact(t): return LAM*np.sqrt(ALPHA/t)
def T_exact(x, t): return TSAT+DTW*(1.0-erf(x/(2.0*np.sqrt(ALPHA*t)))/erf(LAM))
def Q_exact(t): return 2.0*KV*DTW*(np.sqrt(t)-sqrt(T0))/(erf(LAM)*sqrt(pi*ALPHA))


class VariableDensity:
    """Vapor at constant pressure, rho*T=RHOV*TSAT: cp dT/dt|_m = d/dm(k rho dT/dm), h dM/dt = -k dT/dx at the plane, zeta=m/M(t).
    inertia: plane at Ti=Tsat(p_I), Ti-TSAT=SLOPE*(p_I-P0), with the liquid velocity u as one more unknown: RHOL*(LX-x_I)*du/dt = p_I-P0,
    u = dx_I/dt-(dM/dt)/RHOL. The balance (dM*Ti+(F_I-F_w)/cp)/(RHOV*TSAT)-dM/RHOL = u gives Ti; the vapor leaves the plane with h_v(Ti)-h_l(TSAT)."""
    def __init__(self, tend, N=200, inertia=False):
        self.N = N; self.inertia = inertia; dz = 1.0/N; zf = np.arange(N+1)*dz; z = zf[:-1]+0.5*dz
        x = np.linspace(0.0, D0, 20001); T = T_exact(x, T0); r = RHOV*TSAT/T
        m = np.concatenate([[0.0], np.cumsum(0.5*(r[1:]+r[:-1])*np.diff(x))]); self.M0 = m[-1]

        def fluxes(T, M, Ti):
            Tf = np.concatenate([[TSAT+DTW], 0.5*(T[1:]+T[:-1]), [Ti]])
            g = np.concatenate([[(-8.0*Tf[0]+9.0*T[0]-T[1])/(3.0*dz)], np.diff(T)/dz, [(8.0*Ti-9.0*T[-1]+T[-2])/(3.0*dz)]])
            F = KV*RHOV*TSAT/Tf*g/M
            return Tf, F, -F[-1]/(HLG+CPV*(Ti-TSAT))

        def plane(T, M, u):
            def res(Ti): _, F, dM = fluxes(T, M, Ti); return (dM*Ti+(F[-1]-F[0])/CPV)/(RHOV*TSAT)-dM/RHOL-u
            return newton(res, TSAT, x1=TSAT+1.0e-3, tol=1.0e-12)

        def rhs(t, y):
            T, M = y[:N], y[N]; Ti = plane(T, M, y[N+2]) if inertia else TSAT
            Tf, F, dM = fluxes(T, M, Ti)
            du = [(Ti-TSAT)/(SLOPE*RHOL*(LX-M*np.mean(T)/(RHOV*TSAT)))] if inertia else []
            return np.concatenate([(dM/M)*(np.diff(zf*Tf)/dz-T)+np.diff(F)/(dz*CPV*M), [dM, -F[0]], du])
        # Start of the runs: exact profile, liquid at the exact velocity
        y0 = np.concatenate([np.interp(z*m[-1], m, T), [m[-1], 0.0], [(1.0-RHOV/RHOL)*u_exact(T0)] if inertia else []])
        s = solve_ivp(rhs, (T0, tend), y0, method="BDF", rtol=1e-9, atol=1e-11, dense_output=True)
        if not s.success:
            raise SystemExit("variable-density reference failed: "+s.message)
        self.sol = s.sol; self.t = s.t

    def state(self, t): return self.sol(np.clip(t, T0, self.t[-1]))
    def delta(self, t): y = self.state(t); return y[self.N]*np.mean(y[:self.N], axis=0)/(RHOV*TSAT)
    def u(self, t, h=1.0e-6): a, b = np.maximum(t-h, T0), np.minimum(t+h, self.t[-1]); return (self.delta(b)-self.delta(a))/(b-a)
    def mass(self, t): return self.state(t)[self.N]-self.M0
    def Q(self, t): return self.state(t)[self.N+1]

    def Ti(self, t):
        if not self.inertia: return TSAT
        h = 1.0e-7; a, b = max(t-h, T0), min(t+h, self.t[-1])
        return TSAT+SLOPE*RHOL*(LX-self.delta(t))*(self.state(b)[self.N+2]-self.state(a)[self.N+2])/(b-a)

    def T(self, x, t):
        y = self.state(t); T = y[:self.N]; xf = np.concatenate([[0.0], np.cumsum(T)])*y[self.N]/(self.N*RHOV*TSAT)
        return np.interp(x, np.concatenate([[0.0], 0.5*(xf[1:]+xf[:-1]), [xf[-1]]]), np.concatenate([[TSAT+DTW], T, [self.Ti(t)]]))


def velocity(t, d, tm):
    """Interface velocity at the times tm: slope of a linear fit of the position over tm-TFIT to tm+TFIT."""
    u = []
    for c in tm:
        a, b = np.searchsorted(t, [c-TFIT, c+TFIT]); u.append(np.polyfit(t[a:b]-c, d[a:b], 1)[0])
    return np.array(u)


def load(n):
    """Monitors and last field output of one grid (None if the run is missing)."""
    case = f"stefan_nx{n}{suffix}"; mon = args.root/"monitor"
    if not (mon/f"{case}_interface").exists():
        print(f"nx {n}: no monitor/{case}_interface, skipped"); return None
    s = np.loadtxt(mon/f"{case}_interface", skiprows=2, ndmin=2); c = np.loadtxt(mon/f"{case}_conservation", skiprows=2, ndmin=2)
    ms = np.loadtxt(mon/f"{case}_massstep", skiprows=2, ndmin=2)
    dx = LX/n; r = dict(n=n, t=s[:, 1], d=s[:, 2]-0.5*dx, Q=s[:, 8], tm=c[:, 1], nfail=ms[-1, 4])
    if np.abs(s[:, 3]-0.5*dx-delta_exact(s[:, 1])).max() > 2e-5*D0:
        raise SystemExit(f"nx {n}: 'xI exact' of the monitor differs from the problem data of this script")
    f = sorted((args.root/"amrviz"/case).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))[-1]
    ds = yt.load(str(f)); cg = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
    VF, TG = (np.array(cg["boxlib", v])[:, :, 0] for v in ("VF", "TG"))
    # Evaporated mass per unit area from the gas mass of the domain
    r["m"] = (c[:, 4]-c[0, 4])/(float(ds.domain_width[1])*float(ds.domain_width[2]))
    r["tf"] = float(ds.current_time); r["spread"] = np.ptp(VF, axis=1).max()
    # Gas temperature of column 0 at the barycenter of the gas in each cell
    gas = TG[:, 0] > 0.0; gas &= VF[:, 0] < 1.0-1.0e-9
    r["x"] = ((np.arange(n)+0.5*(1.0-VF[:, 0]))*dx-0.5*dx)[gas]; r["T"] = TG[gas, 0]; r["pure"] = VF[gas, 0] < 1.0e-9
    return r


runs = [r for r in map(load, sorted(args.grids)) if r is not None]
if not runs:
    raise SystemExit("no run found")
tend = max(r["t"][-1] for r in runs)
ref = VariableDensity(tend); refp = VariableDensity(tend, inertia=True)

# Errors at the last time common to all runs
tc = min(r["t"][-1] for r in runs)
print(f"errors at t = {tc*1e3:.4f} ms, 'const' = exact solution at constant rho_v, 'var' = rho_v*T constant, 'pI' = the same with Tsat(p_I)")
print(f"{'nx':>4} {'delta const%':>13} {'delta var%':>11} {'delta-d0 var%':>14} {'mass var%':>10} {'Qwall const%':>13} {'Qwall var%':>11} {'delta pI%':>10} {'delta-d0 pI%':>13} {'mass pI%':>9} {'Qwall pI%':>10} {'off var um':>10} {'off pI um':>10} | {'t field ms':>10} {'max|dT| K':>10} {'dT int K':>9} {'VF spread y':>12} {'failed':>7}")
err = []
for r in runs:
    d, Q, m = np.interp(tc, r["t"], r["d"]), np.interp(tc, r["t"], r["Q"]), np.interp(tc, r["tm"], r["m"])
    dT = r["T"]-ref.T(r["x"], r["tf"]); dv = ref.delta(tc)
    e = [100*(d/delta_exact(tc)-1), 100*(d/dv-1), 100*((d-D0)/(dv-D0)-1), 100*(m/ref.mass(tc)-1), 100*(Q/Q_exact(tc)-1), 100*(Q/ref.Q(tc)-1)]
    dp = refp.delta(tc); ep = [100*(d/dp-1), 100*((d-D0)/(dp-D0)-1), 100*(m/refp.mass(tc)-1), 100*(Q/refp.Q(tc)-1), (d-dv)*1e6, (d-dp)*1e6]
    dTint = dT[~r["pure"]][0] if (~r["pure"]).any() else np.nan
    print(f"{r['n']:4d} {e[0]:13.4f} {e[1]:11.4f} {e[2]:14.4f} {e[3]:10.4f} {e[4]:13.4f} {e[5]:11.4f} {ep[0]:10.4f} {ep[1]:13.4f} {ep[2]:9.4f} {ep[3]:10.4f} {ep[4]:10.2f} {ep[5]:10.2f} | {r['tf']*1e3:10.4f} {np.abs(dT[r['pure']]).max():10.2e} {dTint:9.2e} {r['spread']:12.1e} {r['nfail']:7.0f}")
    err.append(e)
for a, b, ra, rb in zip(err, err[1:], runs, runs[1:]):
    p = [np.log(abs(a[i]/b[i]))/np.log(rb["n"]/ra["n"]) for i in (2, 3, 5)]
    print(f"observed order {ra['n']}->{rb['n']} (var): delta-d0 {p[0]:.2f}, mass {p[1]:.2f}, wall heat {p[2]:.2f}")

# Figure
plt.style.use("nga2paper")
fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.2)); ax = axs.ravel()
t = np.linspace(T0, tend, 300); tp = max(r["tf"] for r in runs)
LEX = dict(color=INK, lw=1.0, zorder=1); LVA = dict(color=MUTED, lw=1.2, ls="--", zorder=1.5); LPI = dict(color="#2a78d6", lw=1.0, ls=":", zorder=1.6)
ax[0].plot(t*1e3, delta_exact(t)*1e3, label=r"exact, $\rho_v$ constant", **LEX); ax[0].plot(t*1e3, ref.delta(t)*1e3, label=r"$\rho_v T$ constant", **LVA)
ax[0].plot(t*1e3, refp.delta(t)*1e3, label=r"$\rho_v T$ constant, $T_\mathrm{sat}(p_I)$", **LPI)
ax[1].plot(t*1e3, Q_exact(t), **LEX); ax[1].plot(t*1e3, ref.Q(t), **LVA); ax[1].plot(t*1e3, refp.Q(t), **LPI)
xs = np.linspace(0.0, delta_exact(tp), 300); ax[2].plot(xs*1e3, T_exact(xs, tp), **LEX)
xs = np.linspace(0.0, ref.delta(tp), 300); ax[2].plot(xs*1e3, ref.T(xs, tp), **LVA)
xs = np.linspace(0.0, refp.delta(tp), 300); ax[2].plot(xs*1e3, refp.T(xs, tp), **LPI)
ax[3].plot(t*1e3, u_exact(t), **LEX); ax[3].plot(t*1e3, ref.u(t), **LVA); ax[3].plot(t*1e3, refp.u(t), **LPI)
for i, r in enumerate(runs):
    s = 0.88*i/max(len(runs)-1, 1)
    st = dict(ls="none", marker=MARKERS[i % len(MARKERS)], ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](s), zorder=2)
    # Marker times evenly spaced and staggered between the grids
    tm = T0+(np.arange(NMARK)+(i+0.5)/len(runs))*(tend-T0)/NMARK
    k = np.unique(np.searchsorted(r["t"], tm[tm <= r["t"][-1]]))
    ax[0].plot(r["t"][k]*1e3, r["d"][k]*1e3, label=rf"{r['n']} cells", **st)
    ax[1].plot(r["t"][k]*1e3, r["Q"][k], **st)
    tm = tm[(tm >= r["t"][0]+TFIT) & (tm <= r["t"][-1]-TFIT)]
    ax[3].plot(tm*1e3, velocity(r["t"], r["d"], tm), **st)
    if abs(r["tf"]-tp) < 1.0e-3*tp:
        # Every q-th cell counted from the interfacial cell, staggered between the grids
        q = max(1, round(len(r["x"])/NMARK)); k = np.arange(len(r["x"])-1-(i*q)//len(runs), -1, -q)
        ax[2].plot(r["x"][k]*1e3, r["T"][k], **st)
ax[0].set(xlabel=r"$t$ [ms]", ylabel=r"$x_I$ [mm]"); ax[1].set(xlabel=r"$t$ [ms]", ylabel=r"wall heat [J/m$^2$]")
ax[2].set(xlabel=r"$x-x_w$ [mm]", ylabel=r"$T_g$ [K]"); ax[3].set(xlabel=r"$t$ [ms]", ylabel=r"$u_I$ [m/s]")
for a, l in zip(ax, "abcd"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
h, l = ax[0].get_legend_handles_labels(); nc = 3; nr = -(-len(h)//nc)
# Row-by-row filling of the column-major matplotlib legend
o = [i*nc+j for j in range(nc) for i in range(nr) if i*nc+j < len(h)]
fig.tight_layout(pad=0.6, w_pad=2.0, h_pad=1.2, rect=(0.0, 0.0, 1.0, 0.90))
fig.legend([h[i] for i in o], [l[i] for i in o], loc="upper center", ncol=nc, bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = args.root/f"stefan{suffix}.pdf"; fig.savefig(out); print("wrote", out)
