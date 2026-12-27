"""Drop heated in still gas, heat only, resolved flux: Nusselt number in time against the exact conduction solution, and its relative error.
Usage: python -I plot_still.py  ->  still.pdf, mean error and scatter over 0.1 <= t* <= 2 on stdout. Markers are means over bins in log t*."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

HERE = Path(__file__).resolve().parent
INK = "#333333"; MUTED = "#8a8a8a"; NBIN = 15
CASES = (("Re0_cpd10_res_cf", 10, "s", 0.0), ("Re0_cpd25_res_cf", 25, "^", 0.29))
exact = lambda t: 2.0+1.0/np.sqrt(np.pi*t)


def binned(t, f, a, b, shift):
    """Means of t and f over NBIN bins evenly spaced in log t between a and b, the edges shifted by a fraction of a bin."""
    w = np.log(b/a)/NBIN; edges = np.concatenate([[a], a*np.exp(w*(np.arange(1, NBIN)+shift)), [b]])
    s = [(t >= l) & (t < r) for l, r in zip(edges[:-1], edges[1:])]
    return np.array([(t[m].mean(), f[m].mean()) for m in s if m.any()]).T


plt.style.use("nga2paper")
fig, ax = plt.subplots(1, 2, figsize=(6.5, 2.9))
te = np.logspace(-2, np.log10(2.5), 300); ax[0].plot(te, exact(te), color=INK, lw=1.0, zorder=1, label="exact")
ax[1].axhline(0.0, color=INK, lw=1.0, zorder=1)
for j, (c, n, mk, col) in enumerate(CASES):
    d = np.loadtxt(HERE/"monitor"/f"{c}_nusselt", skiprows=2); d = d[(d[:, 10] > 0) & (d[:, 17] > 0)]; t, nu = d[:, 10], d[:, 17]
    err = 100*(nu/exact(t)-1); style = dict(ls="none", marker=mk, ms=4.4, mfc="none", mew=0.9, color=matplotlib.colormaps["plasma"](col))
    ax[0].plot(*binned(t, nu, 1e-2, min(t[-1]*(1+1e-6), 2.5), 0.5*j), label=rf"$D/\Delta x={n}$", **style)
    ax[1].plot(*binned(t, err, 0.05, min(t[-1]*(1+1e-6), 2.1), 0.5*j), **style)
    m = (t >= 0.1) & (t <= 2.0); print("%s: t* ends at %.3f; 0.1 <= t* <= 2: mean error %+.2f %%, rms scatter about it %.2f %% (%d samples)" % (c, t[-1], err[m].mean(), err[m].std(), m.sum()))
ax[0].set(xscale="log", xlim=(1e-2, 2.5), ylim=(0, None), xlabel=r"$t^*=\alpha_g t/D^2$", ylabel=r"$\mathrm{Nu}$")
ax[1].set(xscale="log", xlim=(0.05, 2.1), xlabel=r"$t^*=\alpha_g t/D^2$", ylabel=r"$\mathrm{Nu}/\mathrm{Nu}_\mathrm{exact}-1$ (\%)")
ax[1].xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")); ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.05, 0.1, 0.2, 0.5, 1, 2]))
for a, l in zip(ax, "ab"):
    a.annotate(rf"$({l})$", (0.0, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", fontsize=11)
fig.tight_layout(pad=0.6, w_pad=2.0, rect=(0.0, 0.0, 1.0, 0.89))
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper center", ncol=len(l), bbox_to_anchor=(0.5, 1.0), handletextpad=0.5, columnspacing=1.8)
out = HERE/"still.pdf"; fig.savefig(out); print("wrote", out)
