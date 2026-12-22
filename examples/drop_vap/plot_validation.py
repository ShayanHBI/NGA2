"""Water drop in air (PR Sec. 4.1 / Tanguy 2007): drp_b16_l1 monitors and plotfiles against water_model.py (drp_573.ref).
Usage: python plot_validation.py [case, default drp_b16_l1] [input file, default input] [profile times in s]  ->  <case>_validation.pdf/.png (4 panels), <case>_talk.pdf/.png (R(t), T(r))
T_Gamma, Y_Gamma: finest-level cells with sliver <= VF <= 1-sliver (sliver cells are not relaxed); the monitor's T_I includes them."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
ARGS = sys.argv[1:]
CASE = next((a for a in ARGS if not a[0].isdigit() and not a.startswith("input")), "drp_b16_l1")
INPUT = next((a for a in ARGS if a.startswith("input")), "input")
SIM, EXA = "#2a78d6", "#3d3d3d"
TCOL = ["#2a78d6", "#d6602a", "#2aa05a", "#8a4fd6", "#d62a8a"]


def read_input(fname):
    d = {}
    for line in open(fname):
        line = line.split("#")[0].split("!")[0]
        if ":" in line:
            k, v = line.split(":", 1); d[k.strip()] = v.strip()
    return d


inp = read_input(HERE/INPUT)
SLIVER = float(inp.get("Sliver fraction", "1e-2"))
# Reference table: line 2 nt nr R0 re X Te Td0 S, line 3 radii, rows t R T_Gamma+S Y_Gamma T(r)+S Y(r)
hdr = open(HERE/inp["Reference table"]).readlines()[1:3]
nt, nr = map(int, hdr[0].split()[:2]); R0, re, X, Te, Td0, S = map(float, hdr[0].split()[2:])
rr = np.array(hdr[1].split(), dtype=float)
tab = np.loadtxt(HERE/inp["Reference table"], skiprows=3)
tm, Rm, TIm, YIm = tab[:, 0], tab[:, 1], tab[:, 2]-S, tab[:, 3]
Tm, Ym = tab[:, 4:4+nr]-S, tab[:, 4+nr:4+2*nr]


def shell_avg(r, val, w, dr, rmax):
    """Weighted mean of val in radial shells of width dr (one finest cell); empty shells dropped."""
    edges = np.arange(0.0, rmax+dr, dr); k = np.digitize(r, edges)-1
    sw = np.bincount(k, weights=w, minlength=len(edges)); sv = np.bincount(k, weights=w*val, minlength=len(edges))
    m = sw > 0
    return (0.5*(edges[:-1]+edges[1:]))[m[:-1]], (sv[:-1]/np.where(m[:-1], sw[:-1], 1.0))[m[:-1]]


def model_profile(t):
    t = min(t, tm[-1]); j = min(max(np.searchsorted(tm, t), 1), len(tm)-1); w = (t-tm[j-1])/(tm[j]-tm[j-1])
    return (1-w)*Tm[j-1]+w*Tm[j], (1-w)*Ym[j-1]+w*Ym[j], (1-w)*Rm[j-1]+w*Rm[j]


d = np.loadtxt(HERE/"monitor"/("drop_"+CASE), skiprows=2)
t, d2m, d2v, TImon = d[:, 1], d[:, 2], d[:, 3], d[:, 5]
# Profile times: fractions of the run, snapped to plotfiles below; time unit for labels
TPROF = [float(a) for a in ARGS if a[0].isdigit()] or [0.2*t[-1], 0.5*t[-1], t[-1]]
TU, TUN = (1e-6, r"$\mu$s") if t[-1] < 1e-3 else ((1e-3, "ms") if t[-1] < 1.0 else (1.0, "s"))

yt.set_log_level(40)
files = sorted((HERE/"amrviz"/CASE).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
ftimes = np.array([float(yt.load(str(f)).current_time) for f in files])
TPROF = sorted({float(ftimes[np.argmin(abs(ftimes-tq))]) for tq in TPROF})
tp, TIp, YIp, prof = [], [], [], {}
for f in files:
    ds = yt.load(str(f)); ad = ds.all_data(); tt = float(ds.current_time)
    lv = np.array(ad["index", "grid_level"]); VF = np.array(ad["boxlib", "VF"])
    TL = np.array(ad["boxlib", "TL"])-S; TG = np.array(ad["boxlib", "TG"])-S; Yv = np.array(ad["boxlib", "Yv"])
    m = (lv == ds.index.max_level) & (VF >= SLIVER) & (VF <= 1.0-SLIVER)
    if tt > 0.0 and m.any():
        tp.append(tt); TIp.append(TL[m].mean()); YIp.append(Yv[m].mean())
    for tq in TPROF:
        if tt == tq:
            # Leaf cells only (yt all_data skips covered cells): shell averages of the mixture T (cell volume) and Y (gas volume)
            x, y, z, h = (np.array(ad["index", c]) for c in ("x", "y", "z", "dx"))
            r = np.sqrt(x*x+y*y+z*z); dxf = float(h.min())
            rT, Ta = shell_avg(r, VF*TL+(1.0-VF)*TG, h**3, dxf, re)
            rY, Ya = shell_avg(r, Yv, (1.0-VF)*h**3, dxf, re)
            prof[tq] = (rT, Ta, rY, Ya)
tp, TIp, YIp = map(np.array, (tp, TIp, YIp))


def panel_d2(a):
    a.plot(tm, (Rm/R0)**2, color=EXA, lw=1.5, ls="--", label="model")
    a.plot(t, d2m, color=SIM, lw=2, label="simulation")
    a.set(xlabel="t [s]", ylabel=r"$(d/d_0)^2$", xlim=(0, t[-1]), ylim=(0, 1.02)); a.legend(frameon=False)
    a.set_ylim(min(0.95*min(d2m.min(), (Rm[tm <= t[-1]]/R0).min()**2), 0.9), 1.02)


def panel_TI(a):
    a.plot(tm, TIm, color=EXA, lw=1.5, ls="--", label="model")
    a.plot(t[1:], TImon[1:], color="#b0b0b0", lw=1, label="all mixed cells (monitor)")
    a.plot(tp, TIp, color=SIM, lw=0, marker="o", ms=5, label=rf"cells with ${SLIVER:g}\leq VF\leq 1-{SLIVER:g}$")
    top = max(Td0+5, TIp.max()+5 if len(TIp) else Td0+5, TImon[len(t)//10:].max()+5)
    a.set(xlabel="t [s]", ylabel=r"$T_\Gamma$ [K]", xlim=(0, t[-1]), ylim=(min(Td0, TIm.min())-5, top)); a.legend(frameon=False, fontsize=8)


def panel_prof(a, k):
    for tq, c in zip(TPROF, TCOL):
        if tq not in prof: continue
        rT, T, rY, Y = prof[tq]; Tmod, Ymod, Rq = model_profile(tq)
        a.plot((rT, rY)[k]*1e6, (T, Y)[k], color=c, lw=1.8)
        a.plot(rr*1e6, (Tmod, Ymod)[k], color=c, lw=1.5, ls="--", label=f"t = {tq/TU:.3g} {TUN}")
        a.axvline(Rq*1e6, color=c, lw=0.6, ls=":")
    a.set(xlabel=r"r [$\mu$m]", ylabel=("T [K]", r"$Y_v$")[k], xlim=(0, re*1e6))
    a.legend(frameon=False, fontsize=8, title="solid: shell average, dashed: model", title_fontsize=8)


fig, ax = plt.subplots(2, 2, figsize=(10, 7.5), constrained_layout=True)
panel_d2(ax[0, 0]); ax[0, 0].set_title(r"$(d/d_0)^2$ (PR Fig. 9b)")
panel_TI(ax[0, 1]); ax[0, 1].set_title(r"Interface temperature (PR Fig. 9a)")
panel_prof(ax[1, 0], 0); ax[1, 0].set_title("Temperature profiles")
panel_prof(ax[1, 1], 1); ax[1, 1].set_title("Vapor mass fraction profiles")
out = HERE/(CASE+"_validation.pdf"); fig.savefig(out); fig.savefig(out.with_suffix(".png"), dpi=130)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
ax[0].plot(tm, Rm*1e6, color=EXA, lw=1.5, ls="--", label="model")
ax[0].plot(t, np.sqrt(d2m)*R0*1e6, color=SIM, lw=2, label="simulation")
ax[0].set(xlabel="t [s]", ylabel=r"R [$\mu$m]", xlim=(0, t[-1]), ylim=(0, 1.05*R0*1e6)); ax[0].legend(frameon=False)
panel_prof(ax[1], 0)
out2 = HERE/(CASE+"_talk.pdf"); fig.savefig(out2); fig.savefig(out2.with_suffix(".png"), dpi=130)

for tq in np.linspace(0.1, 1.0, 10)*t[-1]:
    j = np.argmin(abs(t-tq)); Rq = np.interp(t[j], tm, Rm)
    print(f"t={t[j]:.4e}  d2 mass {d2m[j]:.4f} volume {d2v[j]:.4f} model {(Rq/R0)**2:.4f}  err {d2m[j]/(Rq/R0)**2-1:+.2%}")
for a, b, c in zip(tp, TIp, YIp):
    print(f"t={a:.4e}  T_Gamma {b:.2f} model {np.interp(a, tm, TIm):.2f}  Y_Gamma {c:.4f} model {np.interp(a, tm, YIm):.4f}")
print(out, out2)
