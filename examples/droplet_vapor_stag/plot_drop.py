"""2D drop in its own superheated vapor: droplet_vapor_stag monitors and vapor temperature vs the quasi-steady solution.
Usage: python plot_drop.py [case, default dropvap_nx64_test]  ->  <case>.pdf (diagnostics); mesh study figure: plot_mesh_study.py"""
import sys
from math import log, sqrt
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt

HERE = Path(__file__).resolve().parent
CASE = (sys.argv[1:] or ["dropvap_nx64_test"])[0]
# Must match input: Tsat, far-field superheat, cp_v, h_lg (N10), domain length
TSAT, DT, CPV, HLG, L = 500.0, 20.0, 2000.0, 1.0e5, 2.0e-3
B, RE = CPV*DT/HLG, sqrt(2.0)*L
SIM, EXA = "#2a78d6", "#3d3d3d"


def T_qs(r, R):
    A = log(1.0+B)/log(RE/R)
    return np.where(r > R, TSAT+(HLG/CPV)*((r/R)**A-1.0), np.nan)


d = np.loadtxt(HERE/"monitor"/("drop_"+CASE), skiprows=2)
t, R, Rex, mdot, mqs = d[:, 1]*1e3, d[:, 2], d[:, 3], d[:, 5], d[:, 6]

yt.set_log_level(40)
files = sorted((HERE/"amrviz"/CASE).glob("plt.nga2.cell.*"), key=lambda p: int(p.name.split(".")[-1]))
ds = yt.load(str(files[-1])); n = int(ds.domain_dimensions[0]); tp = float(ds.current_time)
cg = ds.covering_grid(level=0, left_edge=ds.domain_left_edge, dims=ds.domain_dimensions)
VF = np.array(cg["boxlib", "VF"])[:, :, 0]; TG = np.array(cg["boxlib", "TG"])[:, :, 0]
dx = L/n; xc = (np.arange(n)+0.5)*dx
Rp = np.interp(tp*1e3, t, R)
X, Y = np.meshgrid(xc, xc, indexing="ij"); RR = np.sqrt(X**2+Y**2)
Tgas = np.where(VF < 1e-6, TG, np.nan)

fig = plt.figure(figsize=(11, 7.5), constrained_layout=True)
gs = fig.add_gridspec(2, 3)
a = fig.add_subplot(gs[0, 0])
a.plot(t, R*1e3, color=SIM, lw=2, label="simulated")
a.plot(t, Rex*1e3, color=EXA, lw=1.5, ls="--", label="quasi-steady")
a.set(xlabel="t [ms]", ylabel="R [mm]", title="Drop radius"); a.legend(frameon=False)
a = fig.add_subplot(gs[0, 1])
a.plot(t[1:], (R/Rex-1.0)[1:]*1e6, color=SIM, lw=2)
a.axhline(0, color="#b0b0b0", lw=0.8)
a.set(xlabel="t [ms]", ylabel=r"$R/R_{ex}-1$  [$10^{-6}$]", title="Radius error")
a = fig.add_subplot(gs[0, 2])
a.plot(t[1:], mdot[1:]*1e3, color=SIM, lw=1.2, marker="o", ms=3, label="simulated (over monitor period)")
a.plot(t[1:], mqs[1:]*1e3, color=EXA, lw=1.5, ls="--", label=r"quasi-steady $\dot m'(R)$")
a.set(xlabel="t [ms]", ylabel=r"$\dot m'$ [g/(m s)]", title="Evaporation rate per unit depth"); a.legend(frameon=False, fontsize=8)
a = fig.add_subplot(gs[1, 0:2])
r_ax = np.sqrt(xc**2+(0.5*dx)**2); r_dg = sqrt(2.0)*xc
rf = np.linspace(Rp, L*sqrt(2.0), 400)
a.plot(rf*1e3, T_qs(rf, Rp), color=EXA, lw=1.5, ls="--", label="quasi-steady")
a.plot(r_ax*1e3, Tgas[:, 0], color=SIM, lw=0, marker="o", ms=5, label="simulated, x-axis row")
a.plot(r_dg*1e3, np.diag(Tgas), color="#104281", lw=0, marker="s", ms=4, mfc="none", label="simulated, diagonal")
a.axvline(Rp*1e3, color="#b0b0b0", lw=0.8); a.text(Rp*1e3, TSAT+DT*0.95, " R", color="#6b6b6b")
a.set(xlabel="r [mm]", ylabel="T [K]", title=f"Vapor temperature at t = {tp*1e3:.2f} ms (pure-vapor cells)"); a.legend(frameon=False)
a = fig.add_subplot(gs[1, 2])
err = Tgas-T_qs(RR, Rp); lim = np.nanmax(np.abs(err))
im = a.pcolormesh(xc*1e3, xc*1e3, err.T, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="nearest")
a.contour(xc*1e3, xc*1e3, VF.T, levels=[0.5], colors="k", linewidths=1)
a.set(xlabel="x [mm]", ylabel="y [mm]", title=r"$T-T_{qs}$ [K]", aspect="equal")
fig.colorbar(im, ax=a, shrink=0.8)
out = HERE/(CASE+".pdf"); fig.savefig(out); fig.savefig(out.with_suffix(".png"), dpi=130)
print(out, f"plotfile t={tp:.3e} s, R={Rp:.6e} m, max|T-Tqs|={lim:.3e} K, mean mdot/mdot_qs-1={np.mean(mdot[1:]/mqs[1:])-1:+.3e}")

