"""Compare NGA2 evaporation-front runs (runs/T<K>) with Simoes-Moreira & Shepherd (1999) data, the Rankine-Hugoniot + CJ
deflagration theory (both digitized from Le Metayer et al. 2005 Fig. 5) and Pelanti (2022) Fig. 7. Writes
evaporation_front_comparison.pdf. Front speed into the liquid is -U, with U the lab-frame front velocity."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from front_velocity import analyse

HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
INK, BLUE, ORANGE, AQUA, YELLOW = "#1a1a19", "#2a78d6", "#eb6834", "#1baf7a", "#eda100"

lm = {}
for line in (DATA/"lemetayer2005_fig5.csv").read_text().splitlines():
    if line.startswith("#"): continue
    k, T, v = line.split(); lm.setdefault(k, []).append((float(T)+273.15, float(v)))
lm = {k: np.array(v) for k, v in lm.items()}
pel = np.loadtxt(DATA/"pelanti2022_fig7.csv")

T_runs, U_mass, U_jump, p_a = [], [], [], []
for d in sorted((HERE/"runs").glob("T[0-9][0-9][0-9]")):
    res, _ = analyse(d/"amrviz"/"dodecane_stag_relax_pTg")
    T_runs.append(float(d.name[1:])); U_mass.append(-res["Umass"]); U_jump.append(-res["Ujump"]); p_a.append(res["pa"]/1.0e5)
    print(f"{d.name}: mdot={res['mdot']:.1f} U={res['Umass']:.4f} (jump {res['Ujump']:.4f}) p_b={res['pb']:.4e} p_a={res['pa']:.4e} u_b={res['ub']:.3f}")

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "xtick.color": "#5c5c57", "ytick.color": "#5c5c57", "axes.labelcolor": INK, "lines.linewidth": 2})
fig, ax = plt.subplots(1, 3, figsize=(11, 3.4), constrained_layout=True)

a = ax[0]
a.plot(lm["Ucj"][:, 0], lm["Ucj"][:, 1], color=ORANGE, label="RH + CJ theory (Le Métayer 2005)")
a.plot(pel[:, 0], pel[:, 2], "o", color=BLUE, ms=6, label="Pelanti 2022 (diffuse, computed)")
a.plot(lm["Uexp"][:, 0], lm["Uexp"][:, 1], "D", color=INK, ms=6, label="Experiment (Simões-Moreira & Shepherd)")
a.plot(T_runs, U_mass, "s", color=AQUA, ms=7, label="NGA2 sharp, mass method")
a.plot(T_runs, U_jump, "s", mfc="none", mec=AQUA, ms=7, mew=1.5, label="NGA2 sharp, jump formula")
a.axhline(0, color="#c3c2b7", lw=0.8, zorder=0)
a.set_xlabel("Superheated liquid temperature T (K)"); a.set_ylabel("Front speed into the liquid (m/s)")
a.set_title("Evaporation front speed, 400–500 µs", fontsize=9, loc="left")
a.legend(frameon=False, fontsize=7, loc="upper left")

a = ax[1]
a.plot(lm["pcj"][:, 0], lm["pcj"][:, 1], color=ORANGE, label="RH + CJ theory")
a.plot(lm["pexp"][:, 0], lm["pexp"][:, 1], "D", color=INK, ms=6, label="Experiment")
a.plot(T_runs, p_a, "s", color=AQUA, ms=7, label="NGA2 sharp")
a.set_xlabel("Superheated liquid temperature T (K)"); a.set_ylabel("Pressure behind the front (bar)")
a.set_title("Pressure behind the front, 400–500 µs", fontsize=9, loc="left")
a.legend(frameon=False, fontsize=7, loc="upper left")

a = ax[2]
for case, col, mk, lab in [("T523_n1400", YELLOW, "^", "dx = 1 mm"), ("T523", AQUA, "s", "dx = 0.5 mm"), ("T523_n5600", BLUE, "o", "dx = 0.25 mm")]:
    p = HERE/"runs"/case/"amrviz"/"dodecane_stag_relax_pTg"
    if not p.exists(): continue
    _, rows = analyse(p)
    t = np.array([r["t"] for r in rows]); mg = np.array([r["mg"] for r in rows])
    a.plot(t[1:]*1e6, np.gradient(mg, t)[1:], color=col, marker=mk, ms=3, lw=1.5, label=lab)
rho_l = 526.08
a.axhline(rho_l*np.interp(523.0, lm["Uexp"][:, 0], lm["Uexp"][:, 1]), color=INK, ls="--", lw=1, label="ρ_l × experimental speed")
a.set_xlabel("t (µs)"); a.set_ylabel("Evaporation mass flux (kg m⁻² s⁻¹)")
a.set_title("Mass flux history, T = 523 K", fontsize=9, loc="left")
a.legend(frameon=False, fontsize=7)
a.set_ylim(bottom=0)

fig.savefig(HERE/"evaporation_front_comparison.pdf")
print("wrote", HERE/"evaporation_front_comparison.pdf")
