"""Offline test of local estimators of the gas-side film heat-transfer coefficient h against exact laminar BL solutions.

Estimators: S1,S2 (strain on rows 1,2), PA (profile inversion, edge from row 2), PB (two-point shape inversion).
Nondimensional, k=1, Pr=0.7. Departures: curvature neglected, point values of u_t (not face/cell values).
"""
import os
import sys
import csv
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bl import FS, march, MarchTable, PR

OUT = os.path.dirname(os.path.abspath(__file__))
K = 1.0
XIL = (np.arange(1, 17) - 0.5) / 16.0
EST = ["S1", "S2", "PA", "PB"]
RES_MARCH = 10.0 / 64.0  # degrees per marching step = 10/64

# ---------------------------------------------------------------- references
lines_acc = []


def acc(msg):
    print(msg)
    lines_acc.append(msg)


fs1 = FS(m=1.0)
fs0 = FS(m=0.0)
thH = fs1.thp0
th0 = fs0.thp0
acc("FS acceptance (Pr=0.7): f''(0) m=0 %.5f (0.4696)  m=1 %.5f (1.2326) | Nu/sqrtRe m=0 %.5f (0.2927)  m=1 %.5f (0.4959)"
    % (fs0.fpp0, fs1.fpp0, th0 * np.sqrt(0.5), thH))
fs12 = FS(m=1.0, eta_max=10.0)
acc("  eta_max 12 vs 10 insensitivity: df''(0)=%.1e dtheta'(0)=%.1e" % (abs(fs1.fpp0 - fs12.fpp0), abs(fs1.thp0 - fs12.thp0)))

# Blasius tables for the estimators
ETA_T = np.linspace(0.0, 12.0, 24001)
FP0 = fs0.sol.sol(ETA_T)[1]
imx = np.argmax(FP0 >= 0.9999)
assert np.all(np.diff(FP0[:imx + 1]) > 0)
ETA_INV, FP_INV = ETA_T[:imx + 1], FP0[:imx + 1]


def fp0(eta):
    return fs0.sol.sol(np.minimum(eta, 12.0))[1]


# PB inversion tables per xi_l (c = y2/y1 depends only on xi_l)
PB_TAB = []
pb_mono = True
for xl in XIL:
    c = (2.5 - xl) / (1.5 - xl)
    eta = np.linspace(1e-3, 12.0, 24000)
    R = fp0(eta) / fp0(c * eta)
    R = np.concatenate([[1.0 / c], R])
    eta = np.concatenate([[0.0], eta])
    imax = np.argmax(R >= 0.99)
    mono = np.all(np.diff(R[:imax + 1]) > 0)
    pb_mono &= bool(mono)
    PB_TAB.append((c, R[:imax + 1], eta[:imax + 1]))
acc("PB ratio f0'(eta)/f0'(c eta) monotone increasing from 1/c to 0.99 for all 16 xi_l (c in [%.3f,%.3f]): %s"
    % (PB_TAB[-1][0], PB_TAB[0][0], pb_mono))

# ---------------------------------------------------------------- marcher validation
t0 = time.time()
for m in (1.0, 0.5):
    s = np.linspace(0.0, 1.0, 401)
    r = march(s, s**m, s**(m + 1) / (m + 1), np.full_like(s, 2 * m / (m + 1)))
    f = FS(m=m)
    tab = MarchTable(r, 1e-4, lambda x, m=m: x**m, lambda x, m=m: x**(m + 1) / (m + 1), 1.0)
    hfs = f.thp0 * np.sqrt((m + 1) * 1.0 / (2 * 1e-4 * 1.0))
    acc("marcher vs FS m=%.1f at s=1: f''(0) err %.2e, h err %.2e (h_FS=%.4f)" %
        (m, r["f2w"][-1] / f.fpp0 - 1, float(tab.hex(1.0)) / hfs - 1, hfs))
s = np.arange(0.0, 1.2, 1e-3)
ue = 1 - s / 8
xi = s - s**2 / 16
r = march(s, ue, xi, 2 * xi * (-1 / 8) / ue**2)
sh = r["s"][-4:]
f2 = r["f2w"][-4:]
zc = sh[-1] - f2[-1] * (sh[-1] - sh[-2]) / (f2[-1] - f2[-2])
acc("extra non-similar check, Howarth U=1-s/8: wall shear -> 0 at s~%.4f (literature 0.9604; march stops %s)" % (zc, r["status"]))

# ---------------------------------------------------------------- cylinder marching
CYL = {}
for law in "HP":
    ds = np.radians(10.0) / 64.0
    s = np.arange(0.0, 2.2, ds)
    if law == "H":
        ue = 1.814 * s - 0.271 * s**3 - 0.0471 * s**5
        xi = 0.907 * s**2 - 0.06775 * s**4 - 0.00785 * s**6
        due = 1.814 - 0.813 * s**2 - 0.2355 * s**4
        a0 = 1.814
        ue_f = lambda x: 1.814 * x - 0.271 * x**3 - 0.0471 * x**5
        xi_f = lambda x: 0.907 * x**2 - 0.06775 * x**4 - 0.00785 * x**6
    else:
        ue, xi, due, a0 = 2 * np.sin(s), 2 * (1 - np.cos(s)), 2 * np.cos(s), 2.0
        ue_f = lambda x: 2 * np.sin(x)
        xi_f = lambda x: 2 * (1 - np.cos(x))
    beta = np.empty_like(s)
    beta[0] = 1.0
    beta[1:] = 2 * xi[1:] * due[1:] / ue[1:]**2
    r = march(s, ue, xi, beta)
    CYL[law] = dict(res=r, ue=ue_f, xi=xi_f, a0=a0)
    acc("cylinder law %s: marcher %s; last station %.2f deg, f''(0)=%.4f, %.1fs" %
        (law, r["status"], np.degrees(r["s"][-1]), r["f2w"][-1], time.time() - t0))
    # station values at 0..80 deg
    n = 64
    idx = [k * n for k in range(9) if k * n < len(r["s"])]
    acc("   theta'(0) at 0,10,..deg: " + " ".join("%.4f" % r["th1w"][i] for i in idx))
# step-size check on law H at 70 deg (ds/2)
for law in "H":
    ds = np.radians(10.0) / 128.0
    s = np.arange(0.0, 1.5, ds)
    ue = 1.814 * s - 0.271 * s**3 - 0.0471 * s**5
    xi = 0.907 * s**2 - 0.06775 * s**4 - 0.00785 * s**6
    due = 1.814 - 0.813 * s**2 - 0.2355 * s**4
    beta = np.empty_like(s)
    beta[0] = 1.0
    beta[1:] = 2 * xi[1:] * due[1:] / ue[1:]**2
    r2 = march(s, ue, xi, beta)
    r1 = CYL[law]["res"]
    d = max(abs(r2["th1w"][k * 128] / r1["th1w"][k * 64] - 1) for k in range(1, 8))
    d2 = max(abs(r2["f2w"][k * 128] / r1["f2w"][k * 64] - 1) for k in range(1, 8))
    acc("marching step check (ds halved), law H 10..70 deg: max rel diff theta'(0) %.1e, f''(0) %.1e" % (d, d2))
acc("   departures: curvature neglected in sampling; point values u_t(s,y_r) instead of face/cell values")

# ---------------------------------------------------------------- estimators


def estimate(ut, s, Delta, nu):
    y1 = (1.5 - XIL) * Delta
    y2 = (2.5 - XIL) * Delta
    u1, u2 = ut(s, y1), ut(s, y2)
    a1 = (ut(s + Delta, y1) - ut(s - Delta, y1)) / (2 * Delta)
    a2 = (ut(s + Delta, y2) - ut(s - Delta, y2)) / (2 * Delta)
    out = {}
    h = {}
    fl = {}
    for nm, a in (("S1", a1), ("S2", a2)):
        bad = ~(a > 0)
        h[nm] = np.where(bad, 0.0, K * thH * np.sqrt(np.where(bad, 1.0, a) / nu))
        fl[nm] = bad
    q = u1 / u2
    bad = ~((q < 0.99) & (q > 0))
    eta1 = np.interp(np.where(bad, 0.5, q), FP_INV, ETA_INV)
    h["PA"] = np.where(bad, 0.0, K * th0 * eta1 / y1)
    fl["PA"] = bad
    qb = u1 / u2
    hb = np.zeros(16)
    fb = np.zeros(16, dtype=bool)
    for i, (c, R, eta) in enumerate(PB_TAB):
        if (not (qb[i] > R[0])) or (qb[i] >= 0.99):
            fb[i] = True
        else:
            hb[i] = K * th0 * np.interp(qb[i], R, eta) / y1[i]
    h["PB"], fl["PB"] = hb, fb
    return dict(y1=y1, y2=y2, u1=u1, u2=u2, q=q, h=h, fl=fl)


# ---------------------------------------------------------------- runs
SAMPLES = []  # dict rows
STATS = {}  # (group,case,res,station,est) -> dict
QS = []  # (q, ratioPA, flagPA, ratioPB, flagPB)
rows_csv = []


def record(group, case, res, station, ex, hex_, extra=None):
    e = ex
    for j in range(16):
        row = [group, case, res, station, j + 1, XIL[j], e["y1"][j], e["y2"][j], e["u1"][j], e["u2"][j], e["q"][j], hex_]
        for nm in EST:
            row += [e["h"][nm][j], int(e["fl"][nm][j])]
        rows_csv.append(row)
    for nm in EST:
        ratio = e["h"][nm] / hex_
        fl = e["fl"][nm]
        v = ratio[~fl]
        STATS[(group, case, res, station, nm)] = dict(
            med=np.median(v) if len(v) else np.nan, mn=v.min() if len(v) else np.nan, mx=v.max() if len(v) else np.nan,
            fl=fl.mean(), med0=np.median(np.where(fl, 0.0, ratio)), hex=hex_)
    for j in range(16):
        QS.append((e["q"][j], e["h"]["PA"][j] / hex_, e["fl"]["PA"][j], e["h"]["PB"][j] / hex_, e["fl"]["PB"][j]))


# FS cases
FS_M = [1.0, 0.5, 0.0, -0.05]
FS_RES = [1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8]
NU_FS = 1e-4
s0 = 1.0
FSd99 = {}
for m in FS_M:
    f = FS(m=m)
    sc = lambda s: np.sqrt((m + 1) * s**m / (2 * NU_FS * s))
    d99 = f.eta99() / float(sc(s0))
    FSd99[m] = d99
    hex_ = f.thp0 * float(sc(s0))

    def ut(s, y, f=f, m=m, sc=sc):
        s, y = np.broadcast_arrays(np.asarray(s, float), np.asarray(y, float))
        return s**m * f.fp(y * sc(s))

    for r in FS_RES:
        Delta = r * d99
        e = estimate(ut, s0, Delta, NU_FS)
        record("FS", "m=%g" % m, r, 0.0, e, hex_)

# Cylinder cases
RE = [1e3, 1e4, 1e5]
CPDS = [25, 50, 100, 200, 400, 800, 1600, 3200]
DELTA0 = {}
NA = []
for law in "HP":
    c = CYL[law]
    for Re in RE:
        nu = 2.0 / Re
        tab = MarchTable(c["res"], nu, c["ue"], c["xi"], c["a0"])
        for cpd in CPDS:
            Delta = 2.0 / cpd
            DELTA0[(law, Re, cpd)] = Delta / float(tab.d99(0.0))
            for th in range(0, 90, 10):
                s = np.radians(th)
                if s > tab.send * (1 + 1e-9) or s + Delta > tab.send:
                    NA.append((law, Re, cpd, th))
                    continue
                e = estimate(tab.ut, s, Delta, nu)
                record("CYL", "%s_Re%g" % (law, Re), cpd, th, e, float(tab.hex(s)))
acc("cylinder stations n/a (s>table end or s+Delta>table end): %d  e.g. %s" % (len(NA), NA[:4]))

# ---------------------------------------------------------------- outputs: CSV
hdr = ["group", "case", "res", "station", "xi_l_idx", "xi_l", "y1", "y2", "u1", "u2", "q", "h_exact"]
for nm in EST:
    hdr += ["h_" + nm, "flag_" + nm]
with open(os.path.join(OUT, "samples.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(hdr)
    w.writerows(rows_csv)
with open(os.path.join(OUT, "stats.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["group", "case", "res", "station", "est", "median", "min", "max", "frac_flagged", "median_flag0", "h_exact"])
    for k, v in STATS.items():
        w.writerow(list(k) + [v["med"], v["mn"], v["mx"], v["fl"], v["med0"], v["hex"]])

# front integrals
FRONT = {}
for law in "HP":
    for Re in RE:
        case = "%s_Re%g" % (law, Re)
        for cpd in CPDS:
            sts = [th for th in range(0, 90, 10) if ("CYL", case, cpd, th, "PA") in STATS]
            thr = np.radians(sts)
            hx = np.array([STATS[("CYL", case, cpd, th, "PA")]["hex"] for th in sts])
            den = np.trapz(hx, thr)
            for nm in EST:
                m1 = np.array([STATS[("CYL", case, cpd, th, nm)]["med"] for th in sts])
                m0 = np.array([STATS[("CYL", case, cpd, th, nm)]["med0"] for th in sts])
                ok = np.isfinite(m1)  # unflagged column: only stations with at least one unflagged sample
                if ok.sum() > 1:
                    r1 = np.trapz(m1[ok] * hx[ok], thr[ok]) / np.trapz(hx[ok], thr[ok])
                else:
                    r1 = np.nan
                FRONT[(law, Re, cpd, nm)] = (r1, np.trapz(m0 * hx, thr) / den, len(sts), int(ok.sum()))
with open(os.path.join(OUT, "front_integrals.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["law", "Re_D", "CPD", "est", "ratio_unflagged_median", "ratio_flagged_as_0", "n_stations", "n_stations_used_col1", "Delta_over_delta99_theta0"])
    for k, v in FRONT.items():
        w.writerow([k[0], k[1], k[2], k[3], v[0], v[1], v[2], v[3], DELTA0[(k[0], k[1], k[2])]])

# q bins
Q = np.array(QS, dtype=float)
EDGES = [0.0, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99]
qb_rows = []
for i in range(6):
    lo, hi = EDGES[i], EDGES[i + 1]
    inb = (Q[:, 0] > lo) & (Q[:, 0] <= hi) if i > 0 else (Q[:, 0] > 0) & (Q[:, 0] <= hi)
    row = [lo, hi, int(inb.sum())]
    for rc, fc in ((1, 2), (3, 4)):
        good = inb & (Q[:, fc] == 0)
        v = Q[good, rc]
        row += [len(v), np.median(v) if len(v) else np.nan, np.percentile(v, 10) if len(v) else np.nan,
                np.percentile(v, 90) if len(v) else np.nan]
    qb_rows.append(row)
with open(os.path.join(OUT, "qbins.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["q_lo", "q_hi", "n_samples", "PA_n", "PA_med", "PA_p10", "PA_p90", "PB_n", "PB_med", "PB_p10", "PB_p90"])
    w.writerows(qb_rows)

# ---------------------------------------------------------------- summary.txt
S = []
S.append("Local h estimators vs exact laminar BL (k=1, Pr=0.7). ratio = h_est/h_exact over 16 xi_l; med [min,max] fl% = flagged fraction (PA,PB,S flagged samples excluded from med,min,max)")
S += lines_acc
S.append("FS table: delta99(s0) m=1,.5,0,-.05: " + " ".join("%.4f" % FSd99[m] for m in FS_M) + " (nu=1e-4, s0=1)")
S.append("%-6s %-6s |" % ("m", "Dl/d99") + "".join(" %-22s|" % (nm + " med  min  max fl%") for nm in EST))
for m in FS_M:
    for r in FS_RES:
        ln = "%-6g %-6.3g |" % (m, r)
        for nm in EST:
            v = STATS[("FS", "m=%g" % m, r, 0.0, nm)]
            ln += " %5.2f %5.2f %5.2f %3.0f |" % (v["med"], v["mn"], v["mx"], 100 * v["fl"])
        S.append(ln)
S.append("Cylinder Re_D=1e4 law H: median ratio / flagged% vs theta [deg]; rows CPD=D/Delta; Dl/d99 = Delta/delta99(theta=0)")
sts = list(range(0, 80, 10))
for nm in EST:
    S.append("%-3s CPD  Dl/d99 |" % nm + "".join(" %-8d" % th for th in sts))
    for cpd in CPDS:
        ln = "%-4d %-7.3g|" % (cpd, DELTA0[("H", 1e4, cpd)])
        for th in sts:
            key = ("CYL", "H_Re10000", cpd, th, nm)
            if key in STATS:
                v = STATS[key]
                ln += " %4.2f/%-3.0f" % (v["med"], 100 * v["fl"]) if np.isfinite(v["med"]) else "  nan/%-3.0f" % (100 * v["fl"])
            else:
                ln += "   n/a   "
        S.append(ln)
S.append("Front integrals int h_est dth / int h_exact: unflagged-median (stations with >=1 unflagged sample, PA/PB lack theta=0: u_t=0) / flagged-as-0 (all stations 0..70 H, 0..80 P)")
for law in "HP":
    for Re in (1e4,):
        S.append("law %s Re=1e4  CPD  Dl/d99(0)[1e3,1e4,1e5] |" % law + "".join(" %-11s" % nm for nm in EST))
        for cpd in CPDS:
            ln = "                  %-4d %5.2f %5.2f %5.2f    |" % (cpd, DELTA0[(law, 1e3, cpd)], DELTA0[(law, 1e4, cpd)], DELTA0[(law, 1e5, cpd)])
            for nm in EST:
                v = FRONT[(law, Re, cpd, nm)]
                ln += " %4.2f/%-5.2f" % (v[0], v[1]) if np.isfinite(v[0]) else "  nan/%-5.2f" % v[1]
            S.append(ln)
S.append("q bins (all FS+cylinder samples, PA q): n_all; for each est: n_unflagged median [p10,p90] of h_est/h_exact")
S.append("%-10s %5s | %5s %5s %5s %5s | %5s %5s %5s %5s" % ("q bin", "n", "PA n", "med", "p10", "p90", "PB n", "med", "p10", "p90"))
for r in qb_rows:
    S.append("%-4.2f-%-5.2f %5d | %5d %5.2f %5.2f %5.2f | %5d %5.2f %5.2f %5.2f" % tuple(r))
S.append("Files: stats.csv (all medians/min/max/flags), front_integrals.csv (all Re/laws), samples.csv, qbins.csv, fig_fs.pdf, fig_cyl.pdf")
with open(os.path.join(OUT, "summary.txt"), "w") as fh:
    fh.write("\n".join(S) + "\n")
print("summary lines:", len(S))

# ---------------------------------------------------------------- figures
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axs = plt.subplots(1, 4, figsize=(16, 3.8), sharey=True)
for ax, m in zip(axs, FS_M):
    for nm, mk in zip(EST, "osv^"):
        y = [STATS[("FS", "m=%g" % m, r, 0.0, nm)]["med"] for r in FS_RES]
        ax.semilogx(FS_RES, y, marker=mk, label=nm)
    ax.axhline(1.0, color="k", lw=0.5)
    ax.set_title("m=%g" % m)
    ax.set_xlabel(r"$\Delta/\delta_{99}$")
    ax.set_ylim(0, 2.5)
axs[0].set_ylabel(r"median $h_{est}/h_{exact}$")
axs[0].legend()
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig_fs.pdf"))

fig, axs = plt.subplots(1, 4, figsize=(16, 3.8), sharey=True)
for ax, nm in zip(axs, EST):
    for cpd in CPDS:
        ths = [th for th in range(0, 80, 10) if ("CYL", "H_Re10000", cpd, th, nm) in STATS]
        y = [STATS[("CYL", "H_Re10000", cpd, th, nm)]["med"] for th in ths]
        ax.plot(ths, y, marker=".", label="CPD %d" % cpd)
    ax.axhline(1.0, color="k", lw=0.5)
    ax.set_title(nm + " (Re_D=1e4, law H)")
    ax.set_xlabel(r"$\theta$ [deg]")
    ax.set_ylim(0, 2.5)
axs[0].set_ylabel(r"median $h_{est}/h_{exact}$")
axs[-1].legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig_cyl.pdf"))
print("done %.1fs" % (time.time() - t0))
