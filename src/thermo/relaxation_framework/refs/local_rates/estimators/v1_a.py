"""Follow-up V1 part A: 3D stagnation constants (A1), sphere front (A2), PA with clamping on the cylinder (A3)."""
import os
import sys
import csv
import time
import numpy as np
from scipy.integrate import solve_bvp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bl import FS, march, MarchTable, PR

OUT = os.path.dirname(os.path.abspath(__file__))
XIL = (np.arange(1, 17) - 0.5) / 16.0
t0 = time.time()
L = []


def say(msg):
    print(msg)
    L.append(msg)


# ---------------------------------------------------------------- A1 Howarth 3D stagnation point
def stag3d(c, Pr=PR, eta_max=12.0):
    def ode(eta, Y):
        f, f1, f2, g, g1, g2, th, th1 = Y
        s = f + c * g
        return np.vstack([f1, f2, -s * f2 - 1.0 + f1**2, g1, g2, -s * g2 - c * (1.0 - g1**2), th1, -Pr * s * th1])

    def bc(Ya, Yb):
        return np.array([Ya[0], Ya[1], Ya[3], Ya[4], Ya[6], Yb[1] - 1.0, Yb[4] - 1.0, Yb[6] - 1.0])

    eta = np.linspace(0.0, eta_max, 600)
    e = np.exp(-eta)
    Y0 = np.vstack([eta - (1 - e), 1 - e, e, eta - (1 - e), 1 - e, e, 1 - e, e])
    sol = solve_bvp(ode, bc, eta, Y0, tol=1e-10, max_nodes=200000)
    if sol.status != 0:
        raise RuntimeError("stag3d failed c=%g: %s" % (c, sol.message))
    return sol.y[2, 0], sol.y[5, 0], sol.y[7, 0]


CS = [0.0, 0.25, 0.5, 0.75, 1.0]
CT = {}
say("A1 Howarth 3D stagnation (Pr=0.7): c  f''(0)  g''(0)  theta'(0)  C=theta'/sqrt(1+c)")
for c in CS:
    f2, g2, t1 = stag3d(c)
    f2b, g2b, t1b = stag3d(c, eta_max=10.0)
    CT[c] = t1 / np.sqrt(1 + c)
    say("   c=%.2f  %.5f  %.5f  %.5f  %.5f   (eta_max 10 vs 12: %.1e)" % (c, f2, g2, t1, CT[c], abs(t1 - t1b)))
    if c == 0.0:
        say("   acceptance c=0: theta'(0)=%.5f vs theta'_H(FS m=1) = %.5f" % (t1, FS(m=1.0).thp0))
    if c == 1.0:
        say("   acceptance c=1: f''(0)=%.5f vs Homann 1.3119 (err %.2e)" % (f2, abs(f2 / 1.3119 - 1)))
        say("   C(1)*sqrt(2)*Pr^-0.4 = %.4f (Sibulkin 0.763)" % (CT[1.0] * np.sqrt(2) * PR**-0.4))
C0, C1 = CT[0.0], CT[1.0]

# ---------------------------------------------------------------- Blasius tables (as estimators.py)
fs0 = FS(m=0.0)
th0 = fs0.thp0
ETA_T = np.linspace(0.0, 12.0, 24001)
FP0 = fs0.sol.sol(ETA_T)[1]
imx = np.argmax(FP0 >= 0.9999)
ETA_INV, FP_INV = ETA_T[:imx + 1], FP0[:imx + 1]

# ---------------------------------------------------------------- march helper


def beta_arr(s, ue, xi, due, r=None, b0=1.0):
    b = np.empty_like(s)
    b[0] = b0
    rr = np.ones_like(s) if r is None else r
    b[1:] = 2 * xi[1:] * due[1:] / (ue[1:]**2 * rr[1:]**2)
    return b


# ---------------------------------------------------------------- A2 sphere
ds = np.radians(10.0) / 64.0
s = np.arange(0.0, np.radians(100.0) + 1e-9, ds)
ue = 1.5 * np.sin(s)
omc = 2 * np.sin(s / 2)**2
cs = 1 - omc
xi = 1.5 * omc**2 * (2 + cs) / 3.0
due = 1.5 * np.cos(s)
r = np.sin(s)
r_s = march(s, ue, xi, beta_arr(s, ue, xi, due, r, 0.5))
say("A2 sphere marcher: %s; last station %.2f deg, f''(0)=%.4f" % (r_s["status"], np.degrees(r_s["s"][-1]), r_s["f2w"][-1]))


def sph_ue(x): return 1.5 * np.sin(x)
def sph_xi(x): return 1.5 * (2 * np.sin(x / 2)**2)**2 * (2 + np.cos(x)) / 3.0
def sph_r(x): return np.sin(x)


for Re in (1e3, 1e4, 1e5):
    nu = 2.0 / Re
    tab = MarchTable(r_s, nu, sph_ue, sph_xi, 3.0, sph_r)
    f2_, g2_, t1_ = stag3d(1.0)
    hH = t1_ * np.sqrt(1.5 / nu)
    errs = [float(tab.hex(x)) / hH - 1 for x in (0.0, np.radians(10.0 / 64), np.radians(10.0 / 16))]
    say("   Re_D=%g: h_exact/h_Howarth(c=1,a=1.5) - 1 at s=0, 0.16 deg, 0.63 deg: %.2e %.2e %.2e" % (Re, *errs))
    if Re == 1e4:
        say("   h_exact(theta) Re=1e4, 0..80 deg: " + " ".join("%.1f" % float(tab.hex(np.radians(t))) for t in range(0, 90, 10)))

CPDS = [25, 50, 100, 200, 400, 800, 1600, 3200]
SPH_EST = ["S1_C0", "S1_C1", "S2_C0", "S2_C1"]
sph_stats = {}
sph_rows = []
sph_front = {}
n_na = 0
for Re in (1e3, 1e4, 1e5):
    nu = 2.0 / Re
    tab = MarchTable(r_s, nu, sph_ue, sph_xi, 3.0, sph_r)
    for cpd in CPDS:
        Delta = 2.0 / cpd
        for th in range(0, 90, 10):
            sc = np.radians(th)
            if sc + Delta > tab.send:
                n_na += 1
                continue
            y = {1: (1.5 - XIL) * Delta, 2: (2.5 - XIL) * Delta}
            hex_ = float(tab.hex(sc))
            res = {}
            for rr_ in (1, 2):
                a = (tab.ut(sc + Delta, y[rr_]) - tab.ut(sc - Delta, y[rr_])) / (2 * Delta)
                if th == 0:
                    Ds = 2 * a  # u cot(s) -> du/ds as s -> 0 (u antisymmetric)
                else:
                    Ds = a + tab.ut(sc, y[rr_]) / np.tan(sc)
                bad = ~(Ds > 0)
                for nmC, C in (("C0", C0), ("C1", C1)):
                    h = np.where(bad, 0.0, C * np.sqrt(np.where(bad, 1.0, Ds) / nu))
                    nm = "S%d_%s" % (rr_, nmC)
                    ratio = h / hex_
                    v = ratio[~bad]
                    sph_stats[(Re, cpd, th, nm)] = dict(med=np.median(v) if len(v) else np.nan, mn=v.min() if len(v) else np.nan,
                                                        mx=v.max() if len(v) else np.nan, fl=bad.mean(),
                                                        med0=np.median(np.where(bad, 0.0, ratio)), hex=hex_)
                    res[nm] = (h, bad)
            for j in range(16):
                sph_rows.append([Re, cpd, th, j + 1, XIL[j], hex_] + [x for nm in SPH_EST for x in (res[nm][0][j], int(res[nm][1][j]))])
    for cpd in CPDS:
        sts = [th for th in range(0, 90, 10) if (Re, cpd, th, "S1_C0") in sph_stats]
        thr = np.radians(sts)
        hx = np.array([sph_stats[(Re, cpd, th, "S1_C0")]["hex"] for th in sts])
        for nm in SPH_EST:
            m1 = np.array([sph_stats[(Re, cpd, th, nm)]["med"] for th in sts])
            m0 = np.array([sph_stats[(Re, cpd, th, nm)]["med0"] for th in sts])
            ok = np.isfinite(m1)
            r1 = np.trapz(m1[ok] * hx[ok], thr[ok]) / np.trapz(hx[ok], thr[ok]) if ok.sum() > 1 else np.nan
            sph_front[(Re, cpd, nm)] = (r1, np.trapz(m0 * hx, thr) / np.trapz(hx, thr), len(sts), int(ok.sum()))
say("   sphere stations n/a (s+Delta beyond table): %d" % n_na)
with open(os.path.join(OUT, "sphere_samples.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Re_D", "CPD", "theta", "xi_l_idx", "xi_l", "h_exact"] + [x for nm in SPH_EST for x in ("h_" + nm, "flag_" + nm)])
    w.writerows(sph_rows)
with open(os.path.join(OUT, "sphere_stats.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Re_D", "CPD", "theta", "est", "median", "min", "max", "frac_flagged", "median_flag0", "h_exact"])
    for k, v in sph_stats.items():
        w.writerow(list(k) + [v["med"], v["mn"], v["mx"], v["fl"], v["med0"], v["hex"]])
with open(os.path.join(OUT, "sphere_front.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Re_D", "CPD", "est", "ratio_unflagged_median", "ratio_flagged_as_0", "n_stations", "n_used"])
    for k, v in sph_front.items():
        w.writerow(list(k) + list(v))

say("Sphere Re_D=1e4: median ratio/flagged%% (C0 = C(0)=%.4f, C1 = C(1)=%.4f); columns theta 0..80 deg" % (C0, C1))
for cpd in (25, 100, 800):
    for nm in SPH_EST:
        ln = "  CPD %-4d %-6s |" % (cpd, nm)
        for th in range(0, 90, 10):
            v = sph_stats.get((1e4, cpd, th, nm))
            ln += " %4.2f/%-3.0f" % (v["med"], 100 * v["fl"]) if (v and np.isfinite(v["med"])) else (" nan/%-3.0f " % (100 * v["fl"]) if v else "   n/a   ")
        say(ln)
say("Sphere front integrals Re_D=1e4 (unflagged median / flagged as 0), stations 0..80:")
say("  CPD   " + " ".join("%-12s" % nm for nm in SPH_EST))
for cpd in CPDS:
    say("  %-5d " % cpd + " ".join("%4.2f/%-7.2f" % sph_front[(1e4, cpd, nm)][:2] for nm in SPH_EST))

# ---------------------------------------------------------------- A3 PA clamped, cylinder law H, Re_D=1e4
ds = np.radians(10.0) / 64.0
s = np.arange(0.0, 2.2, ds)
ueh = 1.814 * s - 0.271 * s**3 - 0.0471 * s**5
xih = 0.907 * s**2 - 0.06775 * s**4 - 0.00785 * s**6
dueh = 1.814 - 0.813 * s**2 - 0.2355 * s**4
r_h = march(s, ueh, xih, beta_arr(s, ueh, xih, dueh))
ue_f = lambda x: 1.814 * x - 0.271 * x**3 - 0.0471 * x**5
xi_f = lambda x: 0.907 * x**2 - 0.06775 * x**4 - 0.00785 * x**6
nu = 2.0 / 1e4
tab = MarchTable(r_h, nu, ue_f, xi_f, 1.814)
PAC = {}
pac_rows = []
for cpd in CPDS:
    Delta = 2.0 / cpd
    sts, m_c, m_c0, m_u, m_u0, hxs = [], [], [], [], [], []
    for th in range(0, 80, 10):
        sc = np.radians(th)
        y1, y2 = (1.5 - XIL) * Delta, (2.5 - XIL) * Delta
        u1, u2 = tab.ut(sc, y1), tab.ut(sc, y2)
        with np.errstate(invalid="ignore", divide="ignore"):
            q = u1 / u2
        badq = ~(q > 0)
        hex_ = float(tab.hex(sc))
        qc = np.minimum(q, 0.99)
        hc = np.where(badq, 0.0, th0 * np.interp(np.where(badq, 0.5, qc), FP_INV, ETA_INV) / y1)
        bu = ~((q < 0.99) & (q > 0))
        hu = np.where(bu, 0.0, th0 * np.interp(np.where(bu, 0.5, q), FP_INV, ETA_INV) / y1)
        rc, ru = hc / hex_, hu / hex_
        sts.append(th)
        hxs.append(hex_)
        m_c.append(np.median(rc[~badq]) if (~badq).any() else np.nan)
        m_c0.append(np.median(rc))
        m_u.append(np.median(ru[~bu]) if (~bu).any() else np.nan)
        m_u0.append(np.median(ru))
        pac_rows.append([cpd, th, m_c[-1], rc[~badq].min() if (~badq).any() else np.nan, rc[~badq].max() if (~badq).any() else np.nan,
                         badq.mean(), np.mean(q >= 0.99) if (~badq).any() else np.nan, m_u[-1], bu.mean()])
    thr, hx = np.radians(sts), np.array(hxs)
    m_c, m_c0, m_u, m_u0 = map(np.array, (m_c, m_c0, m_u, m_u0))
    ok = np.isfinite(m_c)
    okp = np.isfinite(m_u)
    PAC[cpd] = (np.trapz(m_c[ok] * hx[ok], thr[ok]) / np.trapz(hx[ok], thr[ok]), np.trapz(m_c0 * hx, thr) / np.trapz(hx, thr),
                np.trapz(m_u[okp] * hx[okp], thr[okp]) / np.trapz(hx[okp], thr[okp]) if okp.sum() > 1 else np.nan,
                np.trapz(m_u0 * hx, thr) / np.trapz(hx, thr), m_c)
with open(os.path.join(OUT, "pa_clamped.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["CPD", "theta", "PAc_median", "PAc_min", "PAc_max", "frac_q_le_0", "frac_q_ge_0.99_clamped", "PA_median", "PA_frac_flagged"])
    w.writerows(pac_rows)
say("A3 cylinder law H Re_D=1e4 front integrals (stations 0..70 (clamped: median over unflagged / flagged as 0); PA unclamped for reference)")
say("  CPD   PA_clamped(unfl/fl0)   PA(unfl/fl0)   PA_clamped median at 10,40,70 deg")
for cpd in CPDS:
    p = PAC[cpd]
    say("  %-5d %5.2f/%-5.2f          %5.2f/%-5.2f    %5.2f %5.2f %5.2f" % (cpd, p[0], p[1], p[2], p[3], p[4][1], p[4][4], p[4][7]))
say("done %.1fs" % (time.time() - t0))
with open(os.path.join(OUT, "v1_a_summary.txt"), "w") as fh:
    fh.write("\n".join(L) + "\n")
