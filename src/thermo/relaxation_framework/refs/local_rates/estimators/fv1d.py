"""Follow-up V1 part B: 1D stagnation-line finite-volume coupling test (planar Hiemenz), liquid at T_l=0, far gas T_inf=1.

Units a=1, alpha=k/(rho c)=1 (rho c=1, k=1), nu=Pr. Exchange rate set only in the interface cell 0.
"""
import os
import sys
import csv
import numpy as np
from scipy.linalg import solve_banded

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bl import FS, PR

OUT = os.path.dirname(os.path.abspath(__file__))
XIL = (np.arange(1, 17) - 0.5) / 16.0
a, k, nu, Tl, Tinf = 1.0, 1.0, PR, 0.0, 1.0
fH = FS(m=1.0)
thH, th0 = fH.thp0, FS(m=0.0).thp0
ETA_MAX = fH.eta_max
sq = np.sqrt(a * nu)
d99 = fH.eta99() * np.sqrt(nu / a)
q_exact = thH * k * np.sqrt(a / nu) * (Tinf - Tl)

fb = FS(m=0.0)
ETA_T = np.linspace(0.0, 12.0, 24001)
FP0 = fb.sol.sol(ETA_T)[1]
imx = np.argmax(FP0 >= 0.9999)
ETA_INV, FP_INV = ETA_T[:imx + 1], FP0[:imx + 1]


def f_H(eta):
    eta = np.asarray(eta, float)
    e = np.minimum(eta, ETA_MAX)
    return fH.sol.sol(e)[0] + (eta - e)  # f' = 1 beyond eta_max


def fp_H(eta):
    return fH.fp(eta)


def hcell(mode, xl, Delta):
    lg = (1 - xl) * Delta
    y1, y2 = (1.5 - xl) * Delta, (2.5 - xl) * Delta
    e1, e2 = y1 * np.sqrt(a / nu), y2 * np.sqrt(a / nu)
    hS = thH * k * np.sqrt(a * float(fp_H(e2)) / nu)
    hF = 2 * k / lg
    if mode == "S":
        return hS
    if mode == "F":
        return hF
    if mode == "H":
        return max(hS, hF)
    if mode == "PA":
        q = min(float(fp_H(e1) / fp_H(e2)), 0.99)
        return k * th0 * float(np.interp(q, FP_INV, ETA_INV)) / y1
    raise ValueError(mode)


def solve(mode, option, xl, Delta):
    al = 1 - xl
    lg = al * Delta
    ytop = max(8 * d99, 6 * Delta)
    N = int(np.ceil((ytop - lg) / Delta))
    yf = lg + np.arange(0, N + 1) * Delta  # top faces of cells 0..N
    va = sq * f_H(yf * np.sqrt(a / nu))  # |v| at top faces (index 0 -> cell 0)
    h = hcell(mode, xl, Delta)
    cond = option in ("plain", "dist", "plain_c")
    Cc = k / Delta if cond else 0.0
    Cp = {"none": 0.0, "dist": 0.0, "plain": al * k / Delta, "plain_c": 2 * k / ((1 + al) * Delta)}[option]
    Cd = k / ((0.5 + al) * Delta) if option == "dist" else 0.0
    n = N + 1  # unknowns T_0g, T_1..T_N
    lo = np.zeros(n)
    di = np.zeros(n)
    up = np.zeros(n)
    rhs = np.zeros(n)
    # cell 0: (va0+Cp)(T1-T0) - h(T0-Tl)=0
    di[0] = -(va[0] + Cp) - h
    up[0] = va[0] + Cp
    rhs[0] = -h * Tl
    for j in range(1, N + 1):
        cb = Cp if j == 1 else Cc
        # (va_j+Cc)(T_{j+1}-T_j) - cb(T_j-T_{j-1}) [- Cd(T_1-Tl) if j==1 dist]=0
        di[j] = -(va[j] + Cc) - cb - (Cd if j == 1 else 0.0)
        lo[j] = cb
        if j < N:
            up[j] = va[j] + Cc
        else:
            rhs[j] -= (va[j] + Cc) * Tinf
        if j == 1:
            rhs[j] -= Cd * Tl
    ab = np.zeros((3, n))
    ab[0, 1:] = up[:-1]
    ab[1, :] = di
    ab[2, :-1] = lo[1:]
    T = solve_banded((1, 1), ab, rhs)
    qm = h * (T[0] - Tl) + Cd * (T[1] - Tl)
    return qm / q_exact, T[0], T[1], h


MODES = ["S", "F", "H", "PA"]
OPTS = ["none", "plain", "dist", "plain_c"]
RES = [1 / 64, 1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8]
data = {}
rows = []
for mode in MODES:
    for opt in OPTS:
        for r in RES:
            Delta = r * d99
            out = np.array([solve(mode, opt, xl, Delta) for xl in XIL])
            data[(mode, opt, r)] = (np.median(out[:, 0]), out[:, 0].min(), out[:, 0].max(), np.median(out[:, 1]))
            for xl, o in zip(XIL, out):
                rows.append([mode, opt, r, xl, o[0], o[1], o[2], o[3]])
with open(os.path.join(OUT, "fv1d.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["mode", "option", "Delta_over_delta99", "xi_l", "q_model_over_q_exact", "T_0g", "T_1", "h_cell"])
    w.writerows(rows)

S = []
S.append("1D stagnation-line FV test: a=1, k=1, rho c=1, nu=Pr=0.7; delta99=%.4f, q_exact=%.5f. q_model/q_exact median over 16 xi_l" % (d99, q_exact))
S.append("options none/plain/dist as specified; plain_c = diagnostic with centre-to-centre conductance 2k/((1+alpha_g0)Delta) (not in spec)")
for mode in MODES:
    S.append("mode %s: Delta/d99 | " % mode + " | ".join("%-17s" % (o + " med[min,max] T0g") for o in OPTS))
    for r in RES:
        ln = "   %-9.4g | " % r
        for opt in OPTS:
            v = data[(mode, opt, r)]
            ln += "%5.2f[%4.2f,%5.2f]%5.2f | " % v
        S.append(ln)
with open(os.path.join(OUT, "fv1d_summary.txt"), "w") as fh:
    fh.write("\n".join(S) + "\n")
print("\n".join(S))
