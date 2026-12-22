"""Reference for two water columns pulled apart in a closed tube, and comparison with the probe monitor.

Reference: linear acoustics by the method of characteristics on the right half [0, L/2] (symmetry plane at x=0, wall at L/2),
with a discrete vapor cavity at the plane held at p_sat while it is open (DVCM); --nocav gives the tension solution.
Liquid properties come from the NASG parameters of the input file at (p0, T0).
Usage: python compare_dvcm.py --input input --run probes_pTg:pTg --run probes_p:p
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq


def read_input(path):
    d = {}
    for line in open(path):
        line = line.split('#')[0]
        if ':' in line:
            k, v = line.split(':', 1)
            d[k.strip()] = v.strip()
    return d


class NASG:
    def __init__(s, g, pinf, b, cv, q, qp):
        s.g, s.pinf, s.b, s.cv, s.q, s.qp = g, pinf, b, cv, q, qp
    def v(s, p, T): return (s.g - 1) * s.cv * T / (p + s.pinf) + s.b
    def h(s, p, T): return s.g * s.cv * T + s.b * p + s.q
    def sent(s, p, T): return s.cv * np.log(T**s.g / (p + s.pinf)**(s.g - 1)) + s.qp
    def gib(s, p, T): return s.h(p, T) - T * s.sent(p, T)
    def c(s, p, T):
        v = s.v(p, T)
        return np.sqrt(s.g * (p + s.pinf) * v**2 / (v - s.b))


def psat(L, V, T):
    """Lowest root of g_l = g_v at T (the physical branch)."""
    f = lambda lp: L.gib(np.exp(lp), T) - V.gib(np.exp(lp), T)
    lps = np.linspace(np.log(1e-3), np.log(1e9), 4000)
    fs = [f(x) for x in lps]
    for i in range(len(lps) - 1):
        if fs[i] * fs[i + 1] < 0:
            return np.exp(brentq(f, lps[i], lps[i + 1]))
    raise RuntimeError('no saturation root')


def dvcm(U0, Lh, p0, pv, Z, c, N=4000, tend=1.2e-3, cavity=True, xq=None):
    """Right half: node 0 is the symmetry plane, node N the wall; a cavity at p_sat may open at any node (DVCM).
    Each node has a left and right velocity (equal without cavity). Returns t, p(plane), p(xq), p(wall), total gas length."""
    dx = Lh / N; dt = dx / c
    iq = int(round((xq if xq is not None else 0.5 * Lh) / dx))
    p = np.full(N + 1, p0); uL = np.full(N + 1, U0); uR = uL.copy()
    uL[0] = uR[0] = 0.0; uL[-1] = uR[-1] = 0.0
    V = np.zeros(N + 1); t = 0.0; out = [(0.0, p0, p0, p0, 0.0)]
    while t < tend:
        Cp = p[:-1] + Z * uR[:-1]      # C+ arriving at nodes 1..N
        Cm = p[1:] - Z * uL[1:]        # C- arriving at nodes 0..N-1
        pn = p.copy(); uLn = uL.copy(); uRn = uR.copy(); Vn = V.copy()
        # Interior nodes
        pi = 0.5 * (Cp[:-1] + Cm[1:]); ui = (Cp[:-1] - Cm[1:]) / (2 * Z)
        cav = cavity & ((V[1:-1] > 0) | (pi < pv))
        a = (Cp[:-1] - pv) / Z; b = (pv - Cm[1:]) / Z
        Vi = np.where(cav, V[1:-1] + (b - a) * dt, 0.0)
        shut = cav & (Vi <= 0)
        cav = cav & ~shut
        pn[1:-1] = np.where(cav, pv, pi); Vn[1:-1] = np.where(cav, Vi, 0.0)
        uLn[1:-1] = np.where(cav, a, ui); uRn[1:-1] = np.where(cav, b, ui)
        # Symmetry plane: mirror velocity zero, half cavity
        pc = Cm[0]; Vc = 0.0; uc = 0.0
        if cavity and (V[0] > 0 or pc < pv):
            uc = (pv - Cm[0]) / Z; Vc = V[0] + uc * dt; pc = pv
            if Vc <= 0: Vc = 0.0; uc = 0.0; pc = Cm[0]
        pn[0] = pc; Vn[0] = Vc; uRn[0] = uc; uLn[0] = 0.0
        # Wall: zero velocity on the wall side
        pw = Cp[-1]; Vw = 0.0; uw = 0.0
        if cavity and (V[-1] > 0 or pw < pv):
            uw = (Cp[-1] - pv) / Z; Vw = V[-1] - uw * dt; pw = pv
            if Vw <= 0: Vw = 0.0; uw = 0.0; pw = Cp[-1]
        pn[-1] = pw; Vn[-1] = Vw; uLn[-1] = uw; uRn[-1] = 0.0
        p, uL, uR, V = pn, uLn, uRn, Vn; t += dt
        out.append((t, p[0], p[iq], p[-1], 2 * V.sum()))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', default='input')
    ap.add_argument('--run', action='append', default=[], help='probe file:label (label p shows the no-cavitation reference)')
    ap.add_argument('--out', default='column_separation.pdf')
    ap.add_argument('--no-nocav', action='store_true', help='omit the no-cavitation linear-acoustics curve')
    a = ap.parse_args()
    # Without --run, plot every probes_<label> file next to the script
    if not a.run:
        import glob, os
        a.run = [f'{f}:{os.path.basename(f)[len("probes_"):]}' for f in sorted(glob.glob('probes_*'))]
    d = read_input(a.input)
    f = lambda k: float(d[k])
    L = NASG(f('Liquid gamma'), f('Liquid pinf'), f('Liquid covolume'), f('Liquid cv'), f('Liquid q'), f('Liquid qp'))
    V = NASG(f('Vapor gamma'), 0.0, 0.0, f('Vapor cv'), f('Vapor q'), f('Vapor qp'))
    p0, T0, U0, Lx, tmax = f('Initial pressure'), f('Initial temperature'), f('Column velocity'), f('Domain length'), f('Max time')
    rho0 = 1 / L.v(p0, T0); c0 = L.c(p0, T0); Z = rho0 * c0; pv = psat(L, V, T0)
    print(f'rho0={rho0:.2f} c0={c0:.1f} Z={Z:.4e} psat={pv:.1f} tension={p0 - Z * U0:.4e}')
    # The simulation's second probe sits at x=0.25*xhi=L/8
    ref = dvcm(U0, 0.5 * Lx, p0, pv, Z, c0, tend=tmax, cavity=True, xq=0.125 * Lx)
    nocav = dvcm(U0, 0.5 * Lx, p0, pv, Z, c0, tend=tmax, cavity=False, xq=0.125 * Lx)
    imax = ref[:, 4].argmax()
    print(f'reference: max cavity length {ref[imax, 4] * 1e3:.3f} mm at {ref[imax, 0] * 1e3:.3f} ms')

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    titles = ['P next to the center plane', 'P at x=L/8', 'P at the right wall', 'Gas length (cavity)']
    for k, ttl in enumerate(titles):
        axk = ax.flat[k]
        axk.plot(ref[:, 0] * 1e3, ref[:, k + 1] * (1e3 if k == 3 else 1e-6), 'k-', lw=1.2, label='DVCM (cavity at p_sat)')
        if k < 3 and not a.no_nocav:
            axk.plot(nocav[:, 0] * 1e3, nocav[:, k + 1] * 1e-6, 'k:', lw=1.0, label='linear acoustics, no cavitation')
        axk.set_title(ttl); axk.set_xlabel('t [ms]'); axk.set_ylabel('mm' if k == 3 else 'MPa')
    for spec in a.run:
        path, lab = spec.split(':')
        m = np.loadtxt(path, skiprows=2)
        t = m[:, 1] * 1e3
        for k in range(3):
            ax.flat[k].plot(t, m[:, 2 + k] * 1e-6, lw=0.9, label=lab)
        ax.flat[3].plot(t, m[:, 5] * 1e3, lw=0.9, label=lab)
    for axk in ax.flat:
        axk.legend(fontsize=7)
    fig.suptitle(f'Column separation: water {T0:.0f} K, p0={p0:.0e} Pa, U0={U0:g} m/s, L={Lx:g} m')
    fig.tight_layout()
    fig.savefig(a.out)
    print('wrote', a.out)


if __name__ == '__main__':
    main()
