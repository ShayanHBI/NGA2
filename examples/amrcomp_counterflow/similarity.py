"""Exact two-fluid planar stagnation counterflow (flat interface y=0, gas above, liquid below) for amrcomp_counterflow.
Reads densities and viscosities from the case input, writes the similarity table read by simulation.f90.
Each phase k: u=a_k x f_k'(eta_k), v=-+sqrt(a_k nu_k) f_k, eta_k=|y| sqrt(a_k/nu_k); rho_g a_g^2=rho_l a_l^2.
Usage: python similarity.py [input file]"""
import sys
import numpy as np
from scipy.integrate import solve_bvp

ETA, NTAB = 14.0, 20001


def read_input(fname):
    d = {}
    for line in open(fname):
        line = line.split('#')[0]
        if ':' in line:
            k, v = line.split(':', 1)
            d[k.strip()] = v.strip()
    return d


def solve(r, K):
    """fl'(0)=r fg'(0) (velocity), fg''(0)=-K fl''(0) (shear), r=sqrt(rho_l/rho_g), K=sqrt(mu_l/mu_g)(rho_g/rho_l)^(1/4)."""
    def ode(x, y):
        return np.vstack([y[1], y[2], -y[0]*y[2]-1+y[1]**2, y[4], y[5], -y[3]*y[5]-1+y[4]**2])

    def bc(a, b):
        return np.array([a[0], a[3], a[4]-r*a[1], a[2]+K*a[5], b[1]-1, b[4]-1])
    x = np.linspace(0, ETA, 400); s0 = 0.5; s1 = min(r*s0, 50)
    y = np.vstack([x-(1-s0)*(1-np.exp(-x)), 1-(1-s0)*np.exp(-x), (1-s0)*np.exp(-x),
                   x+(s1-1)*(1-np.exp(-x)), 1+(s1-1)*np.exp(-x), -(s1-1)*np.exp(-x)])
    sol = solve_bvp(ode, bc, x, y, tol=1e-9, max_nodes=200000)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


if __name__ == '__main__':
    inp = read_input(sys.argv[1] if len(sys.argv) > 1 else 'input')
    rl, rg = float(inp['Liquid density']), float(inp['Gas density'])
    ml, mg = float(inp['Liquid viscosity']), float(inp['Gas viscosity'])
    r = np.sqrt(rl/rg); K = np.sqrt(ml/mg)*(rg/rl)**0.25
    sol = solve(r, K)
    eta = np.linspace(0, ETA, NTAB); s = sol.sol(eta)
    out = inp.get('Similarity file', 'similarity.dat')
    with open(out, 'w') as f:
        f.write(f"{r:.16e} {K:.16e} {NTAB:d} {ETA:.16e}\n")
        for i in range(NTAB):
            f.write(f"{s[0,i]:.16e} {s[1,i]:.16e} {s[3,i]:.16e} {s[4,i]:.16e}\n")
    print(f"r={r:.6f} K={K:.6f} a_s/a_g={s[1,0]:.6f} a_s/a_l={s[4,0]:.6f} fg''(0)={s[2,0]:.6f} fl''(0)={s[5,0]:.6f} -> {out}")
