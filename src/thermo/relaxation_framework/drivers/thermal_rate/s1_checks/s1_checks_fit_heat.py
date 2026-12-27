"""S1 checks D (velocity-fit integrals) and E (implicit heat step), local_rates.tex sec. 4-5.
Lengths in cells (dx=1), erf width w=2 (Psi = erf(eta/2))."""
import numpy as np
from math import erf, exp, sqrt, pi
from scipy.integrate import quad

rng = np.random.default_rng(1)
P = print

# ---------------- CHECK D: integrals of the normal velocity
P("=== CHECK D ===")
w = 2.0
Psi = lambda x: erf(x/w)
I3 = lambda e: e*erf(e/w)+w/sqrt(pi)*(exp(-(e/w)**2)-1.0)
eD1 = max(abs(I3(e)-quad(Psi, 0, e, epsabs=1e-15, epsrel=1e-14)[0])/quad(Psi, 0, e)[0] for e in np.linspace(0.05, 2.5, 50))
P(f"D1 closed form of int_0^eta erf(eta'/2dx): max rel err {eD1:.2e} (eta in (0,2.5dx])")
xg = {n: np.polynomial.legendre.leggauss(n) for n in (2, 3, 4, 6)}
def gl(f, e, n):
    x, wt = xg[n]
    return 0.5*e*np.sum(wt*np.array([f(0.5*e*(xi+1)) for xi in x]))
P("D2 Gauss-Legendre for int_0^eta Psi/(1+kappa eta'), max rel err over eta in (0,2.5]")
P("kappa*dx   n=2       n=3       n=4       n=6")
for k in (-0.39, -0.2, 0.0, 0.2, 0.5, 1.0):
    f = lambda x, k=k: Psi(x)/(1+k*x)
    errs = []
    for n in (2, 3, 4, 6):
        errs.append(max(abs(gl(f, e, n)-quad(f, 0, e, epsabs=1e-15, epsrel=1e-14)[0])/quad(f, 0, e)[0] for e in np.linspace(0.05, 2.5, 50)))
    P(f"{k:6.2f}   " + "  ".join(f"{x:.2e}" for x in errs))

# ---------------- CHECK E: implicit heat step, explicit capped face conduction
P("\n=== CHECK E ===")
def exchange(Cl, Cg, Tl, Tg, H):
    gap = (Tl-Tg)/(1+H*(1/Cl+1/Cg))
    Tm = (Cl*Tl+Cg*Tg)/(Cl+Cg)
    return Tm+Cg/(Cl+Cg)*gap, Tm-Cl/(Cl+Cg)*gap
# E1 isolated cell: gap factor and direct 2x2 solve
e1 = e1lin = e1b = 0.0
for _ in range(1000):
    Cl, Cg = 10**rng.uniform(-8, 6, 2); Tl, Tg = rng.uniform(200, 2000, 2); H = 10**rng.uniform(-6, 8)
    a, b = exchange(Cl, Cg, Tl, Tg, H)
    M = np.array([[Cl+H, -H], [-H, Cg+H]]); x = np.linalg.solve(M, [Cl*Tl, Cg*Tg])
    sc = max(Tl, Tg)
    res_l = (Cl*(a-Tl)+H*(a-b))/((Cl+H)*sc); res_g = (Cg*(b-Tg)-H*(a-b))/((Cg+H)*sc)
    e1 = max(e1, abs(res_l), abs(res_g)); e1lin = max(e1lin, abs(a-x[0])/sc, abs(b-x[1])/sc)
    e1b = max(e1b, (max(a, b)-max(Tl, Tg))/sc, (min(Tl, Tg)-min(a, b))/sc)
P(f"E1 isolated cell, closed form (gap + capacity-weighted mean): residuals of Eq. 3 {e1:.2e}, bound violation {e1b:.2e};"
  f" generic 2x2 solve differs by up to {e1lin:.2e} of T (ill-conditioned, H/C to 1e14)")

# E2 random 2D/3D networks with nearly empty phases
def network(dim, N, trials):
    worst_bound, worst_E, nint_tot = 0.0, 0.0, 0
    for _ in range(trials):
        shape = (N,)*dim
        VF = rng.choice([0.0, 1.0, -1.0], size=shape, p=[0.3, 0.3, 0.4])
        mixed = VF < 0
        VF[mixed] = 10**rng.uniform(-6, 0, mixed.sum())*rng.choice([1, -1], mixed.sum())
        VF[mixed] = np.where(VF[mixed] > 0, VF[mixed], 1+VF[mixed])  # some near 0, some near 1
        Cl = VF*10**rng.uniform(5, 7, shape); Cg = (1-VF)*10**rng.uniform(2, 4, shape)
        T0 = {'l': rng.uniform(250, 400, shape), 'g': rng.uniform(250, 2000, shape)}
        C = {'l': Cl, 'g': Cg}
        T = {k: T0[k].copy() for k in T0}
        E0 = np.sum(Cl*T0['l'])+np.sum(Cg*T0['g'])
        dE = {k: np.zeros(shape) for k in C}
        for k in C:
            for ax in range(dim):
                sl_i = [slice(None)]*dim; sl_j = [slice(None)]*dim
                sl_i[ax] = slice(0, N-1); sl_j[ax] = slice(1, N)
                si, sj = tuple(sl_i), tuple(sl_j)
                Ci, Cj = C[k][si], C[k][sj]
                touch = (mixed[si] | mixed[sj]) & (Ci > 0) & (Cj > 0)
                Hf = 10**rng.uniform(-2, 5, Ci.shape)*np.minimum(Ci, Cj)  # diffusion numbers up to 1e5
                Hf = np.where(touch, np.minimum(Hf, np.minimum(Ci, Cj)/(2*dim)), 0.0)
                F = Hf*(T0[k][sj]-T0[k][si])
                dE[k][si] += F; dE[k][sj] -= F
        for k in C:
            has = C[k] > 0
            T[k][has] = T0[k][has]+dE[k][has]/C[k][has]
        H = 10**rng.uniform(-2, 8, shape)*np.where(mixed, 1.0, 0.0)
        Tl, Tg = exchange(np.where(mixed, Cl, 1), np.where(mixed, Cg, 1), T['l'], T['g'], H)
        T['l'] = np.where(mixed, Tl, T['l']); T['g'] = np.where(mixed, Tg, T['g'])
        E1 = np.sum(np.where(Cl > 0, Cl*T['l'], 0))+np.sum(np.where(Cg > 0, Cg*T['g'], 0))
        worst_E = max(worst_E, abs(E1-E0)/E0)
        # local bound: start temperatures of both phases (where present) in the cell and its face neighbours
        big = 1e300
        lo = np.full(shape, big); hi = np.full(shape, -big)
        for k in C:
            Tk_lo = np.where(C[k] > 0, T0[k], big); Tk_hi = np.where(C[k] > 0, T0[k], -big)
            lo = np.minimum(lo, Tk_lo); hi = np.maximum(hi, Tk_hi)
            for ax in range(dim):
                for s in (1, -1):
                    r_lo = np.roll(Tk_lo, s, axis=ax); r_hi = np.roll(Tk_hi, s, axis=ax)
                    edge = [slice(None)]*dim; edge[ax] = 0 if s == 1 else N-1
                    r_lo[tuple(edge)] = big; r_hi[tuple(edge)] = -big
                    lo = np.minimum(lo, r_lo); hi = np.maximum(hi, r_hi)
        for k in C:
            has = C[k] > 0
            v = np.maximum(lo[has]-T[k][has], T[k][has]-hi[has])/(hi[has]-lo[has]+1e-300)
            worst_bound = max(worst_bound, v.max())
        nint_tot += mixed.sum()
    return worst_bound, worst_E, nint_tot
for dim, N, tr in ((2, 24, 400), (3, 10, 200)):
    wb, wE, ni = network(dim, N, tr)
    P(f"E2 {dim}D networks ({tr} grids, {ni} interfacial cells, dt/tauV to 1e8, diffusion numbers to 1e5): "
      f"max bound violation {wb:.2e} (rel. to local range), energy rel err {wE:.2e}")
P(f"Acceptance D: D1 <= 1e-12: {'PASS' if eD1 <= 1e-12 else 'FAIL'}")
P(f"Acceptance E: E1 residuals and bounds <= 1e-12: {'PASS' if max(e1, e1b) <= 1e-12 else 'FAIL'}; bounds <= 1e-12 and energy <= 1e-12 in E2 (see above)")
