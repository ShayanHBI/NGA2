"""Falkner-Skan similarity solutions and a Keller-box marching laminar boundary-layer solver.

Nondimensional, k=1, constant properties, constant wall temperature, no dissipation.
"""
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.linalg import solve_banded
from scipy.interpolate import RectBivariateSpline, CubicSpline

PR = 0.7


class FS:
    """f'''+f f''+beta(1-f'^2)=0, theta''+Pr f theta'=0 (eta=y sqrt((m+1)Ue/(2 nu s)))."""

    def __init__(self, m=None, beta=None, Pr=PR, eta_max=12.0):
        if beta is None:
            beta = 2.0 * m / (m + 1.0)
        self.m, self.beta, self.Pr, self.eta_max = m, beta, Pr, eta_max

        def ode(eta, Y):
            f, fp, fpp, g, gp = Y
            return np.vstack([fp, fpp, -f * fpp - beta * (1.0 - fp**2), gp, -Pr * f * gp])

        def bc(Ya, Yb):
            return np.array([Ya[0], Ya[1], Ya[3], Yb[1] - 1.0, Yb[3] - 1.0])

        eta = np.linspace(0.0, eta_max, 600)
        e = np.exp(-eta)
        Y0 = np.vstack([eta - (1.0 - e), 1.0 - e, e, 1.0 - e, e])
        sol = solve_bvp(ode, bc, eta, Y0, tol=1e-10, max_nodes=200000)
        if sol.status != 0:
            raise RuntimeError("FS solve_bvp failed: " + sol.message)
        self.sol = sol
        self.fpp0 = sol.y[2, 0]
        self.thp0 = sol.y[4, 0]

    def fp(self, eta):
        eta = np.asarray(eta, dtype=float)
        return self.sol.sol(np.minimum(eta, self.eta_max))[1]

    def eta99(self):
        return brentq(lambda e: float(self.fp(e)) - 0.99, 0.05, self.eta_max - 1.0)


def make_grid(N, eta_max, d1):
    g = lambda a: eta_max * np.expm1(a / N) / np.expm1(a) - d1
    a = brentq(g, 1e-6, 60.0)
    j = np.arange(N + 1)
    return eta_max * np.expm1(a * j / N) / np.expm1(a)


def _res(X0, X1, h, beta, xi, c0, Fp, Pr):
    """Keller-box residuals on N intervals; X(N,5)=(f,u,v,g,p). Fp(3,N): history part of xi-derivatives of mid f,u,g."""
    f0, u0, v0, g0, p0 = X0.T
    f1, u1, v1, g1, p1 = X1.T
    fm, um, vm, gm, pm = 0.5 * (f0 + f1), 0.5 * (u0 + u1), 0.5 * (v0 + v1), 0.5 * (g0 + g1), 0.5 * (p0 + p1)
    fxi = c0 * fm + Fp[0]
    uxi = c0 * um + Fp[1]
    gxi = c0 * gm + Fp[2]
    R = np.empty(X0.shape, dtype=np.result_type(X0, X1, float))
    R[:, 0] = (f1 - f0) / h - um
    R[:, 1] = (u1 - u0) / h - vm
    R[:, 2] = (g1 - g0) / h - pm
    R[:, 3] = (v1 - v0) / h + fm * vm + beta * (1.0 - um**2) - 2.0 * xi * (um * uxi - vm * fxi)
    R[:, 4] = (p1 - p0) / h / Pr + fm * pm - 2.0 * xi * (um * gxi - pm * fxi)
    return R


def _newton(x, h, beta, xi, c0, Fp, Pr, tol=1e-11, itmax=25):
    N = len(h)
    jj = np.arange(N)[:, None, None]
    kk = np.arange(5)[None, :, None]
    cc = np.arange(10)[None, None, :]
    rowab = 6 + 3 + kk - cc + 0 * jj
    colab = 5 * jj + cc + 0 * kk
    for it in range(itmax):
        X0, X1 = x[:-1], x[1:]
        R = _res(X0, X1, h, beta, xi, c0, Fp, Pr)
        J = np.empty((N, 5, 10))
        for c in range(10):
            Z0 = X0.astype(complex)
            Z1 = X1.astype(complex)
            if c < 5:
                Z0[:, c] += 1e-30j
            else:
                Z1[:, c - 5] += 1e-30j
            J[:, :, c] = _res(Z0, Z1, h, beta, xi, c0, Fp, Pr).imag / 1e-30
        F = np.empty(5 * (N + 1))
        F[0], F[1], F[2] = x[0, 0], x[0, 1], x[0, 3]
        F[3:3 + 5 * N] = R.real.reshape(-1)
        F[3 + 5 * N], F[4 + 5 * N] = x[N, 1] - 1.0, x[N, 3] - 1.0
        ab = np.zeros((14, 5 * (N + 1)))
        ab[rowab, colab] = J
        ab[6, 0] = 1.0
        ab[6, 1] = 1.0
        ab[5, 3] = 1.0
        ab[8, 5 * N + 1] = 1.0
        ab[7, 5 * N + 3] = 1.0
        dx = solve_banded((7, 6), ab, -F)
        x = x + dx.reshape(N + 1, 5)
        if np.max(np.abs(dx)) < tol:
            return x, True, it + 1
    return x, False, itmax


def march(s, ue, xi, beta, Pr=PR, N=300, eta_max=12.0, d1=0.015):
    """March from s[0]=0 (FS similarity with beta[0]); stop when wall shear <= 0 or Newton fails."""
    eta = make_grid(N, eta_max, d1)
    h = np.diff(eta)
    fs0 = FS(beta=beta[0], Pr=Pr, eta_max=eta_max)
    Y = fs0.sol.sol(eta)
    x = np.stack([Y[0], Y[1], Y[2], Y[3], Y[4]], axis=1)
    mids = lambda x: np.stack([0.5 * (x[:-1, c] + x[1:, c]) for c in (0, 1, 3)])
    hist = [mids(x)]
    fp_l, f2_l, t1_l, s_l = [x[:, 1].copy()], [x[0, 2]], [x[0, 4]], [s[0]]
    status = "reached end"
    for n in range(1, len(s)):
        h1 = xi[n] - xi[n - 1]
        if n == 1:
            c0, c1, c2 = 1.0 / h1, -1.0 / h1, 0.0
        else:
            h2 = xi[n - 1] - xi[n - 2]
            c0 = 1.0 / h1 + 1.0 / (h1 + h2)
            c1 = -(h1 + h2) / (h1 * h2)
            c2 = h1 / (h2 * (h1 + h2))
        Fp = c1 * hist[-1] + (c2 * hist[-2] if n > 1 else 0.0)
        xn, ok, nit = _newton(x.copy(), h, beta[n], xi[n], c0, Fp, Pr)
        if not ok:
            status = "Newton failed at s=%.5f" % s[n]
            break
        if xn[0, 2] <= 0.0:
            status = "wall shear <=0 at s=%.5f" % s[n]
            break
        x = xn
        hist.append(mids(x))
        fp_l.append(x[:, 1].copy())
        f2_l.append(x[0, 2])
        t1_l.append(x[0, 4])
        s_l.append(s[n])
    return dict(s=np.array(s_l), eta=eta, fp=np.array(fp_l), f2w=np.array(f2_l), th1w=np.array(t1_l), status=status,
                eta_max=eta_max)


class MarchTable:
    """u_t(s,y), h_exact(s), delta99(s) from a marched solution (R=1, curvature neglected)."""

    def __init__(self, res, nu, ue, xi, a0, r=None):
        self.res, self.nu, self.ue, self.xi, self.a0 = res, nu, ue, xi, a0
        self.r = r if r is not None else (lambda x: np.ones_like(x))
        self.s = res["s"]
        self.send = self.s[-1]
        self.eta_max = res["eta_max"]
        self.spl = RectBivariateSpline(self.s, res["eta"], res["fp"], kx=3, ky=3)
        self.th = CubicSpline(self.s, res["th1w"])
        e99 = []
        for row in res["fp"]:
            i = np.argmax(row >= 0.99)
            e99.append(np.interp(0.99, row[i - 1:i + 1], res["eta"][i - 1:i + 1]))
        self.e99 = CubicSpline(self.s, np.array(e99))

    def L(self, s):
        s = np.abs(np.asarray(s, dtype=float))
        out = np.full_like(s, np.sqrt(self.nu / self.a0))
        m = s > 1e-7
        out[m] = np.sqrt(2.0 * self.nu * self.xi(s[m])) / (self.ue(s[m]) * self.r(s[m]))
        return out

    def ut(self, s, y):
        s, y = np.broadcast_arrays(np.asarray(s, dtype=float), np.asarray(y, dtype=float))
        sa = np.abs(s)
        out = np.full(s.shape, np.nan)
        ok = sa <= self.send * (1 + 1e-12)
        sa = np.minimum(sa, self.send)
        eta = y / self.L(sa)
        fp = self.spl.ev(sa.ravel(), np.minimum(eta, self.eta_max).ravel()).reshape(s.shape)
        fp = np.where(eta >= self.eta_max, 1.0, fp)
        out[ok] = (np.sign(s) * self.ue(sa) * fp)[ok]
        return out

    def hex(self, s):
        return self.th(s) / self.L(s)

    def d99(self, s):
        return self.e99(s) * self.L(s)
