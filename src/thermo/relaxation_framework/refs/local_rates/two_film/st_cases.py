"""Sphere-in-cell droplet cloud: resolved reference vs 0D local-rate models (simplified thermodynamics ST)."""
import sys, json
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

C = {l.split()[0]: float(l.split()[1]) for l in open('consts.txt')}
p0, T0 = C['p0'], C['T0']
rho_l, cp_l = C['rho_l'], C['cp_l']
Rv, Ra, cv_g = C['Rv'], C['Ra'], C['cv_a']
L, ps0 = C['L0'], C['ps0']
k_l, k_g = 0.61, 0.0263                     # W/(m K), water and air at 300 K
rho_g = p0/(Ra*T0)                           # frozen gas density (rigid gas)
D = k_g/(rho_g*cv_g)                         # Le=1 with the gas capacity of the energy equation


def psat(T):
    return ps0*np.exp(-(L/Rv)*(1.0/T-1.0/T0))


def csat(T):
    return psat(T)/(Rv*T)


def dcsat(T):
    return csat(T)*(L/(Rv*T**2)-1.0/T)


# ---------------------------------------------------------------- film conductances (pseudo-steady cell problems)
def h_liquid(R):
    return 5.0*k_l/R


def h_gas(R, Rc):
    I = (Rc**5-R**5)/10.0-R**2*(Rc**3-R**3)/6.0+Rc**3*((Rc**2-R**2)/2.0-(Rc**3-R**3)/(3.0*R))
    return k_g*(Rc**3-R**3)**2/(3.0*R**2*abs(I))


# ---------------------------------------------------------------- geometry
class Cell:
    def __init__(self, R, alpha):
        self.R, self.alpha = R, alpha
        self.Rc = R/alpha**(1.0/3.0)
        self.Vc = 4.0/3.0*np.pi*self.Rc**3
        self.a = 4.0*np.pi*R**2/self.Vc
        self.Cl = alpha*rho_l*cp_l
        self.Cg = (1.0-alpha)*rho_g*cv_g
        self.ag = 1.0-alpha
        self.hl = h_liquid(R)
        self.hg = h_gas(R, self.Rc)
        self.km = self.hg/(rho_g*cv_g)


# ---------------------------------------------------------------- resolved reference
def grid(r0, r1, n, ratio, toward_r1):
    """n cells on [r0,r1], geometric with size ratio between neighbours; smallest cell at r1 if toward_r1."""
    w = ratio**np.arange(n)
    w = w/w.sum()*(r1-r0)
    if toward_r1:
        w = w[::-1]
    f = np.concatenate([[r0], r0+np.cumsum(w)])
    f[-1] = r1
    return f


def fv_system(f, kcoef, cap, dt, inner_dirichlet_at_end):
    """Banded BE matrix for div(k grad) in a sphere/shell; the interface Dirichlet link is at the last (liquid) or first (gas) cell."""
    n = len(f)-1
    rc = 0.5*(f[1:]+f[:-1])
    V = 4.0/3.0*np.pi*(f[1:]**3-f[:-1]**3)
    A = 4.0*np.pi*f**2
    lo, di, up = np.zeros(n), V*cap/dt, np.zeros(n)
    g = np.zeros(n+1)                            # face conductances k*A/d
    g[1:-1] = kcoef*A[1:-1]/(rc[1:]-rc[:-1])
    for i in range(n):
        di[i] += g[i]+g[i+1]
        if i > 0:
            lo[i] = -g[i]
        if i < n-1:
            up[i] = -g[i+1]
    if inner_dirichlet_at_end:                    # liquid: interface at f[-1]
        gI = kcoef*A[-1]/(f[-1]-rc[-1]); di[-1] += gI; iI = n-1
    else:                                         # gas: interface at f[0]
        gI = kcoef*A[0]/(rc[0]-f[0]); di[0] += gI; iI = 0
    ab = np.zeros((3, n))
    ab[0, 1:] = up[:-1]; ab[1] = di; ab[2, :-1] = lo[1:]
    return ab, V, gI, iI


class Reference:
    def __init__(self, cell, nl, ng, ratio=1.03, evaporate=True):
        self.cell, self.evap = cell, evaporate
        self.fl = grid(0.0, cell.R, nl, ratio, True)
        self.fg = grid(cell.R, cell.Rc, ng, ratio, False)

    def run(self, Tl0, Tg0, c0, t_end, dt0, growth, dtmax):
        cell = self.cell
        Tl = np.full(len(self.fl)-1, Tl0); Tg = np.full(len(self.fg)-1, Tg0); c = np.full(len(self.fg)-1, c0)
        Vl = 4.0/3.0*np.pi*(self.fl[1:]**3-self.fl[:-1]**3)
        Vg = 4.0/3.0*np.pi*(self.fg[1:]**3-self.fg[:-1]**3)
        E0 = rho_l*cp_l*Vl@Tl+rho_g*cv_g*Vg@Tg+L*Vg@c
        t, dt, Ts = 0.0, dt0, Tl0
        out = [(0.0, Vl@Tl/Vl.sum(), Vg@Tg/Vg.sum(), Vg@c/cell.Vc, Tl0)]
        cache = {}
        while t < t_end*(1-1e-12):
            dt = min(dt, t_end-t, dtmax)
            key = dt
            if key not in cache:
                cache = {key: (fv_system(self.fl, k_l, rho_l*cp_l, dt, True),
                               fv_system(self.fg, k_g, rho_g*cv_g, dt, False),
                               fv_system(self.fg, D, 1.0, dt, False))}
            (abl, _, gIl, il), (abg, _, gIg, ig), (abc, _, gIc, ic) = cache[key]

            def solve(Ts_):
                bl = Vl*rho_l*cp_l/dt*Tl; bl[il] += gIl*Ts_
                bg = Vg*rho_g*cv_g/dt*Tg; bg[ig] += gIg*Ts_
                Tl1 = solve_banded((1, 1), abl, bl); Tg1 = solve_banded((1, 1), abg, bg)
                ql = gIl*(Tl1[il]-Ts_); qg = gIg*(Tg1[ig]-Ts_)        # W into the interface
                if self.evap:
                    cs = csat(Ts_)
                    bc = Vg/dt*c; bc[ic] += gIc*cs
                    c1 = solve_banded((1, 1), abc, bc)
                    jm = gIc*(cs-c1[ic])                                # kg/s leaving the interface
                else:
                    c1, jm = c, 0.0
                return ql+qg-L*jm, Tl1, Tg1, c1

            lo_, hi_ = min(Tl.min(), Tg.min())-60.0, max(Tl.max(), Tg.max())+1.0
            Ts = brentq(lambda x: solve(x)[0], lo_, hi_, xtol=1e-12, rtol=1e-15)
            _, Tl, Tg, c = solve(Ts)
            t += dt; dt *= growth
            out.append((t, Vl@Tl/Vl.sum(), Vg@Tg/Vg.sum(), Vg@c/cell.Vc, Ts))
        E1 = rho_l*cp_l*Vl@Tl+rho_g*cv_g*Vg@Tg+L*Vg@c
        return np.array(out), abs(E1-E0)/abs(E0)


# ---------------------------------------------------------------- 0D models
def interface_T(cell, Tl, Tg, c):
    """T_I from h_l(T_l-T_I)+h_g(T_g-T_I)=L k_m (c_sat(T_I)-c)."""
    f = lambda x: cell.hl*(Tl-x)+cell.hg*(Tg-x)-L*cell.km*(csat(x)-c)
    return brentq(f, min(Tl, Tg)-80.0, max(Tl, Tg)+80.0, xtol=1e-13)


def model_TC(cell, Tl0, Tg0, c0, t_eval, evaporate=True):
    """Two-temperature 0D two-film model: thermal and chemical rates finite at once."""
    def rhs(t, y):
        Tl, Tg, M = y
        c = M/cell.ag
        if evaporate:
            TI = interface_T(cell, Tl, Tg, c); j = cell.km*(csat(TI)-c)
        else:
            TI = (cell.hl*Tl+cell.hg*Tg)/(cell.hl+cell.hg); j = 0.0
        return [-cell.a*cell.hl*(Tl-TI)/cell.Cl, -cell.a*cell.hg*(Tg-TI)/cell.Cg, cell.a*j]
    s = solve_ivp(rhs, (0, t_eval[-1]), [Tl0, Tg0, cell.ag*c0], t_eval=t_eval, method='LSODA', rtol=1e-10, atol=[1e-10, 1e-10, 1e-16])
    return s.y


def theta(cell):
    return cell.a*cell.hl*cell.hg/(cell.hl+cell.hg)


def KT(cell):
    return 1.0/cell.Cl+1.0/cell.Cg


def nu_secant(cell, T, c):
    """nu=a*j/dg with j from the film interface solve at T_l=T_g=T; linear limit nu0 at dg->0."""
    dg = Rv*T*np.log(csat(T)/c)
    nu0 = cell.a*cell.km*csat(T)/(Rv*T*(1.0+cell.km*dcsat(T)*L/(cell.hl+cell.hg)))
    if abs(dg) < 1e-8*Rv*T:
        return nu0, dg, nu0
    TI = interface_T(cell, T, T, c)
    return cell.a*cell.km*(csat(TI)-c)/dg, dg, nu0


def KC(cell, T, c, dg):
    Ct = cell.Cl+cell.Cg
    return (L/Ct)*(dg/T+L/T-Rv)+Rv*T/(cell.ag*c)


def model_pT(cell, Tl0, Tg0, c0, t_eval, linear=False):
    """Framework order: p,T instantaneous, chemical rate finite; time-exact integration of dM/dt=nu*dg."""
    Ct = cell.Cl+cell.Cg
    E = cell.Cl*Tl0+cell.Cg*Tg0+L*cell.ag*c0
    def rhs(t, y):
        M = y[0]; T = (E-L*M)/Ct; c = M/cell.ag
        nu, dg, nu0 = nu_secant(cell, T, c)
        return [(nu0 if linear else nu)*dg]
    s = solve_ivp(rhs, (0, t_eval[-1]), [cell.ag*c0], t_eval=t_eval, method='LSODA', rtol=1e-10, atol=1e-16)
    M = s.y[0]; T = (E-L*M)/Ct
    return np.vstack([T, T, M])


def model_pT_steps(cell, Tl0, Tg0, c0, dt, nsteps):
    """Framework step of the finite class: nu and K^C frozen at the step start, omega=1-exp(-nu K^C dt), linear update."""
    Ct = cell.Cl+cell.Cg
    E = cell.Cl*Tl0+cell.Cg*Tg0+L*cell.ag*c0
    M = cell.ag*c0; out = [(0.0, (E-L*M)/Ct, M)]
    for n in range(nsteps):
        T = (E-L*M)/Ct; c = M/cell.ag
        nu, dg, _ = nu_secant(cell, T, c)
        K = KC(cell, T, c, dg)
        M += (1.0-np.exp(-nu*K*dt))*dg/K
        out.append(((n+1)*dt, (E-L*M)/Ct, M))
    return np.array(out)


def equilibrium(cell, Tl0, Tg0, c0):
    Ct = cell.Cl+cell.Cg
    E = cell.Cl*Tl0+cell.Cg*Tg0+L*cell.ag*c0
    T = brentq(lambda T: Ct*T+L*cell.ag*csat(T)-E, 200.0, 400.0, xtol=1e-13)
    return T, cell.ag*csat(T)
