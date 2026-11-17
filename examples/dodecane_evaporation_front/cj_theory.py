"""Chapman-Jouguet evaporation front (Le Metayer, Massoni & Saurel 2005, Sec. 3.2) for stiffened-gas phases.

State 0: superheated liquid (P0,T0). Behind the front: liquid-vapor mixture at saturation, T=Tsat(P), with vapor mass
fraction Y fixed by the Hugoniot e-e0+(P+P0)(v-v0)/2=0 (linear in Y at fixed P). Rayleigh line: m^2=(P0-P)/(v-v0).
CJ deflagration: maximum of m^2 over P<P0 (dm^2/dP=0, Le Metayer eq. 32). Usage: python cj_theory.py"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

LM05 = (dict(gamma=2.19, pinf=4.0e8, q=-755.0e3, qp=0.0, cv=1077.0), dict(gamma=1.025, pinf=0.0, q=-237.0e3, qp=-24.0e3, cv=1956.0))
PS14 = (dict(gamma=2.35, pinf=4.0e8, q=-775.269e3, qp=0.0, cv=1077.7), dict(gamma=1.025, pinf=0.0, q=-237.547e3, qp=-24.4e3, cv=1956.45))


def g(m, p, T):
    cp = m["gamma"]*m["cv"]; R = cp-m["cv"]
    return (cp-m["qp"])*T-T*(cp*np.log(T)-R*np.log(p+m["pinf"]))+m["q"]


def v(m, p, T):
    return (m["gamma"]-1.0)*m["cv"]*T/(p+m["pinf"])


def e(m, p, T):
    return m["cv"]*T+m["pinf"]*v(m, p, T)+m["q"]


def psat(liq, vap, T):
    f = lambda lp: g(liq, np.exp(lp), T)-g(vap, np.exp(lp), T)
    lp = np.linspace(np.log(1.0e-6), np.log(1.0e8), 2001); fv = f(lp)
    i = np.where(np.sign(fv[:-1]) != np.sign(fv[1:]))[0][0]
    return np.exp(brentq(f, lp[i], lp[i+1]))


def tsat(liq, vap, p, Thi):
    # Root in T of g_l(p,T)=g_v(p,T) below Thi (vapor stable above it)
    f = lambda T: g(liq, p, T)-g(vap, p, T)
    Ts = np.linspace(50.0, Thi, 2001); fv = f(Ts)
    i = np.where(np.sign(fv[:-1]) != np.sign(fv[1:]))[0][-1]
    return brentq(f, Ts[i], Ts[i+1])


def crussard(liq, vap, P0, T0, P):
    """Mixture behind the front at pressure P: (Y, v, e, T) on the Hugoniot of state 0."""
    v0, e0 = v(liq, P0, T0), e(liq, P0, T0)
    T = tsat(liq, vap, P, T0)
    vl, vg, el, eg = v(liq, P, T), v(vap, P, T), e(liq, P, T), e(vap, P, T)
    H = lambda vv, ee: ee-e0+0.5*(P+P0)*(vv-v0)
    Y = -H(vl, el)/(H(vg, eg)-H(vl, el))
    if Y > 1.0:
        # Superheated vapor products (pinf=0): e=P v/(gamma-1)+q makes the Hugoniot linear in v
        vv = (e0-vap["q"]+0.5*(P+P0)*v0)/(P/(vap["gamma"]-1.0)+0.5*(P+P0))
        return 1.0, vv, P*vv/(vap["gamma"]-1.0)+vap["q"], (P*vv)/((vap["gamma"]-1.0)*vap["cv"])
    return Y, vl+Y*(vg-vl), el+Y*(eg-el), T


def cj(liq, vap, P0, T0):
    """CJ deflagration from superheated liquid (P0,T0): returns m, P_CJ, Y_CJ, T_CJ, rho0."""
    v0 = v(liq, P0, T0)
    Pmin = 10.0
    def negm2(lP):
        P = np.exp(lP); Y, vv, _, _ = crussard(liq, vap, P0, T0, P)
        if not (0.0 < Y <= 1.0) or vv <= v0: return 0.0
        return -(P0-P)/(vv-v0)
    r = minimize_scalar(negm2, bounds=(np.log(Pmin), np.log(0.999*min(P0, psat(liq, vap, T0)))), method="bounded",
                        options=dict(xatol=1e-10))
    P = np.exp(r.x); Y, vv, _, T = crussard(liq, vap, P0, T0, P)
    return np.sqrt(-r.fun), P, Y, T, 1.0/v0


if __name__ == "__main__":
    import sys
    from pathlib import Path
    lm = {}
    for line in (Path(__file__).resolve().parent/"data"/"lemetayer2005_fig5.csv").read_text().splitlines():
        if line.startswith("#"): continue
        k, T, val = line.split(); lm.setdefault(k, []).append((float(T)+273.15, float(val)))
    for name, (liq, vap) in [("PS14 params", PS14)]:
        print(f"--- {name}")
        for T0, Ucj in lm["Ucj"]:
            pcj = dict(lm["pcj"])[min(dict(lm["pcj"]), key=lambda t: abs(t-T0))]
            ps = psat(liq, vap, T0)
            m, P, Y, T, rho0 = cj(liq, vap, ps, T0)
            m2, P2, Y2, _, rho02 = cj(liq, vap, 0.1*ps, T0)
            print(f"T0={T0:6.1f}  psat={ps:.4e}  [P0=psat] m={m:7.2f} U=m/rho0={m/rho0:.4f} P_CJ={P/1e5:.4f} bar Y={Y:.3f} T_CJ={T:.1f}"
                  f"  [P0=0.1psat] U={m2/rho02:.4f} P_CJ={P2/1e5:.4f} | digitized: U_CJ={Ucj:.3f} P_CJ={pcj:.3f}")
