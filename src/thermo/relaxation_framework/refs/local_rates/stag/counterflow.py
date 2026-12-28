"""Two-fluid planar stagnation counterflow (gas from y>0, liquid from y<0, flat interface y=0): exact film conductances
vs the closure h_k = C_k rho_k c_k sqrt(alpha_k beta).  Each phase k: u=a_k x f_k'(eta), v=-+sqrt(a_k nu_k) f_k, eta=|y| sqrt(a_k/nu_k)."""
import json, sys
import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid

ETA = 14.0


def hiemenz_two_fluid(r, K, f0p_guess=None):
    """r=a_g/a_l=sqrt(rho_l/rho_g) (stagnation pressure balance), K=sqrt(mu_l/mu_g)*(rho_g/rho_l)^(1/4) (shear balance).
    Interface: a_g fg'(0)=a_l fl'(0)  ->  fl'(0)=r fg'(0);  fg''(0)=-K fl''(0)."""
    def ode(x, y):
        fg, fgp, fgpp, fl, flp, flpp = y
        return np.vstack([fgp, fgpp, -fg*fgpp-1+fgp**2, flp, flpp, -fl*flpp-1+flp**2])

    def bc(ya, yb):
        return np.array([ya[0], ya[3], ya[4]-r*ya[1], ya[2]+K*ya[5], yb[1]-1, yb[4]-1])
    x = np.linspace(0, ETA, 400)
    y = np.zeros((6, x.size))
    s0 = 0.5 if f0p_guess is None else f0p_guess
    y[1] = 1-(1-s0)*np.exp(-x); y[0] = x-(1-s0)*(1-np.exp(-x)); y[2] = (1-s0)*np.exp(-x)
    y[4] = 1+(min(r*s0, 50)-1)*np.exp(-x); y[3] = x+(min(r*s0, 50)-1)*(1-np.exp(-x)); y[5] = -(min(r*s0, 50)-1)*np.exp(-x)
    sol = solve_bvp(ode, bc, x, y, tol=1e-8, max_nodes=200000)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def heat_coeff(sol, idx, Pr):
    """Normalised exact conductance h/(rho c sqrt(alpha a_k)) = Pr^-1/2 / int_0^inf exp(-Pr int_0^eta f) deta."""
    x = np.linspace(0, ETA, 20001)
    f = sol.sol(x)[idx]
    F = cumulative_trapezoid(f, x, initial=0)
    I = np.trapz(np.exp(-Pr*F), x)
    return Pr**-0.5/I


def single_hiemenz():
    """Rigid wall check: f(0)=f'(0)=0."""
    def ode(x, y):
        return np.vstack([y[1], y[2], -y[0]*y[2]-1+y[1]**2])
    x = np.linspace(0, ETA, 400); y = np.vstack([x-1+np.exp(-x), 1-np.exp(-x), np.exp(-x)])
    return solve_bvp(ode, lambda a, b: np.array([a[0], a[1], b[1]-1]), x, y, tol=1e-10)


# ------------------------------------------------------------------ checks
s = single_hiemenz()
fpp = s.sol(0)[2]
x = np.linspace(0, ETA, 20001); F = cumulative_trapezoid(s.sol(x)[0], x, initial=0)
nu_re = 1/np.trapz(np.exp(-0.7*F), x)        # Nu/sqrt(Re) = theta'(0) at Pr=0.7
print(f"check rigid Hiemenz: f''(0)={fpp:.5f} (1.23259), Nu/sqrt(Re) Pr=0.7: {nu_re:.4f} (0.4959), 0.57Pr^0.4={0.57*0.7**0.4:.4f}")
xm = np.linspace(0, ETA, 20001)
print(f"check mobile surface f=eta, Pr=5: {5**-0.5/np.trapz(np.exp(-5*xm**2/2), xm):.5f} (sqrt(2/pi)={np.sqrt(2/np.pi):.5f})")

# ------------------------------------------------------------------ fluid pairs (300 K)
L = dict(water=dict(rho=997., mu=8.5e-4, k=0.61, cp=4180.), dodecane=dict(rho=745., mu=1.34e-3, k=0.14, cp=2210.))
G = {'air_1bar': dict(rho=1.16, mu=1.85e-5, k=0.0263, cp=1007.), 'air_50bar': dict(rho=58., mu=1.9e-5, k=0.028, cp=1030.),
     'vapor_3.6kPa': dict(rho=0.026, mu=9.9e-6, k=0.0196, cp=1900.)}
pairs = [('water', 'air_1bar'), ('water', 'air_50bar'), ('water', 'vapor_3.6kPa'), ('dodecane', 'air_1bar')]
Cl, Cg = np.sqrt(2/np.pi), lambda Pr: 0.57*Pr**-0.1
out = {}
print("\nexact conductance as an effective C = h/(rho c sqrt(alpha*beta)) for two strain choices; closure: C_l=0.798, C_g=0.57Pr^-0.1")
print(f"{'pair':24s} {'a_g/a_l':>8s} {'a_s/a_g':>8s} {'a_s/a_l':>8s} | {'Pr_g':>5s} {'Cg(a_g)':>8s} {'Cg(a_s)':>8s} {'clos':>6s} | {'Pr_l':>5s} {'Cl(a_l)':>8s} {'Cl(a_s)':>8s} {'clos':>6s}")
for lq, gs in pairs:
    l, g = L[lq], G[gs]
    r = np.sqrt(l['rho']/g['rho']); K = np.sqrt(l['mu']/g['mu'])*(g['rho']/l['rho'])**0.25
    sol = hiemenz_two_fluid(r, K)
    sg = sol.sol(0)[1]; a_s_ag = sg; a_s_al = r*sg          # interface strain relative to each outer strain
    Prg = g['mu']*g['cp']/g['k']; Prl = l['mu']*l['cp']/l['k']
    cg_ak = heat_coeff(sol, 0, Prg); cl_ak = heat_coeff(sol, 3, Prl)
    cg_as = cg_ak/np.sqrt(a_s_ag); cl_as = cl_ak/np.sqrt(a_s_al)
    print(f"{lq+'/'+gs:24s} {r:8.2f} {a_s_ag:8.4f} {a_s_al:8.4f} | {Prg:5.2f} {cg_ak:8.4f} {cg_as:8.4f} {Cg(Prg):6.3f} | {Prl:5.2f} {cl_ak:8.4f} {cl_as:8.4f} {Cl:6.3f}")
    out[lq+'/'+gs] = dict(r=r, K=K, as_ag=a_s_ag, as_al=a_s_al, Prg=Prg, Prl=Prl, Cg_ag=cg_ak, Cg_as=cg_as, Cl_al=cl_ak, Cl_as=cl_as,
                          fg2=sol.sol(0)[2], fl2=sol.sol(0)[5], sol=sol, g=g, l=l)

# ------------------------------------------------------------------ coarse cell: beta = du/dx at the interface-cell centre
# du/dx(y) = a_g fg'(eta_g) for y>0, a_l fl'(eta_l) for y<0 (x-independent). Cell of size dx holds the interface at offset
# y_c (centre minus interface) uniformly in [-dx/2, dx/2]; closure with this beta for both phases, ratio to exact h.
print("\ncoarse interface cell: beta = du/dx at the cell centre, interface offset uniform in the cell; h_closure/h_exact (min/median/max)")
for key in ['water/air_1bar', 'water/vapor_3.6kPa']:
    o = out[key]; sol = o['sol']; g, l = o['g'], o['l']
    a_g = 1.0; a_l = a_g/o['r']
    nug, nul = g['mu']/g['rho'], l['mu']/l['rho']
    dg = np.sqrt(nug/a_g)                             # gas viscous length
    def strain(y):
        return np.where(y >= 0, a_g*sol.sol(np.minimum(y/dg, ETA))[1], a_l*sol.sol(np.minimum(-y/np.sqrt(nul/a_l), ETA))[4])
    print(f"  {key}: liquid viscous length / gas viscous length = {np.sqrt(nul/a_l)/dg:.3f}")
    for ratio in [0.1, 1, 3, 10, 50]:
        dx = ratio*dg
        yc = np.linspace(-dx/2, dx/2, 401)
        b = strain(yc)
        rg = Cg(o['Prg'])*np.sqrt(b/a_g)/o['Cg_ag']; rl = Cl*np.sqrt(b/a_l)/o['Cl_al']
        print(f"    dx/delta_g={ratio:5.1f}: gas {rg.min():6.3f} {np.median(rg):6.3f} {rg.max():6.3f}   liquid {rl.min():6.3f} {np.median(rl):6.3f} {rl.max():6.3f}")
json.dump({k: {kk: float(vv) for kk, vv in v.items() if kk not in ('sol', 'g', 'l')} for k, v in out.items()},
          open('counterflow.json', 'w'), indent=1)
