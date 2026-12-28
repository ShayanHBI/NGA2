"""Run tests A (thermal), B (evaporation, equal T), C (hot gas, cold drops) and store results."""
import sys, pickle
sys.path.insert(0, '.')
from st_cases import *

R = 20e-6
cases = {
    'A':  dict(alpha=0.05,  Tl0=300.0, Tg0=320.0, rh=None),
    'B':  dict(alpha=0.05,  Tl0=300.0, Tg0=300.0, rh=0.2),
    'C1': dict(alpha=0.05,  Tl0=300.0, Tg0=340.0, rh=0.2),
    'C2': dict(alpha=0.002, Tl0=300.0, Tg0=340.0, rh=0.2),
}
res = {}
for name, cs in cases.items():
    cell = Cell(R, cs['alpha'])
    evap = cs['rh'] is not None
    c0 = cs['rh']*csat(cs['Tl0']) if evap else 0.0
    tauT = 1.0/(theta(cell)*KT(cell))
    if evap:
        Teq, Meq = equilibrium(cell, cs['Tl0'], cs['Tg0'], c0)
        nu0 = nu_secant(cell, Teq, csat(Teq)*(1-1e-12))[2]
        tauC = 1.0/(nu0*KC(cell, Teq, csat(Teq), 0.0))
    else:
        Teq = (cell.Cl*cs['Tl0']+cell.Cg*cs['Tg0'])/(cell.Cl+cell.Cg); Meq = 0.0; tauC = np.nan
    tau = np.nanmax([tauT, tauC])
    t_end = 8.0*tau
    refs = {}
    for lvl, (nl, ng, dt0, gr) in {'coarse': (60, 120, 1e-6*tau, 1.02), 'fine': (120, 240, 0.5e-6*tau, 1.01)}.items():
        ref = Reference(cell, nl, ng, evaporate=evap)
        out, dE = ref.run(cs['Tl0'], cs['Tg0'], c0, t_end, dt0, gr, 2e-3*tau if lvl == 'fine' else 4e-3*tau)
        refs[lvl] = (out, dE)
    t = refs['fine'][0][:, 0]
    tc = np.geomspace(1e-4*tau, t_end, 400); tc = np.concatenate([[0.0], tc])
    TC = model_TC(cell, cs['Tl0'], cs['Tg0'], c0, tc, evaporate=evap)
    entry = dict(cell=dict(R=R, alpha=cs['alpha'], Rc=cell.Rc, a=cell.a, hl=cell.hl, hg=cell.hg, km=cell.km, Cl=cell.Cl, Cg=cell.Cg),
                 case=cs, c0=c0, tauT=tauT, tauC=tauC, Teq=Teq, Meq=Meq, t_end=t_end, refs=refs, tc=tc, TC=TC,
                 theta=theta(cell), KT=KT(cell))
    if evap:
        entry['pT'] = model_pT(cell, cs['Tl0'], cs['Tg0'], c0, tc)
        entry['pT_lin'] = model_pT(cell, cs['Tl0'], cs['Tg0'], c0, tc, linear=True)
        entry['steps'] = {f: model_pT_steps(cell, cs['Tl0'], cs['Tg0'], c0, f*tauC, int(np.ceil(t_end/(f*tauC))))
                          for f in (0.1, 1.0, 10.0)}
    res[name] = entry
    print(f"{name}: tauT={tauT:.3e} s tauC={tauC:.3e} s  tauC/tauT={tauC/tauT:.3g}  Teq={Teq:.4f}  Meq={Meq:.4e}  "
          f"ref dE/E coarse={refs['coarse'][1]:.1e} fine={refs['fine'][1]:.1e}")
pickle.dump(res, open('st_results.pkl', 'wb'))
