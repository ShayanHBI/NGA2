# Reference states for test_vfc_step (SPEC_VFC_F90.md). Run with cwd ../vfc_gas and PYTHONDONTWRITEBYTECODE=1.
# Every number comes from the functions of the vfc_gas scripts; output ref_*.txt goes next to this file.
import os, sys, re, math, signal
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.getcwd())
sys.dont_write_bytecode = True
from mpmath import mp, mpf, log
import dbl, evap, capC, film
from pg import setup, liq, gas, gl, pinf, b, cl, ql, gv, cv, qv, qpv, ca, qa, Rv, Ra
from scipy.optimize import brentq
signal.alarm(0)
P = evap.P

def src(name):
    return open(name).read()

def num(v):
    return '%.16e' % float(v)

def rec(name, *vals):
    out = []
    for v in vals:
        if isinstance(v, (list, tuple)):
            out += [num(a) for a in v]
        elif isinstance(v, int):
            out.append(str(v))
        else:
            out.append(num(v))
    return "'%s' " % name + ' '.join(out) + '\n'

def inputs(C):                       # AUl AUg AUC rBl rBg rBv TBl TBg YvB hB pj
    return [C[k] for k in ('Ul', 'Ug', 'UC', 'Bl', 'Bg', 'Bv', 'TBl', 'TBg', 'YB', 'hB', 'pj')]

def floats(x0, c):
    return [float(v) for v in x0], {a: float(v) for a, v in c.items()}

def write(name, lines):
    with open(os.path.join(HERE, name), 'w') as f:
        f.write('%d\n' % len(lines))
        f.writelines(lines)
    print(name, len(lines))

# ---- dbl: 10 states of cmp.py
def ref_dbl():
    s = src('cmp.py')
    block = s[s.index('base=dict'):s.index('names=list(S)')]
    ns = {}
    exec(block, ns)
    mp.dps = 40
    out = []
    for nm, (kw, dt) in ns['S'].items():
        X, C = floats(*setup(**kw))
        r = dbl.cell_step(X, C, float(dt), P, endl=True)
        assert not r['vanish'], nm
        out.append(rec(nm, X, inputs(C), 0.0, float(dt), 1, r['z'], r['Y'], r['Tl'], r['Tg'], r['pg'], r['dm'], r['dB']))
    write('ref_dbl.txt', out)

# ---- evap: 7 states and part E of evap3.py
def ref_evap():
    mp.dps = 20
    out, outE = [], []
    for nm, k in evap.cases.items():
        X, C = evap.mk(**k)
        if nm == 'hot liq faces':
            C['Bl'] *= 2e4 * 1.0
        assert evap.entry(X, C, 1.0), nm
        q = evap.dtp(X, C, 1.0)
        o = evap.stop(X, C, q)
        out.append(rec(nm, X, inputs(C), 0.0, 1.0, 1, q, o['Tl'], o['Tg'], o['p'], o['Y'], o['dB']))
        if nm in ('T9', 'pj', 'hot liq faces'):            # part E of evap3.py: rest of the step, gas only
            V = X[0] + X[3]; z = o['z']; mv, ma = o['Y'] * z, (1 - o['Y']) * z; T = o['Tg']
            d = 1 - q; xb = d * C['Bv']; Y = (mv + xb * C['YB']) / (z + xb); dm = z * (Y - o['Y']); mv1, ma1 = mv + dm, ma - dm
            Cg = mv1 * evap.CV + ma1 * evap.CA; eps = C['hB'] - (evap.CV * T + evap.QV) + (evap.CA * T + evap.QA)
            T1 = T + (d * C['Bg'] * (C['TBg'] - T) + eps * dm) / (Cg + d * C['Bg'])
            p1 = (mv1 * evap.RV + ma1 * evap.RA) * T1 / V
            outE.append(rec(nm, X, inputs(C), 0.0, 1.0, 1, T1, Y, p1))
    write('ref_evap.txt', out)
    write('ref_evaprest.txt', outE)

# ---- capC: line states of the main block and 'gas would vanish'
def capc_states():
    s = src('capC.py')
    main = s[s.index("if __name__=='__main__':"):s.index('    # complete evaporation: split weights')]
    got = []
    def line(nm, k, HFr, ns=(1, 8), **ch):
        got.append((nm, k, HFr, ch))
    body = main[main.index('\n') + 1:]
    body = '\n'.join(t[4:] for t in body.split('\n'))
    exec(body, {'line': line, 'print': lambda *a: None})
    m = re.search(r"kk=dict\(.*?\); line\('gas would vanish',kk,5\)", s)
    exec(m.group(0), {'line': line})
    return got

def ref_capc():
    mp.dps = 20
    out = []
    for nm, k, HFr, ch in capc_states():
        X, C = evap.mk(**k)
        for a, v in ch.items():
            C[a] = C[a] * v if a != 'TBl' else v
        mg = X[5] + X[6]; HF = HFr * mg
        for n in (1, 8):
            noRule = (nm == 'gas would vanish')            # capC.cap has no condlim rule
            hn, chi, beta = capC.cap(X, C, 1.0, HF)
            Xe, nh = capC.step(X, C, 1.0, hn, n, True)
            X0e, _ = capC.step(X, C, 1.0, 0.0, n, True)
            van = 1 if Xe is None else 0
            van0 = 1 if X0e is None else 0
            out.append(rec('%s n=%d' % (nm, n), X, inputs(C), hn, 1.0, n, HF, int(noRule), chi, beta,
                           van, int(nh), Xe if Xe is not None else [0.0] * 7, van0, X0e if X0e is not None else [0.0] * 7))
    write('ref_capC.txt', out)

# ---- film: 16 states of the table and 6 of the continuity test
def ref_film():
    mp.dps = 20
    s = src('film.py')
    states = eval(re.search(r'for Tl,Tg,Y,eps in (\[.*?\]):', s).group(1))
    cont = eval(re.search(r'for T in (\([^)]*\)): r=film\(T,375', s).group(1))
    d = 1e-4; kap = 3e-5 / d; Ul = .65 / d; Ug = .03 / d; p = 1e5
    rows = [(Tl, Tg, Y, eps, Ul, Ug) for Tl, Tg, Y, eps in states] + [(T, 375, .5, 1, Ul * 1e3, Ug * 1e3) for T in cont]
    out = []
    for i, (Tl, Tg, Y, eps, a, g) in enumerate(rows):
        r = film.film(Tl, Tg, Y, p, kap, a, g, eps)
        out.append(rec('film %02d' % (i + 1), float(Tl), float(Tg), float(Y), float(eps), p, kap, a, g, r['m'], r['UC'], r['TI']))
    write('ref_film.txt', out)

# ---- seed: complete condensation near the switch (same arithmetic as seed.one, returning numbers)
def seed_states():
    s = src('seed.py')
    out = []
    a1 = re.search(r'for ag in (\([^)]*\)): print\(ag,one\(ag\)\)', s)
    a2 = re.search(r"for ag in (\([^)]*\)): print\('pj=2e3 2 bar',ag,one\(ag,([^)]*)\)\)", s)
    for ag in eval(a1.group(1)):
        out.append(('seed %g' % ag, ag, ()))
    extra = tuple(float(t) for t in a2.group(2).split(','))
    for ag in eval(a2.group(1)):
        out.append(('seed pj %g' % ag, ag, extra))
    return out

def seed_one(ag, pj=0., pg=1e5, Yv=.6, Tl=300, Tg=340, YB=.7):
    x0, c = setup(ag=ag, Yv=Yv, Tl=Tl, Tg=Tg, pg=pg, pj=pj, TBl=Tl, TBg=Tg, YB=YB)
    X, C = floats(x0, c)
    r = dbl.cell_step(X, C, 1., P, endl=True)
    if not r['vanish']:
        return X, C, [0, 0.0, 0.0, 0, r['r'], r['pg']]
    ma, mg = X[6], X[5] + X[6]
    tl = ma / (C['Bv'] * C['YB']) * (1 + 1e-12)
    dt = brentq(lambda d: dbl.cell_step(X, C, d, P, endl=True, only0=True), tl, 1.)
    o = dbl.cell_step(X, C, dt, P, endl=True, scan=True)(0., -mg)[1]
    U = X[1] + X[4] - pj * X[3] + dt * C['Bl'] * (C['TBl'] - o[2]) + dt * C['Bg'] * (C['TBg'] - o[3]) + C['hB'] * ma
    pe, Te, ve, ee, se = liq([mpf(1), mpf(U), mpf(X[2] + mg)])
    pv = pe - pj
    acc = 0
    if pv > 0:
        muv = gv * cv * Te + qv - Te * (cv * log(Te**gv / pv**(gv - 1)) + qpv)
        acc = 1 if (muv - (ee + pe * ve - Te * se)) / (Rv * Te) >= 0 else 0
    return X, C, [1, dt, float(pv), acc, 0.0, o[4]]

def ref_seed():
    mp.dps = 20
    out = []
    for nm, ag, extra in seed_states():
        X, C, r = seed_one(ag, *extra)
        out.append(rec(nm, X, inputs(C), 0.0, 1.0, 1, *r))
    write('ref_seed.txt', out)

ref_dbl()
ref_evap()
ref_capc()
ref_film()
ref_seed()
