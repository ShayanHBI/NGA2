"""mpmath reference for V2: dx_ref=R*dt*E[0:n,n]*sf from exp of the augmented matrix scaled as phi1_step does.
usage: source ~/venv/combustion/bin/activate; python -I expm_ref.py <mats file>
"""
import sys
import math
import mpmath as mp


def read_records(fn):
    recs = []
    with open(fn) as f:
        for line in f:
            t = line.split()
            if not t:
                continue
            n = int(t[0])
            v = t[1:]
            S = [[v[i * n + j] for j in range(n)] for i in range(n)]
            o = n * n
            R = v[o:o + n]
            dt = v[o + n]
            F = v[o + n + 1:o + 2 * n + 1]
            dx = [float(x) for x in v[o + 2 * n + 1:o + 3 * n + 1]]
            nrm = float(v[o + 3 * n + 1])
            recs.append((n, S, R, dt, F, dx, nrm))
    return recs


def dx_ref(rec, dps):
    # same row/column scaling by |F| as phi1_step, exp of the augmented matrix at dps digits
    mp.mp.dps = dps
    n, S, R, dt, F, dx, nrm = rec
    Sm = [[mp.mpf(x) for x in row] for row in S]
    Rm = [mp.mpf(x) for x in R]
    dtm = mp.mpf(dt)
    Fm = [mp.mpf(x) for x in F]
    sf = [abs(x) if x != 0 else mp.mpf(1) for x in Fm]
    A = mp.zeros(n + 1, n + 1)
    for i in range(n):
        for j in range(n):
            A[i, j] = -Sm[i][j] * Rm[j] * dtm * sf[j] / sf[i]
        A[i, n] = Fm[i] / sf[i]
    nrm_aug = max(sum(abs(A[i, j]) for j in range(n + 1)) for i in range(n + 1))
    E = mp.expm(A)
    out = [Rm[k] * dtm * E[k, n] * sf[k] for k in range(n)]
    ns = 0
    if nrm_aug > mp.mpf('0.5'):
        ns = int(mp.ceil(mp.log(nrm_aug / mp.mpf('0.5')) / mp.log(2)))
    return out, ns


def main():
    recs = read_records(sys.argv[1])
    dec = {}
    for rec in recs:
        n, S, R, dt, F, dx, nrm = rec
        r60, ns = dx_ref(rec, 60)
        r80, _ = dx_ref(rec, 80)
        mp.mp.dps = 80
        m80 = max(abs(x) for x in r80)
        mx = max(abs(x) for x in r80)
        norm_err = max(abs(mp.mpf(dx[k]) - r80[k]) for k in range(n)) / mx if mx != 0 else mp.mpf(0)
        comp_err = mp.mpf(0)
        for k in range(n):
            if abs(r80[k]) >= mp.mpf('1e-300'):
                comp_err = max(comp_err, abs(mp.mpf(dx[k]) - r80[k]) / abs(r80[k]))
        dps_err = max(abs(r60[k] - r80[k]) for k in range(n)) / mx if mx != 0 else mp.mpf(0)
        d = int(math.floor(math.log10(nrm)))
        e = dec.setdefault(d, [0, 0.0, 0.0, 0.0, 10**9, -1])
        e[0] += 1
        e[1] = max(e[1], float(norm_err))
        e[2] = max(e[2], float(comp_err))
        e[3] = max(e[3], float(dps_err))
        e[4] = min(e[4], ns)
        e[5] = max(e[5], ns)
    print('=== V2 phi1_step vs mpmath expm (dps 80; dps 60 vs 80 difference shown): %d records' % len(recs))
    print('decade(nrm)   n_rec   max normwise err   max componentwise err   dps60-vs-80   squarings s (min..max)')
    for d in sorted(dec):
        e = dec[d]
        print('1e%+03d   %7d   %16.3e   %19.3e   %12.3e   %d..%d' % (d, e[0], e[1], e[2], e[3], e[4], e[5]))
    tot = [max(dec[d][i] for d in dec) for i in (1, 2, 3)]
    print('max over all: normwise %.3e  componentwise %.3e  dps60-vs-80 %.3e' % tuple(tot))


main()
