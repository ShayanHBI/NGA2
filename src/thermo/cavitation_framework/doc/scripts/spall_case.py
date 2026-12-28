# Run one spall_stag case (thermo branch) in the foreground and report Ps.
# usage: python spall_case.py <run_dir> <test 2|3|5|6|7> <dx [m]> [nranks] [Key=Value ...]
# The input is the repo case input with the test's calibrated pulse (28 Nov runs, archive/paper/runs/spall/KCT_t*_lam0.96) and the overrides.
import sys, os, re, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spall_ps import analyze, ld
CASE = os.environ['SPALL_CASE']
# test: (domain length, free surface, pulse velocity, pulse length, pulse front, max time), positions on 4 um faces
TESTS = {'2': (5.104e-3, 3.104e-3, 208.054305, 2.551159e-03, 3.054e-3, 4.060e-07),
         '3': (7.184e-3, 5.184e-3, 202.345952, 4.633075e-03, 5.134e-3, 5.220e-07),
         '5': (4.528e-3, 2.520e-3, 100.749449, 1.969336e-03, 2.470e-3, 4.320e-07),
         '6': (4.960e-3, 2.952e-3, 272.608577, 2.400965e-03, 2.902e-3, 3.930e-07),
         '7': (6.256e-3, 4.252e-3, 288.296567, 3.698177e-03, 4.202e-3, 4.340e-07)}

def write_input(path, test, dx, over):
    Ld, xfs, u0, L, xf, tmax = TESTS[test]
    # Short domain: SHORT=<water [m]>,<air [m]>; its ends cannot act on the surface before the end of the run
    if os.environ.get('SHORT'):
        Lw, La = (float(v) for v in os.environ['SHORT'].split(','))
        Ld, xfs, xf = Lw+La, Lw, Lw-(xfs-xf)
    nx = int(round(Ld/dx))
    assert abs(nx*dx-Ld) < 1e-3*dx, 'domain not a multiple of dx'
    rep = {'Base nx': '%d' % nx, 'Domain length': '%.6e' % Ld, 'Free surface location': '%.6e' % xfs,
           'Pulse velocity': '%.6f' % u0, 'Pulse length': '%.6e' % L, 'Pulse front location': '%.6e' % xf,
           'Max time': '%.3e' % tmax}
    rep.update(over)
    s = open(CASE+'/input').read()
    for k, v in rep.items():
        s, n = re.subn(r'(?m)^(%s\s*:).*$' % re.escape(k), r'\g<1> '+v, s)
        assert n <= 1, 'key %s found %d times' % (k, n)
        if n == 0: s += '%s : %s\n' % (k, v)
    open(path, 'w').write(s)

if __name__ == '__main__':
    d, test, dx = sys.argv[1], sys.argv[2], float(sys.argv[3])
    nr = int(sys.argv[4]) if len(sys.argv) > 4 and '=' not in sys.argv[4] else 2
    over = dict(a.split('=', 1) for a in sys.argv[4:] if '=' in a)
    assert not os.path.exists(d+'/monitor'), 'run directory already holds output: ' + d
    os.makedirs(d, exist_ok=True)
    write_input(d+'/input_test', test, dx, over)
    with open(d+'/run.log', 'w') as f:
        subprocess.run(['mpiexec', '-n', str(nr), os.environ.get('SPALL_EXE',CASE+'/nga2.dp.gnu.opt.mpi.exe'), '-i', 'input_test'], cwd=d, stdout=f, stderr=subprocess.STDOUT)
    log = open(d+'/run.log').read()
    a = ld(d); tend = a[-1, 1]
    fail = re.search(r'\[apply_relax_splitremix\][^\n]*ierr=(\d+) cell=\s*([\d ]+)', log)
    W0, Wm, Ps, rise, pm = analyze(d)
    print(f"{d}: test {test} dx={dx*1e6:g} um | stopped t={tend*1e9:.1f} ns{' (relax ierr='+fail.group(1)+', cell '+fail.group(2).split()[0]+')' if fail else ''} | W0={W0:.1f} Wm={Wm:.1f} dW={W0-Wm:.1f} Ps={Ps:.1f} MPa | spall pulse seen={rise} | running PLmin={pm:.2f} MPa")
