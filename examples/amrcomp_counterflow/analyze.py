"""Final strain profiles of the amrcomp_counterflow runs: cell strain near the interface vs the exact similarity solution, and
the film-conductance closure h_k = C_k rho_k c_k sqrt(alpha_k beta) with beta taken from those cells, as a ratio to the exact h_k.
Exact h_k from the two-fluid similarity solution (air-water, Pr_g=0.71, Pr_l=5.82): C_g,eff(a_g)=0.6044, C_l,eff(a_s)=0.7599.
Usage: python analyze.py   (reads profile_cflow_*.txt and similarity.dat in this directory)"""
import glob, re
import numpy as np

ag = 1000.0
r, K = [float(x) for x in open('similarity.dat').readline().split()[:2]]
tab = np.loadtxt('similarity.dat', skiprows=1)
al = ag/r; as_ = ag*tab[0, 1]
Cg, Cl = 0.57*0.71**-0.1, np.sqrt(2/np.pi)
Cg_ex, Cl_ex = 0.6044, 0.7599
phi = as_/al                                   # a_s/a_l of the exact solution, a function of K


def last_block(fname):
    blocks = open(fname).read().split('# t=')[1:]
    b = blocks[-1]; t = float(b.split()[0])
    a = np.array([[float(x) for x in l.split()] for l in b.splitlines()[2:] if l.strip()])
    return t, a


rows = []
for f in sorted(glob.glob('profile_cflow_*.txt')):
    m = re.match(r'profile_cflow_nx(\d+)_vf([\d.]+)_W(\d+)\.txt', f)
    if not m:
        continue
    nx, vf, W = int(m.group(1)), float(m.group(2)), float(m.group(3))
    t, a = last_block(f)
    ny = a.shape[0]; jI = ny//2
    S = a[:, 2]
    rows.append(dict(dx=W/nx, W=W, vf=vf, t=t, VFI=a[jI, 1], SI=S[jI]/as_, g1=S[jI+1]/ag, g2=S[jI+2]/ag,
                     l1=S[jI-1]/al, l2=S[jI-2]/al, g1ex=a[jI+1, 3]/ag, l1ex=a[jI-1, 3]/al))
rows.sort(key=lambda d: (d['vf'], d['dx'], d['W']))
print(f"exact: a_s/a_g={as_/ag:.4f}  a_s/a_l={phi:.4f}  (r={r:.2f}, K={K:.3f})")
print("cell strain ratios (interface row / a_s, gas rows / a_g, liquid rows / a_l); exact local value of row 1 in brackets")
print(f"{'dx/dg':>6s} {'W':>4s} {'VF0':>5s} {'t':>6s} {'VF(jI)':>7s} {'S_I/a_s':>8s} {'g1':>14s} {'g2':>6s} {'l1':>14s} {'l2':>6s}")
for d in rows:
    print(f"{d['dx']:6.2f} {d['W']:4.0f} {d['vf']:5.2f} {d['t']:6.3f} {d['VFI']:7.3f} {d['SI']:8.3f} {d['g1']:6.3f} [{d['g1ex']:5.3f}] {d['g2']:6.3f} {d['l1']:6.3f} [{d['l1ex']:5.3f}] {d['l2']:6.3f}")
print("\nclosure h/h_exact: gas with beta=S(row g1), S(row g2); liquid with beta=S(interface row), phi(K)*S(row l2)")
print(f"{'dx/dg':>6s} {'W':>4s} {'VF0':>5s} {'gas g1':>8s} {'gas g2':>8s} {'liq SI':>8s} {'liq phi*l2':>11s}")
for d in rows:
    hg1 = Cg*np.sqrt(max(d['g1'], 0))/Cg_ex; hg2 = Cg*np.sqrt(max(d['g2'], 0))/Cg_ex
    hlI = Cl*np.sqrt(max(d['SI'], 0))/Cl_ex; hl2 = Cl*np.sqrt(max(phi*d['l2']/phi, 0))/Cl_ex
    print(f"{d['dx']:6.2f} {d['W']:4.0f} {d['vf']:5.2f} {hg1:8.3f} {hg2:8.3f} {hlI:8.3f} {hl2:11.3f}")
