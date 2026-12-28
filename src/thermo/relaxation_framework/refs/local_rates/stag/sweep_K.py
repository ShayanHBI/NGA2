"""Interface strain a_s/a_l and gas effective C vs the shear-coupling group K and r=a_g/a_l."""
import numpy as np
src = open('counterflow.py').read()
exec(src[:src.index('# ------------------------------------------------------------------ checks')])
print(f"{'r':>6s} {'K':>6s} {'a_s/a_l':>8s} {'(a_s/a_l-1)K':>13s} {'a_s/a_g':>8s} {'Cg(a_g),Pr.71':>14s} {'Cl(a_s),Pr5.8':>14s}")
for r in [5, 30, 200, 1000]:
    for K in [0.3, 0.66, 1.25, 3.3, 10]:
        try:
            s = hiemenz_two_fluid(r, K)
        except RuntimeError as e:
            print(r, K, 'fail', e); continue
        sg = s.sol(0)[1]; asl = r*sg
        print(f"{r:6.0f} {K:6.2f} {asl:8.4f} {(asl-1)*K:13.4f} {sg:8.4f} {heat_coeff(s,0,0.71):14.4f} {heat_coeff(s,3,5.82)/np.sqrt(asl):14.4f}")
