"""1D stagnation layer (profile_shape/coarse2.py, WENO of the solver) with the tangential velocity of the first two cells reduced by the measured factors of vel.py; continuity then gives the normal velocity.
Usage: python -I slow.py"""
import sys, numpy as np; sys.path.insert(0, "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/profile_shape")
import io, contextlib
src = open("/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/profile_shape/coarse2.py").read(); src = src[:src.index("W = (np.arange")].replace("str(Path(__file__).resolve().parent)", "'.'")
src = src.replace("f = m*Pr*(F(np.maximum(zf-w, 0)) if rest else F(zf))", "f = m*Pr*np.concatenate([[0], np.cumsum(np.diff(F(zf))*np.concatenate([rest, np.ones(N-len(rest))]))])"); assert "len(rest)" in src
exec(src)
W = (np.arange(12)+0.5)/12; D = {"resolved": lambda w: w/2, "exponential": lambda w: l*G_exp(w/l), "Leveque": lambda w: l*G_lev(w/l)}
R = {"Re 100, 25": 0.26, "Re 100, 10": 0.66, "Re 1000, 25": 0.72, "Re 1000, 10": 1.8, "Re 1e4, 10": 5.3}
print("mean flux/exact-1 [%]:", "  ".join(R))
for t, fac in (("exact velocity", [1.0, 1.0]), ("measured factors 0.27, 0.66", [0.27, 0.66]), ("only the interfacial cell, 0.27", [0.27, 1.0])):
    print(t)
    for n, d in D.items(): print(f"   {n:12s}", " ".join("%8.1f" % (100*(np.mean([flux(r*l, r*l*w, d(r*l*w), 3, 0, 0, rest=fac) for w in W])*l-1)) for r in R.values()))
