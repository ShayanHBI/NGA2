"""Option C of supply.py in detail: number of faces with the exchange, supply from the model with a_fit exact, 20 % low or high. S = max(0, F_model-F_solver) at the face. Usage: python -I exchange.py"""
import sys; sys.path.insert(0, "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/profile_shape"); sys.path.insert(0, "/Users/shayanhbi/Repositories/NGA2/src/thermo/relaxation_framework/drivers/gas_supply")
import numpy as np
from supply import *
R = {"Re 100, 25": 0.26, "Re 100, 10": 0.66, "Re 1000, 10": 1.8, "Re 1e4, 10": 5.3}; W = (np.arange(6)+0.5)/6
D = {"resolved": lambda w: w/2, "exponential": lambda w: l*G_exp(w/l), "Leveque": lambda w: l*G_lev(w/l)}
V = {"no exchange": (0, None), "exact supply, face 1": (1, 0), "exact supply, faces 1-2": (2, 0), "exact supply, faces 1-4": (4, 0), "model, face 1": (1, 1.0), "model, face 1, a -20 %": (1, 0.8), "model, face 1, a +20 %": (1, 1.2), "model, faces 1-2": (2, 1.0), "model, faces 1-2, a -20 %": (2, 0.8), "model, faces 1-2, a +20 %": (2, 1.2)}
out = {}
for rn, r in R.items():
    for w in W:
        zf, zc = mesh(r*l, r*l*w); _, Fn = momentum(zf, zc, True); Fe = F(zf)
        for v, (nf, fa) in V.items():
            S = np.zeros(len(zf)); S[1:nf+1] = np.maximum((Fe if not fa else Fmod(zf, fa))-Fn, 0)[1:nf+1]
            for n, d in D.items(): out.setdefault((v, n), {}).setdefault(rn, []).append(energy(zf, zc, Fn, d(r*l*w), S))
print("flux/exact-1 [%] (rms over the plane positions):", " | ".join(R))
for (o, n), v in out.items(): print(f"   {o:26s} {n:12s}", " ".join("%7.1f (%4.1f)" % (100*(np.mean(v[rn])-1), 100*np.std(v[rn])) for rn in R))
