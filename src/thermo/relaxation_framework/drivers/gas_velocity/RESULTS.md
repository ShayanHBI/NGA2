# Gas velocity next to the interface, stream drops (session 30, 2026-12-24). No code or tex changed; exponential profile kept (user).
Question (drivers/profile_shape/RESULTS.md, 4): where do the 10-cell drops lose their flux? Reference here: the 25-cell runs, gas-volume mean over each coarse cell, same times (8 to 20 D/U), positions relative to the drop centroid.

## 1. Tangential gas speed, 10 cells/D over filtered 25 cells/D (vel.py) [verified]
| angle from the front | interfacial cells, Re 1000 | first gas cells | second | interfacial, Re 100 | first | second |
|---|---|---|---|---|---|---|
| 0-30 | 0.35 | 0.87 | 0.94 | 0.39 | 0.85 | 0.95 |
| 30-60 | 0.30 | 0.66 | 0.98 | 0.37 | 0.68 | 0.94 |
| 60-90 | 0.20 | 0.64 | 1.00 | 0.33 | 0.71 | 0.95 |
Resolved and modeled runs agree within 0.02, so the velocity does not depend on the gas layer. The 25-cell run has its own interfacial cells, so the true deficit is larger.
The gas temperature of the interfacial cells is 0.56 to 0.62 (modeled) against 0.63 to 0.69 in the filtered fine run: the layer model draws on a gas that is not resupplied.

## 2. Against the liquid fraction, 30 to 90 deg (vf.py) [verified]; cause [supported, not proven]
Ratio at Re 1000: 0.41 (VF < 0.001), 0.30 (0.001-0.01), 0.18 (0.01-0.05), 0.13 (0.05-0.4), then 0.18 to 0.28. A few percent of liquid is enough to stop the gas, as expected when gas and liquid of a face share one momentum (density ratio about 1000).
Does not fit: at VF < 0.001 the cell's own mixture momentum gives 0.86, the runs 0.41 (Re 100: 0.84 against 0.52). Faces shared with neighbours that hold more liquid, and viscosity, are likely; not separated.

## 3. Effect on the flux, 1D stagnation layer with the measured factors 0.27 and 0.66 (slow.py) [verified in 1D]
| flux/exact - 1, % | Re 100, 10 | Re 1000, 10 | Re 1e4, 10 |
|---|---|---|---|
| exact velocity: resolved / exponential / Leveque | +2 / +4 / +2 | -2 / +16 / +4 | -34 / +15 / +1 |
| measured factors: resolved / exponential / Leveque | -17 / -16 / -17 | -32 / -25 / -29 | -51 / -20 / -27 |
- Right size: the run at Re 1000 is 26 % (resolved) and 11 % (modeled) below the 25-cell run. At Re 1000 most of the loss comes from the interfacial cell alone (-28 of -32 %).
- Not quantitative: modeled over resolved is 1.10 and 1.62 here, 1.20 and 1.86 in the runs. The factors were measured at Re 100 and 1000 and only assumed at Re 1e4; the 1D layer is a front stagnation point, not a drop.

## 4. Consequences
- The gas layer model and the profile cannot repair this: they act on the exchange inside the cell, the loss is in the gas that is brought to it.
- The Leveque profile would lower the flux further (-25 to -29 % at Re 1000) until the supply is right. Order: supply first, profile second.
- The same slowdown is expected in every case with a gas stream along the interface, the shock-drop impact included [hypothesis].
