# Conduction with the layer profile; excess over the outer value (session 32, 2026-12-24)
Run in a scratch copy of drivers/gas_supply/ after newcases/: `python full.py` (7 s), `python excess2.py centre|mean`.
**Correction of ../newcases:** there the known cells outside the region had the exact value at the cell centre, the method expects the cell mean. With exact means the same method (two-point conduction) reaches 12.1 % (plate, r = 0.6, gas at rest) and 10.6 % (0.25): one combination above the limit of 12 %, so the PASS was marginal and depended on the boundary value.
**Cause of the remaining error:** the convected value follows the layer profile, the conduction between the same cells a straight line between their means. The consistent conductance of a gas face is
  K_f = D w_f (n.e) <Theta'>_f / (<Theta>_b - <Theta>_a),   Theta'(x) = exp(-C x^3)/ell, C = Gamma(4/3)^3, ell = mean of the two cells,
exact for the profile, symmetric (conservative). Two-point value where K_f < 0 or |<Theta>_b-<Theta>_a| < 1e-6 (6 to 30 % of the faces in the set).
| largest flux error, %, 12 windows, 6 angles | gas at rest | at 0.25 |
|---|---|---|
| laminar fit, two-point | 12.1 | 10.6 |
| laminar fit, profile conduction | 8.4 | 6.6 |
| true outer flow, two-point / profile | 8.1 / 6.0 | 8.1 / 6.0 |
Largest scalar over the outer value inside the windows: 1.12 -> 1.10 (laminar fit), 1.07 -> 1.04 (true flow). Not removed.
These cases were used to find this; it was not tested on others. Factor K_f over the two-point value: 0 to 5 at r = 5.
