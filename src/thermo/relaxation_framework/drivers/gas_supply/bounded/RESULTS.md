# Face value from the cell and the outer gas (session 33, 2026-12-24)
Theory and tables: design/bounded_value.pdf. Rule fixed before the run: SPEC.md. Run in a scratch copy of drivers/gas_supply/: `python test_profile.py new 4 S|P`, `python test_twopoint.py new|old 4 S|P` (about 30 s each plus the flow solves on the first run).
Result of the one test (profile conduction): PASS. Flux error at most 9.0 % (limit 12), largest scalar next to the interface 1.0004 (limit 1.005; present value 1.088 on the same cases). The present value has the smaller flux error here (7.0 %).
Two-point conduction (added afterwards, same cases): front and side 9.3 -> 6.0 %, plate 14.2 -> 14.6 %. The plate at r = 0.8 (about Re 100) is above 12 % with both values. Old cases: 10.0 -> 6.2 % and 12.1 -> 11.4 %.
Not converged to 1e-6 in a tenth to a half of the solves; 90 % of all are below 1e-5 on the new cases, the worst is 3e-2.
old_profile_first_iteration.txt: first version with a slower iteration and a slab mean for comparison.
