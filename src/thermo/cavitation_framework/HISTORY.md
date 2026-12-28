# History of the cavitation work
Order: newest last. Sources: the handoff files named in each entry. Numbers are quoted from them; check the source before printing one.

| Date (2026) | What was done | Outcome | Source |
|---|---|---|---|
| 25-27 Nov | Literature review, drafts v1 to v8, first threshold model with a factor lambda on Psi | 0D temperature trend of De Andrade's CNT reproduced; column of Sembian not mesh converged | archive/work/, archive/old/ |
| 28 Nov | Paper draft with two models: KCT (threshold) and TNP (transported nuclei) | Spall: KCT 22-59 % low, TNP within 9 % except test 5 (-44 %). TNP failed in the drop impact run at 6.1 us | archive/paper/HANDOFF_PAPER.md, archive/paper/notes/results_log.md |
| 7-9 Dec | Threshold ported by hand to branch thermo; Field 1989 focus converged (-117 MPa) but needs lambda = 2.55, which no measured water has | Field dropped by the user as validation; the spall pair (Bogach, Sosikov) stays | archive/onset/HANDOFF_history.md |
| 9 Dec | ke_dual ported to the solver; spall converged with mesh | With instantaneous relief the strength equals the threshold, 25-51 % low at lambda 0.96 | archive/onset/HANDOFF_history.md |
| 10 Dec | User decision: threshold = De Andrade 2021 as published; lambda removed; another water = refit of Psi(T) | In code and input keys; onset document, 47 pages | archive/onset/HANDOFF.md, session 7 |
| 12 Dec | Work parked by the user | | archive/onset/HANDOFF.md |
| 27 Dec, day | Reopened: void transfer, relief at the rate of bubble growth with three transported moments; class relax_igmix_nasg_void | Tests 2, 3, 6, 7 within -4 to +10 % at 1 um; test 5 -19 % at 0.5 um. Site density n0 of Herbert confirmed by the user | archive/relief/START_HERE_2026-12-27.md, archive/relief/relief.pdf |
| 27 Dec, evening | Section for paper 1 on the void transfer; literature check found precedents (Mayer 2014, Log 2024 and 2025, Basko 2021) | Section drafted, then superseded | archive/relief/section/ |
| 27 Dec, evening | User decision: one paper-style document, threshold model only, nothing transported | Current goal | START_HERE.md |
| 27 Dec, late evening | Threshold p_cav(T,E) derived, prototyped in a scratch copy of the solver, five spall tests run; document written | Local rate from div u and grad p rejected (zero at pressure minima); one rate per case, E = 2 x strain rate for spall: +1, -3, -23, +4, +13 % in tests 2, 3, 5, 6, 7 | cavitation.pdf, doc/ |
| 27 Dec, night | Final build without the void class; five tests at 2, 1 and 0.5 um on a short domain; V tau sensitivities corrected (s_cav had been held fixed); spall-pulse recovery and test 4 added to the document | +1, -3, -22, +4, +12 % in tests 2, 3, 5, 6, 7 at 0.5 um; test 5 not converged; repo patch ready | START_HERE.md, doc/code/repo_change.diff |
| 28 Dec | Patch applied to the NGA2 repo (uncommitted); old folders moved into archive/ | Test 2 at 2 um with the repo build: Ps = 42.7 MPa, p_cav(T0) = -41.10 MPa; document rebuilds to 26 pages | START_HERE.md |

## Settled, do not reopen
- No factor lambda, no threshold fitted to spall or to a drop experiment.
- No transported population (TNP, bubble moments).
- Field 1989, Sembian 2016, cavitation tubes and shock tubes are not validation cases.
- The branch `cavitation` (fc45d8a3) is read only.
- The threshold is not used in the Mach 5.12 drop study.
- Water constants: Psi = 0.4869 - 6.1425e-4 T, constant above 110 C; Vtau = 8.65e-17 m3 s (the paper prints V0 = 1.73 m3, mm3 is meant).

## Results that outlast the models
- A local threshold is mesh independent only where the tension field is. Converge the field without phase change first.
- With instantaneous relief the spall strength equals the threshold. The missing strength comes from the finite growth of the bubbles.
- Strength of a nucleating liquid: slope about 0.1 with the strain rate. With a fixed number of nuclei: slope 6/7. Both derived and verified by integration (archive/relief/relief.tex, section 5).
- In a spall test an element is loaded by a step and then held. The front reaches 46-50 MPa where the surface gives 39-45 MPa.
- Bogach test 5 converges slowly because of a numerical undershoot behind a front of 20 um.

## Mistakes to avoid
- 27 Dec: three papers were read again by agents although notes existed in archive/paper/LITERATURE.md and archive/work/.
- 27 Dec: the strength table compared models on different meshes (2 and 1 um).
- November: thresholds were fitted on fields that were not converged.
