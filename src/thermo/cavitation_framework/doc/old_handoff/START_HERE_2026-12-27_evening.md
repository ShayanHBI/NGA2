# Cavitation in NGA2: one paper-style document on a threshold model. START HERE
Written at the end of 2026-12-27. Read this file, then HISTORY.md. The previous START_HERE is relief/START_HERE_2026-12-27.md.

## Goal (user, 2026-12-27, evening)
"One exhaustive, clean, complete, paper style doc on cavitation with appropriate history and handoff md files. The goal is a cavitation model/framework and its implementation in NGA2, validated against experiments. The model should be in the form of cavitation pressure threshold (no transported stuff for cavitation like nuclei population)."

Consequences:
- The model is a threshold: a liquid cell nucleates when p_l < p_cav, and is then relaxed instantaneously (pTg) by the existing scheme.
- The void transfer of relief/ (class `relax_igmix_nasg_void`, three transported moments) and TNP (appendix of the onset document) are out as models. They may appear only as evidence of what limits a threshold model.
- The section for paper 1 in relief/section/ (written 2026-12-27) describes the void transfer: superseded. Reusable: its introduction paragraph A1, the two strength laws, the spall setup text, ref_void.bib.

## State
- Threshold model p_cav(T) of De Andrade 2021: in the repo on branch thermo, COMMITTED (`get_p_cav` in src/thermo/relax_igmix_sg_class.f90, input keys `Cavitation ...`), case `examples/spall`.
- Void class, its line in src/thermo/Make.package, the new keys of examples/spall (simulation.f90, input) and a row in CLAUDE.md: in the repo, UNCOMMITTED. Backup: relief/code/. Not yet taken out. The new goal implies that; show the diff and get a go first. Keep `Whole-cell relaxation` in mind: the input was switched to .true. for the void class.
- No simulation is needed to start the document.

## The scientific problem to settle first
With p_cav(T) and instantaneous relief, the computed spall strength stays near the threshold: 28.9, 28.5, 22.8, 31.0 and 31.0 MPa in tests 2, 3, 5, 6 and 7 on 1 um cells, with a threshold of 28.7 MPa at 20 C. That is 20 to 50 % below the measurements. The values still move by up to 1.5 MPa between 2 and 1 um. A threshold in T alone is therefore not validated by spall.

Candidate, still a pure threshold: p_cav(T, strain rate). The tension at which nucleated bubbles relieve a liquid stretched at the volumetric rate e has a closed form (derived, and checked twice against direct integration, within 1.1 % for 1e4-1e6 1/s):

    8 pi u^3 J = e b^3,   u = sqrt(2 s/(3 rho_l)),   J = n0 (kB T/h) exp(-L (s_cav/s)^2),   L = ln(n0 kB T/h * Vtau),   b = 2 L (s_cav/s)^2 K_l e/s

Solve for s; p_cav = p_sat - s. s_cav is the De Andrade threshold tension, Vtau = 8.65e-17 m3 s, n0(T) from Herbert 2006. Nothing is transported and nothing is fitted to spall.

| Bogach test | 2 | 3 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| strain rate [1e4 1/s] | 9 | 5 | 5 | 14 | 10 |
| measured [MPa] | 42.0 +- 1.5 | 41.0 +- 1.5 | 46 +- 4 | 44.0 +- 1.5 | 39.0 +- 1.5 |
| closed law, 20 C [MPa] | 38.6 (-8 %) | 36.5 (-11 %) | 36.5 (-21 %) | 40.3 (-8 %) | 38.9 (0 %) |

These are values of the formula at the measured strain rate, NOT simulations (hypothesis until run). Script: relief/scripts/law_check_2026-12-27.py.

Open question, decides whether it works: which strain rate a cell should use.
- The law assumes a constant rate. In a spall test a liquid element is loaded by a step (the reflected front) and then held, so div(u) is large and mesh dependent in the front and small behind it.
- With a small rate the law falls below the De Andrade threshold (24.7 MPa at 1e2 1/s, 27.8 at 1e3, 32.2 at 1e4, 38.9 at 1e5, 50.9 at 1e6): decide whether p_cav(T) is the floor.
- Options to derive before running: local div(u) with that floor; a rate given per case (a user input, like the EOS choice; not a tuning to the result); the held-step version of the law.
- If none is defensible, publish p_cav(T) with its known limit and say so.

Cautions for the text:
- n0 was adopted when the spall strengths were already known (confirmed by the user on 2026-12-27). Say so.
- Herbert et al. write that their evidence disfavors nucleation on impurities and that the uncertainty of n0 is large. Use n0 only as the density that brings the steepness of the rate (57) close to the measured one (43.3 +- 1 at 20 C, p. 17); the prefactor of De Andrade gives 112.
- Bogach test 3 is tap water. Test 4 is a lower bound (> 38 MPa). Test 8 (1050 MPa pulse) gives 22.5 MPa: no model here explains it.
- Sosikov 2008 (0.7 C) contradicts a weak rate dependence (slope 0.86 against 0.1).

## Plan for the document
Target: ~/Desktop/cavitation_review/cavitation.tex + .pdf (a new folder doc/ for the parts), START_HERE.md, HISTORY.md; everything else into archive/.
1. Base = onset/parts/p0 to p8 (47 pages, already a threshold document; edit the parts, never onset/cavitation_onset.tex). Cut: the plan section p6, the TNP appendix, the lambda history, file lists, and the labels that only serve a working note.
2. Order: introduction; physics of onset (p2); treatments in compressible solvers (p3); the threshold model (p4 plus the rate-dependent form if it is adopted); implementation in NGA2 (p4, checked against the present code, because p4 still names the cavitation branch and lambda keys); validation (p5); limits; conclusions.
3. Validation cases the user accepts: 0D threshold against temperature data, planar spall. Kedrinskii is a possible trend test. Field 1989 and Sembian 2016 are closed as validation; cavitation tubes and shock tubes have no reliable reference.
4. Give the paragraph plan to the user before writing prose (skill introduction-writing). Register: formal, no hooks.
5. Move old/, onset/, paper/, relief/, work/ into archive/ only after the document compiles without them. paper/ and work/ hold 18 GB each, mostly runs: ask before deleting anything.

## Literature: look here BEFORE sending any agent
1. paper/LITERATURE.md (118 KB, page-checked, read by section): Herbert 2.2, De Andrade 2.4, growth and relief 2.8, spall relations 2.9, spall data 3.2, gap 4.
2. work/data/literature_text/pass5_notes/{spall,nuclei,models,focus,column,pass6}.md; paper/lit/notes_{physics,modelling}.md.
3. ~/Desktop/lit_extracts/ (Herbert2006, DeAndrade2021 and Stan2016 were added on 2026-12-27 and partly repeat 1 and 2).
4. New papers, PDFs in work/data/literature_text/lit_2026-12-27/. They correct the November claim that growth-limited relief exists only in 0D and 1D models:
   - Mayer & Mayer 2014: nucleation and Rayleigh-Plesset growth in a two-phase solver for metal melts, 1D and 2D (read in full). Their fuller paper, J. Appl. Phys. 118, 035903 (2015), was not available: the user should add it to Zotero.
   - Log et al. 2024 (IJMF 171, 104666): transported bubble number density for flashing CO2, constants fitted (model section read).
   - Log 2025 (JFM 1018 R2): attainable metastability limited by growth of pre-existing bubbles, volume balance, one fitted number. Close to the closed law above: cite it (sections 1 and 2 read).
   - Basko 2021 (arXiv:2102.01548): instantaneous decomposition at the spinodal (abstract and introduction read).
   - Raevskiy 2019 (JAP 126, 225902): 1D spall of lead with a prescribed void density (skimmed).
5. Consensus was not available to the lit-scout agents. Web search works.

## Map of the folders
| Folder | What it is | Use |
|---|---|---|
| onset/ (362 MB) | December threshold document (parts/, figs/, scripts/build.sh, HANDOFF.md), spall runs | base of the new document |
| paper/ (18 GB) | November paper draft with two models (KCT, TNP), LITERATURE.md, runs | literature, 0D and Kedrinskii results |
| relief/ (163 MB) | void transfer: note, code, runs, section/ | spall runs, strength laws, limits |
| old/ (2.4 MB) | first review (cavitation_review, pcav_model) | history only |
| work/ (18 GB) | drafts v1 to v8, paper texts, field and column data and runs | paper texts and notes |

## 1 um runs of 2026-12-27
Finished: relief/runs/dx1/, table in its README.md. The in_t* runs are the threshold model. Open: a 0.5 um check, and the failed relaxations counted in the logs (nrelax_fail).

## Rules
No commits. No repo edits without a go. Never edit an `input` for a test. No constant tuned by running the target simulation. No background runs without asking. Python: `source ~/venv/combustion/bin/activate`.
