# HANDOFF 2026-11-27 (late night) — FINAL MODEL. START HERE (earlier blocks are history)

**User decision (2026-11-27 late):** the nuclei/growth/inertia prototype was too much; use the original p_cav(T) threshold model, calibrate if needed, and make Sembian and Field work. Done.
**Read:** `pcav_model.pdf` (2 pages). Data/scripts: `work/data/validation/final_pcavT/`.

- Model = repo code, no change: `Cavitation model : CNT` (De Andrade 2021, Psi(T) fitted to 0-90 C data), `Relaxation type : pTg`, `Cavitation Vtau : 2.4e-18`, one constant per liquid `Cavitation lambda`.
- lambda: Sembian water 0.22 (-2.90 MPa at 300.6 K), valid >=228 cells/D; Field 12 % gelatine 2.175 (-90 MPa at 300 K), valid 128-512 cells/D; clean water 0.87-0.97.
- T check: lambda fitted at 20 C reproduces Vlaisavljevich 2016 at 10/90 C within 3-4 %, Herbert 2006 within 6-12 %.
- Sembian Ma 2.4 pTg: first vapour x=6.6-7.4 mm (228, 36.5 us), 6.75-7.4 mm (456, NEW run, 35.5 us); experiment 6.8 mm. Ma 1.75: none (228 run; 456 focal min -1.30 MPa).
- Field 256 cells/D pTg (NEW run): no interior vapour at frame i (8.72 us), vapour only at focus at frame j (9.72 us, y=6.1-6.7 mm).
- Not reproduced: Sembian sensor-3 attenuation (needs pre-existing free gas, not onset).
- Repo inputs NOT edited (sembian_column_stag input still p relaxation; field_impact_stag input still Wu function + p). Set the keys above to use the model.
- Gotcha: amrio restart Header name is truncated when restart/<case_name>/<time>/Header > 64 chars (wrote "Hea"); use short run labels (or lengthen the buffer like amrviz).
- The scratch prototype (prototype_nga2g/h: NAGM, gas nuclei, growth relief, inertia) is shelved.

## Open loose ends (user to pick; 2026-11-28)
1. Update `cavitation_review.tex` to the final model (bottom line + a final-model section; mark prototype sections superseded). Not done yet.
2. Switch repo inputs to the model (sembian_column_stag/input, field_impact_stag/input: pTg, CNT, Vtau 2.4e-18, lambda 0.22 / 2.175). Not done; needs the user's OK.
3. Uncommitted repo changes from 27 Nov (NAGM nag_hist, ke_dual, material%add_species, relax nag_coef/nag_rate): final model does not use NAGM; decide keep/revert (ke_dual may be worth keeping for spall).
4. Not covered: Sembian sensor-3 attenuation (needs pre-existing gas); spall would need its own lambda (~1.25, one test).

---

# HANDOFF 2026-11-27 (night) — SUPERSEDED by the late-night block above (prototype, shelved)

**Goal (user):** complete the cavitation-onset model. User was AFK and said: "you need to make the decisions on the model ... don't port to repo yet, work in scratch pad. complete the modeling". Done; **wait for the user's review before any repo move.**
**Read first:** `cavitation_review.pdf` Sec. 11 (11.1 "Decisions of this version", 11.6 growth/collapse, 11.9 count rule) and Sec. 12 B4, B7–B10.

## Decisions taken (user away; tex Sec. 11.1)
1. **Bubble inertia.** One wall velocity U per cell (new liquid species `bubVel`), R32*dU/dt + 1.5U² + 4νU/R32 = s/ρ_l, R32=(M3+G3)/(M2+G2) (derived from the radial KE of the population). Exact closed-form sub-steps (tanh/coth/tan), cell "bubble reactor" with s=s0−K_l(α−α0). Reason: RP check showed the quasi-steady v(s) under-predicts void ×2–5 (coasting) → B8 thresholds off ×1.6–2.
2. **Inertial collapse** (U<0) ending at zero void (radii/U → 0, counts kept); radii rescaled whenever void is removed, zeroed at hand-over. Instantaneous collapse kept as option.
3. **Relief = growth** (gate optional).
4. **Gas-nuclei count rule:** measured spectrum if available; else acoustic free-gas counts of the water class; lab/distilled water: central 1e7 m⁻³, band 1e6–1e8. Besov light scattering (1e3–1e4 cm⁻³) and k0 gas contents excluded (reasons in tex). **Disclosed: rule written after B8 runs → consistency check, not blind.**

## Results (all scratch prototype)
- **B9 (new):** inertial law vs full RP (gas, vapour, ST, viscosity) in the 1D column: 1–3 % in threshold; quasi-steady 1.6–2× high. NGA2 = 1D inertial model within 1–3 % (B7).
- **B8 (final model):** at 1e7 all 3 measured thresholds inside the φ=1e-4…1e-3 band (φ=1e-4 at 0.48–0.67 of measured); 1e8 too low; figure `fig_kedrinskii_inertia.pdf`.
- **B4 (one method = json method, reproduced: prototype gate within 0.5 MPa of repo):** final P_s 41.5/38.4/27.3/45.2/42.6 vs 42/41/46/44/39 (test 5 still low). Inertia does not change P_s. **Spall-pulse amplitude A/ΔW: final 1.1–1.4 with ~50 m/s ringing (coherent cloud mode); quasi-steady 0.6; measured ≈1, no visible ringing.** Grid-converged (2 vs 1 µm). Main open physics point: damping of the coherent mode (polydispersity/radiation).
- **Energy:** total-energy change identical with/without cavitation (≈0.2 % of pulse energy, halves with Δx: scheme/boundary property, not the model). New monitor columns `Total energy`, `Energy change` in spall_stag.
- **B10 (2D):** sembian_column_stag L2 with final model (wired in scratch), 1e7/1e9, to 40 µs: runs, mass/energy budgets equal no-gas run to 5–6 digits, +4 % CPU.

## Code
- Durable copy: `work/data/prototype_nga2h/` (amrmpcompstag_class.f90, relax_igmix_sg_class.f90, bubbly_liquid_class.f90, thermo Make.package, spall_stag + sembian_column_stag src) and `nga2h_vs_nga2g.diff` (this session's changes vs the previous prototype).
- New solver fields: `nag_inertia`, `nag_collapse_in`, `nag_mu`; keys `Bubble inertia : .true.`, `Bubble collapse : inertial` (+ `Cavitation relief : growth`). field_impact_stag NOT wired with the bubbly wrapper yet.
- Scratch tree (may be wiped): `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/ce70c6a5-8853-4cdf-bc5c-7b436610050b/scratchpad/nga2h` (rebuild: copy repo, overlay prototype_nga2h over prototype_nga2g, `make -j10 NGA_HOME=<copy>`).
- Repo working tree untouched.

## Data
- `work/data/validation/kedrinskii/inertia_2026-11-27/`: scans (`scanZ.txt` final, `scanI.txt` inertia+instant collapse, `scanG_new.txt` quasi-steady rerun, `pk1d_rp_scan.txt`, `pk1d_in_scan.txt`, `rp_check.txt`), scripts (`pk1d_rp.py`, `rp_check.py`, `spall_ps.py` [json P_s method + pulse shape], `fig_ked_inertia.py`), `spall/` (gate_, qs_, in_, ic_, v_ [final], v1_/qs1_ [1 µm], ingas_), `ked_runs/` (Z_ final, F grid, C_ collapse tests; inputs+monitors).
- `work/data/validation/sembian_gas_L2/Z_N1e7`, `Z_N1e9`.
- Tex: `work/cavitation_review_v8_2026-11-27d.tex` (current), `v7b_before_inertia` (before this session).

## Open (for the user)
1. Accept the decisions above (esp. the count rule and inertia) or redirect.
2. Coherent-cloud overshoot in spall (A/ΔW 1.1–1.4): add a physically grounded damping (polydisperse velocity spread or acoustic radiation, Keller–Miksis) or accept as limitation.
3. Test 5 low (27 vs 46 MPa), unchanged by every relief variant.
4. Repo move only on the user's go; field_impact_stag wiring; HPC runs remain the user's.

---

# HANDOFF 2026-11-27 (evening) — SUPERSEDED (prototype, shelved)

**Goal (user):** complete the cavitation-onset model: theory + implementation + verification + validation, final tex.
**Read first:** `cavitation_review.pdf` **Sec. 11 "How the model works"** (pp. 18–22) and **Sec. 12 B6–B8** (pp. 26–28). The user is reading Sec. 11 to learn the model and **will advise how to proceed. Wait for that advice; do not start new work on your own.**

## User rules (binding; also in the older blocks)
- No calibration by running the target simulation. Per-problem choices only like an EOS: a priori, from material data.
- Flow-solver changes go into the repo only after good results AND preserved properties are shown. **2026-11-27 user: "don't move to repo. you have not shown me that the model works."** Everything new is a scratch prototype.
- **Long runs: none without asking.** The user stopped the 2D Sembian runs: Sembian needs HPC resolution, so it is not feasible on this machine. Short 1D runs (~1 min) were accepted.
- No `&`/background launches. Parallel short jobs with `xargs -P` in the foreground, in batches under 600 s (otherwise they auto-background).
- Be fast, write short: results and decisions, not essays.
- Finite-rate relief: the user said "yes, start growth-limited relief in scratch" (done, below). The reordered max-ent stages (T, C instantaneous at fixed V + finite M) were not used: the relief is implemented outside the relaxation framework.

## Model state (scratch prototype; tex Sec. 11)
- **Liquid carries** (passive species): M0–M3 (intrinsic NAG bubbles), s_max (peak tension), optional G0–G3 (activated gas nuclei), optional w (dispersed void per kg).
- **Intrinsic nuclei:** NAGM as before (Herbert type-I sites, lambda=1, homogeneous branch).
- **Gas nuclei (new):**
  - spectrum N=a R0^-b on [Rlo,Rhi], given as total count N_g;
  - Blake activation, implicit Pardo-Vigil eqs. 38/40/41/42;
  - history via s_max: no deactivation, no double activation;
  - each cohort starts at its R_c (16-pt Gauss in ln R0); grows at the same v(s).
- **Relief:** key `Cavitation relief : gate | growth`.
  - **growth (new):** the moment growth becomes a dispersed void w in pure-liquid cells. The new EOS wrapper `bubbly_liquid` gives p = p_l(rho_l, e) with rho_l = rho/(1−rho w), so the void relieves the tension as the bubbles grow.
    - Limiter: frozen exponential da=(s/K)(1−exp(−K da0/s)), with the moments rescaled to match.
    - Hand-over to pTg at void 0.1; instantaneous collapse under compression.
    - Mixed cells: the void is converted to VF first.
    - Cells with void skip the relaxation.
  - **Why a species, not VF:** a void stored in VF advects geometrically at grid speed and crashes (verified).
  - **gate:** (4π/3)(m M3+(m_g+3) G3) ≥ s_max/K. s_max replaced the current s, which fired spuriously on the pulse tail; spall unchanged by that switch.
- **Code:** durable copy in `work/data/prototype_nga2g/` (src + 3 cases + `prototype_vs_worktree.diff`).
  - Changed: `src/thermo/relax_igmix_sg_class.f90` (`gas_act`, cav_gas_* fields); `src/thermo/bubbly_liquid_class.f90` (new, registered in thermo `Make.package`); `src/amrmpsolvers/amrmpcompstag_class.f90` (`nag_history`, `grow`, `void_to_vf`, flags `nag_gas`, `nag_growth`, `nag_alpha_h`).
  - spall_stag: gas keys, `Cavitation relief`, `Pulse shape : sine-exp` (+ `Pulse amplitude/duration/decay time`), monitor column `Dispersed void length`.
  - field_impact_stag and sembian_column_stag: NAGM + gas + `Kinetic-energy dual faces` keys only, **NOT the growth relief / bubbly wrapper yet**. Both build; nothing validated there.
  - Scratch build tree (may be wiped): `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/ca1acdf8-122d-415f-953d-350128605ea5/scratchpad/nga2g`. Rebuild: copy the repo tree, overlay `prototype_nga2g`, `make -j10 NGA_HOME=<copy>`.
- **Repo working tree:** unchanged since the morning (NAGM + gate + ke_dual, uncommitted).

## Results (tex B4, B6–B8)
- **B6, 0D gas verification** (`work/data/gas_branch`):
  - counts/moments/m_g vs quadrature ≤3e-9;
  - per-nucleus cohort integration ≤5e-5;
  - gate at the true ramp peak within 0–1.2 % (6 cases).
  - Note: `build.sh` links the scratch src; point it at `prototype_nga2g` if scratch is gone.
- **B7, 1D relief verification:** NGA2 vs an independent linear acoustic bubbly model (`work/data/validation/kedrinskii/pk1d.py`) within 2–7 % (p, void, φ). Grid 20 vs 10 µm: 0.3–1.1 %.
- **B8, Kedrinskii 2005 Table 6.2** (distilled water, 3–6 µs pulses at a free surface; threshold vs duration).
  - Observable: φ = (dL_void/dt)/c = 1e-4 … 1e-3 (Kedrinskii's range at threshold).
  - Nuclei: R0 = 1.3–1.7 µm (measured); N_g = 1e7/1e8/1e9 m⁻³ spans the documented counts. **The count is not known for this water.**
  - Thresholds P_m [MPa] at T = 2.9 / 4 / 6 µs (measured 6.5 / 3.4 / 1.8):
    - growth, 1e7 (φ=1e-4): 7.5 / 4.4 / 2.4 (+16…31 %);
    - growth, 1e8 band: [2.1–8.6] / [1.3–5.7] / [0.9–4.1] (all points inside);
    - growth, 1e9: thresholds 3–7× low, duration factor only 1.5;
    - gate, 1e8: trend also shown; gate, 1e7: no cavitation up to 13 MPa for T ≤ 4 µs.
  - Conclusion: the form is validated (sparse population → duration dependence; growth relief needed at 1e7), not the magnitude. The data imply N_g ≈ 10–100 cm⁻³ (Hammitt-like), not Besov's 1e3–1e4.
  - Figure `fig_kedrinskii_nga2.pdf` (copied next to the tex).
- **B4, spall with growth relief** (`work/data/validation/kedrinskii/spall_growth`):
  - P_s rises by 0 / 1.4 / 3.3 / 0 / 2.2 MPa (tests 2/3/5/6/7), giving 39.7 / 38.3 / 33.8 / 42.7 / 42.7 vs 42 / 41 / 46 / 44 / 39 measured; test 5 still low.
  - The json P_s method of the morning session was not reproduced; the deltas are measured with `spall_analyze.py`.
  - Gas nuclei 1e8 m⁻³ leave test 2 identical (consistent with tap = distilled water).
- **Sembian L2 (2D):** 2 short runs only (`work/data/validation/sembian_gas_L2`), a property check only (gas branch relieves the focus, cost +20 %). Not physics.

## Open decisions (for the user)
1. How to choose the gas-nuclei count per problem (published counts like an EOS, or an independent measurement). It controls the result.
2. Next steps: growth relief into field/sembian (scratch, no long runs), more 1D validation, repo move (only after the user is convinced), final tex.

## Known gaps / caveats
- Collapse is instantaneous; the moments keep memory after collapse; bubbles are empty; no acceleration time.
- Total energy is not monitored in spall_stag (conservative by construction only).
- Gate vs growth: the 1D toy cut-off is not equivalent to the NGA2 gate at sparse N (use NGA2 results only).
- The left-panel figure caption explains the missing gate points; fine as is.

## Where things are (new today)
- `work/data/validation/kedrinskii/`: runs (`s_*` gate short domain, `L_*` gate long domain, `G_*` growth, `G10_*` grid, `r10_*`), `ked_scan*.txt`, `ked_analyze*.py`, `pk1d*.py/txt`, `ked0d*.py`, figures, diffs.
- `work/data/gas_branch/`: 0D drivers (`gas_check.f90`, `cohort.py`, `build.sh`).
- `work/data/prototype_nga2g/`: prototype sources + diff.
- Tex versions: `work/cavitation_review_v6_2026-11-27b.tex` (before today's edits), `v7_2026-11-27c` (current).

---

# HANDOFF 2026-11-27 (morning; superseded by the evening block above)

**Goal (user):** complete the cavitation-onset model: theory + implementation + verification + validation, final tex.
Read first: `cavitation_review.pdf`, Sec. "Activation and relief: theory" (sec:theory) and "Benchmarks of the implemented model" (sec:bench). Working list: `work/TODO.md`.

## User rules learned this session (binding)
- **No calibration by running the simulation.** A model whose constants are tuned by repeated runs of the actual problem is unacceptable. Per-problem choices are allowed only like EOS selection (water quality from data, chosen a priori).
- **Flow-solver changes in the repo:** allowed only after showing good results AND that the solver's properties are not hurt (conservation, unchanged results where the change should not act, cost). Prototype in a scratch copy first; show exact diffs when asked.
- **Be fast, write short.** The user has little time to read; give results and decisions, not essays. Do the job without repeated check-ins.
- **Deferred by the user:** reordering the max-ent relaxation stages (T, C instantaneous at fixed volumes + finite M). Needs its own dedicated session.
- Usual rules: no background runs without asking (the 600 s foreground limit auto-backgrounds long commands: split runs); never edit `input` for tests (input_test copies); scratch runs; `source ~/venv/combustion/bin/activate; python -I`; absolute -J for standalone builds; label verified/derived/hypothesis.

## Model state: NAGM (Nucleation And Growth Moments), in the repo, uncommitted
- **Physics:** the liquid carries nuclei moments M0..M3 (4 passive liquid species). Each relaxation call, in every liquid cell (alpha_l>0.99), they are updated exactly for constant J and v over dt.
  - Nucleation rate J: Herbert 2006 type-I sites, J=(n0-M0) kT/h exp(-B1/s^2); B1 is set from the De Andrade CNT threshold (lambda=1, Vtau=2.4e-18); plus a homogeneous branch (lambda_h=2.56, -121 MPa).
  - Growth: inertial, v=sqrt(2s/3rho).
  - Gate: cavitation is allowed once (4pi/3)M3 >= s/(mK), the peak condition of the 0D model. After that, the existing pTg relaxation relieves the cell instantaneously.
- **Code (NGA2 working tree):**
  - `src/amrmpsolvers/amrmpcompstag_class.f90`: `ke_dual` (dual-face KE attribution incl. 2D/3D edge terms: `dual_corr`, `dual`; Ex/Ey/Ez corrections) and `nag_hist` (`nag_history` in apply_relax_splitremix; p_cav set per cell and restored).
  - `src/thermo/relax_igmix_sg_class.f90`: `nag_coef`, `nag_rate` (coefficients tabulated 263-413 K); fields `cav_n0`, `cav_lamh`, `cav_timeref`, `nag_tab`.
  - `src/libraries/material_class.f90`: `add_species` (passive species of a pure-substance EOS).
  - `examples/spall_stag` (untracked): keys `Cavitation model : NAGM`, `Cavitation site density`, `Kinetic-energy dual faces`; `input` synced (NAGM, dual faces, calibrated test 2, 2 um).
  - The other cases (field_impact_stag, sembian_column_stag, amrcomp_impact_stag) do NOT have NAGM or ke_dual keys yet.
- **Verified:**
  - 0D drivers D1-D5 (`work/data/step3`, `build.sh`).
  - 2D identity of the dual-face decomposition (field_impact_stag, round-off); 2D fields on/off within 0.16 % max; energy and mass 2e-12 in 1D; repo = prototype in 1D up to activation.
- **Validated:** Bogach & Utkin 2000 spall, 1D, a priori (P_s [MPa]):

  | Test | 2 | 3 | 6 | 7 | 5 |
  |---|---|---|---|---|---|
  | NAGM | 39.7 | 36.9 | 42.7 | 40.5 | 30.5 |
  | Measured | 42 | 41 | 44 | 39 | 46 |

  Test 5 is the one failure: it is low and sensitive (its pull-back sits at the edge of onset). The old threshold model was 16-29 % low.
- **Not validated:** Stan 2016 ns tension (0D estimate only: 111-171 vs 137-152 MPa).

## What is missing to "complete the model" (in this order)
1. **Gas-nuclei branch (most important).** Blake activation of a nuclei spectrum n(R) ~ R^-beta, carried with the liquid like the NAGM moments (count activated up to the min pressure along the path, cf. Pardo-Vigil 2026 eqs. 33-55). The water's gas content / spectrum is chosen per problem like the EOS (not tuned by runs). Needed because Sembian's water is likely gassy (sensor-3 overprediction x1.9, Damianos 2026 ~1e-3 gas). The count functional with m=beta-1=3-5 converges only marginally (tex sec:th_count).
2. **Verify/validate the branch in 1D first.** Candidate: Sobral 2024 accelerated column (effective c=430 m/s, onset height 200-260 mm, 0.4-1 ms) or Kiyama 2016 (probabilities). Decide with the user's no-tuning rule.
3. **Wire NAGM (+ gas branch) and ke_dual keys into field_impact_stag and sembian_column_stag;** 2D tests (behaviour under refinement, cost, AMR coarse/fine interfaces of ke_dual).
4. **Expectations to state honestly:**
   - Sembian with the clean-water branch predicts no cavitation (focal tension about -10 MPa converged estimate vs -30 MPa needed).
   - Field used 12 % gelatine (not water): qualitative only unless gel data exist.
   - Sembian needs about 1e4 cells/D for a converged focus; the user runs the HPC mesh study (tex sec:hpc); Field at 1024 cells/D is the user's HPC run.
5. **Later (dedicated session):** finite-rate relief (growth-limited M stage) with T, C instantaneous at fixed volumes (tex sec:th_frame), replacing the instantaneous relief after the gate.
6. **Final tex:** model section, properties, validity, V&V; commit when the user says.

## Where things are
- **Tex:** `cavitation_review.tex` (versions in `work/cavitation_review_v*.tex`). Figures: `fig_spall_W.pdf`, `fig_spall_xt.pdf`, `fig_nag0d.pdf`, made by `work/scripts/validation/figs_bench.py`.
- **Spall:**
  - Benchmark runs (repo build): `work/data/validation/spall/bench_repo`.
  - Earlier runs: `grid_study_lambda1`, `nagm_prototype` (prototype diffs), `ke_fix_prototype`, `nag_local_rate` (the failed local-rate threshold).
  - Calibration scripts: `spall_calib.py`, `spall_queue.py` in `bench`/`grid_study_lambda1/scripts`.
- **2D KE check:** `work/data/validation/ke_dual_2d`.
- **Scratch (may be wiped):** `/private/tmp/claude-501/-Users-shayanhbi-Repositories-NGA2/8e70dac9-e3bb-49ca-836c-8c6ea217035d/scratchpad/`, with:
  - `spallrepo/` (repo build of spall_stag);
  - `fieldr/` (repo build of field case + 'Kinetic-energy dual faces' key);
  - `nga2v/` (repo copy with the 2D identity check);
  - `step3/` (drivers).
- **Build a case against the repo in scratch:** copy GNUmakefile + src, then `make -j10 NGA_HOME=$HOME/Repositories/NGA2`.

---

# Cavitation-onset model: handoff (updated 2026-11-26)

**Read first:** `cavitation_review.tex` / `.pdf` in this folder (≈15 pages). It is the full report: review, model, implementation, Sembian calibration, origin of the mesh dependence, physics, plan, V&V ladder, HPC mesh-study specification.

This file holds the working state, the decisions and where everything lives. `work/literature_notes.md` holds the condensed findings from about 40 papers.

## Decisions made with the user
1. **CNT activation implemented** (De Andrade 2021 eqs. 11/17, λ water-quality knob, Vτ), as a runtime option. Keys: `Cavitation model : constant | CNT | function`, `Cavitation lambda`, `Cavitation Vtau`. Verified.
2. **λ is fitted at production resolution** (option 1, 2026-11-26), because the Sembian focal tension does not converge. Brackets (pT relaxation): (0.072, 0.209) at 114 cells/D, (0.098, 0.267) at 228, (0.128, 0.347) at 456.
3. **The mesh dependence comes from the flow solver** and can be addressed by a proper mesh study. The user will run it on HPC; the specification is in tex §11 (outputs, grids, metrics, code to add).
4. **The M–T–C time-scale analysis is deferred** (tex §8). Chemical relaxation only acts on an instantaneous MT end state, and Sembian's thermal relaxation is probably slower than instantaneous.
5. **Three-part grounded model approved as the direction** (tex §9), not implemented: activation statistics, growth-limited relief, resolution criterion R_w. Each part must have its assumptions, properties, validity and V&V stated.
6. **Field and Sembian are not the only targets.** Use more quantitative, simpler experiments (V&V ladder, tex §10).

## Key results (labels as in the tex)
- **Sembian, focal minimum on 114/228/456 cells/D (verified, not converging):**

  | Mach | p relaxation [MPa] | pT relaxation [MPa] |
  |---|---|---|
  | 1.75 | −0.965 / −1.228 / −1.847 | −0.547 / −0.863 / −1.295 |
  | 2.4 | −4.121 / −6.445 / −8.805 | −2.686 / −3.884 / −5.739 |

- **pTg, λ = 0.22, 228 cells/D:** cavitates at Ma 2.4, on the axis at x = 5.1–7.4 mm (experiment 6.8 mm); does not cavitate at Ma 1.75.
- **Sensors at Ma 2.4, 456 cells/D:**
  - sensor 2: 21.9 bar vs 19.6 measured;
  - sensor 3: 15 bar vs 7.89 measured. All pure-liquid models overpredict it; Damianos 2026 needs about 1e−3 gas fraction. Hypothesis: Sembian's water was gassy.
- **pT vs p:** pT and pTg agree within 1% until nucleation. Thermal relaxation lowers the focal tension by 30–43%; the sensor-averaged transmitted peak changes by less than ±10%.
- **V1, 1D centred expansion vs exact NASG fan** (`dodecane_shocktube_stag`, input changes only):
  - 166 MPa: converges (width ratio 1.22 → 1.01).
  - 5 MPa: numerical smearing δ² ≈ 0.2·c·Δx·t (∝ Δx^0.58); at 2.9 µm the front is still 1.24× the exact width (δ = 105 µm, 36 cells). The artificial viscosity is irrelevant.
  - Physical width w = β·Δp·L/(ρc²), with β(NASG) = 4.10. This gives about 50 µm for Sembian and about 1 mm for Field.
  - R_w ≈ 4.6 at 456 cells/D; R_w = 1 needs about 10⁴ cells/D.
- **V2, linear pulse focusing in the column vs exact Fourier–Bessel solution** (`sembian_column_stag`, new pulse keys):
  - Exact gain 1.790 / 2.263 / 3.001 / 3.851 for w₀ = 2 / 1 / 0.5 / 0.25 mm, i.e. ∝ w^−0.36.
  - Solver fraction of the exact gain at 108 / 217 / 433 cells/D: 0.835 / 0.947 / 0.980 for w₀ = 1 mm; 0.509 / 0.753 / 0.915 for w₀ = 0.5 mm. Location and time match the exact values.
- **Estimate (hypothesis):** the converged ideal-2D focal tension is about 1.7× the 456 value, i.e. about −10 MPa at Ma 2.4 and −2.2 MPa at Ma 1.75 (pT).
- **Field 1989 used 12 wt% gelatine, not water.** Field 2012 also labels near-surface roughening as cavitation.
- **Integral functionals:** moments ∫(−p)^m of the time-minimum field converge for m = 1–2 (Ma 2.4, p) and diverge for m ≥ 4.

## Code state (NGA2 repo, uncommitted)
- `src/thermo/relax_igmix_sg_class.f90`: `CAV_CONSTANT` / `CAV_CNT` / `CAV_FUNCTION`; `get_p_cav` with a CNT branch and fields `cav_model`, `cav_lambda`, `cav_Vtau`, `cav_pref`, `cav_Tref`, `cav_rhoref`.
- `src/amrbase/amrviz_class.f90`: filename buffer changed to `str_long`.
- `examples/field_impact_stag` (src + input) and `examples/amrcomp_impact_stag` (src + input): CNT wiring. Their inputs keep the previous behaviour.
- `examples/sembian_column_stag/` (untracked):
  - SI case with a blast table, a column diagnostics monitor and the CNT option;
  - **new** optional liquid pulse (`Liquid pulse amplitude/width/location/window radii`, default off; `input` has `Liquid pulse amplitude : 0`);
  - `blast1d.py`;
  - `blast_Ma2.40.dat` and `blast_Ma1.75.dat` (the run directories need these copied next to their input).
- Executables are not kept. Build in a scratch copy with `make -j8 NGA_HOME=~/Repositories/NGA2`. The dodecane shock tube needs no code change for V1.

## Data and scripts (all under `work/`)
- **`data/runs/`**: Sembian runs (inputs `input_test`, monitors, amrviz plotfiles, logs), about 14 GB.
  - Names: `M{1.75,2.40}_L{2,3,4}` (p), `_pT` (pT; `M1.75_L2_pT48` replaces the truncated `M1.75_L2_pT`), `M2.40_L4_pTnow` (pT L4), `M*_L3_pTg` (pTg, λ = 0.22), `gaptest` (1 mm gap start-up test), `check`.
  - Rerunning needs the blast table and an executable.
- **`data/verification/`**: V1 (`v1/<amp>_nx<N>`) and V2 (`v2/w<w0>_L<L>`) inputs, monitors and plotfiles; exact-solution outputs `fb_w*.txt`; `ambient.dat`.
- **`data/eos_checks/`**: Fortran drivers `beta.f90` (fundamental derivative) and `isen.f90` (NASG isentrope for the exact V1 fan), plus their output. Build line (absolute `-J`):
  ```
  gfortran -O2 -J$PWD/mod $N/libraries/precision_dp.f90 $N/libraries/string.f90 \
    ~/Repositories/NGA2/examples/eos_relax/messager_stub.f90 $N/libraries/material_class.f90 \
    $N/thermo/{ideal_gas,stiffened_gas,nasg}_class.f90 X.f90
  ```
- **`data/cntcheck/`**: `cnt_check.f90` and `lam_scan.f90` (build against the relax classes the same way), `lam_scan.txt` (p_cav(λ) at 300.6 K for Vτ × 0.1, 1, 10), `out.txt`.
- **`data/blast1d/`, `data/sembian/`**: blast calibration scripts and the probe at 200 mm; the Sembian PDF, its text, and the digitized Fig. 5 (`fig5_num200.txt`).
- **`data/literature_text/`**: extracted PDF texts.
- **`scripts/sembian/`** (run with `source ~/venv/combustion/bin/activate; python -I <script> <dirs>`):
  - `figs_sembian.py` regenerates the tex figures from `data/runs`;
  - `focal.py` gives focal minima;
  - `integ.py` gives moments and areas of the time-minimum field;
  - `sensors.py` gives sensor-disc peaks;
  - `filt.py` (disk averages), `pA.py` (area quantiles), `area.py`.
- **`scripts/verification/`**:
  - `v1_analyze.py` (V1 widths vs exact; it reads `data/eos_checks/isen_*.txt`);
  - `fb_exact.py` (exact Fourier–Bessel focal history), `fb_exact_focal.py` (focal window only, cheaper for small w₀).
- **`scripts/` (older)**: `models.py`, `cnt.py`, `figs.py` (Field figures; its data paths point to a deleted scratch directory), `vapor.py`, `vapmap.py`, `focal.py`.
- **`monitors/`**: Field mesh-study monitors L2–L4 and the T25 run, with their inputs.

## Pending / next steps
1. **V2 at 866 cells/D** (`data/verification/v2/w*_L5_pending`, about 3–4 h each on 5 ranks) was not run.
   - Rename the directories to drop `_pending`, link a freshly built `sembian_column_stag` executable, and run.
   - Fill the red `\tbd` entries of tex Table "V2" (and any V1 entries still red).
2. **HPC diagnostics code** (tex §11): in-situ p_min / t_min / max ∇·u fields; probes, sensor-disc averages and axis line output; moment and area monitor columns; tagging restricted to the downstream liquid; restart with a deeper Max level. Implement only after the user says go.
3. **Read the new Zotero papers** ("Cavitation Onset" collection, not yet read; list in `work/literature_notes.md`, last section). Bogach & Utkin, Sosikov, Kuksin and Sobral come first: they define the 1D validation cases. Then design those cases.
4. **Theory of the three-part model** (tex §9): start with activation statistics.
   - Derive the convergence condition of the nuclei-count functional.
   - Derive the growth-limited relief rate in the max-ent finite-rate framework.
   - Verify each in standalone drivers first.
5. **Later:**
   - the deferred M–T–C scale analysis;
   - a less dissipative treatment of weak expansion fronts in the scheme (δ_num is a scheme property);
   - the Field 1024 cells/D run (user, HPC).

## Conventions
- Run from scratch copies; never overwrite repo inputs or outputs.
- Background runs only with approval.
- Say what will change before editing code.
- Do not update resume docs unless asked.
- Python: `source ~/venv/combustion/bin/activate` and `python -I`.
- The machine has 12 cores.
