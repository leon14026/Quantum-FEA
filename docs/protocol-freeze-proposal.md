# Configuration v1.0-rc2: approved design, implementation review and freeze proposal

**Status: APPROVED DESIGN — PENDING IMPLEMENTATION REVIEW AND FORMAL FREEZE.** The owner and the independent reviewer approved the 12 protocol decisions after PR #3. `configs/experiment-v1.0-rc2.json` records them. `configs/experiment-v1.0-rc1.json` is kept unchanged for traceability. Nothing is frozen, no evaluation outcome has been opened, and neither the calibration campaign nor the benchmark has been run.

Everything here comes from pilot geometries, synthetic jobs or the configuration itself. The engineering model and scope are unchanged. ANSYS validation is the owner's task and is not touched or marked complete.

Evidence:

- `docs/computational-budget.md` (rc2 budget at the top, PR #3 timing pilot below it)
- `docs/execution-guide.md` (how to run on the 4-core Cursor environment)
- `docs/phase0-log.md` (entry of 2026-12-18)
- `results/phase0/encoded_minima_pilot.json` (660 pilot models, now including λ = 316,000 and 1,000,000)
- `results/phase0/conditioning_rc2.json` (dynamic range and quantization reach of 1,320 pilot models)
- `results/timing/timing_rc2.json`, `results/timing/budget_rc2.json`

## Approved decisions

| # | Decision | Config | Implementation | Tests |
| --- | --- | --- | --- | --- |
| 1 | g = 0.001; slack precision rule for Q2 and Q4, max-bit safeguard, per-instance check; numerical limits documented | `formulations.slack_precision`, `numerical_limits` | `qfea.calibration.slack_bits` (flags capped bits) | `test_calibration`, `test_qubo_rule` |
| 2 | Primary success: valid one-hot, every frozen engineering constraint, mass gap ≤ 1% of the certified optimum. Feasibility mandatory everywhere. Secondary: exact optimum (1e-9 relative), 0.5%, 2%. Per size and difficulty | `metrics` | `qfea.selection.score_selection` | `test_selection` |
| 3 | Random sampling at 100 and 100,000 designs from one sequence (two checkpoints); exploratory | `solvers.random_sampling` | `qfea.controls.random_sampling` | `test_controls` |
| 4 | Local search A (100 restarts) and B (runtime-matched to SA and to SQA), steepest single-member moves, lightest feasible candidate ever evaluated | `solvers.local_search` | `qfea.controls.local_search`, `qfea.runtime_match` | `test_controls`, `test_runtime_match`, `test_pipeline` |
| 5 | Strategies A (lowest energy), B (lowest feasible energy), C (lightest feasible, primary); deterministic tie-breaks; no repair | `selection` | `qfea.selection.select_reads` | `test_selection` |
| 6 | One global configuration per formulation × annealer: highest mean success over the 12 pilots, equal instance weight, deterministic ties; diagnostics never override | `calibration` | `qfea.calibration.select` (exact fractions) | `test_calibration` |
| 7 | λ grid of 11 values to 1,000,000; κ {1.5, 4.0}; Q3c centres {0.5, 0.75}; 21,120 calibration runs | `calibration` | `qfea.calibration.configurations` | `test_calibration`, `test_experiment` |
| 8 | 100 reads, 1,000 sweeps, 30 seeds, Trotter 8, 1 thread; sensitivity at 4,000 sweeps with 10 seeds on the 12-instance subset | `solvers`, `experiments.schedule_check` | `qfea.solvers`, `qfea.experiment` | `test_solvers`, `test_experiment` |
| 9 | Quantization 4/6/8 bits; additive 0.1–5%; relative 1/2/5%; 15 seeds deterministic, 3 draws × 5 seeds stochastic; 15,840 runs; "simulated coefficient perturbations" | `experiments.quantization_noise` | `qfea.perturb` | `test_perturb` |
| 10 | Perturbed 9-bar models: 120 s, extended to at most 300 s cumulative by an objective rule; incumbent, bound, gap, status, runtime, domain, classification kept | `certification` | `qfea.certify` | `test_certify`, `test_pipeline` |
| 11 | Geometry-level statistics; 6 contrasts; 10,000 stratified bootstrap resamples; exact sign-flip; Holm α = 0.05; effects in pp with a 5 pp practical reference reported separately | `statistics` | `qfea.stats.family_report` | `test_stats` |
| 12 | Cursor, 4 cores: ≤ 4 single-thread workers, windows ≤ 2 h, checkpoints, resume, durable storage, guards, audit | `execution` | `qfea.runner`, `qfea.durable`, `scripts/run_experiment.py` | `test_runner`, `test_experiment` |

Optional extension: `docs/adaptive-penalty-research.md` (documentation only; not scheduled, never on evaluation cases, never influencing calibration).

## Implementation choices made here, for review

The decisions left these details open. Each is fixed in the config and code, and each can be changed before the freeze.

1. **Local search (D4).**
   - **Objective.** Lexicographic (band violation, mass), using exact stiffness. Steepest strict improvement over every single-member size change, scanned in bar order then catalogue order.
   - **Restarts.** Restart r starts from a uniform admissible design drawn from `SeedSequence([seed, r])`. A restart stops at a local optimum or after 50·Σn_i steps.
   - **Candidates.** Every evaluated neighbour is a candidate, confirmed with `validate_design`.
   - **Variant B.** A step runs only if its whole neighbourhood fits the remaining evaluation budget. The restart in progress when the budget runs out is recorded as incomplete.
2. **Runtime matching (D4).** Wall-clock matching is turned into an evaluation budget before evaluation:
   - E = round(median annealer time per run ÷ median local-search time per evaluation), per size and annealer;
   - measured in the runtime-matching campaign on the pilots, on the production hardware;
   - frozen in the calibration record. Success never enters it.
3. **Perturbed-model extension rule (D10).** Extend if the model is not optimal at 120 s and incumbent − bound ≤ 0.01 in the model's energy units (the mass term spans [0, 1]). The rule is offset-invariant, ignores the formulation and uses only solver progress.
   - **Cumulative cap.** The extension resumes the same solve. Gurobi 14 resets TimeLimit and WorkLimit on every `optimize` call (measured), so stage 2 gets only 300 s minus what stage 1 used; actual totals and overruns are recorded.
   - **Certification gate.** A model is certified only if the solver reports optimality, the incumbent is integral, and the recomputed energy, solver objective and solver bound agree within 1e-9·max(1, |E|). This is separate from O1.
   - **Determinism.** A WorkLimit variant exists for determinism and is not used unless approved.
4. **Showcase formulation.** The formulation with the highest mean of its SA and SQA calibrated success, ties in the order Q1, Q2, Q3c, Q4. It is fixed in the calibration record (`qfea.calibration.best_formulation`).
5. **Embedding model.** Each job embeds the larger of the SA- and SQA-calibrated models, an upper bound on what either annealer needs. The Q1 and Q3c graphs do not depend on the weights. Both model sizes are recorded.
6. **Seeds.** Each seed is 31 bits: the SeedSequence output with its top bit cleared. dwave-samplers' SA rejects seeds ≥ 2³¹ despite its error message (found by the pilot integration test; see Findings).
   - **Shared seeds.** Calibration configurations share seeds within a cell. The sensitivity experiments share stream 50000. The main experiment is independent of both.
7. **Calibration record.** Two stages, built by `scripts/build_calibration_record.py`:
   - **Stage 1** fixes the settings for the runtime-matching campaign.
   - **Final** adds the matching budgets.
   - **Refused inputs.** The builder refuses incomplete or smoke campaigns, other configurations, unresolved pilot optima and mixed hosts.
8. **Unlisted noise details.**
   - Additive noise also perturbs zero linear biases.
   - Absent couplings stay absent.
   - The offset is never perturbed.
   - Nothing is clipped.
   - Coefficients are visited in the model's own order.

## Findings during implementation

- **Energy resolution at the new weights (D7, D1).** 119 of the 120 new pilot models certify (12 pilots × 5 models × 2 weights), and 117 also complete their tie enumeration.
  - **Exception.** 44-bar medium Q2 at λ = 1,000,000 fails the 1e-9 agreement check between the solver objective and the direct energy (they differ by 1.04e-9). It is recorded as unresolved.
  - **Open tie enumeration.** For two more models at 1,000,000 (27-bar easy Q3c at f = 0.75, 44-bar easy Q1), the second solve, which excludes the minimizer to prove there is no tie, fails the same check. Their minimum is certified but their ground class is unresolved.
  - **Cause.** Three valid evaluations of the same state differ by up to 1.0e-8. The bound ε·Σ|coefficients| is 21× the tie tolerance at 316,000 and 68× at 1,000,000.
  - **Unaffected.** Engineering success uses mass and exact feasibility, so it does not change.
  - **Affected.** Energy tie-breaks, ground/excited labels and tie enumeration at these weights are unreliable below about 1e-8. See decision O1.
- **Quantization reach (D9).** Pilot dynamic ranges are 2¹⁹–2³².
  - **Quantization.** It rounds to zero a median of 59% of nonzero coefficients at 8 bits, 79% at 6 bits and 93% at 4 bits. At 44 bars the 8-bit median is 82–86%.
  - **Additive noise.** At 0.1% of c_max it already exceeds most mass coefficients.
  - **Interpretation.** These settings mainly measure the loss of small coefficients; relative noise preserves structure. This is reported as a limitation, and no setting changed.
- **The 9-bar perturbed models certify quickly.** Q2 and Q4 under 8-bit quantization and 1% additive noise certified in 4–15 s. The 120 s limit is ample at 9 bars.
- **Fixed after the independent review of 4bb7dda.**
  - **Energy scoring.** Scoring did not check run energies against the certified minimum: an energy below E* − tolerance was labelled "ground" with a negative gap. It is now a recorded contradiction: energy diagnostics become unresolved and engineering scores are kept.
  - **Cumulative cap.** The 300 s cap was not cumulative, because Gurobi 14 resets limits per call; stage 2 now gets only the remaining budget.
  - **Window margin.** The runner's shutdown margin fell outside the window, so a 2 h session could run 2 h + margin. The margin is now reserved inside the window and the window counts from the command's start, sync included.
- **Bugs found by the new tests and fixed before any production run.**
  - **SA seeds.** About half the derived seeds were refused by SA.
  - **Q3b encoded-minimum jobs** asked for a calibrated Q3b setting that never exists.
  - **Embedding jobs** had no annealer to resolve their calibrated model.
  - **Certification records** kept tuple-keyed samples that cannot be written as JSON.
  - **Mirror-image designs** were separated by float rounding in selection tie-breaks; every comparison now has a tolerance.
  - **A runner sharing a campaign** reported "all jobs done" while another runner still held jobs.
  - **SQA records** carried a 22 kB per-read replica dump (dropped; records are now 12.8 kB).
  - **Durable restore** trusted archive member paths.
- **Counts verified from the enumeration.**
  - **Required counts:** 21,120 calibration runs, 15,840 perturbed runs and 324 certification jobs.
  - **Total:** 71,622 jobs, including encoded minima per annealer, references, matching and embedding.

## Outstanding decisions before the freeze

| | Decision | Recommendation |
| --- | --- | --- |
| O1 | Energy tolerance at large λ (finding above) | Model-aware tolerance, tol = max(1e-9, 64·ε·Σ\|coefficients\|), recorded per model, for MIQP agreement, tie enumeration, selection tie-breaks and ground/excited labels. Until decided: unchanged, with failures recorded as unresolved |
| O2 | Showcase formulation rule (choice 4) | Accept |
| O3 | Embedding model rule (choice 5) | Accept |
| O4 | Certification models per job. The SA and SQA settings may differ, so up to 648 solves rather than 324 | Certify both distinct models (implemented; identical models are solved once). The conservative budget assumes 648 |
| O5 | Extension criterion (choice 3) and time limit vs WorkLimit | Accept the gap rule with time limits. Wall time stays machine-dependent but is recorded per stage |
| O6 | Durable storage remote. The repository is public, so a results branch on origin publishes raw evaluation outcomes as they arrive | A private remote for raw results; publish after analysis |
| O7 | Cursor environment details: is storage persistent, can it push to the chosen remote, licence count for Gurobi? | Confirm before step 2 of the freeze procedure |
| O8 | Local-search details (choice 1) and runtime-matching rule (choice 2) | Accept |

ANSYS validation remains an open owner task. It does not block the freeze of the computational protocol, but it bounds the engineering conclusions.

## Methodological risks

**Encoding and metrics**

- **Q1 and Q3 succeed mostly through excited reads.** Their certified minima are within 1% of the optimum in 1 of 396 pilot cells. The contrasts Q4 − Q1 and Q3c − Q1 therefore measure encoding geometry together with sampler spread. The selection strategies and ground classes make this visible but do not remove it.
- **Strategy C rewards spread.** It selects with an exact verifier, so a formulation that spreads reads near the band edge benefits. Strategies A and B are kept as secondary measures.
- **Equal reads and sweeps are not equal work.** SQA with Trotter 8 costs about 5–8× SA per run. All primary contrasts are within one annealer, and SA versus SQA is exploratory. Nothing here supports a claim of quantum advantage.
- **Simulated perturbations are not hardware.** They are simulated coefficient perturbations on a classical computer. At these dynamic ranges, quantization and additive noise mostly erase small coefficients (finding above).

**Calibration**

- **Transfer.** Calibration transfers from 4 pilot geometries to 20 evaluation geometries.
- **One global setting.** One configuration per formulation × annealer compromises across sizes whose weights needed span three orders of magnitude. Per-size optima are diagnostics only.
- **The grids bound performance.** The λ, κ and centre grids are fixed before calibration. Their limits are limits of the conclusions.
- **Precision at the top of the grid.** Above 316,000 the energy precision limits apply (O1).

**Controls**

- **Random sampling at 9 bars** is near-certain to succeed, while at 27 and 44 bars it essentially never does. On the 44-bar pilot, local search A reached a 12.6% gap. These are honest baselines, not tuned ones.
- **Runtime matching depends on hardware.** It is fixed once, on one machine, before evaluation. Each matched run records its own wall time, so the realized ratio is reported.

**Statistics**

- **Few clusters.** Inference rests on 20 geometries. Per-size intervals have only 126 distinct resamples and are descriptive.
- **The sign-flip test is the decision rule.** It is pre-registered and can disagree with the bootstrap near the threshold.
- **Practical significance is reported separately** against ±5 pp.

**Runtime and execution**

- **Machine drift.** The same configuration ran at 0.67–1.5× in different sessions.
- **Run order.** Runs are scheduled in job-list order. Every job is self-contained and seeded, so order affects only timing measurements.
- **Certification and the window.** A certification job starts only if its 630 s maximum fits before the window's hard stop, so certification windows can end with up to 630 s idle per worker.

**Dependencies**

- **Encoded minima and perturbed certification need Gurobi** (the restricted pip licence; every pilot model fits). CBC reproduces the engineering references only.

## Freeze procedure (proposed)

1. **Independent implementation review** of this branch. Reviewer replies are recorded on the PR.
2. **Owner decisions** O1–O8. The config and code are edited to match, with tests.
3. **Freeze.**
   - Set `version` to "1.0" and `status` to "FROZEN v1.0 (date)".
   - Record the file's SHA-256 in EXPERIMENT_PROTOCOL.md and tag the commit.
   - From then on, deviations go in a dated deviation log and are never edited into the frozen file.
4. **Calibration** on Cursor under the frozen config (`docs/execution-guide.md`, steps 2–5).
   - Build the stage-1 record, then run the runtime-matching campaign on the same hardware.
   - Build the final record and record its SHA-256.
   - A calibration run under any other config is refused by the record builder.
5. **Evaluation authorization.**
   - The owner commits `authorizations/evaluation.json` naming the config SHA-256 and the calibration-record SHA-256.
   - Until then, the runner refuses every evaluation job before spending any compute.
6. **Evaluation** in the order of `docs/execution-guide.md`, with durable sync after every session and the completeness audit before analysis.
