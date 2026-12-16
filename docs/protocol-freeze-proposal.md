# Proposed experimental configuration v1.0-rc1: review notes

**Status: proposed, not frozen.** `configs/experiment-v1.0-rc1.json` collects every setting the confirmatory experiment needs. Before it is frozen it needs an independent review and the owner's approval of the decisions listed below.

Nothing in it came from evaluation geometries. Pilot geometries supplied the timing, threshold and ground-state evidence, and no threshold was chosen by how any solver or encoding performed. The engineering model and research scope are unchanged, and ANSYS validation is the owner's and is not touched here.

Evidence behind this note:

- `docs/computational-budget.md` (runtime and hardware)
- `docs/threshold-sensitivity.md` (g, success thresholds, exact ground states)
- `docs/phase0-log.md` (timing-pilot entry)

## What the configuration fixes

| Area | Proposed setting | Config key |
| --- | --- | --- |
| Instances | 20 evaluation geometries × 3 levels = 60 core instances; 18 showcase cases; sensitivity subset = the first evaluation geometry of each size × 3 levels | `instances` |
| Formulations | Q1, Q2 (half the Q4 weight), Q3c, Q4; λ_one = κ·U_ref; slack bits by the precision rule at g = 0.001 | `formulations` |
| Samplers | SA (dwave-samplers 1.9.0) and SQA (OpenJij 0.13.0, Trotter 8), both 100 reads × 1,000 sweeps and single-threaded | `solvers` |
| Controls | Random sampling and local search (definitions proposed, not implemented) | `solvers` |
| Seeds | SeedSequence per (stream, case, level, method, replicate); stream bases fixed | `seeds` |
| Calibration | 12 pilot instances; 9 target weights × 2 values of κ (or 2 Q3c centres); 10 seeds; one global setting per formulation and sampler | `calibration` |
| Metrics | Run result = lightest verified-feasible read. Primary: success at 1% of the certified optimum. Secondaries listed in the config | `metrics` |
| Statistics | Geometry as unit (20 clusters, 5 per size, targets nested); paired contrasts within sampler; exact two-sided cluster sign-flip test; Holm over 6 primary contrasts; stratified geometry bootstrap for intervals | `statistics` |
| Treatment | Infeasible and invalid reads count as failures; unresolved references are reported, not imputed | `treatment` |
| Runtime | Per-stage wall time, single-threaded, descriptive only | `runtime_measurement` |

## Changes the pilot supports (included in rc1)

1. **Encoded minima by convex MIQP.**
   - **Old route fails.** The unrestricted BQP route (`gurobi_minimum`) certified only 9-bar Q1 and Q3 within 120 s.
   - **New route works.** The MIQP over valid designs and integer slacks certifies every pilot model in under 0.25 s, and it agrees with enumeration on the 9-bar pilot. When λ_one exceeds the valid minimum, the valid minimum is the unrestricted one, which the λ_one rule guarantees.
   - **Ties.** One optimizer certifies the minimum energy, not the class of every minimizer. Each model's tied designs are therefore enumerated with no-good cuts (`qfea.verify.encoded_minimizers`), and designs up to 1e-7 above the minimum are reported as near ties. On the 540 pilot models every minimum is unique, the next design is at least 2.0e-6 above, and enumeration costs a second solve (at most 0.41 s per model).
   - **Full binary model.** The MIQP covers valid one-hot designs only, so ground-state claims also need proof that no invalid state is lower or tied.
     - **Penalty bound.** λ_one − E* > 1e-7 is that proof.
     - **Fallback.** Failing that, a separate Gurobi certificate over the invalid states can provide it. Otherwise the ground-state diagnostics are unresolved, and feasible-read success is unaffected.
     - **Pilot check.** All 540 pilot models pass the bound: minimum margin 0.525, minimum λ_one/E* of 1.5, which is κ.
   - **Proposal.** Certify every distinct unperturbed model in the experiment, with its ties and a full-model proof.
   - **Exception.** Quantized and noisy models lose the structure the MIQP needs. They stay with time-limited BQP at 9 bars and are reported as unresolved when not certified.
2. **CBC fix and agreement rule.** CBC's default objective cutoff increment made it return the second-lightest design of the 44-bar easy pilot as "optimal". The Phase 0 checks had recorded the 2.1e-5 discrepancy, but the log said the two backends agreed. It is now fixed with a regression test. The proposal requires Gurobi and CBC to agree to 1e-12 relative on every engineering reference; any disagreement marks the instance unresolved until it is explained.
3. **Pinned SQA threads and Trotter number.**
   - **Threads.** OpenJij 0.13 defaults to all cores, which would make SQA timings machine-dependent and unfair to single-threaded SA. The wrapper now pins 1 thread and Trotter 8.
   - **Same samples.** With the same seed, 1 and 2 threads give identical samples.
4. **New secondary measures.** These are exact and cheap, and they separate encoding limits from sampler behaviour:
   - **Ground class per model and threshold:** all minimizers succeed, no minimizer succeeds, mixed, or unresolved (incomplete tie enumeration, or a near tie that would change the class).
   - **Lowest observed energy gap per run** (lowest observed energy minus E*), and the ground-state hit rate: how often that gap is within 1e-9. A run's lowest-energy read can itself be excited, so it is never taken as the ground state on its own.
   - **Success source:** for each success, "ground-state read" if the run result's energy is within 1e-9 of E*, otherwise "excited read", whether or not it was the lowest energy the run saw (`qfea.attribution.classify_run`).
   - **Success-set size** per instance at each threshold.
5. **A per-instance precision check** (see `docs/threshold-sensitivity.md`): 0.1·g·m_ref ≤ 0.0005·m_opt. Failing instances are flagged, not dropped.
6. **Run order.** Runs are interleaved across methods in a seeded random order within each instance. Between-session machine drift (up to 1.5× measured) must not line up with method.
7. **Inference across geometries** (`qfea.stats`). The 60 targets share 20 geometries, so the geometry is the unit:
   - **Interval.** Within each size, resample the five geometry IDs with replacement, carrying all of a geometry's targets, both methods and every replicate together.
   - **Unresolved targets** get weight 0 and are listed; every resolved target gets weight 1.
   - **Test.** Each primary p-value comes from an exact two-sided cluster sign-flip test over all 2^20 sign patterns of the geometry sums, before Holm.
   - **Synthetic checks** (`tests/test_stats.py`) confirm that resamples keep whole geometries, five per size, every target and replicate, and every method pair. On a synthetic data set with a shared geometry effect, resampling targets instead of geometries gave an interval 1.7× narrower that excluded zero, (0.039, 0.211). The geometry interval, (−0.014, 0.273), included zero, and the sign-flip p was 0.14.
8. **Perturbation plan** (`qfea.perturb`).
   - **Quantization is deterministic** (round to the nearest of 2^(b−1)−1 levels per sign after common scaling), so each of its three settings is one model sampled with 15 distinct seeds.
   - **Additive and relative noise are stochastic,** with 3 independent draws × 5 seeds per setting.
   - **Exact solves are cached by a SHA-256 model key.** The 9-bar exact solves fall from 324 to 252 (12 × (3 + 6 × 3)). Sampled runs are unchanged at 12,960.

## Decisions needing owner approval

1. **g = 0.001.** Recommended: keep it. See the threshold report.
2. **Success thresholds 1% primary; 0.5% and 2% secondary.** Recommended: keep them, plus exact-optimum success. Success rates are reported per size only, never pooled across sizes.
3. **Random-sampling control budget.**
   - **The problem.** 100,000 designs per run is near-certain to succeed at 9 bars (above 99.8% at 1%), and essentially never succeeds at 27 and 44 bars.
   - **Option (a):** keep it and pre-register 9 bars as a sanity tier, outside the primary contrasts. This matters only if a control enters a primary contrast, which it does not in rc1.
   - **Option (b):** match it to the annealers' reads, at 100 designs.
   - **Option (c), recommended:** report both budgets, labelled exploratory. The cost is negligible.
4. **Local-search budget and neighbourhood.** Not implemented. Its definition needs approval before implementation.
5. **Calibration selection criterion.**
   - **The issue.** The mean success rate over the 12 pilot instances pools sizes whose 1% success sets differ by four orders of magnitude, so the 44-bar pilots, where success is easiest to hit, can dominate the choice.
   - **Alternatives:** the mean of per-size success ranks, or the mean of per-size success rates. Each is still decided on pilots only.
6. **Weight grid upper bound.**
   - **Pilot evidence.** The pilot weights needed span 27–58,820. The grid's 100,000 only just covers the hardest pilot.
   - **Risk.** On evaluation instances the weight needed may exceed the grid. Q4 and Q2 ground states would then be infeasible at every grid point.
   - **Recommendation.** Keep the grid, which a change would retune, and report each evaluation instance's weight needed against the calibrated λ. That is an instance property from the exact reference, computed after the freeze.
7. **Q3c centre grid {0.5, 0.75}.** On the pilots, the certified ground state is within 1% of the optimum in 0 of 108 cells at f = 0.5 and 1 of 108 at f = 0.75, so Q3c's attainable performance is set largely by this grid. Decide whether the grid should reach nearer the flexible band edge (for example 0.9) before calibration. Either way it is decided by sampler success on pilots, as now.
8. **Noise scale in the perturbation experiments.**
   - **The problem.** Additive noise relative to the largest coefficient (about λ) swamps the mass terms (about 1/n) at every proposed level when λ is large.
   - **Choices:** relative to the largest coefficient (hardware-like), or per-coefficient relative noise only. Either way, label it.
9. **Sensitivity subset, replicate counts, Holm family, sign-flip test and geometry-bootstrap settings,** as listed in `open_decisions`.
10. **Time limit for the 252 exact solves of perturbed 9-bar models.** Q2 and Q4 did not certify in 120 s even unperturbed. A 30 s limit would save about 4 CPU-hours.
11. **Execution platform.** See `docs/computational-budget.md`. The plan fits a modest multi-core machine, and no cloud or HPC allocation is needed.

## Remaining weaknesses, biases and degrees of freedom

**Encoding and metric interactions**

- **Q1 and Q3 mostly succeed through excited reads.**
  - **Ground states.** Their certified minimizers, all unique, are within 1% of the optimum in 1 of 324 pilot cells (Q3 at f = 0.75, 9-bar medium, λ = 10). Q1 and Q3 at the midpoint never are.
  - **Consequence.** In the other cells, a sampler that finds ground states more reliably can score lower. The primary contrasts Q4 − Q1 and Q3c − Q1 therefore measure encoding geometry together with the spread a sampler leaves above the ground state. They are not a comparison of how well each model is solved.
  - **Mitigation.** Secondary measures 4 above make this visible per model and per run, but they do not remove it.
- **The run-result rule rewards spread.** "Lightest verified-feasible read" selects with an exact verifier. Any formulation that spreads reads near the band edge benefits. The pure-QUBO view (lowest-energy read) is kept as a secondary measure.
- **A finite-bit model's minimum can be infeasible even above the continuous weight needed.** It happened once in 60 pilot cells. Attribution therefore needs the certified minimum of the exact model that was sampled, not the continuous threshold.
- **Q2 at half weight matches Q4 exactly.** It had the same minimum in all 108 pilot cells. Differences between them are about slack structure (two slacks, up to one extra bit) and sampler dynamics, not ground states.

**Calibration**

- **One pilot geometry per size.** Calibration transfers from 4 geometries to 20. A setting that suits a pilot's quirks may not generalize, and this cannot be checked without evaluation data. Report per-size calibration optima as diagnostics.
- **Global setting across sizes.** Weights needed spanning three orders of magnitude mean one λ is a compromise. The selection criterion (decision 5) decides which sizes it favours.
- **Grids bound performance.** The λ grid, the κ grid and the Q3c centre grid are researcher degrees of freedom. Fixing them before calibration, as here, is the control. Their limits should be stated as limits of the conclusions.
- **Default SA temperature range.** dwave-samplers derives β from the model's coefficients. Different formulations and weights therefore get different effective schedules, so part of any formulation effect is a schedule effect. The β range used is recorded per run but not equalized.

**Metrics and statistics**

- **Thresholds are scale-dependent.**
  - 1% admits 1–5 designs at 9 bars and 18,000 or more at 44 bars.
  - Per-size reporting and success-set sizes help.
  - Pooled contrasts are averages over a deliberately mixed instance set and should be read that way.
- **9 bars is near-enumerable.** Success there mostly tests correctness. Expect ceiling effects in both samplers and controls.
- **Few clusters.** Inference rests on 20 geometries, 5 per size. A geometry bootstrap within one size has only 126 distinct resamples, so per-size intervals are descriptive. Percentile intervals from 20 clusters can undercover, which is why each p-value comes from the exact sign-flip test rather than the bootstrap. The two can disagree near the threshold, and the test is the pre-registered decision rule.
- **Many secondary measures.** They are all labelled exploratory. Only the 6 primary contrasts carry the Holm-corrected inference.
- **Difficulty levels are defined by feasible fraction,** an engineering property. They need not track sampler difficulty, and the levels should not be read as solver difficulty.

**Runtime**

- **Machine drift.** The same configuration took up to 1.5× longer in a different session on this shared cloud machine. Runtime stays descriptive, and only runs measured in the same session, with interleaved order, should be compared.
- **Runtime depends on the weights.** The interleaved check (in `docs/computational-budget.md`) separates this from drift: on the 44-bar pilot, run time ranged from 0.50 to 1.49 times the timing configuration across the weight settings. Runtime comparisons between formulations therefore partly reflect their coefficients. Per-run time is recorded.
- **Equal reads × sweeps is not equal compute.** SQA with Trotter 8 costs 6.4–8.3× SA per run. All primary contrasts are within a sampler. SA-versus-SQA comparisons are exploratory, and none of this supports any claim of quantum advantage.

**References**

- **Exact references are certified, not assumed.** The CBC bug shows why both backends and an agreement rule are needed. The rest of the reference chain (validate_design, cuts, weight needed) is unchanged from PR #2.
- **Perturbed models at 14–44 bars have no exact minimum.** Quantized and noisy models there will have no certified minimum, so attribution in those experiments is limited to 9 bars. Even there, Q2 and Q4 may stay unresolved at the time limit.
- **Encoded minima depend on Gurobi.** The MIQP certifier needs Gurobi (here the restricted pip licence, which caps model size; every pilot model fits). CBC reproduces the engineering references but cannot solve the MIQP. An open-source route (for example SCIP) would make the encoded minima reproducible without a commercial solver; it is not implemented.

## What stays exploratory

Everything run so far: the timing pilot, the threshold study, the encoded-minimum characterization and all calibration-related evidence. All of it is on pilot geometries and is exploratory. Confirmatory results begin only after this configuration is approved, hashed and frozen, and every confirmatory result file records the config hash.

Deviations after the freeze go in a dated deviation log, each with its reason. They are never edited into the frozen file.

## Freeze procedure (proposed)

1. Independent review of this note and the config; replies recorded.
2. The owner decides each item under "Decisions needing approval".
3. The config is edited to match, its version set to 1.0, its status to "FROZEN", and its SHA-256 hash recorded in EXPERIMENT_PROTOCOL.md. Tag the commit.
4. Calibration runs on pilots. The calibrated settings go into a separate, hashed calibration record, and only then does the main experiment start.
