# Experimental protocol

**Approved design, not yet frozen.** The [engineering model](PLAN.md#engineering-model) and [scope](SCOPE.md) are fixed. The owner and the independent reviewer approved the 12 protocol decisions after PR #3. `configs/experiment-v1.0-rc2.json` records them with status "APPROVED DESIGN — PENDING IMPLEMENTATION REVIEW AND FORMAL FREEZE", and `configs/experiment-v1.0-rc1.json` is kept for traceability. The implementation, the open implementation choices and the freeze procedure are in [the freeze proposal](docs/protocol-freeze-proposal.md). How to run it is in [the execution guide](docs/execution-guide.md).

## Triangle regression test

A hand-checkable first test. Nodes (−1, 0), (1, 0), (0, 1). Pin at the left node,
vertical roller at the right node, unit downward load at the apex. E = ρ = 1, bar
areas from {1, 2, 4}, K* = 1, t = 0.10, displacement bounds [1/1.1, 1/0.9], no stress or buckling filters. Bar order:
base, left, right.

| Design | Deflection | Mass | Note |
| --- | --- | --- | --- |
| (2, 2, 2) | 0.95711 | 9.65685 | Lightest in band |
| (1, 2, 4), (1, 4, 2) | 1.03033 | 10.48528 | In band |
| (4, 1, 4), (4, 4, 1) | 1.00888 | 15.07107 | Closest stiffness |

Enumerate 27 designs. Exactly five should pass. Check δ = 0.5/A_base + (1/A_left + 1/A_right)/√2. Assert the lightest feasible and closest designs separately. The penalized optimum depends on weights and discretization.

## Four formulations

Use z = δ/δ*, l = L/δ*, u = U/δ* and positive reference mass m_ref. Minimize

```
m/m_ref + λ_one Σ_i (Σ_k x_ik − 1)² + λ_target R
Q1   R = (z − 1)²
Q2   R = (z − l − s_L)² + (u − z − s_U)²
Q3   R = (z − c)²
Q4   R = (z − l − s)²
```

For Q3, −a(u−z) + b(u−z)² gives c = u − a/(2b) for b > 0 after absorbing scale and dropping a constant. Use Q3a with c = 1 to check equality with Q1 at matched weights. Q3b uses the arithmetic midpoint (l + u)/2 to equalize the two edge penalties. At t = 0.10 this is 1.0101, while Q1 penalizes the flexible edge about 1.49 times as much as the stiff edge. Q3c uses a pilot-calibrated centre for the main comparison. Run the controls on a predefined subset with other parameters fixed. Neither Q1 nor Q3 guarantees band feasibility.

Each slack uses B bits with value (u−l) times the unsigned integer divided by (2^B−1). Match resolution across Q2 and Q4. On valid designs with independently optimized slack, mirrored grids imply Q2 has twice Q4’s minimum residual. Include a matched comparison with half the Q2 target weight. Auxiliary states and connectivity can still change search behaviour.

### Slack precision

Define g > 0 as the smallest meaningful mass difference divided by m_ref before calibration. With grid spacing Δ = (u−l)/(2^B−1), the maximum feasible residual after minimizing slack is Δ²/4 for Q4 and Δ²/2 for Q2. For the main comparison choose the smallest B at which both bounds, each multiplied by its own target weight, are at most 0.1g. Record the observed weighted residual range on enumerated feasible designs and flag exceptions if the bit budget prevents meeting the bound. Retain coarse grids for sensitivity tests. This criterion limits mass ranking bias among feasible designs only. g is a resolution setting in units of m_ref; it is separate from the near-optimal success threshold, which is a relative mass gap (m − m_opt)/m_opt.

The criterion does not make the encoded minimum feasible. A design just outside the band pays only λ·d², so with finite bits it can beat the optimum while the continuous-slack weight needed says it should not. This happened once in 60 pilot cells at or above the weight needed ([threshold report](docs/threshold-sensitivity.md#exact-ground-states-across-the-calibration-grid)). Attribution therefore always uses the certified minimum of the model actually sampled.

Approved (Decision 1): g = 0.001 from the [threshold report](docs/threshold-sensitivity.md). Each instance is also checked, and flagged (never dropped) if 0.1·g·m_ref exceeds 0.0005·m_opt, a tenth of the smallest success threshold. If the rule needs more than 16 bits, the bits are capped and the model flagged; no pilot model at any grid weight needs more than 14.

**Numerical limits at the top of the grid.**
- **Resolution.** At λ ≥ 316,000, the energy of one state evaluated three valid ways differs by up to 1.0e-8, and ε·Σ|coefficients| is 21–68 times the 1e-9 tie tolerance.
- **Certification.** One of 120 new pilot models (44-bar medium Q2 at λ = 1,000,000) therefore fails the 1e-9 agreement check and is recorded as unresolved. For two more at 1,000,000, the tie-enumeration solve fails the same check, so their ground class is unresolved.
- **Scope.** Success scoring is unaffected. Energy tie-breaks and ground/excited labels at these weights are unreliable below about 1e-8.
- **Open.** A model-aware tolerance is proposed as owner decision O1 in the freeze proposal.

## Exact verification

Check the triangle and seven-bar pilot before larger validation cases. Compare direct and expanded energies including offsets. On the triangle, include unrestricted searches for invalid and tied minima at tractable bit depths.

- Prefer direct binary quadratic optimization when available. For CBC replace each distinct product x_i x_j by y with 0 ≤ y ≤ x_i, y ≤ x_j and y ≥ x_i + x_j − 1. Use x_i² = x_i.
- Alternatively, for the original nonnegative objective including constants, obtain an upper bound U_best from a valid assignment including its slack. If λ_one > U_best, every invalid assignment costs strictly more. Enumerate at most 4⁷ = 16,384 valid size assignments and minimize each slack analytically, preserving ties.
- If the bound fails, use an unrestricted exact solve or report the valid-only result separately. Never claim an unrestricted optimum without a certificate. Recheck the bound after any coefficient changes or use an unrestricted solve.
- **Valid-only minima at every size.** Enumeration stops at small cases and the unrestricted Gurobi BQP does not certify beyond 9 bars, so the valid-only minimum is solved as a convex MIQP instead: binary sizes with one-hot constraints and one integer per slack (`qfea.verify.encoded_minimum_miqp`). It certified every pilot model in under 0.3 s and matches enumeration on the 9-bar pilot. With λ_one = κ·U_ref and κ > 1, the bound above holds by construction (U_ref is the heaviest valid design's encoded objective), so this is also the unrestricted minimum. Quantized or noisy models lose the structure the MIQP needs and keep the unrestricted route.
- **Ground-state claims need a full-model proof.** A valid-domain certificate alone never supports a ground-state claim.
  - **Penalty bound.** `encoded_minimizers` records whether λ_one − E* > 1e-7 proves the result for the full binary model.
  - **Separate certificate.** If the bound fails, a Gurobi lower bound over the invalid states can certify instead (`qfea.verify.invalid_state_bound`).
  - **Otherwise unresolved.** Without either, ground-state diagnostics (ground class, ground-state hit, success source) are unresolved. Ordinary feasible-read success is still scored.
  - **Pilot check.** All 659 certified pilot models (11 weights) pass the penalty bound, with minimum margin 0.525 and minimum λ_one/E* of 1.5. The 660th is the uncertified model above.
- **Engineering references** need both backends to certify and agree to 1e-12 relative mass. CBC runs with objective cutoff increment 0: with its default it returned the second-lightest design of the 44-bar easy pilot as optimal (fixed 2026-12-16, regression test in `tests/test_exact.py`).

## Geometry generation

Approved 2026-12-14; implemented in `qfea/geometry.py` and generated by `scripts/build_geometries.py`. Evidence for the tilt and supports is in `results/phase0/geometry_rationale.json`.

- **Block and loading.** The approved 10 × 10 mm specimen on a rigid base, pressed evenly on top: pin at the bottom-left node, vertical rollers at every other base node, and equal downward forces on every top node with resultant P. This is the loading that K* = E_bone A_ref / H describes. Deflection is the work-conjugate (P · u)/P, here the mean top-node deflection, and K = P/δ.
- **Grid.** nx × ny nodes: 2 × 3 (9 bars), 3 × 3 (14), 4 × 4 (27) and 5 × 5 (44), since m = nx(2ny − 1) − 1. Rows are evenly spaced. Bays are W/(nx − 1 + 0.3) wide and every other row is shifted by 0.3 of a bay, tilting the posts away from the load line.
- **Jitter.** Inner-row nodes move by up to ±10% of a bay in x and y, top-row nodes in x only and base nodes not at all. Nodes stay inside the block.
- **Bars.** Horizontal ties in every row, posts between rows and one diagonal per storey in a random bay with a random direction. Each storey on an already fixed row then has exactly enough bars, so layouts are determinate by construction; the rank check confirms each one.
- **Acceptance**, in this order, moving to the next seed on the first failure: determinate with full rank; no crossing or touching bars; no angle below 20° between bars at a node; every bar carries at least 2% of P; every bar has at least one admissible size after stress and Johnson/Euler buckling screening. Reaching the bone target is recorded, not required.
- **Seeds.** Evaluation geometries are the first five accepted seeds counting up from 0 for each size; pilot geometries are the first accepted seed from 10,000. Every tried seed and its result is logged in `cases/geometry_log.json`.
- **Limitations.** Struts in the larger lattices are stocky (shortest length/diameter about 2.5 at 44 bars), where pin-jointed truss behaviour is a rough idealization. Equal nodal forces model uniform pressure, not a rigid platen, which would impose equal deflection and break determinacy.

## Target selection

Approved 2026-12-15; implemented in `qfea/targets.py` and generated by `scripts/build_targets.py` into `cases/targets.json`.

- **Difficulty** is the feasible fraction: the share of random valid designs inside the ±10% band, with each bar's size drawn uniformly from its admissible sizes. Geometries with at most 1,000,000 valid designs are counted exactly. Larger ones use 1,000,000 samples from `default_rng([20000, geometry seed])`, a stream separate from the geometry and solver seeds.
- **Levels:** easy (10%), medium (1%) and hard (0.1%) for every geometry.
- **Side:** targets sit on the stiff side. As the target moves from stiff to flexible, each design enters the band at one target and leaves it at another, so the feasible fraction is constant between these events and can fall as well as rise. An exact sweep over the events (no grid) finds the first stretch where the fraction reaches the level. The target goes at the stretch's geometric middle, so no design of the population sits on a band edge, and the stretch is recorded with it. The all-thinnest design never qualifies, so the stiffness constraint always binds. A level the fraction never reaches is labelled unreachable and skipped.
- **Chance baseline:** where enumeration is possible, record the fraction of all valid designs that are feasible and within the near-optimal mass gap. This is the chance rate for the actual success criterion, which can be far below the feasible fraction. It needs the optimum, so it is computed for pilots now and for evaluation instances after the protocol freeze.
- **Sensitivity runs** (±5% and ±20%) keep each level's target stiffness and change only the band.
- **Bone reference target:** its share is recorded for every geometry. It is also run as a showcase on every evaluation geometry where at least one design meets it (see the run budget).
- **Weight needed** is recorded for every instance as a descriptor of its near misses. It is the smallest target weight at which, with valid one-hot assignments and continuous slack, no design lighter than the certified optimum scores m/m_ref + λ·dist(z, [l, u])² below the optimum. That is Q4 with continuous slack; Q2's continuous penalty is twice as large, so its equivalent is half. It says nothing about Q1 or Q3, which penalize distance to a centre, or about finite slack grids, which can reorder feasible designs. It is sensitive to the exact target (record it at ±0.1% too). Compute it for the pilots now. For evaluation instances, compute it together with their certified optima only after calibration is frozen, so neither can influence calibration.
- **Gurobi** (the free size-limited licence bundled with `pip install gurobipy`) is needed for the weight needed, for the feasibility check run when no sampled design meets a target, and for one of the two exact reference backends. CBC alone reproduces the engineering references once its objective cutoff increment is set to 0 (see Exact verification); the MIQP for encoded minima needs Gurobi.

## Pilot and calibration

- Start with the triangle and the seven-bar pilot (kept as regression tests). Check m_bars + r = 2j for r support reactions (3 for pin and roller, nx + 1 for full base support), full restrained rank, equilibrium and independent FEA agreement. Document units, numerical tolerances, material sources, catalogue and buckling assumptions.
- Sizes are 9, 14, 27 and 44 bars from the [geometry rules](#geometry-generation). Start with four diameters, five geometries per size, three target difficulty levels and 30 independent seeds. Estimate difficulty by the feasible fraction among valid assignments, using the [target rules](#target-selection). Label infeasible targets separately, including geometries whose reachable stiffness range misses the bone reference target.
- Calibrate on the pilot geometries in `cases/pilot/`, one per size, never on `cases/eval/`.
- Keep pilot and evaluation geometries and seeds disjoint. Set the generation and target-selection rules before opening evaluation results.
- Compare enumeration with MILP. Save solver status, bounds and gaps. Before certifying a reference, first check the raw decoded design without touching the model: one entry per bar, each an integer catalogue index (not a boolean or float), in range and admissible for its bar. A malformed design is recorded and never certified or cut. Then recompute mass, normalized deflection and stiffness and compare with the solver's objective. Only an otherwise valid design whose sole failure is the exact band test (one a backend accepted within its tolerance) is excluded with a no-good cut and the model re-solved; any other disagreement leaves the result uncertified. Check QUBO energies against direct formulas including offsets. Search unrestricted bitstrings on tractable cases, including invalid one-hot states and tied minima. Report unresolved cases explicitly.
- Give each formulation the same tuning budget. Choose normalization, penalties, centre, slack depths, schedules and stopping rules on pilots only. Match reads and sweeps within each solver and report wall time and computing environment separately across solvers.
- **Approved calibration (Decisions 6 and 7).**
  - **Grid.** λ_target from {10, 31.6, 100, 316, 1,000, 3,160, 10,000, 31,600, 100,000, 316,000, 1,000,000}. Q2 is calibrated at half the weight (the matched convention). κ is 1.5 or 4.0, and Q3c (at κ = 1.5) uses centre fractions 0.5 or 0.75 instead. That gives 22 configurations per formulation × annealer.
  - **Runs.** 10 seeds on each of the 12 pilot instances: 21,120 runs.
  - **Selection.** One global configuration per formulation × annealer: the highest mean primary success over the 12 pilots with equal instance weight. Means are compared as exact fractions, and ties go to the smaller λ, then the smaller κ or f. Per-size optima and mean ranks across sizes are diagnostics and never override it (`qfea.calibration`).
  - **Equal treatment.** Every formulation and annealer gets the same budget, and seeds are common across configurations.
- **Calibration record.** Built by `scripts/build_calibration_record.py` in two stages:
  - **Stage 1:** selected settings and the showcase formulation.
  - **Final:** adds the runtime-matching budgets measured on the production hardware.
  - **Freeze.** Its SHA-256 is frozen and named in the evaluation authorization.

## Run budget and fallbacks

Random sampling and single-bar local search run per instance and seed on the engineering objective. They use valid size choices and evaluate stiffness feasibility and mass directly, and their results are reused across formulations.

- **Approved controls (Decisions 3 and 4).** Random sampling records checkpoints at 100 and 100,000 designs of one random sequence. Local search runs in two variants: A with 100 restarts, and B matched to SA and to SQA.
- **Core count.** The two annealers each run on four formulations. With 60 instances and 30 seeds, the core count is 60 × 30 × (4 + 2 × 4) = 21,600 runs; rc1's 18,000 counted two controls. The bone showcase adds the best formulation from calibration (the highest mean of its SA and SQA calibrated success, fixed in the calibration record), run by both annealers on the 18 eligible evaluation geometries with 30 seeds: 18 × 30 × 2 = 1,080 runs. Seed reductions below apply to it too. Budget controls, calibration, exact checks and sensitivity sweeps separately.

Before timing, record the available compute window and hardware. The workload to time is the 19,080 planned runs (18,000 core plus the 1,080-run showcase) together with controls, calibration, exact checks and sweeps. Time simulated quantum annealing (SQA) on the separate representative 44-bar pilot (`cases/pilot/pilot_44b_s10000.json`) at planned reads and sweeps for each formulation. This is a runtime probe only. Project total wall time including overhead, controls and sweeps. Recalculate after each reduction and stop at the first configuration that fits.

1. Start with all sizes and 30 seeds.
2. Reduce to 15 seeds across methods.
3. Retain 15 seeds and cap the benchmark at 27 bars. Time the reduced workload.
4. Only if SQA still makes that workload impractical, time simulated bifurcation as its replacement across all retained sizes. If neither fits, revisit the budget with the owner before freezing.

Record timings, selected configuration and rationale before examining evaluation performance.

**rc2 budget (2026-12-18; [budget report](docs/computational-budget.md)).**

- **Every approved component:** 71,622 jobs, 20.8 / 42.5 / 158.7 CPU-hours (optimistic / expected / conservative).
- **On the 4-core Cursor environment:** 6.1 / 14.2 / 66.1 hours of wall time, or 5 / 8 / 35 sessions of 2 hours.
- **Fallback:** step 1 still fits, so no reduction is proposed.

**Timing pilot (2026-12-16, pilots only, rc1 counts).**

- **The 19,080 planned runs:** 4.4 / 8.2 / 24.9 CPU-hours (optimistic / expected / conservative).
- **Everything the protocol requires:** 22.1 / 39.4 / 105.3 CPU-hours (revised after review: 252 rather than 324 perturbed exact solves, plus tie enumeration). That is about 7 hours of wall time on 8 cores in the expected case (24 conservative), or 25 hours on the 2-core timing machine (73 conservative).
- **Fallback:** step 1 fits, so none is proposed. Simulated bifurcation is not needed.
- **Still open:** the owner has not yet recorded a compute window, and step 1 fits any window of a few days on modest hardware.
- **SQA runs single-threaded with Trotter 8,** set explicitly. OpenJij's default would use every core.

## Evaluation

0. **Approved metrics and selection (Decisions 2 and 5).**
   - **Success.** Engineering feasibility (a valid one-hot assignment and every frozen constraint) is mandatory under every success definition. Primary success is a feasible run result within 1% of the certified optimum. The secondary definitions are the exact optimum (within 1e-9 relative), 0.5% and 2%.
   - **Selection.** Each annealing run is reduced to one design in three ways: A, the lowest energy; B, the lowest feasible energy; C, the lightest feasible design (the primary run result). Ties are broken deterministically, and every floating-point comparison has a tolerance. No read is repaired (`qfea.selection`).
   - **Reporting.** Everything is reported per size and difficulty.
1. Score raw samples against the original unperturbed engineering constraints. Report one-hot validity, unconditional feasibility and relative stiffness error |K/K* − 1| on valid designs. For feasible designs report mass gap (m − m_opt)/m_opt against a certified optimum. Count invalid samples as failures. Report near-optimal success per fixed-budget run using a threshold chosen in Phase 0.
   - **Proposed thresholds:** 1% primary; 0.5%, 2% and exact optimum secondary.
   - **Report per size.** Success rates are never pooled across sizes as a headline, because the same 1% admits 1–5 designs at 9 bars and over 18,000 at 44 bars.
   - **Report the success-set size per instance.**
2. For formulation fidelity, report feasibility and mass gaps of decoded exact QUBO minima, including ties. Attribute a failure to the formulation only when the encoded model itself (its actual weights, centre and slack bits) has a certified minimum, or decisive bounds, showing that minimum is infeasible or not the engineering optimum. Attribute it to the solver only when that certified minimum is the engineering optimum and the solver missed it. Otherwise mark the attribution unresolved. Report the weight needed beside these as a descriptor, not as the attribution.
   - **Certify every model, with its ties.** Every distinct unperturbed model's minimum energy E* is certified by the MIQP (Exact verification). One optimizer does not exclude other designs with the same energy, so every tied design (within 1e-9) is enumerated with no-good cuts, and designs up to 1e-7 above E* are reported as near ties (`qfea.verify.encoded_minimizers`).
   - **Ground class per model and threshold:** all minimizers succeed, no minimizer succeeds, mixed, or unresolved. Unresolved means the tie enumeration is incomplete, or a near tie would change the class.
   - **Attribution follows the class.**
     - Only with a full-model proof (above).
     - To the formulation only if no certified minimizer succeeds and the tie set is complete.
     - To the solver only if some certified minimizer succeeds and the run failed.
     - Otherwise unresolved.
   - **Per run, keep two energies apart.** The lowest energy the run observed can itself be an excited state. Report its gap to E*, and count a ground-state hit only within 1e-9 of E*. Report a success as coming from a ground-state read only if the run result's own energy is within 1e-9 of E* (`qfea.attribution.classify_run`).
   - **Why this is needed.** On the pilots, the certified (and unique) Q1 and Q3 minima are within 1% of the optimum in 1 of 396 certified cells over the 11 approved weights (Q3 with its centre at 0.75 of the band, 9-bar medium, λ = 10). Elsewhere, a 1% success for those formulations can only come from a read above the ground energy.
   - **Other reporting.** For solver error, report energy above the same QUBO optimum. For total engineering performance, score returned designs against the engineering reference. Keep energy and mass in separate units. Report bounds where optimality is unproven.
3. Compare random admissible size selections, single-bar local search, simulated annealing and simulated quantum annealing on paired instances. Record raw reads, seeds and runtime. Summarize across instances with uncertainty intervals, keeping repeated runs grouped by instance.
   - **Unit of inference.** The 60 targets share 20 geometries, so the geometry is the unit (`qfea.stats`).
   - **Intervals.** Resample the five geometry IDs within each size, carrying all three targets, both methods and every replicate of a geometry together.
   - **Unresolved targets** get weight 0; resolved targets get weight 1.
   - **P-values.** Each of the six primary p-values comes from an exact two-sided cluster sign-flip test before Holm.
   - **Effects (Decision 11).** Effects are in percentage points with 95% stratified bootstrap intervals (10,000 resamples), Holm at α = 0.05. Practical significance against ±5 pp is reported separately from statistical significance, and every difference is reported (`qfea.stats.family_report`).
4. **Simulated coefficient perturbations (Decision 9)**, after common scaling by the largest coefficient:
   - **Settings.** Quantization at 4, 6 and 8 bits; additive Gaussian noise at 0.1, 0.5, 1, 2 and 5% of c_max; relative Gaussian noise at 1, 2 and 5%. Clean runs are the controls.
   - **Draws.** Quantization is deterministic, so each setting gives one model, never regenerated, sampled with 15 seeds. Each noise setting gets 3 independent draws × 5 seeds.
   - **Runs.** 12 × 4 × 2 × 11 × 15 = 15,840.
   - **Definitions.** Rounding, zeros, the offset, coefficient order and seeds are defined in `qfea.perturb` and the config.
   - **Interpretation.** Pilot dynamic ranges of 2¹⁹–2³² mean quantization and additive noise mostly erase the small mass coefficients, so these results are read as such. No hardware claim is made.
   - **Certification (Decision 10).** The 9-bar models (3 levels × 4 formulations × 27 = 324 jobs; 1–2 models each) are certified over all binaries. The limit is 120 s, extended to at most 300 s cumulative when incumbent − bound ≤ 0.01. Stage 2 gets only the remaining budget, because Gurobi resets limits on each call. A model is certified only when solver optimality, an integral incumbent, and agreement of recomputed energy, objective and bound (1e-9 relative) all hold. Incumbent, bound, gap, status, runtime, domain and classification are kept (`qfea.certify`). Exact solves are cached by model key.
5. Record logical variables, couplings and density. Repeat offline embedding with fixed graph versions, seeds and timeouts on Pegasus and Zephyr. Report success rates, physical qubits and mean and maximum chain lengths. Retain failed attempts. Simulations and graph estimates cannot establish device performance.

## Execution (Decision 12)

`scripts/run_experiment.py` runs campaigns on up to 4 single-thread workers in windows of at most 2 hours. Every job has a deterministic id and seed; results are written atomically with their config, job-list and record hashes; interrupted campaigns resume; concurrent runners never duplicate a job; corrupted outputs are quarantined and redone; results are synced to a git remote after every session; and evaluation jobs are refused until the protocol is frozen and `authorizations/evaluation.json` names the config and calibration-record hashes. See [the execution guide](docs/execution-guide.md).

## Phase 0 exit criteria

- [ ] Cite a named bone reference and modulus with loading direction. Record H, width, thickness, reference area, units and K* = E_target A_ref / H.
- [ ] Archive timing projections and fallback decision, Q3 controls, normalized mass threshold and slack precision checks. (Timing projections and threshold evidence archived 2026-12-16; decisions await owner approval.)
- [ ] Verify literature gap, engineering inputs and geometry rules.
- [ ] Pass triangle, FEA, enumeration, MILP and energy checks. Document approximation errors and invalid minima.
- [ ] Confirm pilot difficulty varies and projected runtime fits the budget (target rules set; runtime projected in `docs/computational-budget.md`; compute window still to be recorded by the owner).
- [ ] Lock instance split, parameters, baseline behaviour, metrics, uncertainty method and compute limits. (Approved design in `configs/experiment-v1.0-rc2.json`; implementation review and owner decisions O1–O8 pending; not frozen.)
- [ ] Archive reproducible pilot commands, dependencies, seeds and configuration revision. Mark the protocol frozen before the main benchmark.
