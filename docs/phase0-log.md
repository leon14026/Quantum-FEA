# Phase 0 log

Working notes for Phase 0 (see [EXPERIMENT_PROTOCOL.md](../EXPERIMENT_PROTOCOL.md)). The design is approved (rc2) but the protocol is **not frozen**. Nothing here is a benchmark result.

## How to reproduce

```
pip install -r requirements.txt
python scripts/build_cases.py          # regenerates cases/pilot7.json from the inputs
python scripts/build_geometries.py     # regenerates cases/eval, cases/pilot and cases/geometry_log.json
python scripts/build_targets.py        # regenerates cases/targets.json (about 12 s)
python -m pytest                       # 314 tests, about 85 s
python scripts/phase0_checks.py        # writes results/phase0/checks.json
python scripts/geometry_rationale.py   # writes results/phase0/geometry_rationale.json
python scripts/timing_pilot.py         # timing pilot (pilots only), about 45 min; see docs/computational-budget.md
python scripts/exact_and_embedding_probe.py
python scripts/budget_report.py
python scripts/threshold_study.py      # docs/threshold-sensitivity.md
python scripts/encoded_minima_pilot.py            # add --merge to certify only grid weights not yet in the file
python scripts/conditioning_check.py              # dynamic range and quantization reach, about 25 s
python scripts/timing_rc2.py                      # rc2 timing inputs, about 40 s
python scripts/budget_rc2.py                      # rc2 budget, about 50 s
python scripts/run_experiment.py counts           # job counts of every experiment
```

Running the experiment itself is described in [the execution guide](execution-guide.md).

Checked on Python 3.13 with the versions pinned in `requirements.txt`.

## Exit checklist status

| Item | Status |
| --- | --- |
| Cite a named bone reference, modulus, loading direction and specimen dimensions | Done in `inputs/engineering_v1.json`; the 344 MPa mean still needs checking against the original table |
| Verify literature gap, engineering inputs and geometry rules | Inputs and geometry rules done; literature gap open |
| Triangle regression test | Done |
| Independent FEA agreement | Done for the triangle, pilot7 and all 24 lattice cases; ANSYS still to do |
| Enumeration vs MILP | Done (CBC and Gurobi agree with enumeration). Corrected 2026-12-16: CBC needed objective cutoff increment 0 on the 44-bar easy pilot (see the timing-pilot entry) |
| QUBO energies vs direct formulas, including offsets | Done for Q1, Q2, Q3a, Q3b, Q4 |
| Unrestricted search for invalid and tied minima | Done on the triangle; certified on the pilot |
| Slack precision checks | Bounds verified; g = 0.001 approved (Decision 1); numerical limits at λ ≥ 316,000 documented (entry of 2026-12-18) |
| Pilot difficulty varies; timing projection; fallback decision | Target rules set and pilot targets solved; timing pilot and projection done (`docs/computational-budget.md`); no fallback proposed; compute window still to be recorded |
| Lock instance split, parameters, metrics, compute limits | Design approved and recorded in `configs/experiment-v1.0-rc2.json`; implemented; implementation review and owner decisions O1–O8 pending (`docs/protocol-freeze-proposal.md`); not frozen |

## Decisions

| Date | Decision | By |
| --- | --- | --- |
| 2026-12-14 | Cancellous (spongy) bone as the reference | Owner |
| 2026-12-14 | Vertebral body, on-axis modulus 344 MPa; Ti-6Al-4V ELI (LPBF), E 110 GPa, density 4.43 g/cm³, yield 760 MPa; safety factor 1.5 on stress and buckling, pinned ends; struts 0.4, 0.5, 0.6, 0.8 mm; specimen 10 × 10 mm | Owner |
| 2026-12-14 | Design load from peak physiological strain 0.3%, not bone yield strain 0.85% (see below) | Owner |
| 2026-12-14 | One planar truss represents the whole 10 × 10 × 10 mm cube (depth 10 mm, not 5 mm) | Owner |
| 2026-12-14 | Lower-modulus materials recorded in FUTURE_WORK.md, not in v1 | Owner |
| 2026-12-14 | Evaluation family: storey lattice with full base support (pin + vertical rollers) and uniform top pressure, replacing corner supports and an apex load | Owner |
| 2026-12-14 | Sizes 9, 14, 27 and 44 bars (replacing the candidate 7, 13, 25 and 49), strut tilt 0.3, jitter ±10%, acceptance checks and seed streams as in the protocol's geometry section | Owner |
| 2026-12-14 | Pilot7 kept as a regression test only; calibration uses the lattice pilots | Owner |
| 2026-12-14 | Johnson curve for stocky struts in the buckling screen | Owner |
| 2026-12-15 | Target rules: shares 10%, 1% and 0.1% of random valid designs, stiff side, exact up to 10⁶ designs else 10⁶ seeded samples; weight needed recorded per instance | Owner |
| 2026-12-15 | Bone showcase run: best calibrated formulation, both annealers, 18 eligible evaluation geometries, 30 seeds (1,080 runs) | Owner |

Sources and caveats for every value are in [`inputs/engineering_v1.json`](../inputs/engineering_v1.json).

### Why the design load is not the bone's yield load

Matching the bone's apparent stiffness under the same load and specimen size means matching the specimen's overall strain, not each strut's: individual axial strains depend on the geometry and how the load spreads. The rejection of the higher load rests on the member-level checks. At the load that strains the bone specimen to yield (about 0.85%), every admissible design of the pilot that meets the stiffness band fails the strut stress (yield/1.5) or buckling screen, so none is feasible (`tests/test_inputs.py` keeps this as a test). The 0.46% allowable strain of Ti-6Al-4V (760 / 1.5 / 110,000) is a rough indication of why, not the check itself. The benchmark therefore uses a chosen loading scenario: 0.3% apparent strain, the upper end of peak physiological strain (0.2–0.3% in long bones).

### Why the depth is 10 mm

With a 5 mm depth the bone target (1,720 N/mm) sat at or below the softest screened pilot design, so the lightest design was trivially "every strut at its thinnest". With 10 mm the target is 3,440 N/mm, about 20% into the reachable range of the Euler-screened pilot. (After the Johnson change, pilot7's lightest admissible design happens to be feasible, so pilot7 is now a trivial instance; it is kept only as a regression test.)

### Why the geometry family changed

K* = E_bone A_ref / H is the stiffness of a block on a rigid base pressed evenly on top, so the lattices use that loading instead of pilot7's corner supports and apex load. It also keeps bars loaded: on 100 exploratory seeds per size (`scripts/geometry_rationale.py`), corner supports accepted 7 layouts at 27 bars and none at 44 (most failed the 2% bar-force rule or were not determinate), against 34 and 44 with full base support.

The strut tilt sets how much load the ties and diagonals carry. With straight posts (tilt 0) the posts carry everything and almost no layout passes; at 44 bars none passes for tilt 0 or 0.1. A half-bay shift passes more layouts but makes most of them too flexible to reach the bone target. Tilt 0.3 accepted 100, 60, 34 and 44 of 100 seeds at 9, 14, 27 and 44 bars, with the bone target inside the reachable range for 62, 49, 32 and 41 of them.

## Derived quantities

| Quantity | Value |
| --- | --- |
| Reference area A_ref = width × depth | 100 mm² |
| Target stiffness K* = E_bone A_ref / H | 3,440 N/mm |
| Design load P = E_bone × 0.3% × A_ref | 103.2 N |
| Allowable strut strain (760 / 1.5 / 110,000) | 0.46% |
| Stiffness band (±10%) | 3,127–3,822 N/mm by stiffness; l = 0.909 ≤ z ≤ u = 1.111 |

## What exists

| Module | Purpose |
| --- | --- |
| `qfea/truss.py` | Geometry, equilibrium matrix, determinacy and rank checks, unit load deflection for a point load or equal nodal forces |
| `qfea/fea.py` | Independent direct-stiffness solver (never uses the equilibrium matrix) |
| `qfea/catalogue.py` | Circular areas, stress screening, Euler and Johnson buckling |
| `qfea/geometry.py` | Storey-lattice generator and acceptance checks |
| `qfea/targets.py` | Difficulty shares, stiff-side target search, instance at a level, weight needed |
| `qfea/inputs.py` | Approved inputs, derived K* and load, scaling a shape to the specimen |
| `qfea/problem.py` | Instance: catalogue, target K*, tolerance t, normalized coefficients |
| `qfea/exact.py` | Enumeration and MILP (CBC via PuLP, Gurobi) for the lightest design in the band |
| `qfea/qubo.py` | Q1, Q2, Q3 (any centre), Q4 as dimod models; decoding; direct objective |
| `qfea/verify.py` | Brute force, certified valid-only minimum, Gurobi and linearized CBC exact QUBO minima, convex-MIQP encoded minimum at every size, energy checks |
| `qfea/solvers.py` | Seeded wrappers for simulated annealing (dwave-samplers) and simulated quantum annealing (OpenJij, pinned to 1 thread and Trotter 8) |
| `qfea/timing.py` | Timing pilot: per-stage run timing, model statistics, hardware record, interleaved weight check (pilots only) |

## Conventions and tolerances

- Units: mm, N, MPa, g. Bar forces are positive in tension. Displacement is work-conjugate, (P · u)/P: along the load for a point load, the mean top-node deflection for the lattices' equal nodal forces.
- Normalized deflection z = δ/δ*, with δ* = P/K*. The band K*(1 ± t) becomes l = 1/(1+t) ≤ z ≤ u = 1/(1−t).
- The virtual load is the applied pattern scaled to unit resultant, so every deflection coefficient F_i f_i L_i/(E A) equals F_i² L_i/(P E A) ≥ 0.
- Buckling: pinned ends (K = 1), safety factor 1.5 on the critical load. Johnson applies below slenderness π√(2E/σ_y) = 53.5, which is length/diameter 13.4 for this alloy; Euler applies above it.
- Instance.n_valid_designs uses exact Python integers (an int64 product wrapped to 0 at 44 bars).
- Weight needed counts a design as lighter only if it is at least 1e-6 (relative) lighter than the optimum. A 1e-9 margin was inside Gurobi's feasibility tolerance and let the optimum itself, or mass ties, through. The 44-bar pilot has such ties because its equal-length base ties can swap sizes.
- Weight needed lets Gurobi propose candidates but judges each decoded design in exact arithmetic, and computes the reported weight exactly from the near-miss design. With the default integrality tolerance (1e-5), Gurobi had slightly fractional binaries pass the optimum off as lighter, which put the 9-bar hard target at 671,094 instead of 36,682. With the integrality tolerance at 1e-9 and exact judging, the result matches brute force to about 1e-14 on all 12 enumerable pilot cases (four targets, each also moved ±0.1%).
- Exact references are validated after decoding (`validate_design`). The raw design is checked first, before any model indexing: one entry per bar, each a Python or NumPy integer (booleans and floats refused, so 0.9 can no longer pass as 0), in range and admissible. A malformed design returns a structured invalid result listing the bad entries and is never certified or cut. Then come recomputed mass, z and stiffness, margins to both band edges, and a finite objective that agrees with the mass. Both CBC and Gurobi accept a design 1e-9 beyond the band edge and report it optimal. Only such a design, otherwise valid and failing only the band test, is excluded with a no-good cut and the model re-solved. Any other disagreement leaves the result uncertified. Every current pilot reference passed with no rejection (objective agreement within 4e-17).
- The feasibility check behind showcase eligibility returns True only with a witness that passes the exact band test, False only when Gurobi proves infeasibility, and raises otherwise (for example on a time limit), so an unresolved case is never silently dropped.
- Target search is an exact sweep over the points where designs enter and leave the band; it matches a brute-force count in every stretch on pilot7 and the 9-bar pilot, where the fraction falls 733 and 6,024 times respectively before its peak. Targets sit at the middle of their stretch. Moving from the earlier grid search changed targets by at most 0.18%.
- Designs are tuples of catalogue indices, one per bar.
- m_ref defaults to the mass of the heaviest valid design.
- Ties: relative 1e-9 for engineering objectives, absolute 1e-9 for QUBO energies.
- MILP results count as certified when the relative gap is at most 1e-9. CBC reports "GapLimit" with gaps around 1e-14; the `certified` flag records that these are optimal.
- CBC runs with objective cutoff increment 0 (`options=["increment 0"]`). With its default increment, CBC discards nodes that cannot beat the incumbent by more than a small absolute amount; masses here differ by as little as 2e-5 g, and it returned a suboptimal design as optimal (see the timing-pilot entry).
- Rank tolerance for determinacy: 1e-9.

## Test cases

**Triangle** (`cases/triangle.json`, nondimensional): the protocol's regression test. 5 of 27 designs pass; the lightest is areas (2, 2, 2) at mass 9.65685; the closest stiffness is (4, 1, 4) and (4, 4, 1) at deflection 1.00888. The unit load method, the independent FEA and the closed form δ = 0.5/A_base + (1/A_left + 1/A_right)/√2 agree for all 27 designs.

**Seven-bar pilot** (`cases/pilot7.json`, real units, generated by `scripts/build_cases.py`):

- Splayed two-panel tower stretched to 10 × 10 mm: nodes (−5, 0), (5, 0), (−3.33, 5.56), (3.33, 5.56), (0.83, 10) mm; pin at node 0, vertical roller at node 1; 103.2 N downward at the apex.
- A symmetric tower was rejected because two bars carried zero force under a vertical load. Here the smallest bar force is 7.8 N.
- Screening removes the 0.4 mm size from the four most compressed bars, and Johnson also removes 0.5 mm from the two most compressed: 2,304 admissible designs, of which 399 (17%) are feasible. (Euler alone left 5,184 and 2,069.)
- Lightest feasible design: 0.4, 0.5, 0.6, 0.4, 0.4, 0.5, 0.6 mm, mass 0.0389 g, stiffness 3,096 N/mm (just inside the flexible edge of the band). CBC, Gurobi and the independent FEA agree. Under Johnson screening this is also the lightest admissible design overall, so pilot7 no longer tests the stiffness constraint.

**Storey lattices** (`cases/eval/`, `cases/pilot/`, generated by `scripts/build_geometries.py`, every tried seed in `cases/geometry_log.json`):

| Bars | Grid | Size choices | Seeds tried for 5 evaluation cases | Bone target in reachable range | Shortest length/diameter |
| --- | --- | --- | --- | --- | --- |
| 9 | 2 × 3 | 26–30 | 5 | 5 of 5 | 6.0 |
| 14 | 3 × 3 | 51–53 | 8 | 4 of 5 | 4.7 |
| 27 | 4 × 4 | 104–107 | 13 | 5 of 5 | 3.1 |
| 44 | 5 × 5 | 166–176 | 7 | 4 of 5 | 2.5 |

All rejections were bars carrying under 2% of the load. The two evaluation cases whose range misses the bone target (eval_14b_s00000, eval_44b_s00004) are labelled, not dropped. All 24 cases match the independent FEA to about 1e-14. Exact bone-target references are computed for the four pilots only (CBC and Gurobi agree; see the correction in the timing-pilot entry for the 44-bar easy target); evaluation optima stay unopened until calibration is frozen.

**Targets** (`cases/targets.json`, generated by `scripts/build_targets.py`): every case has all three levels, and none was unreachable (at the most common stiffness, 36–71% of designs qualify). Across the 20 evaluation geometries the bone target's share ranges from 0 (two geometries, out of range) to 67%; 18 geometries are eligible for the showcase. Pilot references, all certified by both CBC and Gurobi. Correction (2026-12-16): on the 44-bar easy target CBC's certified design was 0.021% heavier than Gurobi's. `results/phase0/checks.json` had recorded the 2.1e-5 g difference, but this log said they agreed. Gurobi's design was the true optimum and is the one used everywhere (targets, weights needed); CBC now matches it:

| Pilot | Easy | Medium | Hard | Bone | Weight needed (easy / medium / hard / bone) |
| --- | --- | --- | --- | --- | --- |
| 9 bars | 2,906 N/mm | 3,404 | 3,673 | 3,440 (share 0.8%) | 27 / 83 / 36,682 / 173,105 |
| 14 bars | 3,768 | 4,553 | 5,144 | 3,440 (21%) | 57 / 22,737 / 73 / 175 |
| 27 bars | 3,352 | 3,840 | 4,240 | 3,440 (7%) | 36 / 49 / 3,523 / 85 |
| 44 bars | 4,311 | 4,900 | 5,369 | 3,440 (60%) | 1,064 / 58,820 / 163 / 1,546 |

In every pilot target the optimum sits at the flexible edge of the band, so the stiffness constraint binds, and every reference passed independent validation. Moving each pilot target by ±0.1% leaves its feasible fraction within 10% of the level (relative) but moves its weight needed anywhere between 24 and 757,000 (`results/phase0/checks.json`, `sensitivity`).

Chance baselines on the 9-bar pilot show how much harder the success criterion is than feasibility. At the easy target 10% of valid designs are feasible, but only 0.006% (one design, the optimum) are feasible and within 1% of the lightest mass; within 5% it is 0.16%. At the medium, hard and bone targets, the within-1% rates are 0.026%, 0.032% and 0.026%. Evaluation optima, weights and baselines are deliberately not computed yet.

**Superseded nondimensional pilot** (`cases/pilot7_nondim.json`): the same shape without units or screening, kept for the record.

## Implementation notes

- PuLP 4 ships CBC as the optional `pulp[cbc]` extra, run through `COIN_CMD`; its solve statistics expose CBC's bound and gap, which are saved.
- Gurobi's free size-limited licence (bundled with `pip install gurobipy`) solved a 40-variable binary quadratic model and refused a 2,500-variable model. The engineering MILPs for every planned size fit within the limit.
- OpenJij's C++ core rejects mixed tuple labels, so `qfea/solvers.py` relabels models to integers and maps samples back.
- Steps that need Gurobi: `weight_needed`, `has_feasible_design` (run only when no sampled design meets the bone target), the Gurobi half of the exact references, the convex-MIQP encoded minima, and the tests and scripts that call them. CBC alone reproduces every engineering reference (with increment 0); it cannot solve the MIQP.

## Pilot observation: how hard the penalty is to calibrate depends on near misses

For the slack formulations, a lighter design outside the band beats the true optimum unless the target weight exceeds roughly

    (mass it saves / m_ref) / (how far it misses the band in z)^2

so one lighter design that only just misses the band can demand a very large weight.

| Pilot | Closest lighter miss | Weight needed | Q2 and Q4 exact minima |
| --- | --- | --- | --- |
| Nondimensional | 4.4% lighter, misses by 0.004 in z | > 1,100 | Infeasible below a weight of 1,600; optimal only at 1,600+ with 7 slack bits |
| Real units, Euler screening | 5.7% lighter, misses by 0.105 in z | > 2 | Optimal at every weight (50–3,200) and slack depth (3, 5, 7 bits) tested |
| Real units, Johnson screening | No lighter admissible design exists | Any | Optimal at every weight and slack depth tested |
| 9-bar lattice pilot, bone target | 1.9% lighter, misses by 0.0003 in z | > 170,000 | Not yet run |
| 16 lattice pilot targets | 0.04–2% lighter, stiffness 0.005–1.9% outside the band | 27 to 173,000 | Certified for the 12 easy, medium and hard targets across the calibration grid (timing-pilot entry) |

The earlier warning sign therefore came from one near-miss design in the nondimensional pilot, not from the formulations themselves. Calibration difficulty is an instance property worth measuring for every benchmark instance (for example, the smallest band miss among lighter designs). This is a calibration input, not a result.

The 9-bar lattice pilot already has 15,552 admissible designs, and one 1.9% lighter design misses the band by only 0.0003 in z. Making the exact QUBO minimum equal the engineering optimum there would need a target weight above 170,000, which would swamp the mass term. Larger lattices have more designs near the band edge, so this is likely the norm rather than the exception. It bears on the near-optimal success threshold and on mass threshold g.

Across the 16 pilot targets the weight needed spans about four orders of magnitude, with no pattern by difficulty level or size. It is set by whichever lighter design happens to sit just outside the band edge, so it is fragile: moving a target by 0.1% changed it from 49 to 757,000 on the 27-bar medium target and from 173,105 to 82 on the 9-bar bone target.

A wide spread alone does not rule out one common weight. A weight above the largest finite threshold (here about 173,000, or about 757,000 counting the shifted targets) clears every one of these continuous-slack Q4 comparisons under the 1e-6 mass-tie convention. The testable concern is whether such a weight costs mass resolution once coefficients are scaled and quantized, or makes the landscape harder for the samplers. That is a hypothesis for the calibration and precision tests, not a finding. The weight needed is recorded per instance as a descriptor only; it describes continuous-slack Q4 (half that for Q2), not Q1, Q3 or finite slack grids. (An earlier quick estimate of about 75 million for one target came from the tolerance bug noted above; the corrected value is 38.)

Uncalibrated smoke runs on the nondimensional pilot (weight 1,600, 7 bits, 100 reads, 1,000 sweeps, default schedules) found no true optimum with either sampler. Schedules and budgets are not tuned yet, so this says nothing about the solvers.

## Timing pilot and proposed configuration (2026-12-16)

Exploratory, pilot geometries only. No evaluation geometry was run, no evaluation outcome was opened, nothing was tuned, and no threshold was chosen by how a solver or encoding performed. PR #2 was merged first (149 tests passed, none skipped).

**Implemented**

- **Timing pilot** (`scripts/timing_pilot.py`, `qfea/timing.py`). Costs per stage for 9/14/27/44 bars × easy/medium/hard × Q1–Q4 × SA/SQA, with warm-ups and repeats. It covers scaling in reads and sweeps, slack bits, Trotter number, threads, two-worker parallelism, and an interleaved check of the penalty weights.
- **Reference, control and embedding costs** (`scripts/exact_and_embedding_probe.py`).
- **Budget** (`scripts/budget_report.py`).
- **Threshold study** (`scripts/threshold_study.py`).
- **Exact ground states across the calibration grid** (`scripts/encoded_minima_pilot.py`).
- **Convex-MIQP certifier** for encoded minima (`qfea/verify.py`) and the λ_one rule (`qfea/qubo.py`).
- **Results:** `docs/computational-budget.md`, `docs/threshold-sensitivity.md`, `docs/protocol-freeze-proposal.md`, `configs/experiment-v1.0-rc1.json`.

**Findings**

1. **Runtime.** The 19,080 planned runs need 4.4 / 8.2 / 24.9 CPU-hours (optimistic / expected / conservative). Everything the protocol requires needs 23.5 / 41.1 / 107.3 CPU-hours (22.1 / 39.4 / 105.3 after the review revisions below). No fallback is needed. Sampling takes 92–99% of each run, and SQA costs 6.4–8.3 times SA.
2. **OpenJij used every core by default.** SQA is now pinned to 1 thread and Trotter 8. Samples are unchanged.
3. **CBC returned a suboptimal reference.** On the 44-bar easy pilot, CBC reported a design 0.021% heavier than the optimum as optimal (gap 6e-14). Its default objective cutoff increment pruned the true optimum. Fixed with `increment 0` in both CBC call sites, and a regression test checks CBC against Gurobi on all 12 pilot instances. The discrepancy was already in `results/phase0/checks.json` and was missed; that file is regenerated. Targets and weights needed came from Gurobi and are unaffected.
4. **Encoded minima are now cheap to certify.** The unrestricted BQP route certified only 9-bar Q1 and Q3 in 120 s. The MIQP certifies every pilot model in under 0.3 s and agrees with enumeration.
5. **Thresholds.** g = 0.001 is finer than every single-bar mass change and than every proposed success threshold. The success sets at 1% grow from 1–5 designs (9 bars) to over 18,000 (44 bars).
6. **Exact ground states on the pilots:**
   - Q4 and matched Q2 have identical minima in all 108 cells.
   - Their minimum is the optimum in 59 of the 60 cells at or above the weight needed. In the 60th (27-bar medium at λ = 10,000, 10 bits) it is an infeasible design 0.012% heavier: finite slack grids break the continuous-slack guarantee.
   - Q1 and Q3 minima are feasible in 322 of 324 cells. Their minima are within 1% of the optimum in 1 cell (Q3 at 0.75 of the band, 9-bar medium, λ = 10; 0.74%). (Corrected after review; see the next entry.)
7. **Run time is not stable across sessions or settings.** It varied up to 1.5× between sessions, and it depends on the penalty weights (0.50–1.49× the timing configuration).

**Not done here:** the controls (random sampling and local search) are specified but not implemented; ANSYS validation is the owner's.

## Review of PR #3: revisions (2026-12-16)

The review asked for three corrections before freezing. Pilots and synthetic data only; evaluation stays closed and the configuration stays proposed.

1. **Statistical independence.** The 60 targets share 20 geometries, so the geometry is now the unit of inference (`qfea/stats.py`).
   - **Intervals.** Stratified bootstrap of the five geometry IDs per size, carrying all targets, methods and replicates together.
   - **Weights.** Unresolved targets get weight 0; resolved targets get weight 1.
   - **Test.** Each primary p-value comes from an exact two-sided cluster sign-flip test over all 2^20 sign patterns, then Holm.
   - **Synthetic checks** (`tests/test_stats.py`): resamples keep whole geometries, five per size, every target, replicate and method pair. On one synthetic set with a shared geometry effect, resampling targets gave a 1.7× narrower interval that excluded zero; the geometry interval included it (sign-flip p = 0.14).
2. **Ground-state claims.**
   - **Corrected claim.** "Any 1% success for Q1 and Q3 comes from excited states" was wrong: Q3 at f = 0.75 has a ground state within 1% in one pilot cell. Counts are now given by formulation and centre (`docs/threshold-sensitivity.md`).
   - **Ties enumerated.** One MIQP optimizer certifies the minimum energy only, so every tied design is now enumerated with no-good cuts, and near ties up to 1e-7 are reported (`qfea.verify.encoded_minimizers`). All 540 pilot models have a unique minimum, with the next design at least 2.0e-6 above.
   - **Two energies kept apart.** Runs are scored against the certified ground energy, never against the lowest energy they observed (`qfea/attribution.py`).
   - **Regression tests** (`tests/test_attribution.py`) cover:
     - triangle ties that differ in feasibility;
     - ties that differ in mass class;
     - a near tie;
     - an incomplete enumeration;
     - coarse slack moving the Q4 ground state;
     - runs that miss or hit the ground state.
3. **Perturbation budget.**
   - **Quantization is deterministic,** so its three "draws" were one model. Each quantization setting is now one model with 15 sampling seeds.
   - **Noise settings** keep 3 independent draws × 5 seeds.
   - **Exact solves are cached by model key** (`qfea/perturb.py`). The 9-bar exact solves fall from 324 to 252; sampled runs stay at 12,960.
   - **Budget.** Totals are now 22.1 / 39.4 / 105.3 CPU-hours.

## Follow-up review of PR #3: full-model ground states (2026-12-16)

**Gap found.** `encoded_minimum_miqp` certifies the valid one-hot domain only. `encoded_minimizers` could still mark attribution resolved, and `classify_run` and `model_ground_class` did not check the domain. In the reviewer's example (valid minimum 1, unsampled invalid minimum 0.9) a run that sampled only the valid state would have been labelled a ground-state hit.

**Fixed:**
- **Domain recorded.** `encoded_minimizers` now records the domain of its proof. It covers the full binary model only if λ_one − E* > 1e-7, the penalty bound, since every invalid state costs at least λ_one. Failing that, a separate Gurobi certificate over the invalid states can provide it (`invalid_state_bound`, optional).
- **Attribution.** It is resolved only with a full-model proof.
- **`model_ground_class`.** Returns unresolved without one.
- **`classify_run`.** Reports the ground-state diagnostics as unresolved without that proof, but still scores feasible-read success. A sampled invalid read below a valid-only minimum is flagged rather than raised.

**Regression tests** (`tests/test_attribution.py`) cover:
- certified = True with unrestricted = False, including a run that sampled no invalid state;
- an invalid read below the valid minimum;
- a separate certificate proving the full domain when the penalty bound fails;
- a certificate refuting it;
- an inconclusive certificate;
- the penalty-bound premise checked by brute force on the built triangle models.

**Pilot check.** All 540 pilot models pass the penalty bound, with no exceptions.
- **Margins.** The minimum margin is 0.525. The minimum λ_one/E* is 1.5, which is κ, on 9-bar hard Q1 and Q3, where the minimum is the heaviest design itself.
- **Earlier results stand.** No previously reported pilot result changes.
- **Rounding.** The optimistic budget total now rounds to 22.1 CPU-hours (from 22.0) after the pilot MIQP times were re-measured.

## Approved design implemented (2026-12-18)

The 12 decisions approved after PR #3 are implemented on branch `phase0-protocol-finalization` and recorded in `configs/experiment-v1.0-rc2.json` (rc1 kept). Authorized here: implementation, pilot validation and freeze preparation. Not authorized and not done: opening evaluation outcomes, the full calibration campaign, the benchmark.

**What was built.**
- **Controls:** random sampling with two checkpoints of one sequence, and local search A and B (`qfea.controls`).
- **Run reduction:** selection strategies A, B and C (`qfea.selection`).
- **Calibration:** grid, deterministic selection, showcase rule and the two-stage calibration record (`qfea.calibration`, `qfea.records`, `scripts/build_calibration_record.py`).
- **Runtime matching:** turned into evaluation budgets (`qfea.runtime_match`).
- **Perturbed-model certification** with the extension rule (`qfea.certify`).
- **Statistics:** practical-significance reporting with Holm (`qfea.stats.family_report`).
- **Execution:**
  - job enumeration with deterministic ids and seeds, plus the evaluation guard (`qfea.experiment`);
  - handlers (`qfea.jobs`); the runner (`qfea.runner`);
  - durable git storage (`qfea.durable`);
  - CLIs (`scripts/run_experiment.py`, `scripts/check_progress.py`).
- **Documents:** `docs/execution-guide.md` and `docs/adaptive-penalty-research.md`.

**Validation, all on pilots or synthetic jobs, about 6 minutes of compute in total.**
- **Infrastructure tests (synthetic jobs):**
  - recovery after killing the runner's whole process group, with every finished result byte-identical afterwards;
  - two concurrent runners, each job run exactly once;
  - SIGTERM shutdown and window deadlines, including terminating an overrunning job;
  - retries with failure records;
  - corrupted, partial and missing outputs quarantined and redone;
  - config, record and job-list mismatches rejected;
  - results restored from a git remote after deleting the workspace, then completed;
  - refusal of evaluation jobs before any dispatch.
- **Pilot pipeline at toy scale** (10 reads, 50 sweeps, a reduced grid): calibration campaign, stage-1 record, runtime-matching campaign, final record, then every evaluation handler on a pilot instance.
- **Certification at the new weights:** 120 more pilot models; 119 certified and 117 with complete tie enumeration (`results/phase0/encoded_minima_pilot.json`).
- **Conditioning scan:** 1,320 pilot models (`results/phase0/conditioning_rc2.json`).
- **Small timings** (`results/timing/timing_rc2.json`), then the budget (`docs/computational-budget.md`).

**Found and fixed before any production run.**
- About half the derived seeds were ≥ 2³¹, which dwave-samplers' SA rejects. Seeds are now 31-bit.
- Q3b encoded-minimum jobs requested a calibrated Q3b setting that does not exist.
- Embedding jobs could not resolve which annealer's calibrated model to embed.
- Certification records were not valid JSON (tuple keys).
- Selection tie-breaks separated mirror-image designs by float rounding.
- A runner sharing a campaign reported "all jobs done" while another still held jobs.
- SQA records carried a 22 kB replica dump (now 12.8 kB).
- Durable restore trusted archive member paths.

**Findings documented, no setting changed.**
- **Energy precision at the top of the grid.** At λ ≥ 316,000 the precision of the energy is coarser than the 1e-9 tie tolerance, by 21–68×. One of 120 models is uncertified and two have open tie enumeration for this reason, and owner decision O1 is proposed.
- **Quantization reach.** 8-bit quantization zeroes a median 59% of nonzero coefficients.
- **9-bar perturbed models** certify in 4–15 s.

## Independent review of PR #4 addressed (2026-12-18)

The reviewer's three findings on 4bb7dda were reproduced on that commit and fixed. All checks used synthetic or scaled-down models (about 3 minutes of compute in total, test runs included); no production workload ran.

1. **Energies below the certified minimum.**
   - **Before.** E* = 1 (full-model certificate) with a read at 0.9 was scored "ground" with gap −0.1.
   - **Now.** `score_selection` checks the lowest observed energy and every pick against E* − 1e-9. With a full-model certificate any lower energy is a contradiction; with a valid-designs certificate only a valid pick is.
   - **Effect of a contradiction.** It makes all energy diagnostics of the run unresolved and is recorded with its values. Mass gap, feasibility and success are kept.
   - **Certification gate.** `certify_perturbed` now also requires the recomputed incumbent energy, the solver objective and the bound to agree (1e-9 relative, separate from O1), with an integral incumbent.
2. **The 300 s cumulative cap.**
   - **Measurement.** On gurobipy 14.0.0 both TimeLimit and WorkLimit reset on every `optimize` call. A 1 s stage then a 2.5 s stage ran 3.5 s, and the reviewed code would have allowed 120 + 300 s.
   - **Fix.** Stage 2 now gets only the remaining budget.
   - **Scaled test.** At 0.5 s then 1.5 s cumulative on a hard 44-bar model, the total was 1.500 s with a recorded overrun of 0.0003 s (previously 2.003 s).
   - **Job bound.** A certification job's bound (2 models × (300 s + 10 s) + 10 s = 630 s) is used by the runner's dispatch and by the budget; the conservative budget rose from 154.7 to 158.7 CPU-h.
3. **Strict windows.**
   - **Hard stop.** The shutdown margin is now inside the window: running jobs are terminated at window − margin.
   - **Measured.** With a 6 s window and 2 s margin, the session ended at 4.01 s; previously it ended at 8.05 s, outside the window.
   - **Window start.** The window counts from the command's start, and `--sync-remote` syncs inside its own reserve or is deferred.
   - **Restart.** A restart left the terminated job pending, then completed it as attempt 1 with no failure record.

## Decisions still needed from the owner

Listed with recommendations in `docs/protocol-freeze-proposal.md` (O1–O8):

- the energy tolerance at large λ;
- the showcase and embedding rules;
- certifying both annealers' perturbed models;
- the extension criterion and the time limit vs WorkLimit;
- the durable-storage remote (a private remote is recommended);
- the Cursor environment details;
- the local-search and matching details.

## Owner tasks

- **ANSYS check of the pin-joint idealization.** Model one 27-bar lattice (for example `cases/pilot/pilot_27b_s10000.json`) twice: with LINK180 pin-jointed elements it should reproduce our deflection and bar forces to rounding; with BEAM188 and rigid joints the difference shows how much the truss idealization costs for these stocky struts.
