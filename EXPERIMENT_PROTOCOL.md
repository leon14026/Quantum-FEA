# Experimental protocol

**Provisional.** Freeze a versioned configuration at the end of Phase 0. The [engineering model](PLAN.md#engineering-model) and [scope](SCOPE.md) are fixed.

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

Define g > 0 as the smallest meaningful mass difference divided by m_ref before calibration. With grid spacing Δ = (u−l)/(2^B−1), the maximum feasible residual after minimizing slack is Δ²/4 for Q4 and Δ²/2 for Q2. For the main comparison choose the smallest B at which both bounds, each multiplied by its own target weight, are at most 0.1g. Record the observed weighted residual range on enumerated feasible designs and flag exceptions if the bit budget prevents meeting the bound. Retain coarse grids for sensitivity tests. This criterion limits mass ranking bias among feasible designs only.

## Exact verification

Check the triangle and seven-bar pilot before larger validation cases. Compare direct and expanded energies including offsets. On the triangle, include unrestricted searches for invalid and tied minima at tractable bit depths.

- Prefer direct binary quadratic optimization when available. For CBC replace each distinct product x_i x_j by y with 0 ≤ y ≤ x_i, y ≤ x_j and y ≥ x_i + x_j − 1. Use x_i² = x_i.
- Alternatively, for the original nonnegative objective including constants, obtain an upper bound U_best from a valid assignment including its slack. If λ_one > U_best, every invalid assignment costs strictly more. Enumerate at most 4⁷ = 16,384 valid size assignments and minimize each slack analytically, preserving ties.
- If the bound fails, use an unrestricted exact solve or report the valid-only result separately. Never claim an unrestricted optimum without a certificate. Recheck the bound after any coefficient changes or use an unrestricted solve.

## Pilot and calibration

- Start with the triangle and a seven-bar pilot. For pin and roller supports check m_bars + 3 = 2j, full restrained rank, equilibrium and independent FEA agreement. Document units, numerical tolerances, material sources, catalogue and buckling assumptions.
- Candidate sizes are 7, 13, 25 and 49 bars. Start with four diameters, five geometries per size, three target difficulty levels and 30 independent seeds. Estimate difficulty by the feasible fraction among valid assignments. Label infeasible targets separately.
- Keep pilot and evaluation geometries and seeds disjoint. Set the generation and target-selection rules before opening evaluation results.
- Compare enumeration with MILP. Save solver status, bounds and gaps. Check QUBO energies against direct formulas including offsets. Search unrestricted bitstrings on tractable cases, including invalid one-hot states and tied minima. Report unresolved cases explicitly.
- Give each formulation the same tuning budget. Choose normalization, penalties, centre, slack depths, schedules and stopping rules on pilots only. Match reads and sweeps within each solver and report wall time and computing environment separately across solvers.

## Run budget and fallbacks

Random sampling and single-bar local search each run once per instance and seed on the engineering objective. Both use valid size choices and evaluate stiffness feasibility and mass directly. Reuse their results across formulations. The two annealers each run on four formulations. With 60 instances and 30 seeds, the core count is 60 × 30 × (2 + 2 × 4) = 18,000 runs. Budget controls, calibration, exact checks and sensitivity sweeps separately.

Before timing, record the available compute window and hardware. Time simulated quantum annealing (SQA) on a separate representative 49-bar pilot at planned reads and sweeps for each formulation. This is a runtime probe only. Project total wall time including overhead, controls and sweeps. Recalculate after each reduction and stop at the first configuration that fits.

1. Start with all sizes and 30 seeds.
2. Reduce to 15 seeds across methods.
3. Retain 15 seeds and cap the benchmark at 25 bars. Time the reduced workload.
4. Only if SQA still makes that workload impractical, time simulated bifurcation as its replacement across all retained sizes. If neither fits, revisit the budget with the owner before freezing.

Record timings, selected configuration and rationale before examining evaluation performance.

## Evaluation

1. Score raw samples against the original unperturbed engineering constraints. Report one-hot validity, unconditional feasibility and relative stiffness error |K/K* − 1| on valid designs. For feasible designs report mass gap (m − m_opt)/m_opt against a certified optimum. Count invalid samples as failures. Report near-optimal success per fixed-budget run using a threshold chosen in Phase 0.
2. For formulation fidelity, report feasibility and mass gaps of decoded exact QUBO minima, including ties. For solver error, report energy above the same QUBO optimum. For total engineering performance, score returned designs against the engineering reference. Keep energy and mass in separate units. Report bounds where optimality is unproven.
3. Compare random admissible size selections, single-bar local search, simulated annealing and simulated quantum annealing on paired instances. Record raw reads, seeds and runtime. Summarize across instances with uncertainty intervals, keeping repeated runs grouped by instance.
4. Sweep quantization, additive and relative perturbations separately after common coefficient scaling. Start with 0–5% noise and include clean controls. Lock the distributions, precision levels, perturbation replicates and sensitivity subset in advance. Re-solve small perturbed models exactly to isolate objective changes.
5. Record logical variables, couplings and density. Repeat offline embedding with fixed graph versions, seeds and timeouts on Pegasus and Zephyr. Report success rates, physical qubits and mean and maximum chain lengths. Retain failed attempts. Simulations and graph estimates cannot establish device performance.

## Phase 0 exit criteria

- [ ] Cite a named bone reference and modulus with loading direction. Record H, width, thickness, reference area, units and K* = E_target A_ref / H.
- [ ] Archive timing projections and fallback decision, Q3 controls, normalized mass threshold and slack precision checks.
- [ ] Verify literature gap, engineering inputs and geometry rules.
- [ ] Pass triangle, FEA, enumeration, MILP and energy checks. Document approximation errors and invalid minima.
- [ ] Confirm pilot difficulty varies and projected runtime fits the budget.
- [ ] Lock instance split, parameters, baseline behaviour, metrics, uncertainty method and compute limits.
- [ ] Archive reproducible pilot commands, dependencies, seeds and configuration revision. Mark the protocol frozen before the main benchmark.
