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

For Q3, −a(u−z) + b(u−z)² gives c = u − a/(2b) for b > 0 after absorbing scale and dropping a constant. Compare against c = 1 as a control. Neither Q1 nor Q3 guarantees band feasibility.

Each slack uses B bits with value (u−l) times the unsigned integer divided by (2^B−1). Match resolution across Q2 and Q4. On valid designs with independently optimized slack, mirrored grids imply Q2 has twice Q4’s minimum residual. Include a matched comparison with half the Q2 target weight. Auxiliary states and connectivity can still change search behaviour.

## Pilot and calibration

- Start with the triangle and a seven-bar pilot. For pin and roller supports check m_bars + 3 = 2j, full restrained rank, equilibrium and independent FEA agreement. Document units, numerical tolerances, material sources, catalogue and buckling assumptions.
- Candidate sizes are 7, 13, 25 and 49 bars. Start with four diameters, five geometries per size, three target difficulty levels and 30 independent seeds. Estimate difficulty by the feasible fraction among valid assignments. Label infeasible targets separately.
- Keep pilot and evaluation geometries and seeds disjoint. Set the generation and target-selection rules before opening evaluation results.
- Compare enumeration with MILP. Save solver status, bounds and gaps. Check QUBO energies against direct formulas including offsets. Search unrestricted bitstrings on tractable cases, including invalid one-hot states and tied minima. Report unresolved cases explicitly.
- Give each formulation the same tuning budget. Choose normalization, penalties, centre, slack depths, schedules and stopping rules on pilots only. Match reads and sweeps within each solver and report wall time and computing environment separately across solvers.

## Evaluation

1. Score raw samples against the original unperturbed engineering constraints. Report one-hot validity, unconditional feasibility and relative stiffness error |K/K* − 1| on valid designs. For feasible designs report mass gap (m − m_opt)/m_opt against a certified optimum. Count invalid samples as failures. Report near-optimal success per fixed-budget run using a threshold chosen in Phase 0.
2. For formulation fidelity, report feasibility and mass gaps of decoded exact QUBO minima, including ties. For solver error, report energy above the same QUBO optimum. For total engineering performance, score returned designs against the engineering reference. Keep energy and mass in separate units. Report bounds where optimality is unproven.
3. Compare random admissible size selections, single-bar local search, simulated annealing and simulated quantum annealing on paired instances. Record raw reads, seeds and runtime. Summarize across instances with uncertainty intervals, keeping repeated runs grouped by instance.
4. Sweep quantization, additive and relative perturbations separately after common coefficient scaling. Start with 0–5% noise and include clean controls. Lock the distributions, precision levels, perturbation replicates and sensitivity subset in advance. Re-solve small perturbed models exactly to isolate objective changes.
5. Record logical variables, couplings and density. Repeat offline embedding with fixed graph versions, seeds and timeouts on Pegasus and Zephyr. Report success rates, physical qubits and mean and maximum chain lengths. Retain failed attempts. Simulations and graph estimates cannot establish device performance.

## Phase 0 exit criteria

- [ ] Verify literature gap, engineering inputs and geometry rules.
- [ ] Pass triangle, FEA, enumeration, MILP and energy checks. Document approximation errors and invalid minima.
- [ ] Confirm pilot difficulty varies and projected runtime fits the budget.
- [ ] Lock instance split, parameters, baseline behaviour, metrics, uncertainty method and compute limits.
- [ ] Archive reproducible pilot commands, dependencies, seeds and configuration revision. Mark the protocol frozen before the main benchmark.
