# From Finite Elements to QUBO

**Evaluating annealing-based optimization for stiffness-constrained structures**

Research scope v1.0 is frozen. Phase 0 is next. No benchmark results yet.

[Scope and completion criteria](SCOPE.md) · [Experimental protocol](EXPERIMENT_PROTOCOL.md) · [Future work](FUTURE_WORK.md)

## Research question

How do alternative quadratic unconstrained binary optimization (QUBO) formulations affect engineering optimality, feasibility, numerical robustness and hardware resource requirements in discrete structural sizing?

Bone-inspired structures provide the case study. A lightweight structure can still miss its stiffness target. Equally, a design that matches the target almost exactly can carry unnecessary mass. The experiment asks how much of that trade-off comes from the mathematical formulation and how much comes from the solver.

| Question | Main evidence |
| --- | --- |
| RQ1. How faithfully does each formulation represent the engineering problem? | Compare exact engineering solutions with decoded QUBO ground states on tractable cases. |
| RQ2. How reliably do annealers recover feasible, near-optimal designs? | Compare feasibility, mass gaps and runtime against random sampling and local search. |
| RQ3. How sensitive are solutions to precision and perturbations? | Measure changes under quantization, noise, slack resolution and penalty variation. |
| RQ4. How do resource estimates scale? | Track logical connectivity and repeated offline embeddings on Pegasus and Zephyr. |

## Engineering model

Minimize mass subject to a prescribed stiffness band. For each bar i, select exactly one retained circular area A_k using binary variables x_ik. Screen sizes for axial stress and, in compression, column buckling (Euler, or the Johnson curve for stocky struts) under documented end conditions. Reject unstable geometries and flag bars with no admissible size.

For a determinate truss the real and unit-load axial forces F_i and f_i are independent of area. Measure the work-conjugate displacement of the applied loads, (P · u)/P: along the load for a point load, the mean top-node deflection for equal nodal forces. With positive load magnitude P and displacement δ,

```
m = Σ_i Σ_k ρ L_i A_k x_ik
δ = Σ_i Σ_k [F_i f_i L_i / (E A_k)] x_ik
K = P / δ                  δ* = P / K*
L = δ* / (1 + t)           U = δ* / (1 − t)
L ≤ δ ≤ U                  Σ_k x_ik = 1 for each bar
```

The reciprocal bounds enforce relative stiffness tolerance t. For a representative specimen, document height H, reference area including thickness, supports and loading before using K* = E_target A_ref / H. This is a structural proxy with no clinical performance claim.

Independently assemble the global stiffness matrix, solve the restrained system and compare displacements, reactions and member forces. Verify representative cases in ANSYS.

## Execution budget

| Phase | Deliverable | Hours |
| --- | --- | ---: |
| 0 | Literature check, triangle and small pilot, exact references, four formulations, pilot runs and protocol freeze | 25 |
| 1 | Generate and validate benchmark instances | 12 |
| 2 | Compare solvers on locked instances | 15 |
| 3 | Evaluate numerical robustness | 12 |
| 4 | Estimate embedding resources | 10 |
| 5 | Verify in ANSYS and analyze results | 12 |
| 6 | Write the 6–8 page paper | 18 |
| 7 | Prepare README and lightweight interactive visualization | 10 |
| | **Total** | **114** |

Phase 0 allocates 4 hours to literature and inputs, 5 to mechanics, 3 to engineering references, 6 to QUBO implementation, 4 to verification and 3 to timing and protocol freeze. If needed, move up to five hours from Phase 7 visualization to Phase 0. Keep the 114-hour total and protect validation.

Start with the [triangle regression test](EXPERIMENT_PROTOCOL.md#triangle-regression-test). Freeze the protocol before evaluating benchmark instances.

## Implementation outline

Use Python with NumPy for mechanics, Gurobi or PuLP/CBC for the engineering MILP, dimod for QUBOs, dwave-samplers for simulated annealing, OpenJij for simulated quantum annealing and minorminer for embedding. Keep geometry definitions, solver configurations, raw samples, analysis scripts and regression tests separately versioned or linked by immutable identifiers.

For exact QUBO checks, prefer Gurobi when available. Test access early. PuLP/CBC can solve a linearized model with auxiliary product variables. Small pilots can also use certified enumeration as described in the [protocol](EXPERIMENT_PROTOCOL.md#exact-verification).

## Literature starting points

Verify the research gap and bibliographic details during Phase 0 before making novelty claims.

Background and literature review: [Quantum annealing for bone-matching lattices: gap and literature review](https://claude.ai/artifact/Sr4GBjyHvZNCgvYB5XbNRu)

- Nguyen, Kuci, Rasquin and Noels (2025), hybrid classical–quantum annealing truss
  optimisation: https://arxiv.org/abs/2502.19570
- Sukulthanasorn et al. (2024), topology optimization with quantum annealing:
  https://arxiv.org/abs/2406.18833
- Wils and Chen (2023), symbolic approach to discrete structural optimization with
  quantum annealing: https://arxiv.org/abs/2307.00153
- Nakano, Nishiguchi and Kato, a QUBO formulation for multi-material topology
  optimization with quantum annealing, International Journal for Numerical Methods in
  Engineering 127(16), e70405 (listed at https://amplify.fixstars.com/en/resources/papers)
- Montañez-Barrera et al. (2022), unbalanced penalization:
  https://arxiv.org/abs/2211.13914
- Kitai et al. (2020), metamaterial design with quantum annealing and factorization
  machines (FMQA): https://dx.doi.org/10.1103/PhysRevResearch.2.013319
- Safavi et al. (2023), porous implant designs to reduce stress shielding, systematic
  review: https://link.springer.com/article/10.1186/s13018-022-03492-9
