# Research scope v1.0

Frozen 14 December 2026. The [plan](PLAN.md) defines RQ1–RQ4. The [experimental protocol](EXPERIMENT_PROTOCOL.md) remains provisional through Phase 0.

## Boundaries

- Aim for an undergraduate research study and a portfolio demonstration within 100–120 hours.
- Use linear elastic, small-displacement, statically determinate 2D pin-jointed trusses under one static compression load case. Use discrete circular Ti-6Al-4V struts, allowable stress and simplified compression buckling checks.
- Minimize mass within ±10% stiffness. Use ±5% and ±20% for sensitivity checks.
- Compare Q1 centred squared error, Q2 two-sided binary slack, Q3 shifted squared error and Q4 single bounded binary slack. Treat Q1 and Q3 as related penalties.
- Use enumeration, engineering MILP, exact QUBO optimization on tractable cases, random valid designs, local search, simulated annealing and simulated quantum annealing.
- Estimate hardware resources offline. Neither hardware access nor publication is required. No speedup claim.

## Completion checklist

- [ ] Validate analytical mechanics against independent Python FEA and ANSYS.
- [ ] Verify all four formulations, including invalid binary assignments.
- [ ] Archive exact engineering references and solver certificates or bounds.
- [ ] Reproduce solver comparisons from saved configurations and seeds.
- [ ] Report precision, perturbation and embedding experiments.
- [ ] Answer all four questions, including negative findings and limitations.
- [ ] Deliver a 6–8 page paper, README and lightweight interactive view of geometry, deformation, stress and design trade-offs.

## Change control

Keep the four questions fixed. Add a solver only to replace an unusable one. Offset any extra experimental dimension by reducing another. Review any expansion exceeding five hours with the owner. Route extensions to [future work](FUTURE_WORK.md).

Document corrections and affected results. After protocol freeze, obtain owner approval for protocol changes and record the rationale, revision and rerun requirements. Keep original results identifiable. Close the project when the checklist is complete.
