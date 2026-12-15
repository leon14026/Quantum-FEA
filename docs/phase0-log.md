# Phase 0 log

Working notes for Phase 0 (see [EXPERIMENT_PROTOCOL.md](../EXPERIMENT_PROTOCOL.md)). The protocol is **not frozen**. Nothing here is a benchmark result.

## How to reproduce

```
pip install -r requirements.txt
python -m pytest            # 35 tests, about 12 s
python scripts/phase0_checks.py   # writes results/phase0/checks.json
```

Checked on Python 3.13 with the versions pinned in `requirements.txt`.

## Exit checklist status

| Item | Status |
| --- | --- |
| Cite a named bone reference, modulus, loading direction and specimen dimensions | **Open: needs owner decision** |
| Verify literature gap, engineering inputs and geometry rules | Open: inputs and geometry rules need owner decision |
| Triangle regression test | Done |
| Independent FEA agreement | Done for triangle and seven-bar pilot; ANSYS still to do |
| Enumeration vs MILP | Done (CBC and Gurobi agree with enumeration) |
| QUBO energies vs direct formulas, including offsets | Done for Q1, Q2, Q3a, Q3b, Q4 |
| Unrestricted search for invalid and tied minima | Done on the triangle; certified on the pilot |
| Slack precision checks | Bounds verified; slack depth not yet chosen |
| Pilot difficulty varies; timing projection; fallback decision | Not started |
| Lock instance split, parameters, metrics, compute limits | Not started |

## What exists

| Module | Purpose |
| --- | --- |
| `qfea/truss.py` | Geometry, equilibrium matrix, determinacy and rank checks, unit load deflection |
| `qfea/fea.py` | Independent direct-stiffness solver (never uses the equilibrium matrix) |
| `qfea/catalogue.py` | Circular areas, stress and Euler buckling screening |
| `qfea/problem.py` | Instance: catalogue, target K*, tolerance t, normalized coefficients |
| `qfea/exact.py` | Enumeration and MILP (CBC via PuLP, Gurobi) for the lightest design in the band |
| `qfea/qubo.py` | Q1, Q2, Q3 (any centre), Q4 as dimod models; decoding; direct objective |
| `qfea/verify.py` | Brute force, certified valid-only minimum, Gurobi and linearized CBC exact QUBO minima, energy checks |
| `qfea/solvers.py` | Seeded wrappers for simulated annealing (dwave-samplers) and simulated quantum annealing (OpenJij) |

## Conventions and tolerances

- Bar forces are positive in tension. Displacement is measured at the load node along the load.
- Normalized deflection z = δ/δ*, with δ* = P/K*. The stiffness band K*(1 ± t) becomes l = 1/(1+t) ≤ z ≤ u = 1/(1−t).
- With a single load measured along itself, every deflection coefficient F_i f_i L_i/(E A) equals F_i² L_i/(P E A) ≥ 0.
- Designs are tuples of catalogue indices, one per bar. For the triangle, indices 0, 1, 2 are areas 1, 2, 4.
- m_ref defaults to the mass of the heaviest valid design.
- Ties: relative 1e-9 for engineering objectives, absolute 1e-9 for QUBO energies.
- MILP results count as certified when the relative gap is at most 1e-9. CBC reports "GapLimit" with gaps around 1e-14; the `certified` flag records that these are optimal.
- Rank tolerance for determinacy: 1e-9.

## Test cases

**Triangle** (`cases/triangle.json`): the protocol's regression test. 5 of 27 designs pass; the lightest is areas (2, 2, 2) at mass 9.65685; the closest stiffness is (4, 1, 4) and (4, 4, 1) at deflection 1.00888. The unit load method, the independent FEA and the closed form δ = 0.5/A_base + (1/A_left + 1/A_right)/√2 agree for all 27 designs.

**Seven-bar pilot** (`cases/pilot7.json`), provisional and nondimensional until engineering inputs are chosen:

- Splayed two-panel tower: nodes (−1.2, 0), (1.2, 0), (−0.8, 1), (0.8, 1), (0.2, 1.8); pin at node 0, vertical roller at node 1; unit downward load at the apex.
- A symmetric tower was rejected because two bars carried zero force under a vertical load, so their sizes would only add mass. The apex offset makes every bar carry force (smallest |F| = 0.093).
- Four diameters 1.0, 1.25, 1.5, 1.75; 4⁷ = 16,384 valid designs.
- Target K* = 0.66, close to the median stiffness of all designs (0.6635). 6,044 designs (37%) are feasible. This is an easy target; difficulty levels are still to be set.

## Implementation notes

- PuLP 4 ships CBC as the optional `pulp[cbc]` extra, run through `COIN_CMD`; its solve statistics now expose CBC's bound and gap, which are saved.
- Gurobi's free size-limited licence (bundled with `pip install gurobipy`) solved a 40-variable binary quadratic model and refused a 2,500-variable model. The engineering MILPs for every planned size fit within the limit. Exact QUBO minima for the pilot (28–38 variables) take under 3 s.
- OpenJij's C++ core rejects mixed tuple labels, so `qfea/solvers.py` relabels models to integers and maps samples back.

## Pilot observation: penalty weight and slack depth

On the pilot, with lam_one = 10 and target weights of 50 (Q4) and 25 (Q2), the certified exact minimum of both slack formulations is an **infeasible** design just outside the band: a lighter design pays only a small squared penalty for a small violation. Scanning the Q4 target weight (Q2 at half weight gave the same outcomes):

| Slack bits | Weight 50–800 | 1600 | 3200 |
| --- | --- | --- | --- |
| 3 | infeasible | infeasible | feasible, not optimal |
| 5 | infeasible | feasible, not optimal | feasible, not optimal |
| 7 | infeasible | **optimal** | **optimal** |

Recovering the true lightest design needs both a large target weight and a fine slack grid. That widens the coefficient range, which is the precision pressure RQ3 is meant to measure. This is a pilot observation for calibration, not a result.

Uncalibrated smoke runs on the pilot (λ = 1600, 7 bits, 100 reads, 1000 sweeps, default schedules) returned no true optimum from either sampler; 31% of simulated annealing reads and 95% of simulated quantum annealing reads were feasible. Schedules and budgets are not tuned yet, so these numbers say nothing about the solvers.

## Decisions needed from the owner

1. Bone reference: cancellous or cortical, the modulus source and loading direction.
2. Specimen dimensions (H, width, thickness) that set K* = E_target A_ref / H.
3. Material property sources for Ti-6Al-4V (E, density, allowable stress) and buckling end conditions.
4. Strut diameter catalogue (four printable diameters).
5. Geometry generation rules for the 7, 13, 25 and 49-bar instances.
6. Normalized mass threshold g for the slack precision rule.
7. Compute window and hardware for the timing pilot.
