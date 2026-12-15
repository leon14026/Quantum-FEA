# Phase 0 log

Working notes for Phase 0 (see [EXPERIMENT_PROTOCOL.md](../EXPERIMENT_PROTOCOL.md)). The protocol is **not frozen**. Nothing here is a benchmark result.

## How to reproduce

```
pip install -r requirements.txt
python scripts/build_cases.py       # regenerates cases/pilot7.json from the inputs
python -m pytest                    # 39 tests, about 8 s
python scripts/phase0_checks.py     # writes results/phase0/checks.json
```

Checked on Python 3.13 with the versions pinned in `requirements.txt`.

## Exit checklist status

| Item | Status |
| --- | --- |
| Cite a named bone reference, modulus, loading direction and specimen dimensions | Done in `inputs/engineering_v1.json`; the 344 MPa mean still needs checking against the original table |
| Verify literature gap, engineering inputs and geometry rules | Inputs done; literature gap and geometry rules open |
| Triangle regression test | Done |
| Independent FEA agreement | Done for triangle and pilot; ANSYS still to do |
| Enumeration vs MILP | Done (CBC and Gurobi agree with enumeration) |
| QUBO energies vs direct formulas, including offsets | Done for Q1, Q2, Q3a, Q3b, Q4 |
| Unrestricted search for invalid and tied minima | Done on the triangle; certified on the pilot |
| Slack precision checks | Bounds verified; slack depth and mass threshold g not yet chosen |
| Pilot difficulty varies; timing projection; fallback decision | Not started |
| Lock instance split, parameters, metrics, compute limits | Not started |

## Decisions

| Date | Decision | By |
| --- | --- | --- |
| 2026-12-14 | Cancellous (spongy) bone as the reference | Owner |
| 2026-12-14 | Vertebral body, on-axis modulus 344 MPa; Ti-6Al-4V ELI (LPBF), E 110 GPa, density 4.43 g/cm³, yield 760 MPa; safety factor 1.5 on stress and buckling, pinned ends; struts 0.4, 0.5, 0.6, 0.8 mm; specimen 10 × 10 mm | Owner |
| 2026-12-14 | Design load from peak physiological strain 0.3%, not bone yield strain 0.85% (see below) | Owner |
| 2026-12-14 | One planar truss represents the whole 10 × 10 × 10 mm cube (depth 10 mm, not 5 mm) | Owner |
| 2026-12-14 | Lower-modulus materials recorded in FUTURE_WORK.md, not in v1 | Owner |

Sources and caveats for every value are in [`inputs/engineering_v1.json`](../inputs/engineering_v1.json).

### Why the design load is not the bone's yield load

A truss exactly as stiff as the bone strains about as much as the bone under the same load. At bone yield (about 0.85% strain), the struts would strain about 0.85%, but Ti-6Al-4V allows only 760 / 1.5 / 110,000 = 0.46%. Every design soft enough to match the bone then fails the stress or buckling screen; on the pilot, none was feasible (`tests/test_inputs.py` keeps this as a test). Peak physiological strain (0.2–0.3% in long bones) is used instead, taking 0.3%.

### Why the depth is 10 mm

With a 5 mm depth the bone target (1,720 N/mm) sat at or below the softest screened pilot design, so the lightest design was trivially "every strut at its thinnest". With 10 mm the target is 3,440 N/mm, about 20% into the reachable range.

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
| `qfea/truss.py` | Geometry, equilibrium matrix, determinacy and rank checks, unit load deflection |
| `qfea/fea.py` | Independent direct-stiffness solver (never uses the equilibrium matrix) |
| `qfea/catalogue.py` | Circular areas, stress and Euler buckling screening |
| `qfea/inputs.py` | Approved inputs, derived K* and load, scaling a shape to the specimen |
| `qfea/problem.py` | Instance: catalogue, target K*, tolerance t, normalized coefficients |
| `qfea/exact.py` | Enumeration and MILP (CBC via PuLP, Gurobi) for the lightest design in the band |
| `qfea/qubo.py` | Q1, Q2, Q3 (any centre), Q4 as dimod models; decoding; direct objective |
| `qfea/verify.py` | Brute force, certified valid-only minimum, Gurobi and linearized CBC exact QUBO minima, energy checks |
| `qfea/solvers.py` | Seeded wrappers for simulated annealing (dwave-samplers) and simulated quantum annealing (OpenJij) |

## Conventions and tolerances

- Units: mm, N, MPa, g. Bar forces are positive in tension. Displacement is measured at the load node along the load.
- Normalized deflection z = δ/δ*, with δ* = P/K*. The band K*(1 ± t) becomes l = 1/(1+t) ≤ z ≤ u = 1/(1−t).
- With a single load measured along itself, every deflection coefficient F_i f_i L_i/(E A) equals F_i² L_i/(P E A) ≥ 0.
- Designs are tuples of catalogue indices, one per bar.
- m_ref defaults to the mass of the heaviest valid design.
- Ties: relative 1e-9 for engineering objectives, absolute 1e-9 for QUBO energies.
- MILP results count as certified when the relative gap is at most 1e-9. CBC reports "GapLimit" with gaps around 1e-14; the `certified` flag records that these are optimal.
- Rank tolerance for determinacy: 1e-9.

## Test cases

**Triangle** (`cases/triangle.json`, nondimensional): the protocol's regression test. 5 of 27 designs pass; the lightest is areas (2, 2, 2) at mass 9.65685; the closest stiffness is (4, 1, 4) and (4, 4, 1) at deflection 1.00888. The unit load method, the independent FEA and the closed form δ = 0.5/A_base + (1/A_left + 1/A_right)/√2 agree for all 27 designs.

**Seven-bar pilot** (`cases/pilot7.json`, real units, generated by `scripts/build_cases.py`):

- Splayed two-panel tower stretched to 10 × 10 mm: nodes (−5, 0), (5, 0), (−3.33, 5.56), (3.33, 5.56), (0.83, 10) mm; pin at node 0, vertical roller at node 1; 103.2 N downward at the apex.
- A symmetric tower was rejected because two bars carried zero force under a vertical load. Here the smallest bar force is 7.8 N.
- Screening removes the 0.4 mm size from the four most compressed bars: 5,184 admissible designs, of which 2,069 (40%) are feasible.
- Lightest feasible design: 0.4, 0.5, 0.6, 0.4, 0.4, 0.5, 0.6 mm, mass 0.0389 g, stiffness 3,096 N/mm (just inside the flexible edge of the band). CBC, Gurobi and the independent FEA agree.

**Superseded nondimensional pilot** (`cases/pilot7_nondim.json`): the same shape without units or screening, kept for the record.

## Implementation notes

- PuLP 4 ships CBC as the optional `pulp[cbc]` extra, run through `COIN_CMD`; its solve statistics expose CBC's bound and gap, which are saved.
- Gurobi's free size-limited licence (bundled with `pip install gurobipy`) solved a 40-variable binary quadratic model and refused a 2,500-variable model. The engineering MILPs for every planned size fit within the limit.
- OpenJij's C++ core rejects mixed tuple labels, so `qfea/solvers.py` relabels models to integers and maps samples back.

## Pilot observation: how hard the penalty is to calibrate depends on near misses

For the slack formulations, a lighter design outside the band beats the true optimum unless the target weight exceeds roughly

    (mass it saves / m_ref) / (how far it misses the band in z)^2

so one lighter design that only just misses the band can demand a very large weight.

| Pilot | Closest lighter miss | Weight needed | Q2 and Q4 exact minima |
| --- | --- | --- | --- |
| Nondimensional | 4.4% lighter, misses by 0.004 in z | > 1,100 | Infeasible below a weight of 1,600; optimal only at 1,600+ with 7 slack bits |
| Real units | 5.7% lighter, misses by 0.105 in z | > 2 | Optimal at every weight (50–3,200) and slack depth (3, 5, 7 bits) tested |

The earlier warning sign therefore came from one near-miss design in the nondimensional pilot, not from the formulations themselves. Calibration difficulty is an instance property worth measuring for every benchmark instance (for example, the smallest band miss among lighter designs). This is a calibration input, not a result.

Uncalibrated smoke runs on the nondimensional pilot (weight 1,600, 7 bits, 100 reads, 1,000 sweeps, default schedules) found no true optimum with either sampler. Schedules and budgets are not tuned yet, so this says nothing about the solvers.

## Decisions still needed from the owner

1. Geometry generation rules for the 7, 13, 25 and 49-bar instances (cell size, shapes, supports, how to vary five geometries per size).
2. Normalized mass threshold g for the slack precision rule.
3. Compute window and hardware for the timing pilot.
