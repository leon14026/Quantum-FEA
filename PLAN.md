# Quantum-FEA plan: how close can a quantum annealer get to a bone stiffness target?

Status: plan only. No code yet.

Background and literature review: [Quantum annealing for bone-matching lattices: gap and literature review](https://claude.ai/artifact/Sr4GBjyHvZNCgvYB5XbNRu)

## 1. The idea in one paragraph

Metal implants are far stiffer than bone, so the bone around them carries less load
and weakens (stress shielding). A 3D-printed lattice can be tuned to match bone
stiffness, but printers only make certain strut thicknesses, so choosing the struts
is a discrete (pick-from-a-list) problem. Quantum annealers are built for exactly this
kind of yes/no choice problem. Published quantum structural work only minimizes
weight or flexibility; none was found that aims at a stiffness *target*, and none
looks at implants. This project tests, on small 2D trusses, how close an annealer can
reliably get to a bone stiffness target, and which way of writing the problem works best.

The goal is a small, interesting finding that points to further research, not a
speedup claim. Classical solvers will be faster on every case here.

## 2. Research question

**How close to a bone stiffness target can a quantum annealer reliably get, and which
encoding of that target gets closest per qubit?**

Possible findings that would each be worth reporting:

- **A precision ceiling:** the annealer gets within about X% of the target and no
  closer, whatever the settings.
- **A clear winner:** one encoding lands in the target band far more often per qubit.
- **A surprise:** the simplest-looking encoding does worse on hardware, for example
  because many designs nearly tie.

## 3. Terms used here

- **Qubit:** the quantum version of a bit. On an annealer, one yes/no variable needs
  at least one qubit.
- **Quantum annealer (D-Wave):** hardware that searches for the lowest-cost answer to
  a yes/no optimization problem.
- **QUBO:** quadratic unconstrained binary optimization. Every variable is 0 or 1,
  and you minimize one score made of single terms and pair terms. Annealers only
  accept problems in this form.
- **Penalty:** an extra term in the score that makes rule-breaking designs expensive.
- **Slack variable:** extra yes/no variables used to turn a "less than" rule into
  something a QUBO can hold. They cost qubits.
- **Embedding / chain:** the hardware's qubits are not all connected, so one problem
  variable may need a chain of several physical qubits. A **chain break** is when
  those qubits disagree, which spoils the answer.
- **Simulated annealing (SA):** a classical algorithm that mimics annealing on a
  normal computer. It is the fair classical rival and the free test bed.
- **Statically determinate truss:** a truss whose bar forces come from equilibrium
  alone, so they do not change when bar sizes change.

## 4. The engineering model

- 2D pin-jointed trusses, statically determinate, one load case to start.
- Each bar picks one cross-section from a printable catalogue of k sizes.
- Variables: `x[i,k] = 1` if bar i uses size k.
- Deflection at the loaded node, by the unit load method:

  `δ = Σ_i F_i f_i L_i / (E A_i)`

  where `F_i` is the bar force from the real load, `f_i` from a unit load at the
  measured point, `L_i` the length, `E` the modulus and `A_i` the chosen area.
  Because forces do not depend on sizes, this is linear in the choices:

  `δ = Σ_i Σ_k c[i,k] x[i,k]`, with `c[i,k] = F_i f_i L_i / (E A_k)`.

- Stiffness `K = P / δ`. The bone target is set as a target deflection `δ*`, and the
  goal is `δ` within ±10% of `δ*`.
- Stress check: any size that would overstress a bar is removed from that bar's
  catalogue before encoding.
- Mass: `m = Σ_i Σ_k ρ L_i A_k x[i,k]`, kept as a secondary objective (lighter is
  better once the target is met).

## 5. The three encodings compared

All three include a one-hot penalty so each bar gets exactly one size:
`λ1 Σ_i (Σ_k x[i,k] − 1)²`.

1. **Squared error to the target** (no extra variables)

   `H = λt (Σ c x − δ*)² + λm Σ m x + one-hot`

2. **Band as two limits with slack variables** (the standard approach in D-Wave Ocean
   and Qiskit): `0.9 δ* ≤ δ ≤ 1.1 δ*`, each side turned into an equality with binary
   slack variables, plus `λm Σ m x`.
3. **Unbalanced penalization** (slack-free penalty for limits,
   [Montañez-Barrera et al.](https://arxiv.org/abs/2211.13914)), applied to both
   sides of the band, plus `λm Σ m x`.

Penalty weights (λ) are the fiddly part. Fairness rule: every encoding gets the
same tuning budget (same number of SA trial runs to pick its λs), fixed before
results are compared.

## 6. Test cases

| Case | Bars | Sizes per bar | Ground truth |
| --- | --- | --- | --- |
| Small | 6 | 2–4 | Brute force (every design checked) |
| Medium | 12 | 4 | Exact MILP solver |
| Large | 20 | 4 | Exact MILP solver |

MILP = mixed-integer linear programming. Because deflection and mass are both linear
in the choices, the "lightest design inside the band" is an exact MILP that a free
solver (CBC via PuLP, or OR-Tools) solves quickly. That gives the true answer for
every case.

## 7. What gets measured

For every encoding × truss size × solver:

- Logical qubits (problem variables, including slack).
- Physical qubits and longest chain after embedding (D-Wave only).
- Chain-break fraction (D-Wave only).
- Share of samples that land in the ±10% band.
- Distance from target: `|δ − δ*| / δ*`, best and median.
- Mass of the best in-band design vs the exact optimum.

**Headline plot:** distance from the target against truss size, one line per
encoding, SA and D-Wave side by side.

## 8. Phases

1. **Truss solver.** NumPy code for bar forces and deflection. Check one case by hand
   and, optionally, once in ANSYS.
2. **Exact answers.** Brute force for 6 bars, MILP for 12 and 20.
3. **Encodings.** Build all three QUBOs with `dimod`. Check: for the 6-bar case,
   evaluate every design's QUBO energy and confirm the lowest-energy valid design
   matches the brute-force answer.
4. **Simulated annealing runs.** Tune λs under the fixed budget, then run every case
   with the same number of reads. Record every metric. This phase answers most of
   the question for free.
5. **D-Wave session.** Sign up for Leap only once phase 4 is done (the free trial is
   about 1 minute of QPU time and expires a month after signup). Pre-pick the most
   informative cases, run them in one planned session, save every raw sample.
6. **Write-up.** 3–4 page note: setup, headline plot, the finding, what to test next.

**Stretch goals (only if time allows)**

- An indeterminate lattice cell, where forces depend on sizes, using FMQA (a learned
  QUBO surrogate refitted from simulation results) with SA as the solver.
- QAOA (the gate-based version) on the 6-bar case in a simulator, plus one run on
  IBM's free tier, to see how noise compares.
- Two load cases (compression and bending), which stays a QUBO.

Timeline: not set yet.

## 9. Tools

All Python.

| Job | Package |
| --- | --- |
| Truss maths | `numpy` |
| Exact solver | `pulp` (CBC) or `ortools` |
| QUBO building | `dimod` |
| Simulated annealing | `dwave-samplers` |
| Real annealer | `dwave-system` + a Leap account |
| Plots | `matplotlib` |
| Optional QAOA | `qiskit`, `qiskit-aer`, `qiskit-optimization` |

## 10. Planned repo layout

```
quantum-fea/
  PLAN.md
  README.md            (later)
  qfea/
    truss.py           geometry, forces, deflection
    catalogue.py       printable sizes, stress filtering
    exact.py           brute force + MILP
    encodings.py       the three QUBOs
    run_sa.py          simulated annealing experiments
    run_dwave.py       planned hardware session
    metrics.py
  cases/               truss definitions (6, 12, 20 bars)
  results/             raw samples + summary tables
  notebooks/           plots for the write-up
  tests/
```

## 11. Honest limits

- No speedup claim. Exact classical solvers handle every case here quickly; the
  finding is about how well annealers handle stiffness targets, not speed.
- The squared target still links every strut to every other, so embedding stays the
  bottleneck as trusses grow.
- Real implant lattices are 3D, statically indeterminate and limited by fatigue;
  none of that is captured.
- The free D-Wave time allows only a small number of hardware runs.

## 12. Open questions to settle before coding

- Target stiffness: which bone (cancellous or cortical), and how it maps to a target
  deflection for a 2D truss cell.
- Material (Ti-6Al-4V assumed) and the strut-size catalogue (printable diameters).
- Truss geometries for the 6, 12 and 20-bar cases.
- Band width: is ±10% right, or test several (±5%, ±10%, ±20%)?
- Timeline and how many hours a week.

## 13. Key references

- Nguyen, Kuci, Rasquin and Noels (2025), hybrid classical–quantum annealing truss
  optimisation: https://arxiv.org/abs/2502.19570
- Sukulthanasorn et al. (2024), topology optimization with quantum annealing:
  https://arxiv.org/abs/2406.18833
- Wils and Chen (2023), symbolic approach to discrete structural optimization with
  quantum annealing: https://arxiv.org/abs/2307.00153
- Montañez-Barrera et al. (2022), unbalanced penalization:
  https://arxiv.org/abs/2211.13914
- Kitai et al. (2020), metamaterial design with quantum annealing and factorization
  machines (FMQA): https://dx.doi.org/10.1103/PhysRevResearch.2.013319
- Safavi et al. (2023), porous implant designs to reduce stress shielding, systematic
  review: https://link.springer.com/article/10.1186/s13018-022-03492-9
