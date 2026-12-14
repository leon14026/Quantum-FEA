# Quantum-FEA plan: encoding a bone stiffness target for annealing-style solvers

Status: plan only. No code yet.

Background and literature review: [Quantum annealing for bone-matching lattices: gap and literature review](https://claude.ai/artifact/Sr4GBjyHvZNCgvYB5XbNRu)

## 1. The idea in one paragraph

Metal implants are far stiffer than bone, so the bone around them carries less load
and weakens (stress shielding). A 3D-printed lattice can be tuned to match bone
stiffness, but printers only make certain strut thicknesses, so choosing the struts
is a discrete (pick-from-a-list) problem. Quantum annealers and the
"quantum-inspired" solvers built after them are designed for exactly this kind of
yes/no choice problem. Published quantum structural work only minimizes weight or
flexibility; none was found that aims at a stiffness *target*, and none looks at
implants. This project tests, on 2D trusses, which way of writing a bone stiffness
target is easiest for annealing-style solvers, and what each way would cost on a
real quantum annealer.

The goal is a small, interesting finding that points to further research, not a
speedup claim. Exact classical solvers will be faster on every case here.

## 2. Research question

**Which way of encoding a bone stiffness target is easiest for annealing-style
solvers, and what would each encoding cost on a real quantum annealer?**

Three parts, all testable with free tools:

1. **Encoding contest.** Compare three encodings across several annealing-style
   solvers. If one encoding wins on all of them, the advantage comes from how the
   problem is written, not from one solver.
2. **Hardware cost.** Embed each encoding offline onto D-Wave's real chip layouts
   and report physical qubits and chain lengths.
3. **Precision test.** Add small random errors to the QUBO numbers, as real hardware
   does, and measure how quickly each encoding stops landing in the target band.

Findings that would each be worth reporting:

- **A clear winner:** one encoding lands in the band far more often, on every solver.
- **A noise threshold:** one encoding keeps working at error levels that break the others.
- **A surprise:** the simplest-looking encoding does worse, for example because many
  designs nearly tie.

How to describe the work honestly: tested with classical simulations of quantum
annealing and quantum-inspired solvers, with hardware cost estimated from D-Wave's
real chip layouts. Real quantum hardware is an optional check (section 10).

## 3. Terms used here

- **Qubit:** the quantum version of a bit. On an annealer, one yes/no variable needs
  at least one qubit.
- **Quantum annealer (D-Wave):** hardware that searches for the lowest-cost answer to
  a yes/no optimization problem.
- **QUBO:** quadratic unconstrained binary optimization. Every variable is 0 or 1,
  and you minimize one score made of single terms and pair terms. Annealers and
  quantum-inspired solvers accept problems in this form.
- **Penalty:** an extra term in the score that makes rule-breaking designs expensive.
- **Slack variable:** extra yes/no variables used to turn a "less than" rule into
  something a QUBO can hold. They cost qubits.
- **Embedding / chain:** the hardware's qubits are not all connected, so one problem
  variable may need a chain of several physical qubits. Pegasus and Zephyr are the
  chip layouts of D-Wave's Advantage and Advantage2 machines.
- **Simulated annealing (SA):** a classical algorithm that mimics slowly cooling a
  material to find low-energy states. The standard classical rival.
- **Simulated quantum annealing (SQA):** a classical simulation of the quantum physics
  of annealing. The closest stand-in for a quantum annealer without one.
- **Simulated bifurcation (SB):** a quantum-inspired algorithm (from Toshiba) that
  follows a simulated physical system as it settles into low-energy states.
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
3. **One-sided unbalanced penalization** (slack-free,
   [Montañez-Barrera et al.](https://arxiv.org/abs/2211.13914)): only the upper limit
   `δ ≤ 1.1 δ*` is encoded, plus `λm Σ m x`. Lighter designs are more flexible, so the
   mass term pushes designs toward that limit by itself. The lower limit is checked
   after solving.

Why encoding 3 is one-sided: unbalanced penalization approximates each limit with a
linear term plus a squared term in `δ`. Applied to both edges of a band, the two
add up to a single squared error to some centre point. With equal weights that centre
is `δ*`, which is exactly encoding 1, so a two-sided version would not be a distinct
method.

Penalty weights (λ) are the fiddly part. Fairness rules, fixed before any results:

- Every encoding gets the same tuning budget (same number of trial runs to pick its λs).
- Every solver gets the same small compute budget per problem (fixed number of reads
  and sweeps), so differences between encodings can show.
- Seeds are recorded so every run can be repeated.

## 6. Test cases

| Case | Bars | Sizes per bar | Ground truth |
| --- | --- | --- | --- |
| Triangle (regression test) | 3 | 3 | Brute force, known answers below |
| Small | 6 | 2–4 | Brute force |
| Medium | 12 | 4 | Exact solver |
| Large | 24 | 4 | Exact solver |
| Stress test | 48 | 4 | Exact solver |

The larger cases exist so the solvers start to struggle under the fixed budget. If
every solver finds the best design every time, all encodings tie and there is nothing
to report.

**Exact solver.** Because deflection and mass are both linear in the choices, "the
lightest design inside the band" and "the design closest to the target" are both
exact integer programs. Gurobi (free academic licence) solves them quickly; PuLP with
the free CBC solver is the fallback.

### Triangle regression test

A hand-checkable first test. Nodes (−1, 0), (1, 0), (0, 1). Pin at the left node,
vertical roller at the right node, unit downward load at the apex. E = ρ = 1, bar
areas from {1, 2, 4}, band [0.9, 1.1] (so `δ* = 1`), no stress filter. Bar order:
base, left, right.

| Design | Deflection | Mass | Note |
| --- | --- | --- | --- |
| (2, 2, 2) | 0.95711 | 9.65685 | Lightest in band |
| (1, 2, 4), (1, 4, 2) | 1.03033 | 10.48528 | In band |
| (4, 1, 4), (4, 4, 1) | 1.00888 | 15.07107 | Closest to target |

5 of the 27 designs land in the band. Expected answers:

- Encodings 2 and 3 (lightest in band): (2, 2, 2).
- Encoding 1 with a very small mass weight (closest to target): (4, 1, 4) or (4, 4, 1).

If "closest" and "lightest" return the same design, something is wrong. This is also
the two-bar rounding example in miniature: the closest design is lopsided.

## 7. Solvers

| Solver | Type | Access |
| --- | --- | --- |
| Brute force / Gurobi / PuLP | Exact, ground truth | Free (Gurobi academic licence) |
| Simulated annealing (`dwave-samplers`) | Classical baseline | Free, open source |
| Simulated quantum annealing (OpenJij `SQASampler`) | Classical simulation of quantum annealing | Free, open source |
| Simulated bifurcation (`simulated-bifurcation`) | Quantum-inspired | Free, open source |
| Fixstars Amplify AE | GPU annealing, cloud | Free token for academic use |

## 8. What gets measured

For every encoding × truss size × solver:

- Logical variables (including slack).
- Share of samples that land in the ±10% band.
- Distance from target: `|δ − δ*| / δ*`, best and median.
- Mass of the best in-band design vs the exact optimum.

For every encoding × truss size, offline (no hardware needed):

- Physical qubits and longest chain after embedding on Pegasus and Zephyr graphs
  (`minorminer` + `dwave_networkx`).

For the precision test:

- Scale each QUBO to a fixed coefficient range, add random relative error of size σ
  (sweep, for example 0.5%, 1%, 2%, 5%), re-solve, and record the in-band share.
- Report the largest σ at which each encoding still lands in the band at least half
  the time.

**Headline plots**

1. In-band share against truss size: one line per encoding, one panel per solver.
2. Physical qubits against truss size: one line per encoding.
3. In-band share against noise level σ: one line per encoding.

## 9. Phases

1. **Truss solver.** NumPy code for bar forces and deflection. Pass the triangle test.
   Check one larger case by hand or once in ANSYS.
2. **Exact answers.** Brute force for 3 and 6 bars, exact solver for 12, 24 and 48.
3. **Encodings.** Build all three QUBOs with `dimod`. Check: for the triangle and 6-bar
   cases, evaluate every design's QUBO energy and confirm the lowest-energy valid
   design matches the brute-force answer.
4. **Encoding contest.** Tune λs under the fixed budget, then run every encoding on
   every solver at every size. Record every metric.
5. **Hardware cost.** Offline embedding on Pegasus and Zephyr.
6. **Precision test.** Noise sweep on the most informative sizes.
7. **Write-up.** 3–4 page note: setup, headline plots, the finding, what to test next.

Timeline: not set yet.

## 10. Real quantum hardware (optional)

The main experiment needs no quantum hardware. These routes are for an optional check.

- **D-Wave.** Since January 2025, self sign-up Trial and Developer accounts cannot use
  API tokens, so they cannot submit their own problems, only demos
  ([release notes](https://docs.dwavequantum.com/projects/leap_sapi/en/latest/release_notes.html)).
  The route is the Leap Quantum LaunchPad: a selective, free 3-month trial for
  accepted applicants, asking for a research abstract and a QPU-time plan. Apply once
  phases 4–6 have results, ideally with a professor's backing.
- **Fujitsu Digital Annealer.** UofT hosts the Fujitsu Co-Creation Research
  Laboratory; access would come through a professor in that lab.
- **Gate-based hardware (for a QAOA side test on the 6-bar case):** IBM Open Plan
  (10 minutes a month, with a one-time 180-minute bonus for eligible users), Quantum
  Inspire (TU Delft, free, account approved by a person), IQM Resonance Starter (up to
  30 credits a month) and Open Quantum via qBraid ($50 free credits, refreshed every
  90 days).
- **Closed:** Azure Quantum credits ended on 1 June 2025.

**Stretch goals (only if time allows)**

- An indeterminate lattice cell, where forces depend on sizes, using FMQA (a learned
  QUBO surrogate refitted from simulation results).
- QAOA (gate-based optimization) on the 6-bar case: simulator first, then one of the
  free gate-based platforms above.
- Two load cases (compression and bending), which stays a QUBO.

## 11. Tools

All Python.

| Job | Package |
| --- | --- |
| Truss maths | `numpy` |
| Exact solver | `gurobipy` (academic licence, activate once on the UofT network), fallback `pulp` |
| QUBO building | `dimod` |
| Simulated annealing | `dwave-samplers` |
| Simulated quantum annealing | `openjij` |
| Simulated bifurcation | `simulated-bifurcation` (PyTorch) |
| Fixstars Amplify AE | `amplify` + free API token |
| Offline embedding | `minorminer`, `dwave_networkx` |
| Plots | `matplotlib` |
| Optional QAOA | `qiskit`, `qiskit-aer`, `qiskit-optimization` |

## 12. Planned repo layout

```
quantum-fea/
  PLAN.md
  README.md            (later)
  qfea/
    truss.py           geometry, forces, deflection
    catalogue.py       printable sizes, stress filtering
    exact.py           brute force + integer programs
    encodings.py       the three QUBOs
    solvers.py         SA, SQA, SB, Amplify wrappers with a shared budget
    embedding.py       offline Pegasus / Zephyr embedding
    noise.py           precision test
    metrics.py
  cases/               truss definitions (3, 6, 12, 24, 48 bars)
  results/             raw samples + summary tables
  notebooks/           plots for the write-up
  tests/               triangle regression test first
```

## 13. Honest limits

- No speedup claim. Exact classical solvers handle every case here quickly; the
  finding is about how encodings behave, not speed.
- No real quantum annealer in the main experiment. SQA and quantum-inspired solvers
  are stand-ins, and offline embedding gives hardware cost, not hardware results.
- The noise model is simplified; real hardware errors are more complex.
- The squared target links every strut to every other, so embedding stays the
  bottleneck as trusses grow.
- Real implant lattices are 3D, statically indeterminate and limited by fatigue;
  none of that is captured.

## 14. Open questions to settle before coding

- Target stiffness: which bone (cancellous or cortical), and how it maps to a target
  deflection for a 2D truss cell.
- Material (Ti-6Al-4V assumed) and the strut-size catalogue (printable diameters).
- Truss geometries for the 6, 12, 24 and 48-bar cases.
- Band width: is ±10% right, or test several (±5%, ±10%, ±20%)?
- Compute budget per solver run (reads and sweeps).
- Timeline and how many hours a week.

## 15. Key references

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
- D-Wave Leap release notes on trial access:
  https://docs.dwavequantum.com/projects/leap_sapi/en/latest/release_notes.html
