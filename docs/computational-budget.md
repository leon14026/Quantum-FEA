# Computational budget

**Pilot geometries and synthetic jobs only.** No evaluation geometry was run and no sample quality was recorded.

This report has two parts:

- **The rc2 budget** (first): every approved component of `configs/experiment-v1.0-rc2.json`, with run counts taken directly from the job enumeration (`qfea.experiment`). The runner and the budget therefore cannot disagree.
- **The PR #3 timing pilot** (below): the measurements most per-run costs still come from, under the rc1 counts. It is kept unchanged as the record of that pilot.

Labels used throughout:

- **Measured:** timed on this machine.
- **Extrapolated:** computed from measured primitives with a stated model.
- **Assumed:** a stated assumption, not measured.
- **Policy bound:** the most the approved policy allows.

## rc2 budget (approved design, 2026-12-18)

Data and scripts: `results/timing/budget_rc2.json` (`scripts/budget_rc2.py`), new measurements in `results/timing/timing_rc2.json` (`scripts/timing_rc2.py`, about 40 s), and the PR #3 data below.

### Summary

| | Optimistic | Expected | Conservative |
| --- | --- | --- | --- |
| Jobs (all experiments) | 71,622 | 71,622 | 71,622 |
| CPU hours, including overhead | 20.8 | 42.5 | 158.7 |
| Wall time, 4 workers (Cursor) | 6.1 h | 14.2 h | 66.1 h |
| 2-hour sessions | 5 (4 + 1 certification) | 8 (7 + 1) | 35 (25 + 10) |
| Peak memory, 4 workers | 0.64 GB | 0.80 GB | 1.28 GB |
| Storage: result records / compressed durable archives | 0.81 GB / about 0.2 GB | same | same |

**Everything approved fits** a few days of 2-hour sessions on 4 cores even in the conservative case. No scope reduction is proposed. The approved fallback ladder in EXPERIMENT_PROTOCOL.md is not needed.

### By experiment (CPU hours, including overhead)

| Experiment | Jobs | Optimistic | Expected | Conservative |
| --- | --- | --- | --- | --- |
| Calibration (pilots) | 22,188 | 6.1 | 11.1 | 33.8 |
| Runtime matching (pilots) | 540 | 0.1 | 0.3 | 0.8 |
| Main: annealers, random sampling, local search A and B, references, encoded minima | 22,140 | 5.2 | 10.0 | 29.6 |
| Bone showcase | 1,134 | 0.3 | 0.6 | 2.0 |
| Schedule check (4,000 sweeps) | 960 | 1.0 | 2.0 | 5.9 |
| Penalty sensitivity | 4,224 | 1.1 | 2.1 | 6.3 |
| Slack precision sweep | 1,584 | 0.4 | 0.8 | 2.5 |
| Band tolerance sensitivity | 2,136 | 0.6 | 1.1 | 3.2 |
| Q3b control | 264 | 0.1 | 0.1 | 0.4 |
| Simulated coefficient perturbations, with 9-bar certification | 16,164 | 5.1 | 11.0 | 66.9 |
| Embedding | 288 | 0.6 | 3.4 | 7.2 |
| Runner (scheduling, claims, checkpoints) | | 0.2 | 0.2 | 0.2 |
| **Total** | **71,622** | **20.8** | **42.5** | **158.7** |

Rows are rounded; the totals are computed before rounding.

Within the main experiment (expected case):

- **Annealers:** 7.7 CPU-h.
- **Matched local search B:** 1.9 CPU-h. By construction it costs what its annealer costs per run, and B-SQA is 1.7 of that.
- **Random sampling (100,000 designs):** 0.27 CPU-h. **Local search A:** 0.01 CPU-h.
- **References and encoded minima:** under 0.1 CPU-h together.

In the conservative case the perturbation experiment dominates: 2 models per certification job at the 120–300 s policy bound.

### What each number rests on

| Component | Basis |
| --- | --- |
| Annealer runs at 100 reads × 1,000 sweeps | **Measured** per size × solver × formulation in the PR #3 pilot. Re-checked today on the 44-bar pilot through the job handler: 0.79× (SA) and 0.67× (SQA) of those medians, within the measured session drift |
| Slack bits of calibrated Q2/Q4 models | **Assumed** weight per scenario, since it is unknown until calibration: λ = 1,000 (9 bits), 31,600 (11 bits), 1,000,000 (14 bits). The cost per bit is **interpolated** from the measured 4–16-bit plan. Calibration runs use each configuration's own bits |
| 4,000 sweeps | **Extrapolated** with the scaling fit (checked out of sample in PR #3) |
| Random sampling, local search A | **Measured** today on all 12 pilot instances, 2 seeds each: 0.03–0.10 s (100,000 designs) and 0.008–0.018 s (100 restarts) per run |
| Local search B | Cost per run equals its annealer's measured cost (the matching rule) |
| Engineering references, embeddings | **Measured** in the PR #3 probe. Heuristic embeddings at 27 and 44 bars are bounded by the 60 s timeout |
| Encoded minima (convex MIQP with tie enumeration) | **Measured** on 660 pilot models, now including λ = 316,000 and 1,000,000 |
| Perturbed 9-bar certification | Optimistic and expected: **measured** today, 4–15 s for Q2 and Q4 under 8-bit quantization and 1% noise (1 and 1.5 models per job). Conservative: 2 models × (90% stopping at stage 1 = 120 s, 10% extended to the 300 s cumulative cap = stage 1 + stage 2, + 10 s building per model) + 10 s per job = 306 s. The 300 s cap is enforced by allocating stage 2 only the remaining budget, because Gurobi 14 resets limits per call (measured; tested). **Policy maximum**, as a ceiling: 630 s per job (both models, both stages, overheads), 56.7 CPU-h for the 324 jobs, 17.5–35.4 h on 4 workers |
| Runner overhead | **Measured:** 3.6 ms per job, including pool start-up (150 synthetic jobs, 2 workers) |
| Memory | **Measured:** 97–126 MB per worker; scenarios scale it by 1, 1.25 and 2, plus 150 MB for the parent |
| Storage | **Measured** record sizes: 12.6 kB (SA) and 12.8 kB (SQA) per annealing run with all 100 reads bit-packed; 0.9–2.5 kB for other job types. Archives are tar.gz of the same records |
| 4-worker efficiency | **Assumed** 0.85 / 0.75 / 0.60. The 2-worker efficiency measured here was 0.85–0.91. This machine has 2 CPUs, so 4-worker efficiency could not be measured; check it on Cursor with `resources` and the first session's throughput |
| Drift, overhead factor | As in PR #3: ×1 / ×1.01 / ×1.50 drift; ×1.05 / ×1.25 / ×1.5 overhead (assumed) |

**Sessions.** The count assumes campaigns are packed into sessions:

- **Usable time.** Each 2-hour window loses about 30 s at start-up, its margin and half a job per worker at the end.
- **Certification jobs** start only if their 630 s maximum ends before the window's hard stop, so a certification window can end with up to 630 s idle per worker.
- **One campaign per step** wastes up to one partly used session per campaign. Combining steps 7, 8, 9a and 10 into one campaign avoids this (`docs/execution-guide.md`).

### Recommended execution order

1. Independent implementation review; owner decisions O1–O8 (`docs/protocol-freeze-proposal.md`).
2. Formal freeze of the protocol, before any calibration run.
3. Calibration on the pilots (3.7 h expected on 4 workers).
4. Calibration record, stage 1.
5. Runtime matching on the pilots, on the evaluation hardware (minutes).
6. Final calibration record, hashed.
7. Evaluation authorization (owner).
8. Main and showcase (3.5 h).
9. Sensitivity (2.0 h).
10. Perturbation runs (2.8 h).
11. Certification (0.8 h expected; 17.2 h conservative; 17.5–35.4 h if every job ran to the policy maximum).
12. Embedding (1.1 h).
13. Audit; durable sync after every session.

## PR #3 timing pilot (rc1 counts, 2026-12-16)

**Exploratory, pilot geometries only.** No evaluation geometry was run, and no sample quality was recorded: the timing scripts store costs and model sizes only.

Data and scripts:

| Data | Produced by |
| --- | --- |
| `results/timing/timing_pilot.json` | `scripts/timing_pilot.py` |
| `results/timing/exact_and_embedding_probe.json` | `scripts/exact_and_embedding_probe.py` |
| `results/timing/budget.json` and the figures | `scripts/budget_report.py` |

### Summary

| | Optimistic | Expected | Conservative |
| --- | --- | --- | --- |
| The 19,080 planned runs (core annealers, controls, showcase) | 4.4 CPU-h | 8.2 CPU-h | 24.9 CPU-h |
| Everything the protocol requires (58,008 sampled runs, references, embeddings) | 22.1 CPU-h | 39.4 CPU-h | 105.3 CPU-h |
| Wall time on this machine (2 workers) | 13 h | 25 h | 73 h |
| Wall time, 4 cores | 6.5 h | 13 h | 44 h |
| Wall time, 8 cores | 3.4 h | 7 h | 24 h |
| Peak memory | 0.25 GB at 2 workers, about 1 GB at 8 workers (126 MB per worker, measured) | | |

**The plan is not excessive,** and no reduced design is proposed. It fits a single workstation in a day or two, or this 2-core machine in one to three days. If the owner wanted 4,000 sweeps everywhere instead of 1,000, the expected total would rise to 92 CPU-h (31 CPU-h for the 19,080 planned runs).

**Revision after review (16 Dec).** Three things changed:

- **Fewer perturbed exact solves.** Quantization is deterministic, so its three draws were one model, and the 9-bar perturbed exact solves fall from 324 to 252.
- **Tie enumeration.** Encoded minima now include a search for ties, about twice the cost of a single solve.
- **Net effect.** The totals fell by about 1.5–2 CPU-h (previously 23.5 / 41.1 / 107.3). Sampled runs are unchanged.
- **Full-model proof (follow-up review).** Ground-state claims need proof that no invalid state is lower than the valid minimum. Under the λ_one rule the penalty bound gives this by construction, and all 540 pilot models pass it, so it costs nothing extra.
  - **Fallback.** The separate Gurobi certificate over invalid states runs only when the bound fails. It is a generic binary QP like the BQP route, so it may not certify beyond 9 bars.
  - **Timing.** Re-measuring the pilot MIQP times for this check moved the optimistic total from 22.0496 to 22.0513 CPU-h, timing noise across a rounding edge. It is now shown as 22.1, up from 22.0.

### Machine and method

**Machine (measured):** 2 logical CPUs (Intel Xeon @ 2.30 GHz, shared cloud machine), 7.8 GB RAM.

**Software:** Python 3.13.18, numpy 2.5.3, dimod 0.12.24, dwave-samplers 1.9.0, OpenJij 0.13.0, PuLP 4.3.1 (CBC), gurobipy 14.0.0 (restricted pip licence), minorminer 0.2.23, dwave-networkx 0.8.19.

**Measurement rules:**

- Every (plan, size, solver) group ran in its own subprocess, one group at a time, with no other work on the machine.
- Each cell had 1 warm-up run and 5 repeats (3 in the scaling plan), on seeds 90000+.
- Both samplers ran single-threaded.
- Each run was timed by stage with `perf_counter`: model conversion, sampler set-up, sampling (plus process CPU time), collecting the reads, and decoding plus validating every read.
- Model build time and its Python heap peak were measured separately, as were one-time costs (imports, first call).

**Settings measured** (the proposed settings unless varied):

- 100 reads × 1,000 sweeps; target weight 1,000; 8 slack bits; λ_one = 2; SQA Trotter 8.
- Q2 at half the weight, Q3 at the band midpoint.
- All three levels of each pilot.

**Two corrections came out of the pilot:**

1. **OpenJij threads.** OpenJij 0.13 uses every core by default, so SQA timings would have been machine-dependent and unfair to single-threaded SA. The wrapper (`qfea/solvers.py`) now pins 1 thread and Trotter 8 explicitly. Samples with the same seed are identical at 1 and 2 threads (test added).
2. **λ_one in the timing cells.** λ_one = 2 in the timing cells is not the proposed rule (κ·U_ref, about 104 at λ = 1,000, κ = 1.5). The interleaved check below measures what that changes.

### Measured per-run cost

Median end-to-end seconds per run at 100 reads × 1,000 sweeps, over 3 levels × 5 repeats (range in brackets). Variables and couplings are at 8 slack bits.

| Pilot | Formulation | Variables | Couplings | Density | SA run (s) | SQA run (s) |
| --- | --- | --- | --- | --- | --- | --- |
| 9 bars | Q1 | 27 | 351 | 1.00 | 0.058 (0.057–0.068) | 0.47 (0.45–0.62) |
| 9 bars | Q2 | 43 | 839 | 0.93 | 0.097 (0.094–0.152) | 0.80 (0.76–0.97) |
| 9 bars | Q3 | 27 | 351 | 1.00 | 0.058 (0.057–0.095) | 0.46 (0.45–0.52) |
| 9 bars | Q4 | 35 | 595 | 1.00 | 0.064 (0.064–0.109) | 0.65 (0.60–1.03) |
| 14 bars | Q1 | 52 | 1,326 | 1.00 | 0.112 (0.110–0.115) | 0.98 (0.93–1.30) |
| 14 bars | Q2 | 68 | 2,214 | 0.97 | 0.179 (0.176–0.218) | 1.39 (1.32–2.25) |
| 14 bars | Q3 | 52 | 1,326 | 1.00 | 0.113 (0.110–0.132) | 0.94 (0.91–1.34) |
| 14 bars | Q4 | 60 | 1,770 | 1.00 | 0.147 (0.144–0.156) | 1.17 (1.13–1.50) |
| 27 bars | Q1 | 105 | 5,460 | 1.00 | 0.320 (0.312–0.348) | 2.39 (2.30–3.08) |
| 27 bars | Q2 | 121 | 7,196 | 0.99 | 0.434 (0.424–0.460) | 3.04 (2.88–3.75) |
| 27 bars | Q3 | 105 | 5,460 | 1.00 | 0.326 (0.322–0.515) | 2.36 (2.28–3.36) |
| 27 bars | Q4 | 113 | 6,328 | 1.00 | 0.383 (0.369–0.420) | 2.68 (2.57–3.77) |
| 44 bars | Q1 | 175 | 15,225 | 1.00 | 0.782 (0.763–1.017) | 5.20 (4.90–7.08) |
| 44 bars | Q2 | 191 | 18,081 | 1.00 | 0.957 (0.938–1.206) | 6.08 (5.60–6.93) |
| 44 bars | Q3 | 175 | 15,225 | 1.00 | 0.793 (0.735–0.835) | 5.05 (4.84–6.96) |
| 44 bars | Q4 | 183 | 16,653 | 1.00 | 0.864 (0.829–1.058) | 5.47 (5.18–6.37) |

**Where the time goes:**

- **The models are essentially fully dense.** Every logical variable couples to every other, because each formulation squares a sum over all bars.
- **Sampling dominates.** It takes 92–99% of each run (SA median 96.8%, SQA median 99.5%).
- **Everything else is small:**
  - building the model: median 7.5 ms, at most 71 ms;
  - conversion: at most 1.4 ms;
  - sampler set-up: at most 0.6 ms;
  - collecting reads: at most 13 ms;
  - decoding and validating all 100 reads: at most 18 ms.
- **SQA costs 6.4–8.3 times SA per run** at equal reads and sweeps, and accounts for 86–89% of annealer time.
- **One-time costs per worker:** imports take 0.21 s (SA), 0.29 s (SQA) and 0.21 s (qfea). The first sampler call is slower than the second (SA 0.011 s against 0.003 s; SQA 0.11 s against 0.017 s). All are excluded from per-run costs.
- **Peak resident memory per worker:** 84–126 MB.

**Variability:**

- **Within a session.** The coefficient of variation per cell has a median of 0.03, a 90th percentile of 0.13, and a maximum of 0.24.
- **Between sessions.** The same configuration measured again in later plans ran at 0.81–1.50 times its core-session time (18 pairs). The largest slowdowns were 1.50 (9-bar SQA Q2), 1.47 (44-bar SA Q4) and 1.42 (44-bar SQA Q4). On a shared cloud machine this is drift, so only runs from the same session should be compared.

**Scaling with reads, sweeps, bits, Trotter number and penalty weights:**

![Measured sampling time against work](figures/timing_work_scaling.png)

- **Reads and sweeps (measured, 9 and 44 bars; reads 10–1,000 × sweeps 100–10,000).** Time grows close to linearly in reads × sweeps. A fit of t = a + b·R·S + c·R reproduces its own cells to within 3–4% at 9 bars, 16% (SQA) and 31% (SA) at 44 bars.
  - **Out-of-sample check.** Interpolated to the 14- and 27-bar pilots, the fit predicts the measured core times to within −14% to +1%; it underestimates.
- **Slack bits (measured, 4 to 16 bits, 9 and 44 bars).** The effect on run time stays within the run-to-run spread, so precision is not a cost driver.
- **Trotter number (measured, 27 bars).** 4, 8 and 16 cost 1.37, 2.69 and 6.19 s: roughly linear, slightly superlinear at 16.
- **SQA threads.** 2 threads took 3.2 s against 7.6 s for 1. That is more than a 2× speedup, which two cores cannot give, so the single-thread measurement fell in a slow period. It is not used. Process-level parallelism is measured directly instead (below).
- **Penalty weights (measured, interleaved).** All five weight settings ran alternately, in random order, in one process on the 44-bar pilot (6 rounds, load average 0.5–1.0). Run time relative to the timing configuration (λ = 1,000, λ_one = 2):

  | Arm | λ = 10 | λ = 1e5 | λ = 1,000, λ_one by rule, κ = 1.5 | λ = 1,000, κ = 4 |
  | --- | --- | --- | --- | --- |
  | SA | 0.55 | 1.49 | 0.62 | 0.50 |
  | SQA | 0.65 | 1.37 | 0.70 | 0.57 |

  **Run time depends on the coefficients,** through acceptance rates. An earlier, sequential version of this check got the direction for λ = 1e5 wrong, because drift confounded it. The calibrated weights are unknown, so the scenarios bracket this effect.

**Process-level parallelism (measured).** Two concurrent single-threaded workers against one:

- SA: speedup 1.81 (efficiency 0.91).
- SQA: speedup 1.69 (efficiency 0.85).

### Measured cost of references, controls and embeddings

**Exact references (measured, single pilot instance per size):**

| Task | 9 bars | 14 bars | 27 bars | 44 bars |
| --- | --- | --- | --- | --- |
| Lightest feasible design, Gurobi MILP | 0.03 s | 0.03 s | 0.01 s | 0.03 s |
| Lightest feasible design, CBC MILP | 0.24 s | 0.02 s | 0.02 s | 0.04 s |
| Weight needed (Gurobi) | 0.18 s | 1.9 s | 0.39 s | 1.6 s |
| Encoded minimum, convex MIQP (median and max over 3 levels × 4 formulations × 2 weights, 1 thread) | 0.004 / 0.04 s | 0.013 / 0.06 s | 0.02 / 0.18 s | 0.10 / 0.29 s |
| Encoded minimum with tie enumeration (2 solves; the budget uses these times, from the 540 pilot models) | at most 0.41 s per model at any size; 36 s for all 540 | | | |
| Encoded minimum, unrestricted Gurobi BQP, 120 s limit | Q1 and Q3b certified in 19 s; Q2 and Q4 unresolved | unresolved | unresolved | unresolved |

- **The MIQP certified all 96 models.** The unrestricted BQP route is kept only as evidence that it does not scale.
- **Ties.** Every one of the 540 pilot models in `results/phase0/encoded_minima_pilot.json` has a unique minimum; the second solve proves it.
- **Perturbed models.** Quantized and noisy models are generic QUBOs the MIQP cannot certify, so their minima are costed at 9 bars only, with the BQP times above.
- **CBC bug, now fixed.** While cross-checking references for this work, CBC turned out to return a suboptimal design on the 44-bar easy pilot (see `docs/phase0-log.md`).
- **Timing caveats.** The MILP times above are for the medium targets, and the CBC times predate the fix. A spot check with the fix took 0.05–0.07 s at 44 bars.

**Controls (extrapolated from measured primitives; the controls are not implemented).**

- **Primitives.** Scoring 100,000 random valid designs takes 0.009 s (9 bars) to 0.10 s (44 bars). One local-search step, an incremental neighbour evaluation, takes 5–7 µs.
- **Per run.** 100,000 random designs plus 100 restarts × 2n steps cost well under a second per run.

**Embeddings (measured on topology graphs; no device was used):**

| Embedding | Size | Result |
| --- | --- | --- |
| Clique (busclique), Pegasus P16 and Zephyr Z12 (t = 4) | Up to 27 bars | Every formulation embeds in about 0.02 s after a one-time 0.8 s cache build. Chains 4–12 qubits |
| Clique, Pegasus P16 | 44 bars | Only Q1 embeds (2,920 qubits, chains of 17). Q4 and Q2 (183 and 191 variables) do not |
| Clique, Zephyr Z12 | 44 bars | Q1 and Q4 embed (chains of 13). Q2 does not |
| Heuristic (minorminer, 60 s timeout) | 9 bars | 2–4 s |
| Heuristic | 14 bars | 11–42 s. Larger sizes were not tried; they are costed at the timeout |

**Dense models of about 180 variables reach the limit of whole-graph clique embeddings** on these topologies. This bounds any later hardware discussion. It says nothing about solution quality.

### Estimated runtime

**Method (extrapolated):**

- **Base costs.** Each component's run count comes from the proposed config. Evaluation instances are costed with the pilot of the same size, which has the same model size.
- **Settings.** Slack bits follow the precision rule at g = 0.001 (Q4 at λ = 1,000: 9 bits; Q2 at λ/2: 9 bits). Other settings use the measured ratios above.
- **Encoded minima.** Every distinct unperturbed model is certified by the MIQP with tie enumeration: 1,494 models. The cost is the measured time per pilot model, including the extra solve.
- **Perturbed 9-bar models.** There are 252 distinct models: 3 levels × 4 formulations × (3 deterministic quantization settings + 6 noise settings × 3 draws). Repeats are cached by model key. They are costed with the BQP times above, 120 s for Q2 and Q4 since those runs hit the limit.
- **Perturbation runs.** 135 per instance, formulation and sampler: 15 seeds on each quantized model, and 3 draws × 5 seeds for each noise setting. That is 12,960 in total.
- **Embeddings.** Clique embeddings use their measured times. The 288 heuristic embeddings use the measured median (optimistic), the midpoint between median and timeout (expected), and the timeout (conservative).

**Scenarios:**

| Assumption | Optimistic | Expected | Conservative |
| --- | --- | --- | --- |
| Per-run cost | Median | Upper quartile | Maximum observed |
| Between-session drift | None | Median measured (×1.01) | Largest measured (×1.50) |
| Penalty weights | λ_one by rule (×0.62 SA, ×0.70 SQA) | As timed (×1) | Slowest arm (×1.49 SA, ×1.37 SQA) |
| Overhead (I/O, storage, scheduling; assumed) | ×1.05 | ×1.25 | ×1.5 |
| 2-worker efficiency (measured) | 0.85 | 0.80 | 0.72 |
| 4- and 8-worker efficiency (assumed, not measured) | 0.85, 0.80 | 0.75, 0.70 | 0.60, 0.55 |

**CPU hours by component (single-threaded, including overhead):**

| Component | Runs | Optimistic | Expected | Conservative |
| --- | --- | --- | --- | --- |
| Core annealers (60 instances × 4 formulations × 2 samplers × 30) | 14,400 | 4.1 | 7.5 | 22.9 |
| Core controls (extrapolated) | 3,600 | 0.04 | 0.16 | 0.19 |
| Bone showcase | 1,080 | 0.26 | 0.54 | 1.9 |
| **Subtotal: the 19,080 planned runs** | 19,080 | **4.4** | **8.2** | **24.9** |
| Calibration (pilots only) | 17,280 | 4.9 | 9.0 | 27.3 |
| Penalty sensitivity | 3,840 | 1.1 | 2.0 | 6.1 |
| Slack precision sweep | 1,440 | 0.43 | 0.79 | 2.3 |
| Band tolerance sensitivity | 1,920 | 0.55 | 1.0 | 3.1 |
| Q3b control | 240 | 0.06 | 0.11 | 0.36 |
| Schedule check (4,000 sweeps) | 960 | 1.1 | 1.9 | 5.8 |
| Quantization and noise | 12,960 | 3.7 | 6.8 | 20.6 |
| Engineering references (MILP, CBC cross-check, weight needed) | | 0.09 | 0.11 | 0.13 |
| Encoded minima, convex MIQP with tie enumeration (1,494 models) | | 0.02 | 0.05 | 0.14 |
| Encoded minima of perturbed 9-bar models (252 BQP solves, time-limited) | | 5.1 | 6.1 | 7.3 |
| Embedding | 288 heuristic | 0.60 | 3.4 | 7.2 |
| **Total** | 58,008 sampled | **22.1** | **39.4** | **105.3** |

![CPU hours by component](figures/budget_by_component.png)

**Wall time** = CPU time ÷ (workers × efficiency): 13 h / 25 h / 73 h on this machine's 2 workers, 6.5 / 13 / 44 h on 4 cores, and 3.4 / 7 / 24 h on 8 cores. Parallel efficiency beyond 2 workers is an assumption: memory bandwidth and shared caches usually lower it, so it is set lower than the 2-worker measurement.

**Storage (extrapolated).** Every read stored bit-packed takes at most 200 bits, so 100 reads per run is about 2.5 kB plus energies. Across 58,008 sampled runs that is under 0.2 GB.

### Bottlenecks

1. **SQA sampling** is 86–89% of annealer time at every size. Its cost is linear in Trotter number, reads and sweeps, so any change to those moves the budget directly.
2. **Calibration** is the largest single component (17,280 runs, all four formulations over the 9-point weight grid, 2 values of κ, 10 seeds). It runs on pilots only, and it must finish before the main experiment.
3. **Perturbed-model minima.** About 85% of this time is spent waiting for Q2 and Q4 BQPs to reach their time limit. None of those certified at 120 s on the pilot. Lowering the limit, for example to 30 s, would save about 3–4 CPU-h. It is listed as an owner decision.
4. **Quantization and noise runs:** 12,960 runs at full sampling cost.
5. **Heuristic embeddings** at 27 and 44 bars probably run to their timeout. Their cost is bounded by it.

Exact engineering references, the MIQP-certified encoded minima and the controls together cost under 0.5 CPU-h in every scenario.

### Hardware and execution strategy

- **No GPU, cluster or cloud allocation is needed.** A dedicated machine with 8 or more physical cores finishes the expected plan in about a day, and the conservative one in about two to three days. This 2-core machine would need roughly 1–3 days of uninterrupted running. A dedicated machine is preferred, because between-session drift on a shared machine reached 1.5×.
- **Parallelize across runs, not within them.** Use one single-threaded worker per physical core, which keeps per-run times comparable between samplers and matches the timing pilot. Gurobi runs with 1 thread.
- **Unit of work:** one instance × one formulation. The model is built once and the solver × replicate runs are interleaved in a seeded random order, so drift does not line up with method. Write results per unit with the config hash, git commit and hardware record, so an interrupted run resumes at the unit.
- **Order of work:**
  1. exact references and encoded minima (cheap, and they confirm every instance resolves);
  2. calibration on pilots;
  3. after the calibration record is frozen, the core and showcase runs;
  4. the sensitivity, perturbation and embedding experiments.
- **Record runtime as descriptive only.** Compare runtimes only within a session, and record the load average per batch.

### Measured, extrapolated and assumed

| Quantity | Status |
| --- | --- |
| Per-run cost at the planned settings, every size × formulation × sampler | Measured on pilots |
| Model sizes, densities, dynamic ranges | Measured |
| One-time costs, memory per worker | Measured |
| Effect of weights, bits, Trotter, reads and sweeps | Measured on 1–2 sizes; ratios applied to the others (extrapolated) |
| Between-session drift | Measured (18 pairs); applied as a future drift factor (assumed) |
| Evaluation-instance costs | Extrapolated from the pilot of the same size |
| Controls | Extrapolated from measured primitives; not implemented |
| Exact references and encoded minima | Measured on pilots; extrapolated per model |
| Heuristic embeddings at 27 and 44 bars | Bounded by the timeout (assumed) |
| Parallel efficiency beyond 2 workers, overhead factors | Assumed |

### Reproduce

```bash
python3 scripts/timing_pilot.py                         # all timing plans
python3 scripts/timing_pilot.py --plans interleaved --merge
python3 scripts/exact_and_embedding_probe.py            # controls, exact, miqp, embedding
python3 scripts/budget_report.py                        # budget.json and the two figures
```

Timings will differ on other machines. The model sizes, run counts and component structure will not.
