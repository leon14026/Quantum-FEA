# Adaptive penalty selection: research design (optional extension)

**Documentation only.** Nothing here is implemented or scheduled. It must not delay the main experiment, it never influences the primary calibration (Decision 6), and it never runs on evaluation cases. If it is ever carried out, it is exploratory and reported separately from the confirmatory results.

## Question

Can a per-instance rule for the target weight λ, set from properties computable before sampling, reach the near-optimal success of the best fixed weight with fewer wasted runs? The question arises because the pilots' weights needed span 27 to 58,820, so any single global weight is a compromise (`docs/protocol-freeze-proposal.md`, calibration risks).

## Candidate rules (fixed before any data is looked at)

1. **Bound-based.** Set λ from a cheap upper bound on the weight needed, for example from the mass and stiffness spread of the admissible sizes. No exact solve is used, so the rule is usable on new instances.
2. **Feedback.** Start at the calibrated global λ. After each batch of reads, raise λ by a fixed factor (×3.16, one grid step) if no read is feasible, and lower it one step if every read is feasible but none is within 2% of the lightest feasible read seen. The total read budget equals the fixed-weight runs.
3. **Oracle (upper reference only).** λ = the instance's certified weight needed × a fixed margin. It needs the exact reference, so it is never a method, only a ceiling.

## Design

- **Data.** Pilot instances only: the 12 calibration pilots plus, if more are needed, newly generated pilot geometries from fresh seed streams (≥ 100,000, never evaluation seeds). The evaluation geometries are never used, even after the main experiment, unless a separate protocol is frozen first.
- **Comparator.** The fixed calibrated configuration from the frozen calibration record, with the same reads, sweeps, seeds and selection strategy C.
- **Formulations.** Q2 and Q4 only (the slack formulations, where the weight needed is defined).
- **Measures.**
  - Primary-threshold success.
  - Feasible-read rate.
  - Weight changes per run.
  - The share of the budget spent at weights below each instance's weight needed (computed after the fact).
- **Budget.** Equal total reads and sweeps per instance. Bits follow the precision rule at each weight, so model size changes with λ, and the extra build and sampling time is recorded.
- **Analysis.** Paired differences against the fixed configuration per instance. Descriptive only, with no hypothesis test unless a separate pre-registration is written.

## Safeguards

- **Separate configuration.** It would be a separate configuration file, results directory and seed streams (a new stream base, never 30000–90000), and none of it feeds the calibration record.
- **Approval.** Any decision to run it is the owner's, after the main experiment has started or finished, and it is logged as an addition, never as a deviation from the frozen protocol.
