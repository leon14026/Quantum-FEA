"""Runtime matching for local search B (Decision 4).

Wall-clock matching is not reproducible across machines, so the match is turned into a
deterministic evaluation budget BEFORE evaluation, from pilot measurements on the production
hardware (the runtime_matching experiment, calibrated configurations):

  T_a(s)  = median end-to-end wall time per run of annealer a on size s, over that size's
            3 pilot instances, all 4 formulations and every timing repeat;
  t_e(s)  = median local-search wall time per objective evaluation on size s, over the
            fixed-budget timing runs on the same pilots;
  E_a(s)  = round(T_a(s) / t_e(s)) objective evaluations per matched run.

The record is frozen with the calibration record. Budgets depend only on timings, never on
success. Each matched run still records its own wall time, so the realized ratio to the
annealer's time is reported.
"""

from __future__ import annotations

import statistics
from collections import defaultdict


def size_of(case: str) -> int:
    return int(case.split("_")[1].rstrip("b"))


def build_record(anneal_runs: list[dict], ls_runs: list[dict], hardware: dict, config_sha: str) -> dict:
    """anneal_runs: dicts with case, solver, seconds (end-to-end). ls_runs: dicts with case,
    seconds, evaluations."""
    T = defaultdict(list)
    for r in anneal_runs:
        T[(size_of(r["case"]), r["solver"])].append(float(r["seconds"]))
    te = defaultdict(list)
    for r in ls_runs:
        if r["evaluations"] > 0:
            te[size_of(r["case"])].append(float(r["seconds"]) / int(r["evaluations"]))
    budgets, detail = {}, {}
    for (size, solver), vals in sorted(T.items()):
        if size not in te:
            raise ValueError(f"no local-search timing for size {size}")
        t_a = statistics.median(vals)
        t_e = statistics.median(te[size])
        budgets.setdefault(str(size), {})[solver] = max(1, round(t_a / t_e))
        detail.setdefault(str(size), {})[solver] = {"T_annealer_median_s": t_a, "n_anneal_runs": len(vals),
                                                     "t_eval_median_s": t_e, "n_ls_runs": len(te[size])}
    return {"budgets_evaluations": budgets, "detail": detail, "hardware": hardware, "config_sha256": config_sha,
            "rule": "E = round(median annealer wall time per run / median local-search time per evaluation), per size and annealer"}


def evaluation_budget(record: dict, case: str, annealer: str) -> int:
    return int(record["budgets_evaluations"][str(size_of(case))][annealer])
