"""Runtime matching turns pilot timings into a fixed evaluation budget (Decision 4)."""

import pytest

from qfea.runtime_match import build_record, evaluation_budget


def test_budget_is_the_median_time_ratio_per_size_and_annealer():
    anneal = [{"case": "pilot_09b_s1", "solver": "SA", "seconds": s} for s in (1.0, 2.0, 9.0)]
    anneal += [{"case": "pilot_09b_s1", "solver": "SQA", "seconds": 4.0}]
    ls = [{"case": "pilot_09b_s1", "seconds": 0.01, "evaluations": 1000},  # 1e-5 s per evaluation
          {"case": "pilot_09b_s1", "seconds": 0.03, "evaluations": 1000},
          {"case": "pilot_09b_s1", "seconds": 0.02, "evaluations": 1000}]
    rec = build_record(anneal, ls, {"host": "h"}, "sha")
    assert rec["budgets_evaluations"]["9"] == {"SA": 100_000, "SQA": 200_000}  # 2 s / 2e-5 s, 4 s / 2e-5 s
    assert evaluation_budget(rec, "eval_09b_s00003", "SQA") == 200_000
    assert rec["detail"]["9"]["SA"]["n_anneal_runs"] == 3


def test_success_never_enters_and_missing_sizes_are_refused():
    anneal = [{"case": "pilot_27b_s1", "solver": "SA", "seconds": 1.0, "success": True}]
    with pytest.raises(ValueError, match="no local-search timing"):
        build_record(anneal, [{"case": "pilot_09b_s1", "seconds": 1.0, "evaluations": 10}], {}, "sha")
    a = build_record(anneal, [{"case": "pilot_27b_s1", "seconds": 1.0, "evaluations": 10}], {}, "sha")
    b = build_record([{**anneal[0], "success": False}], [{"case": "pilot_27b_s1", "seconds": 1.0, "evaluations": 10}], {}, "sha")
    assert a["budgets_evaluations"] == b["budgets_evaluations"]
