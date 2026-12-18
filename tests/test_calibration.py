"""Calibration grid, budgets and deterministic selection (Decisions 6 and 7)."""

import json
from pathlib import Path

import pytest

from qfea.calibration import KINDS, build_formulation, check_equal_budgets, config_id, configurations, select, slack_bits
from qfea.qubo import u_ref
from qfea.timing import load_pilot

ROOT = Path(__file__).resolve().parents[1]
CFG = json.loads((ROOT / "configs" / "experiment-v1.0-rc2.json").read_text())
CAL = CFG["calibration"]
PILOTS = [f"{c}@{lv}" for c in CFG["instances"]["pilot_cases"] for lv in CFG["instances"]["levels"]]


def test_expanded_grid_and_equal_budgets():
    assert CAL["lam_target_grid"] == [10, 31.6, 100, 316, 1000, 3160, 10000, 31600, 100000, 316000, 1000000]
    assert check_equal_budgets(CAL) == 22
    for k in KINDS:
        assert len(configurations(CAL, k)) == 22
    assert {c["centre_fraction"] for c in configurations(CAL, "Q3c")} == {0.5, 0.75}
    assert {c["kappa"] for c in configurations(CAL, "Q4")} == {1.5, 4.0}
    # 12 instances x 4 formulations x 2 annealers x 22 configurations x 10 seeds
    assert len(PILOTS) * 4 * 2 * 22 * CAL["seeds_per_configuration_instance"] == 21_120
    with pytest.raises(ValueError):
        check_equal_budgets({**CAL, "q3_centre_fractions": [0.5]})


def test_formulations_follow_the_rules_at_the_new_weights():
    inst = load_pilot(9, "medium")
    for lam, bits in ((316000, 13), (1000000, 14)):
        f4, i4 = build_formulation(inst, "Q4", {"lam_target": lam, "kappa": 1.5}, 0.001)
        f2, i2 = build_formulation(inst, "Q2", {"lam_target": lam, "kappa": 1.5}, 0.001)
        assert f4.bits == bits and not i4["capped_bits"]
        assert f2.lam_target == lam / 2 and f2.bits == slack_bits(inst, lam / 2, "Q2", 0.001)[0]
        assert f4.lam_one == pytest.approx(1.5 * u_ref(inst, f4))
    q3, _ = build_formulation(inst, "Q3c", {"lam_target": 100, "kappa": 1.5, "centre_fraction": 0.75}, 0.001)
    assert q3.centre == pytest.approx(inst.lower + 0.75 * (inst.upper - inst.lower))
    f, info = build_formulation(inst, "Q4", {"lam_target": 1e6, "kappa": 1.5}, 0.001, max_bits=10)
    assert f.bits == 10 and info["capped_bits"]  # the safeguard caps and flags


def _rows(rates, seeds=10, solver="SA", kind="Q4"):
    """rates: config_id -> success rate per instance (same for every instance unless dict)."""
    rows = []
    for cid, rate in rates.items():
        for inst in PILOTS:
            r = rate[inst] if isinstance(rate, dict) else rate
            n_ok = round(r * seeds)
            for s in range(seeds):
                rows.append({"kind": kind, "solver": solver, "config": cid, "instance": inst, "seed": s, "success": s < n_ok})
    return rows


def _all(kind, default=0.0, **over):
    return {config_id(kind, c): over.get(config_id(kind, c), default) for c in configurations(CAL, kind)}


def test_selection_takes_the_highest_equal_weight_mean_and_breaks_ties_deterministically():
    rates = _all("Q4", 0.1, **{"Q4,lam=1000,kappa=4": 0.6, "Q4,lam=316000,kappa=1.5": 0.6, "Q4,lam=100,kappa=1.5": 0.5})
    out = select(_rows(rates), CAL, PILOTS, 10)
    assert out["selected"]["Q4,SA"]["config"] == "Q4,lam=1000,kappa=4"  # tie at 0.6 -> smaller lam
    rates = _all("Q4", 0.1, **{"Q4,lam=1000,kappa=4": 0.6, "Q4,lam=1000,kappa=1.5": 0.6})
    assert select(_rows(rates), CAL, PILOTS, 10)["selected"]["Q4,SA"]["config"] == "Q4,lam=1000,kappa=1.5"  # then kappa
    # same result whatever the row order
    rows = _rows(rates)
    assert select(rows[::-1], CAL, PILOTS, 10)["selected"] == select(rows, CAL, PILOTS, 10)["selected"]


def test_equal_instance_weight_not_pooled_runs():
    # config X: perfect on one instance, zero elsewhere (mean 1/12); config Y: 0.2 everywhere
    x = {i: (1.0 if i == PILOTS[0] else 0.0) for i in PILOTS}
    rates = _all("Q4", 0.0, **{"Q4,lam=10,kappa=1.5": x, "Q4,lam=31.6,kappa=1.5": 0.2})
    assert select(_rows(rates), CAL, PILOTS, 10)["selected"]["Q4,SA"]["config"] == "Q4,lam=31.6,kappa=1.5"


def test_incomplete_or_unequal_cells_are_refused():
    rows = _rows(_all("Q4", 0.3))
    with pytest.raises(ValueError):
        select(rows[:-1], CAL, PILOTS, 10)  # one run missing
    with pytest.raises(ValueError):
        select(rows + rows[:1], CAL, PILOTS, 10)  # one run duplicated


def test_diagnostics_never_override_the_global_choice():
    sizes = {i: int(i.split("_")[1].rstrip("b")) for i in PILOTS}
    # per size, a different config wins on 9 bars; globally another wins
    nine = {i: (1.0 if sizes[i] == 9 else 0.0) for i in PILOTS}
    rates = _all("Q4", 0.0, **{"Q4,lam=10,kappa=1.5": nine, "Q4,lam=100,kappa=1.5": 0.4})
    out = select(_rows(rates), CAL, PILOTS, 10, sizes=sizes)
    assert out["selected"]["Q4,SA"]["config"] == "Q4,lam=100,kappa=1.5"
    diag = out["diagnostics"]["Q4,SA"]
    assert diag["per_size_selection"]["9"] == "Q4,lam=10,kappa=1.5"
    assert "never overrides" in diag["note"]
