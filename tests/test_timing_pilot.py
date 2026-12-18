"""Timing pilot, budget inputs and the proposed configuration."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from qfea import timing as T
from qfea.qubo import build_bqm

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "configs" / "experiment-v1.0-rc1.json").read_text())
TARGETS = json.loads((ROOT / "cases" / "targets.json").read_text())["cases"]

sys.path.insert(0, str(ROOT / "scripts"))
import budget_report as B
import threshold_study as TS


# ---------------------------------------------------------------------- pilot-only guard
def test_timing_refuses_evaluation_geometries():
    with pytest.raises(ValueError, match="pilot geometries only"):
        T.assert_pilot(ROOT / "cases" / "eval" / "eval_09b_s00000.json")
    T.assert_pilot(T.pilot_path(44))  # accepted
    assert set(T.PILOTS) == {9, 14, 27, 44}


def test_representative_formulations():
    inst = T.load_pilot(9, "medium")
    q2 = T.formulation("Q2", inst, 1000.0, 8)
    q3 = T.formulation("Q3", inst, 1000.0, 8)
    assert q2.lam_target == 500.0 and q2.bits == 8  # matched comparison: half weight
    assert q3.centre == pytest.approx((inst.lower + inst.upper) / 2) and q3.name == "Q3b"


def test_bqm_stats_dynamic_range():
    inst = T.load_pilot(9, "medium")
    bqm = build_bqm(inst, T.formulation("Q4", inst, 1000.0, 8))
    s = T.bqm_stats(bqm)
    coefs = np.abs(np.concatenate([list(bqm.linear.values()), list(bqm.quadratic.values())]))
    coefs = coefs[coefs > 0]
    assert s["dynamic_range"] == pytest.approx(coefs.max() / coefs.min())
    assert s["variables"] == bqm.num_variables and s["couplings"] == bqm.num_interactions


@pytest.mark.parametrize("solver", ["SA", "SQA"])
def test_one_run_times_every_stage(solver):
    inst = T.load_pilot(9, "medium")
    form = T.formulation("Q4", inst, 1000.0, 4)
    r = T.one_run(inst, form, build_bqm(inst, form), solver, reads=5, sweeps=20, seed=T.TIMING_SEED_BASE)
    stages = ("convert", "sampler_init", "sample", "collect", "decode_validate")
    assert all(r[k] >= 0 for k in stages) and r["n_reads"] == 5
    assert r["run_total"] == pytest.approx(sum(r[k] for k in stages), rel=1e-6, abs=1e-4)


def test_quick_timing_run_writes_a_complete_report(tmp_path):
    out = tmp_path / "quick.json"
    subprocess.run([sys.executable, str(ROOT / "scripts" / "timing_pilot.py"), "--quick", "--out", str(out)],
                   check=True, cwd=ROOT, capture_output=True)
    d = json.loads(out.read_text())
    assert d["hardware"]["logical_cpus"] >= 1 and d["hardware"]["packages"]["openjij"]
    assert {(g["solver"]) for g in d["groups"]} == {"SA", "SQA"}
    for g in d["groups"]:
        assert g["rss_mb"]["peak"] >= g["rss_mb"]["start"] > 0
        for res in g["results"]:
            assert res["cell"]["size"] == 9 and len(res["runs"]) == 2 and res["runs"][0]["warmup"]
            assert "n_feasible" not in res["runs"][0]  # costs only, no sample quality


def test_summary_statistics():
    s = T.summarize([1.0, 2.0, 3.0, 4.0])
    assert s["median"] == 2.5 and s["min"] == 1 and s["max"] == 4 and s["n"] == 4


# ---------------------------------------------------------------------- slack precision rule
@pytest.mark.parametrize("g", [0.0005, 0.001, 0.002])
@pytest.mark.parametrize("lam", [10.0, 1e3, 1e5])
@pytest.mark.parametrize("kind", ["Q4", "Q2"])
def test_required_bits_is_the_smallest_meeting_the_rule(g, lam, kind):
    width = B.WIDTH
    b = TS.required_bits(g, lam, width, kind)
    assert b == B.required_bits(g, lam, kind)
    factor = 4 if kind == "Q4" else 2
    resid = lambda bits: lam * (width / (2**bits - 1)) ** 2 / factor
    assert resid(b) <= 0.1 * g
    if b > 1:
        assert resid(b - 1) > 0.1 * g


def test_threshold_study_residuals_verified():
    d = json.loads((ROOT / "results" / "phase0" / "threshold_study.json").read_text())
    assert d["precision"]["verified_residuals"]
    for key, v in d["precision"]["verified_residuals"].items():
        assert v["within_bound"] and v["worst_weighted_residual"] <= 1e-4 * (1 + 1e-9), key
    for name, e in d["instances"].items():
        succ = [e["success"][str(gp)] for gp in d["gaps"]]
        assert succ[0]["count"] >= 1, name  # the optimum itself is always inside
        # Success sets are nested. A count that hit the pool cap or time limit is only a lower
        # bound, so the check applies wherever the wider set's count is exact.
        for narrow, wide in zip(succ, succ[1:]):
            if wide["exact"]:
                assert narrow["exact"] and narrow["count"] <= wide["count"], name
            if not narrow["exact"]:
                assert not wide["exact"], name


# ---------------------------------------------------------------------- proposed configuration
def test_configuration_is_marked_proposed_and_consistent():
    assert CONFIG["status"].startswith("PROPOSED")
    ev = CONFIG["instances"]["evaluation_cases"]
    assert ev == sorted(k for k in TARGETS if k.startswith("eval")) and len(ev) == 20
    assert CONFIG["instances"]["pilot_cases"] == sorted(k for k in TARGETS if k.startswith("pilot"))
    assert CONFIG["instances"]["bone_showcase_cases"] == sorted(k for k, e in TARGETS.items() if e.get("showcase_eligible"))
    for name in ev + CONFIG["instances"]["pilot_cases"]:
        folder = "eval" if name.startswith("eval") else "pilot"
        assert (ROOT / "cases" / folder / f"{name}.json").exists()
    assert set(CONFIG["instances"]["sensitivity_subset"]["cases"]) <= set(ev)
    assert CONFIG["engineering_model"]["frozen"] is True


def test_seed_streams_are_distinct():
    streams = CONFIG["seeds"]["streams"]
    numeric = [v for v in streams.values() if isinstance(v, int)]
    assert len(numeric) == len(set(numeric))
    assert T.TIMING_SEED_BASE not in numeric


def test_core_run_count_matches_protocol():
    core = CONFIG["experiments"]["core"]
    n = core["instances"] * core["replicates"] * (core["controls"] + len(core["annealers"]) * core["formulations"])
    show = CONFIG["experiments"]["showcase"]
    assert n == 18_000
    assert n + show["instances"] * show["replicates"] * len(show["annealers"]) == 19_080


# ---------------------------------------------------------------------- saved pilot results
RC1_WEIGHTS = (10, 31.6, 100, 316, 1000, 3160, 10000, 31600, 100000)
NEW_WEIGHTS = (316000, 1000000)


def test_encoded_minima_pilot_results_match_the_reported_findings():
    """docs/threshold-sensitivity.md quotes these counts; keep them tied to the saved data.
    The 9 rc1 weights keep their reported counts; the 2 weights added in rc2 are checked below."""
    d = json.loads((ROOT / "results" / "phase0" / "encoded_minima_pilot.json").read_text())
    assert d["lam_grid"] == [float(x) for x in RC1_WEIGHTS + NEW_WEIGHTS]
    models = [m for r in d["instances"].values() for m in r["models"].values() if m["lam_target"] in RC1_WEIGHTS]
    assert len(models) == 12 * 5 * 9
    assert all(m["certified"] and m["unrestricted"] for m in models)
    # Follow-up review: every pilot minimum is proved for the FULL binary model by the penalty
    # bound (lam_one - E* > 1e-7), checked from the stored numbers, with no exceptions.
    assert all(m["domain"]["scope"] == "full binary model" and m["domain"]["method"] == "penalty bound" for m in models)
    assert all(m["lam_one"] - m["energy"] > 1e-7 for m in models)
    chk = d["unrestricted_check"]
    assert chk["models"] == 660 and chk["proved_by_penalty_bound"] == 659
    assert chk["exceptions"] == ["44b-medium Q2,lam=1e+06"]  # the one uncertified model (not a penalty-bound failure)
    assert chk["min_ratio_lam_one_over_energy"] >= 1.5 - 1e-12  # kappa = 1.5 and E* <= U_ref
    above = below = opt_above = infeasible_below = 0
    for r in d["instances"].values():
        for lam in RC1_WEIGHTS:
            q4, q2 = r["models"][f"Q4,lam={lam:g}"], r["models"][f"Q2,lam={lam:g}"]
            assert q4["feasible"] == q2["feasible"] and q4["mass_gap"] == pytest.approx(q2["mass_gap"], abs=1e-12)
            if lam >= r["weight_needed"]:
                above += 1
                opt_above += q4["feasible"] and abs(q4["mass_gap"]) < 1e-9
            else:
                below += 1
                infeasible_below += (not q4["feasible"]) and q4["mass_gap"] < 0
    assert (above, opt_above, below, infeasible_below) == (60, 59, 48, 48)
    # Ties enumerated: every pilot minimum is unique and complete, so no classification is open.
    assert all(m["complete"] and m["n_minimizers"] == 1 and not m["near_ties"] for m in models)
    # Ground states within 1% of the optimum, by formulation and centre (the reported counts).
    by_kind = {}
    for m in models:
        by_kind.setdefault(m["kind"], []).append(m["ground_class"]["0.01"] == "all minimizers succeed")
    assert {k: sum(v) for k, v in by_kind.items()} == {"Q1": 0, "Q3 f=0.5": 0, "Q3 f=0.75": 1, "Q4": 59, "Q2": 59}
    assert all(len(v) == 108 for v in by_kind.values())


def test_the_two_new_weights_certify_except_one_precision_limited_model():
    """rc2 extension (Decision 7): 120 models at 316,000 and 1,000,000."""
    d = json.loads((ROOT / "results" / "phase0" / "encoded_minima_pilot.json").read_text())
    new = [(n, m) for n, r in d["instances"].items() for m in r["models"].values() if m["lam_target"] in NEW_WEIGHTS]
    assert len(new) == 120
    unc = [(n, m["kind"], m["lam_target"]) for n, m in new if not m["certified"]]
    assert unc == [("44b-medium", "Q2", 1000000.0)] and d["uncertified"] == ["44b-medium Q2,lam=1e+06"]
    ok = [m for _, m in new if m["certified"]]
    assert all(m["unrestricted"] and m["n_minimizers"] == 1 and not m["near_ties"] for m in ok)
    # two more models at 1,000,000 have a certified minimum but an incomplete tie enumeration (the
    # second solve fails the same agreement check); their ground class is unresolved, never guessed
    open_ties = sorted((n, m["kind"]) for n, m in new if m["certified"] and not m["complete"])
    assert open_ties == [("27b-easy", "Q3 f=0.75"), ("44b-easy", "Q1")]
    assert all(set(m["ground_class"].values()) == {"unresolved"} for _, m in new if m["certified"] and not m["complete"])
    # every pilot's weight needed is below 316,000, so Q2 and Q4 minima are the optimum wherever certified
    assert all(m["feasible"] and abs(m["mass_gap"]) < 1e-9 for m in ok if m["kind"] in ("Q2", "Q4"))
    assert not any(m["ground_class"]["0.01"] == "all minimizers succeed" for m in ok if m["kind"] not in ("Q2", "Q4"))
    assert sum(m["ground_class"]["0.01"] == "all minimizers succeed" for m in ok) == 47  # 24 Q4 + 23 Q2
    # the precision finding: resolution bound 21x / 68x the tie tolerance; observed spread up to 1e-8
    res = {lam: max(m["numerics"]["resolution_over_tie_tol"] for _, m in new if m["lam_target"] == lam) for lam in NEW_WEIGHTS}
    assert 20 < res[316000] < 23 and 66 < res[1000000] < 70
    assert max(m["numerics"]["observed_spread"] for _, m in new) < 1.1e-8


def test_budget_counts_the_planned_runs_and_orders_the_scenarios():
    b = json.loads((ROOT / "results" / "timing" / "budget.json").read_text())
    sc = b["scenarios"]
    assert all(s["planned_19080"]["runs"] == 19_080 for s in sc.values())
    cpu = [sc[k]["cpu_hours_with_overhead"] for k in ("optimistic", "expected", "conservative")]
    assert cpu == sorted(cpu)
    assert b["session_drift"]["max_factor"] >= b["session_drift"]["median_factor"] >= 1.0
