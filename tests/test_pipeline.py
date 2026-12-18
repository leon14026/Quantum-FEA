"""Pilot-only integration at toy scale: calibration campaign -> calibration record ->
runtime-matching campaign -> final record, then every job handler on a pilot instance.
Reads and sweeps are cut (10 and 50) and the grid is reduced; nothing here is confirmatory and
no evaluation case is opened."""

import copy
import json
from pathlib import Path

import pytest

from qfea import experiment as X
from qfea import runner
from qfea.calibration import config_id
from qfea.jobs import HANDLERS, JobContext
from qfea.records import calibration_record, final_record

ROOT = Path(__file__).resolve().parents[1]
CFG_PATH = ROOT / "configs" / "experiment-v1.0-rc2.json"
CFG, SHA = X.load_config(CFG_PATH)
CASE, LEVEL = "pilot_09b_s10000", "medium"
SMALL = {"reads": 10, "sweeps": 50}
REDUCED = {**CFG["calibration"], "lam_target_grid": [1000, 10000], "kappa_grid": [1.5], "q3_centre_fractions": [0.75]}


def _keep(j):
    c = j.get("config")
    if j["case"] != CASE or j["level"] != LEVEL:
        return False
    if j["type"] == "anneal":
        return (c["lam_target"] in (1000, 10000) and c["kappa"] == 1.5 and c.get("centre_fraction", 0.75) == 0.75
                and j["replicate"] < 2)
    return j["type"] == "engineering_reference"


@pytest.fixture(scope="module")
def pipeline(tmp_path_factory):
    root = tmp_path_factory.mktemp("camp")
    jobs = [j for j in X.enumerate_jobs(CFG, "calibration") if _keep(j)]
    assert len(jobs) == 4 * 2 * 2 * 2 + 1  # 4 formulations x 2 configs x 2 annealers x 2 seeds + reference
    d = runner.init_campaign(root, "cal-smoke", CFG_PATH, ["calibration"], overrides=SMALL, jobs=jobs)
    s = runner.run(d, CFG_PATH, workers=2, window=600, margin=5, log=None)
    assert s["exit_reason"] == "all jobs done", s
    rec1 = calibration_record(CFG, SHA, d, allow_smoke=True, cal=REDUCED)
    p1 = root / "record-stage1.json"
    runner.atomic_write_json(p1, rec1)
    rm = [j for j in X.enumerate_jobs(CFG, "runtime_matching")
          if j["case"] == CASE and j["level"] == LEVEL and j["replicate"] == 0]
    assert len(rm) == 4 * 2 + 1
    d2 = runner.init_campaign(root, "rm-smoke", CFG_PATH, ["runtime_matching"], record_path=p1,
                              overrides={**SMALL, "restarts": 5}, jobs=rm)
    s2 = runner.run(d2, CFG_PATH, record_path=p1, workers=2, window=600, margin=5, log=None)
    assert s2["exit_reason"] == "all jobs done", s2
    rec2 = final_record(rec1, X.sha256_file(p1), SHA, d2, allow_smoke=True)
    return {"d": d, "d2": d2, "rec1": rec1, "rec2": rec2, "p1": p1}


def test_calibration_record_from_a_pilot_campaign(pipeline):
    rec = pipeline["rec1"]
    assert rec["stage"] == "calibration" and not rec["usable_for_freeze"]  # smoke: never freezable
    assert set(rec["selected"]) == {f"{k},{a}" for k in X.FORMULATIONS for a in X.ANNEALERS}
    for key, params in rec["selected"].items():
        kind = key.split(",")[0]
        assert params["lam_target"] in (1000, 10000) and config_id(kind, params) in rec["selection"]["selected"][key]["table"]
    assert rec["best_formulation"] in X.FORMULATIONS and "ties to the order" in rec["best_formulation_rule"]
    assert rec["inputs"]["n_runs_scored"] == 32
    a = runner.audit(pipeline["d"])
    assert a["complete"] and a["smoke"]


def test_final_record_adds_reproducible_matching_budgets(pipeline):
    rec = pipeline["rec2"]
    rm = rec["runtime_matching"]
    assert rec["stage"] == "final" and set(rm["budgets_evaluations"]["9"]) == {"SA", "SQA"}
    assert all(v >= 1 for v in rm["budgets_evaluations"]["9"].values())
    assert rm["hardware"]["hosts"] and rec["inputs"]["calibration_record_sha256"] == X.sha256_file(pipeline["p1"])
    with pytest.raises(ValueError, match="did not run with this calibration record"):
        final_record(pipeline["rec1"], "0" * 64, SHA, pipeline["d2"], allow_smoke=True)
    with pytest.raises(ValueError, match="smoke"):
        calibration_record(CFG, SHA, pipeline["d"], cal=REDUCED)


@pytest.fixture(scope="module")
def ctx(pipeline, tmp_path_factory):
    cfg = copy.deepcopy(CFG)
    cfg["certification"]["perturbed_models"]["initial_limit_seconds"] = 2
    cfg["certification"]["perturbed_models"]["max_cumulative_seconds"] = 4
    return JobContext(cfg, SHA, pipeline["rec2"], str(tmp_path_factory.mktemp("cache")))


def _pilot(job, **kw):
    """An evaluation-type job pointed at the pilot instance (handler test only, never via the runner)."""
    return {**job, "case": CASE, "level": LEVEL, "split": "pilot-handler-test", **SMALL, **kw}


def test_every_evaluation_handler_runs_on_a_pilot_instance(ctx):
    one = {}
    for e in X.EXPERIMENTS:
        if e in X.PILOT_EXPERIMENTS:
            continue
        for j in X.enumerate_jobs(CFG, e):
            one.setdefault((j["type"], j.get("variant"), j.get("formulation"), str(j.get("setting"))[:4]), j)
    picked = {}
    for (t, v, f, s), j in one.items():
        picked.setdefault((t, v), j)
    assert {k[0] for k in picked} == {"anneal", "random_sampling", "local_search", "engineering_reference", "encoded_minimum",
                                      "perturbed_anneal", "perturbed_certification", "embedding"}
    for (t, v), j in sorted(picked.items(), key=lambda kv: str(kv[0])):
        extra = {}
        if t == "random_sampling":
            extra = {"checkpoints": [100, 2000]}
        elif t == "local_search" and v == "A":
            extra = {"restarts": 5}
        elif t == "embedding":
            extra = {"timeout": 5, "graph": "pegasus_graph(16)"}
        out = HANDLERS[t](_pilot(j, **extra), ctx)
        json.dumps(out)  # every payload is plain JSON
        if t == "local_search" and v != "A":
            assert out["evaluation_budget"] == ctx.record["runtime_matching"]["budgets_evaluations"]["9"][j["matched_to"]]


def test_q3b_showcase_and_sensitivity_models_resolve(ctx):
    for e in ("q3_controls", "showcase", "slack_precision_sweep", "penalty_sensitivity", "band_tolerance_sensitivity"):
        for j in X.enumerate_jobs(CFG, e):
            if j["type"] == "encoded_minimum":
                out = HANDLERS["encoded_minimum"](_pilot(j), ctx)
                g = out["results"][j["solver"]]["ground"]
                assert g["certified"] and "unrestricted" in g
                break


def test_perturbed_certification_reuses_identical_models(ctx):
    j = next(j for j in X.enumerate_jobs(CFG, "quantization_noise") if j["type"] == "perturbed_certification")
    a = HANDLERS["perturbed_certification"](_pilot(j), ctx)
    b = HANDLERS["perturbed_certification"](_pilot(j), ctx)
    for s in ("SA", "SQA"):
        if "certification" in b[s]:
            assert b[s]["certification"].get("from_cache") and b[s]["model_key"] == a[s]["model_key"]
        else:
            assert b[s]["same_model_as"] == "SA"
