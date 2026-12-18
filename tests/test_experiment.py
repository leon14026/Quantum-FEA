"""Job enumeration, seeds and the evaluation guard (Decisions 6-10, 12). Reads only case names."""

import json
import random
from pathlib import Path

import pytest

from qfea import experiment as X

ROOT = Path(__file__).resolve().parents[1]
CFG_PATH = ROOT / "configs" / "experiment-v1.0-rc2.json"
CFG, SHA = X.load_config(CFG_PATH)


@pytest.fixture(scope="module")
def counts():
    return X.counts(CFG)


def test_status_and_traceability():
    assert CFG["status"] == "APPROVED DESIGN — PENDING IMPLEMENTATION REVIEW AND FORMAL FREEZE"
    assert (ROOT / "configs" / "experiment-v1.0-rc1.json").exists()  # kept for traceability
    assert CFG["supersedes"]["version"] == "1.0-rc1"


def test_approved_run_counts(counts):
    assert counts["calibration"]["anneal"] == 21_120  # 12 x 4 x 2 x 22 x 10
    assert counts["quantization_noise"]["perturbed_anneal"] == 15_840  # 12 x 4 x 2 x 11 x 15
    assert counts["quantization_noise"]["perturbed_certification"] == 324  # 3 x 4 x 27, before dedup
    assert counts["schedule_check"]["anneal"] == 960  # 12 x 4 x 2 x 10 at 4,000 sweeps
    m = counts["main"]
    assert m["anneal"] == 14_400  # 60 x 4 x 2 x 30
    for c in ("random_sampling", "local_search_A", "local_search_B-SA", "local_search_B-SQA"):
        assert m[c] == 1_800  # 60 x 30
    assert counts["embedding"]["embedding"] == 288


def test_job_ids_are_unique_and_do_not_depend_on_order():
    seen = {}
    for e in X.EXPERIMENTS:
        for j in X.enumerate_jobs(CFG, e):
            assert j["id"] not in seen, (j, seen.get(j["id"]))
            seen[j["id"]] = j
    jobs = X.enumerate_jobs(CFG, "calibration")
    shuffled = jobs[:]
    random.Random(3).shuffle(shuffled)
    for j in shuffled[:200]:
        ident = {k: v for k, v in j.items() if k not in ("id", "requires_gurobi")}
        assert X.job_id(dict(reversed(list(ident.items())))) == j["id"]  # key order does not matter


def test_calibration_uses_common_random_numbers_across_configurations():
    jobs = X.enumerate_jobs(CFG, "calibration")
    anneal = [j for j in jobs if j["type"] == "anneal"]
    by_cell = {}
    for j in anneal:
        by_cell.setdefault((j["case"], j["level"], j["formulation"], j["solver"], j["replicate"]), set()).add(j["seed"])
    assert all(len(s) == 1 for s in by_cell.values())  # one seed per cell, shared by all 22 configurations
    assert len({next(iter(s)) for s in by_cell.values()}) == len(by_cell)  # and distinct across cells
    assert {j["split"] for j in jobs} == {"pilot"}
    assert all(j["case"].startswith("pilot_") for j in jobs)
    assert {(j["reads"], j["sweeps"]) for j in anneal} == {(100, 1000)}


def test_seed_streams_do_not_collide_between_experiments():
    seeds = {}
    for e in ("calibration", "main", "schedule_check", "quantization_noise"):
        seeds[e] = {j["seed"] for j in X.enumerate_jobs(CFG, e) if "seed" in j and j["seed"] is not None}
    names = list(seeds)
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            assert not seeds[names[a]] & seeds[names[b]], (names[a], names[b])


def test_pilot_jobs_are_allowed_and_evaluation_jobs_are_refused_before_freeze(tmp_path):
    pilot = X.enumerate_jobs(CFG, "calibration")[0]
    X.assert_authorized(pilot, CFG, SHA)
    for e in ("main", "quantization_noise", "schedule_check", "embedding", "showcase"):
        job = X.enumerate_jobs(CFG, e)[0]
        with pytest.raises(X.EvaluationNotAuthorized, match="FROZEN"):
            X.assert_authorized(job, CFG, SHA, auth_path=tmp_path / "none.json")
    bad = {**pilot, "case": "eval_" + pilot["case"]}
    with pytest.raises(X.EvaluationNotAuthorized):
        X.assert_authorized(bad, CFG, SHA)


def test_a_frozen_config_still_needs_a_matching_authorization(tmp_path):
    frozen = {**CFG, "status": "FROZEN v1.0"}
    job = X.enumerate_jobs(CFG, "main")[0]
    auth = tmp_path / "evaluation.json"
    with pytest.raises(X.EvaluationNotAuthorized, match="no evaluation authorization"):
        X.assert_authorized(job, frozen, SHA, auth_path=auth)
    auth.write_text(json.dumps({"config_sha256": "0" * 64, "calibration_record_sha256": "c"}))
    with pytest.raises(X.EvaluationNotAuthorized, match="different configuration"):
        X.assert_authorized(job, frozen, SHA, auth_path=auth, calibration_sha="c")
    auth.write_text(json.dumps({"config_sha256": SHA, "calibration_record_sha256": "c"}))
    with pytest.raises(X.EvaluationNotAuthorized, match="calibration record"):
        X.assert_authorized(job, frozen, SHA, auth_path=auth, calibration_sha="other")
    X.assert_authorized(job, frozen, SHA, auth_path=auth, calibration_sha="c")  # all three match


def test_the_synthetic_split_cannot_carry_real_work():
    syn = {"id": "s", "experiment": "synthetic", "type": "synthetic", "split": "synthetic", "case": "none"}
    X.assert_authorized(syn, CFG, SHA)
    main = X.enumerate_jobs(CFG, "main")[0]
    with pytest.raises(X.EvaluationNotAuthorized):
        X.assert_authorized({**main, "split": "synthetic"}, CFG, SHA)
    with pytest.raises(X.EvaluationNotAuthorized):
        X.assert_authorized({**syn, "case": main["case"]}, CFG, SHA)


def test_no_repository_authorization_exists_yet():
    assert not (ROOT / "authorizations" / "evaluation.json").exists()


def test_every_seed_is_accepted_by_the_samplers():
    for e in X.EXPERIMENTS:
        for j in X.enumerate_jobs(CFG, e):
            if j.get("seed") is not None:
                assert 0 <= j["seed"] < 2 ** 31, (e, j["id"])
