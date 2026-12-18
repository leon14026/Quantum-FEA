"""Perturbed-model certification policy (Decision 10). Small models and tiny limits only."""

import dataclasses
import time

import numpy as np
import pytest

from qfea import perturb as P
from qfea.certify import certify_perturbed, extension_rule
from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, lam_one_by_rule
from qfea.timing import formulation, load_pilot
from qfea.verify import brute_force


def _stage(certified=False, incumbent=1.0, bound=0.995):
    return {"certified": certified, "incumbent": incumbent, "bound": bound}


def test_extension_rule_is_gap_based_offset_invariant_and_formulation_blind():
    assert extension_rule(_stage(incumbent=1.0, bound=0.995))  # gap 0.005 <= 0.01
    assert not extension_rule(_stage(incumbent=1.0, bound=0.9))  # gap 0.1
    assert not extension_rule(_stage(certified=True))  # nothing to extend
    assert not extension_rule(_stage(incumbent=None))
    for c in (-1e6, 0.0, 123.4):  # adding a constant to the energy changes nothing
        assert extension_rule(_stage(incumbent=1.0 + c, bound=0.995 + c))
        assert not extension_rule(_stage(incumbent=1.0 + c, bound=0.95 + c))


def test_small_perturbed_model_is_certified_and_matches_brute_force():
    inst = load_instance("cases/triangle.json")
    base = Formulation("Q4", 1.0, 50.0, bits=3)
    form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5))
    pm = P.quantize(build_bqm(inst, form), 6)
    r = certify_perturbed(pm, initial_limit=10, max_cumulative=20)
    assert r["certified"] and r["classification"] == "certified" and not r["extended"]
    assert r["domain"].startswith("full binary model")
    assert r["incumbent_energy"] == pytest.approx(brute_force(pm)["energy"], abs=1e-9)
    assert len(r["stages"]) == 1 and r["stages"][0]["status"] == "Optimal"


def test_uncertified_model_is_unresolved_with_its_bound_and_gap_recorded():
    inst = load_pilot(9, "medium")
    pm = P.additive_noise(build_bqm(inst, formulation("Q2", inst, 1000.0, 9)), 0.01, P.noise_rng(0, 1, 1, 4, 0))
    r = certify_perturbed(pm, initial_limit=0.05, max_cumulative=0.05)
    assert not r["certified"] and r["classification"] == "unresolved" and not r["extended"]
    s = r["stages"][0]
    assert s["status"] == "TimeLimit" and s["bound"] is not None and s["incumbent"] is not None
    assert r["abs_gap"] == pytest.approx(s["incumbent"] - s["bound"])


def test_extension_continues_the_same_solve_up_to_the_cumulative_cap():
    inst = load_pilot(9, "medium")
    pm = P.additive_noise(build_bqm(inst, formulation("Q2", inst, 1000.0, 9)), 0.01, P.noise_rng(0, 1, 1, 4, 1))
    r = certify_perturbed(pm, initial_limit=0.05, max_cumulative=0.3, gap_threshold=1e12)  # force the rule to fire
    assert r["extended"] and len(r["stages"]) == 2
    assert r["seconds_total"] <= 0.3 + 1.0  # cumulative cap (plus solver overhead)
    if not r["certified"]:
        assert r["stages"][1]["bound"] >= r["stages"][0]["bound"] - 1e-9  # resumed, not restarted
    w = certify_perturbed(pm, initial_limit=0.05, max_cumulative=0.05, limit="work")
    assert w["limit_type"] == "work"
    with pytest.raises(ValueError):
        certify_perturbed(pm, initial_limit=10, max_cumulative=5)


# ---------------------------------------------------------------------- cumulative cap and agreement gate
def _hard_model():
    """A 44-bar perturbed model that is not solved within a few seconds (a scaled-down stand-in
    for a 9-bar model that runs past 120 s)."""
    inst = load_pilot(44, "medium")
    return P.additive_noise(build_bqm(inst, formulation("Q4", inst, 1000.0, 10)), 0.01, P.noise_rng(0, 3, 1, 3, 0))


def test_the_pinned_gurobi_resets_limits_on_each_optimize_call():
    """Why qfea.certify allocates only the remaining budget: on gurobipy 14 a second optimize()
    with TimeLimit T runs another T seconds, not T minus the first call's time."""
    import gurobipy as gp
    from gurobipy import GRB

    from qfea.verify import bqm_arrays

    order, h, J, off = bqm_arrays(_hard_model())
    md = gp.Model()
    md.Params.OutputFlag, md.Params.MIPGap, md.Params.Threads = 0, 0.0, 1
    x = md.addVars(len(order), vtype=GRB.BINARY)
    q = gp.QuadExpr()
    for a, b in zip(*np.nonzero(J)):
        q.add(x[int(a)] * x[int(b)], float(J[a, b]))
    md.setObjective(gp.quicksum(float(h[i]) * x[i] for i in range(len(order))) + q + off, GRB.MINIMIZE)
    md.Params.TimeLimit = 0.3
    md.optimize()
    md.Params.TimeLimit = 0.6
    t = time.perf_counter()
    md.optimize()
    assert md.Status == GRB.TIME_LIMIT and time.perf_counter() - t > 0.5  # a fresh 0.6 s, not 0.3 s


def test_two_stage_solve_stays_within_the_cumulative_cap():
    """Scaled-down D10 policy: 0.5 s then extension to 1.5 s cumulative (ratio as 120/300)."""
    t = time.perf_counter()
    r = certify_perturbed(_hard_model(), initial_limit=0.5, max_cumulative=1.5, gap_threshold=1e12)  # force extension
    elapsed = time.perf_counter() - t
    s1, s2 = r["stages"]
    assert r["extended"] and not r["certified"] and r["classification"] == "unresolved"
    assert s2["limit_given"] == pytest.approx(1.5 - s1["seconds"], abs=1e-9)  # only what is left
    assert r["budget_used"] == pytest.approx(s1["seconds"] + s2["seconds"])
    assert r["budget_used"] <= 1.5 + 0.1 and r["overrun"] == pytest.approx(r["budget_used"] - 1.5)
    assert elapsed - r["build_seconds"] <= 1.5 + 0.2  # measured from outside, not only as reported
    assert "not optimal" in r["unresolved_reason"]


def test_work_limit_is_cumulative_too():
    r = certify_perturbed(_hard_model(), initial_limit=0.2, max_cumulative=0.5, limit="work", gap_threshold=1e12)
    assert r["extended"] and r["stages"][1]["limit_given"] == pytest.approx(0.5 - r["stages"][0]["work"])
    assert r["budget_used"] == pytest.approx(sum(s["work"] for s in r["stages"])) and r["budget_used"] <= 0.5 + 0.02


def test_no_second_stage_when_the_first_used_the_whole_budget():
    r = certify_perturbed(_hard_model(), initial_limit=0.5, max_cumulative=0.52, gap_threshold=1e12)
    assert not r["extended"] and len(r["stages"]) == 1 and "exhausted" in r["extension_skipped"]


class _Skewed:
    """A model whose energy evaluation is off by delta: the decoded incumbent then disagrees with
    the solver objective (stands in for a wrong energy function or a precision failure)."""

    def __init__(self, bqm, delta):
        self._bqm, self._delta = bqm, delta

    def __getattr__(self, name):
        return getattr(self._bqm, name)

    def energy(self, sample):
        return self._bqm.energy(sample) + self._delta


def test_certification_requires_energy_objective_and_bound_to_agree():
    inst = load_instance("cases/triangle.json")
    base = Formulation("Q4", 1.0, 50.0, bits=3)
    bqm = build_bqm(inst, dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5)))
    good = certify_perturbed(bqm, initial_limit=10, max_cumulative=10)
    a = good["agreement"]
    assert good["certified"] and a["passed"] and a["integrality_violation"] <= 1e-6
    assert abs(a["energy_vs_objective"]) <= a["tolerance"] and abs(a["objective_vs_bound"]) <= a["tolerance"]
    bad = certify_perturbed(_Skewed(bqm, 1e-6), initial_limit=10, max_cumulative=10)
    assert bad["stages"][0]["optimal"] and not bad["certified"]  # the solver says optimal; the gate says no
    assert bad["classification"] == "unresolved" and "recomputed energy disagrees" in bad["unresolved_reason"]
    assert bad["agreement"]["energy_vs_objective"] == pytest.approx(1e-6, rel=1e-3)
    tiny = certify_perturbed(_Skewed(bqm, 1e-12), initial_limit=10, max_cumulative=10)
    assert tiny["certified"]  # inside the 1e-9 relative tolerance


def test_a_certification_job_with_two_distinct_models_stays_within_its_bound(tmp_path):
    """Both models, both stages: the job's wall time is within the policy bound the runner uses."""
    import copy
    import json as _json
    from pathlib import Path as _Path

    from qfea import experiment as X
    from qfea.jobs import HANDLERS, JobContext
    from qfea.runner import policy_bound

    cfg, sha = X.load_config(_Path(__file__).resolve().parents[1] / "configs" / "experiment-v1.0-rc2.json")
    full = next(j for j in X.enumerate_jobs(cfg, "quantization_noise") if j["type"] == "perturbed_certification")
    assert policy_bound(full, cfg) == 2 * (300 + 10) + 10  # 630 s, both models x both stages
    cfg = copy.deepcopy(cfg)
    cfg["certification"]["perturbed_models"].update(initial_limit_seconds=0.2, max_cumulative_seconds=0.5,
                                                    extension_gap=1e12, model_overhead_seconds=1.0,
                                                    job_overhead_seconds=1.0)
    job = next(j for j in X.enumerate_jobs(cfg, "quantization_noise")
               if j["type"] == "perturbed_certification" and j["formulation"] == "Q4" and j["perturbation"] == "additive_noise")
    job = {**job, "case": "pilot_09b_s10000", "level": "medium"}
    sel = {f"{k},{a}": {"lam_target": 1000 if a == "SA" else 3160, "kappa": 1.5, **({"centre_fraction": 0.75} if k == "Q3c" else {})}
           for k in X.FORMULATIONS for a in X.ANNEALERS}  # SA and SQA settings differ: two distinct models
    ctx = JobContext(cfg, sha, {"selected": sel}, str(tmp_path))
    t = time.perf_counter()
    out = HANDLERS["perturbed_certification"](job, ctx)
    elapsed = time.perf_counter() - t
    assert out["SA"]["model_key"] != out["SQA"]["model_key"] and "certification" in out["SQA"]
    for s in ("SA", "SQA"):
        assert out[s]["certification"]["budget_used"] <= 0.5 + 0.1
    assert elapsed <= policy_bound(job, cfg)  # 2 x (0.5 + 1) + 1 = 4 s
    _json.dumps(out)
