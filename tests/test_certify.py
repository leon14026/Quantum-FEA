"""Perturbed-model certification policy (Decision 10). Small models and tiny limits only."""

import dataclasses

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
