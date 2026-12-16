"""Tie-aware ground states and per-run scoring (review of PR #3, item 2).

One optimizer certifies the minimum energy but not every design that reaches it, and the lowest
energy a run observes can belong to an excited state. These cases pin both down.
"""

import dataclasses
import itertools

import numpy as np
import pytest

from qfea.attribution import classify_run, model_ground_class
from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, lam_one_by_rule, slack_vars, xvar
from qfea.verify import (
    brute_force,
    certified_valid_minimum,
    encoded_minimizers,
    encoded_minimum_miqp,
    invalid_state_bound,
)

TRI = "cases/triangle.json"
OPT = (1, 1, 1)  # lightest feasible triangle design


def _tri():
    inst = load_instance(TRI)
    return inst, inst.mass(OPT)


def _q1_crossover(inst, a, b) -> float:
    """Exact Q1 weight at which designs a and b have equal energy."""
    m_ref = inst.heaviest_mass()
    ra, rb = (inst.z(a) - 1) ** 2, (inst.z(b) - 1) ** 2
    return (inst.mass(b) - inst.mass(a)) / m_ref / (ra - rb)


def _q1(inst, lam):
    base = Formulation("Q1", 1.0, lam)
    return dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5))


def test_tied_minimizers_with_different_feasibility_are_all_found():
    inst, m_opt = _tri()
    lam = _q1_crossover(inst, (0, 1, 1), OPT)  # infeasible (0,1,1) ties the optimum
    form = _q1(inst, lam)
    g = encoded_minimizers(inst, form, m_opt=m_opt)
    found = {tuple(m["design"]) for m in g["minimizers"]}
    assert found == {(0, 1, 1), OPT}
    assert g["complete"] and g["unrestricted"]
    assert g["any_feasible"] and not g["all_feasible"]
    assert g["any_success"]["0.01"] and not g["all_success"]["0.01"]
    assert model_ground_class(g, 0.01) == "mixed"
    # A single optimizer returns only one of them, so it cannot settle the classification.
    one = encoded_minimum_miqp(inst, form, threads=1)
    assert tuple(one["design"]) in found
    # Enumeration agrees on the tie set.
    ref = certified_valid_minimum(inst, form)
    assert set(ref["designs"]) == found


def test_tie_between_the_optimum_and_heavier_feasible_designs():
    inst, m_opt = _tri()
    lam = _q1_crossover(inst, OPT, (0, 1, 2))
    g = encoded_minimizers(inst, _q1(inst, lam), m_opt=m_opt, thresholds=(0.01, 0.10))
    found = {tuple(m["design"]) for m in g["minimizers"]}
    assert found == {OPT, (0, 1, 2), (0, 2, 1)}  # mirror designs tie too
    assert g["all_feasible"]
    assert model_ground_class(g, 0.01) == "mixed"  # all feasible, but only the optimum is within 1%
    assert model_ground_class(g, 0.10) == "all minimizers succeed"
    with pytest.raises(ValueError):
        model_ground_class(g, 0.02)  # not evaluated


def test_near_tie_is_reported_and_makes_attribution_unresolved():
    inst, m_opt = _tri()
    lam0 = _q1_crossover(inst, (0, 1, 1), OPT)
    r_diff = (inst.z((0, 1, 1)) - 1) ** 2 - (inst.z(OPT) - 1) ** 2
    lam = lam0 + 5e-8 / r_diff  # the infeasible design now sits 5e-8 above the optimum
    g = encoded_minimizers(inst, _q1(inst, lam), m_opt=m_opt)
    assert [tuple(m["design"]) for m in g["minimizers"]] == [OPT]
    assert [tuple(m["design"]) for m in g["near_ties"]] == [(0, 1, 1)]
    assert g["near_ties"][0]["energy_gap"] == pytest.approx(5e-8, rel=1e-3)
    assert g["attribution"]["0.01"] == "unresolved"
    assert model_ground_class(g, 0.01) == "unresolved"


def test_unique_minimum_is_resolved():
    inst, m_opt = _tri()
    g = encoded_minimizers(inst, _q1(inst, 10.0), m_opt=m_opt)
    assert [tuple(m["design"]) for m in g["minimizers"]] == [OPT]
    assert g["complete"] and g["next_gap"] > 1e-7 and not g["near_ties"]
    assert model_ground_class(g, 0.01) == "all minimizers succeed"


def test_incomplete_enumeration_is_unresolved():
    inst, m_opt = _tri()
    lam = _q1_crossover(inst, OPT, (0, 1, 2))
    g = encoded_minimizers(inst, _q1(inst, lam), m_opt=m_opt, max_designs=1)
    assert not g["complete"]
    assert model_ground_class(g, 0.01) == "unresolved"


@pytest.mark.parametrize("kind", ["Q1", "Q2", "Q3", "Q4"])
def test_tie_sets_match_enumeration_on_the_9_bar_pilot(kind):
    from qfea.timing import formulation, load_pilot

    for level in ("easy", "medium", "hard"):
        inst = load_pilot(9, level)
        f = formulation(kind, inst, 1000.0, 9)
        f = dataclasses.replace(f, lam_one=lam_one_by_rule(inst, f, 1.5))
        g = encoded_minimizers(inst, f)
        ref = certified_valid_minimum(inst, f)
        assert g["complete"]
        assert {tuple(m["design"]) for m in g["minimizers"]} == set(ref["designs"]), (kind, level)
        assert g["energy"] == pytest.approx(ref["objective"], abs=1e-9)


def test_coarse_slack_moves_the_q4_ground_state_off_the_optimum():
    """Finite-bit regression: with 4 slack bits at weight 2,000 the Q4 minimum on the triangle is
    a pair of heavier feasible mirror designs, not the optimum; 6 bits restore the optimum."""
    inst, m_opt = _tri()
    for bits, expected in ((4, {(0, 1, 2), (0, 2, 1)}), (6, {OPT})):
        base = Formulation("Q4", 1.0, 2000.0, bits=bits)
        form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5))
        g = encoded_minimizers(inst, form, m_opt=m_opt)
        assert {tuple(m["design"]) for m in g["minimizers"]} == expected
        assert g["all_feasible"]


# ---------------------------------------------------------------------- runs
def _sample(inst, form, design, slack: int | None) -> dict:
    s = {xvar(i, k): int(k == design[i]) for i, adm in enumerate(inst.admissible) for k in adm}
    if form.kind == "Q4":
        for b, v in enumerate(slack_vars("s", form.bits)):
            s[v] = (slack >> b) & 1
    return s


def _q4_triangle():
    inst, m_opt = _tri()
    base = Formulation("Q4", 1.0, 2000.0, bits=6)
    form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5))
    g = encoded_minimizers(inst, form, m_opt=m_opt)
    assert [tuple(m["design"]) for m in g["minimizers"]] == [OPT]  # the ground state is the optimum
    best_slack = encoded_minimum_miqp(inst, form, threads=1)["slack"]["s"]
    return inst, m_opt, form, build_bqm(inst, form), g, best_slack


def test_run_that_misses_the_ground_state_is_not_called_a_ground_state_success():
    inst, m_opt, form, bqm, g, best = _q4_triangle()
    wrong = (best + 3) % 64
    reads = [_sample(inst, form, OPT, wrong),  # the optimum's design with a poor slack: excited
             _sample(inst, form, (0, 1, 1), 0)]  # lighter, infeasible
    r = classify_run(inst, form, bqm, reads, g, m_opt)
    assert r["success"]  # the lightest feasible read is the optimum ...
    assert not r["result"]["is_ground_state"]  # ... but it is an excited state
    assert r["success_source"] == "excited read"
    assert not r["ground_state_hit"] and r["lowest_energy_gap"] > 1e-9
    # Whichever read is lowest in this run, it is still above the certified minimum.
    assert r["lowest_observed_energy"] > g["energy"]


def test_lowest_observed_read_can_be_excited_even_when_it_is_the_run_result():
    inst, m_opt, form, bqm, g, best = _q4_triangle()
    reads = [_sample(inst, form, OPT, (best + 1) % 64)]
    r = classify_run(inst, form, bqm, reads, g, m_opt)
    assert r["result"]["is_lowest_observed"] and not r["result"]["is_ground_state"]
    assert r["success_source"] == "excited read"


def test_run_that_hits_the_ground_state():
    inst, m_opt, form, bqm, g, best = _q4_triangle()
    reads = [_sample(inst, form, OPT, best), _sample(inst, form, (2, 2, 2), 0)]
    r = classify_run(inst, form, bqm, reads, g, m_opt)
    assert r["ground_state_hit"] and r["result"]["is_ground_state"]
    assert r["success_source"] == "ground-state read"
    assert r["lowest_energy_gap"] == pytest.approx(0.0, abs=1e-9)


def test_run_without_feasible_reads_and_bad_inputs():
    inst, m_opt, form, bqm, g, best = _q4_triangle()
    r = classify_run(inst, form, bqm, [_sample(inst, form, (0, 0, 0), 0)], g, m_opt)
    assert r["result"] is None and not r["success"] and r["success_source"] is None
    with pytest.raises(ValueError):
        classify_run(inst, form, bqm, [], g, m_opt)
    with pytest.raises(ValueError):
        classify_run(inst, form, bqm, [_sample(inst, form, OPT, best)], {"energy": None, "certified": False}, m_opt)
    with pytest.raises(ValueError):  # a read below the certified minimum means the certificate is wrong
        classify_run(inst, form, bqm, [_sample(inst, form, OPT, best)], {**g, "energy": g["energy"] + 1.0}, m_opt)


def test_energies_are_recomputed_not_taken_from_the_sampler():
    inst, m_opt, form, bqm, g, best = _q4_triangle()
    s = _sample(inst, form, OPT, best)
    r = classify_run(inst, form, bqm, [s], g, m_opt)
    assert r["lowest_observed_energy"] == pytest.approx(float(bqm.energy(s)), abs=0)
    assert np.isfinite(r["lowest_observed_energy"])


# ---------------------------------------------------------------------- full-model domain
# Follow-up review: the MIQP certifies the valid one-hot domain only. Ground-state claims need a
# proof that no invalid state of the full binary model is lower (or tied).

def _invalid_minimum(bqm):
    """Brute-force minimum over invalid one-hot states (triangle-sized models only)."""
    vs, best = list(bqm.variables), None
    for bits in itertools.product((0, 1), repeat=len(vs)):
        s = dict(zip(vs, bits))
        g = {}
        for k, x in s.items():
            if isinstance(k, tuple) and k[0] == "x":
                g[k[1]] = g.get(k[1], 0) + x
        if all(c == 1 for c in g.values()):
            continue
        e = bqm.energy(s)
        if best is None or e < best[0]:
            best = (e, s)
    return best


def _small_penalty(lam_one):
    """Triangle Q1 at weight 10 with a deliberately small lam_one: the valid minimum is the
    optimum (1, 1, 1) with energy 0.5184."""
    inst, m_opt = _tri()
    form = Formulation("Q1", lam_one, 10.0)
    return inst, m_opt, form, build_bqm(inst, form)


def test_valid_domain_certificate_alone_never_resolves_ground_state_claims():
    inst, m_opt, form, bqm = _small_penalty(0.1)
    g = encoded_minimizers(inst, form, m_opt=m_opt)
    assert g["certified"] and not g["unrestricted"]  # certified=True, unrestricted=False
    assert g["domain"]["scope"] == "valid one-hot designs only" and g["domain"]["method"] == "penalty bound failed"
    assert [tuple(m["design"]) for m in g["minimizers"]] == [OPT]
    assert brute_force(bqm)["energy"] < g["energy"] - 0.1  # an invalid state really is lower
    assert set(g["attribution"].values()) == {"unresolved"}
    for t in (0.005, 0.01, 0.02):
        assert model_ground_class(g, t) == "unresolved"


def test_run_sampling_only_the_valid_minimum_is_not_a_ground_state_hit():
    """The review's example: the run sees only the valid minimum; a lower invalid state exists
    but was never sampled, so the below-minimum guard cannot fire."""
    inst, m_opt, form, bqm = _small_penalty(0.1)
    g = encoded_minimizers(inst, form, m_opt=m_opt)
    r = classify_run(inst, form, bqm, [_sample(inst, form, OPT, None)], g, m_opt)
    assert r["lowest_observed_energy"] == pytest.approx(g["energy"], abs=1e-9)
    assert r["ground_state_hit"] is None and r["lowest_energy_gap"] is None  # not True
    assert r["result"]["is_ground_state"] is None and r["ground_energy"] is None
    assert r["ground_diagnostics"].startswith("unresolved")
    assert not r["sampled_below_valid_minimum"]
    assert r["success"] and r["success_source"] == "unresolved"  # ordinary success is kept


def test_sampled_invalid_state_below_the_valid_minimum_is_flagged_not_an_error():
    inst, m_opt, form, bqm = _small_penalty(0.1)
    g = encoded_minimizers(inst, form, m_opt=m_opt)
    low_e, low = _invalid_minimum(bqm)
    r = classify_run(inst, form, bqm, [low, _sample(inst, form, OPT, None)], g, m_opt)
    assert r["sampled_below_valid_minimum"] and r["lowest_observed_energy"] == pytest.approx(low_e)
    assert r["ground_state_hit"] is None
    assert r["success"] and r["n_valid"] == 1


def test_separate_certificate_proves_the_full_domain_when_the_penalty_bound_fails():
    inst, m_opt, form, bqm = _small_penalty(0.3)  # lam_one 0.3 < E* 0.518, yet every invalid state is higher
    g0 = encoded_minimizers(inst, form, m_opt=m_opt)
    assert not g0["unrestricted"] and model_ground_class(g0, 0.01) == "unresolved"
    g = encoded_minimizers(inst, form, m_opt=m_opt, unrestricted_certificate=30.0)
    assert g["unrestricted"] and g["domain"]["method"] == "invalid-state certificate"
    inv_e, _ = _invalid_minimum(bqm)
    assert g["domain"]["certificate"]["bound"] == pytest.approx(inv_e, abs=1e-7)
    assert inv_e > g["energy"] + 1e-7
    assert model_ground_class(g, 0.01) == "all minimizers succeed"
    r = classify_run(inst, form, bqm, [_sample(inst, form, OPT, None)], g, m_opt)
    assert r["ground_state_hit"] is True and r["success_source"] == "ground-state read"


def test_certificate_refutes_the_valid_minimum_when_an_invalid_state_is_lower():
    inst, m_opt, form, bqm = _small_penalty(0.1)
    g = encoded_minimizers(inst, form, m_opt=m_opt, unrestricted_certificate=30.0)
    assert not g["unrestricted"] and g["domain"]["scope"].startswith("refuted")
    assert g["domain"]["certificate"]["best_invalid_energy"] == pytest.approx(brute_force(bqm)["energy"], abs=1e-9)
    assert model_ground_class(g, 0.01) == "unresolved"


def test_inconclusive_certificate_is_unresolved(monkeypatch):
    import qfea.verify as V

    inst, m_opt, form, _ = _small_penalty(0.3)
    monkeypatch.setattr(V, "invalid_state_bound", lambda *a, **k: {"status": "9", "bound": None, "best_invalid_energy": None, "sample": None})
    g = V.encoded_minimizers(inst, form, m_opt=m_opt, unrestricted_certificate=0.01)
    assert not g["unrestricted"] and "inconclusive" in g["domain"]["method"]
    assert model_ground_class(g, 0.01) == "unresolved"


@pytest.mark.parametrize("kind,bits", [("Q1", None), ("Q4", 3), ("Q2", 3)])
def test_penalty_bound_premise_holds_on_the_built_model(kind, bits):
    """Every invalid state of the BQM as built costs at least lam_one (other terms are >= 0)."""
    inst, _ = _tri()
    for lam_one in (0.05, 0.4, 3.0):
        form = Formulation(kind, lam_one, 10.0, bits=bits) if bits else Formulation(kind, lam_one, 10.0)
        bqm = build_bqm(inst, form)
        inv_e, _ = _invalid_minimum(bqm)
        assert inv_e >= lam_one - 1e-9, (kind, lam_one, inv_e)
        c = invalid_state_bound(inst, form)
        assert c["status"] == "Optimal" and c["bound"] == pytest.approx(inv_e, abs=1e-7)
