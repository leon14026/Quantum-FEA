"""Classical controls (Decisions 3 and 4): random sampling and local search. Pilots and the
triangle only."""

import numpy as np
import pytest

from qfea.controls import local_search, random_sampling
from qfea.exact import milp_lightest, validate_design
from qfea.problem import load_instance
from qfea.timing import load_pilot


@pytest.fixture(scope="module")
def p9():
    inst = load_pilot(9, "medium")
    return inst, inst.mass(milp_lightest(inst, "gurobi")["design"])


def test_random_sampling_checkpoints_share_one_sequence(p9):
    inst, m_opt = p9
    both = random_sampling(inst, 11, checkpoints=(100, 5000), m_opt=m_opt)
    first = random_sampling(inst, 11, checkpoints=(100,), m_opt=m_opt)
    a, b = both["checkpoints"]
    assert a["designs"] == 100 and b["designs"] == 5000
    assert a["best"] == first["checkpoints"][0]["best"] or (a["best"]["design"] == first["checkpoints"][0]["best"]["design"])
    assert a["n_feasible"] == first["checkpoints"][0]["n_feasible"]
    # nested: the later checkpoint can only be as good or better, and success is monotone
    if a["best"]:
        assert b["best"]["mass"] <= a["best"]["mass"]
        for t, ok in a["best"]["success"].items():
            assert (not ok) or b["best"]["success"][t]
    assert "prefix" in both["dependence"]


def test_random_sampling_does_not_depend_on_chunk_size(p9):
    inst, m_opt = p9
    r1 = random_sampling(inst, 3, checkpoints=(100, 3000), chunk=7, m_opt=m_opt)
    r2 = random_sampling(inst, 3, checkpoints=(100, 3000), chunk=4096, m_opt=m_opt)
    for x, y in zip(r1["checkpoints"], r2["checkpoints"]):
        assert x["n_feasible"] == y["n_feasible"] and x["best"]["design"] == y["best"]["design"]


def test_random_sampling_best_is_the_lightest_exactly_feasible_sample(p9):
    inst, m_opt = p9
    seed, n = 5, 2000
    r = random_sampling(inst, seed, checkpoints=(n,), m_opt=m_opt)
    # regenerate the same sequence independently and check by exact validation
    rng = np.random.default_rng(seed)
    counts = np.array([len(a) for a in inst.admissible])
    u = rng.random((n, inst.truss.n_bars))
    pos = np.minimum(np.floor(u * counts).astype(int), counts - 1)
    feas = []
    for row in pos:
        d = tuple(int(inst.admissible[i][p]) for i, p in enumerate(row))
        v = validate_design(inst, d)
        if v["feasible"]:
            feas.append(v["mass"])
    cp = r["checkpoints"][0]
    assert cp["n_feasible"] == len(feas)
    assert cp["best"]["mass"] == pytest.approx(min(feas), rel=0, abs=0)
    assert validate_design(inst, cp["best"]["design"])["feasible"]


def test_local_search_reports_the_lightest_feasible_candidate_ever_evaluated(p9):
    inst, m_opt = p9
    r = local_search(inst, 2, restarts=20, m_opt=m_opt, trace=True)
    feas = [inst.mass(d) for d in r["trace"] if inst.feasible(d)]
    assert r["best"]["mass"] == pytest.approx(min(feas), rel=1e-15)
    assert r["evaluations"] == len(r["trace"])
    assert validate_design(inst, r["best"]["design"])["feasible"]


def test_each_restart_ends_at_a_local_optimum(p9):
    inst, _ = p9
    r = local_search(inst, 9, restarts=10, trace=True)

    def key(d):
        z = inst.z(d)
        return (max(0.0, inst.lower - z, z - inst.upper), inst.mass(d))

    for log in r["restart_log"]:
        assert log["complete"]
        d = log["final"]
        for i, adm in enumerate(inst.admissible):
            for k in adm:
                if k != d[i]:
                    nb = list(d)
                    nb[i] = int(k)
                    assert not key(tuple(nb)) < key(d)  # no strictly better neighbour


def test_local_search_is_deterministic_and_respects_the_evaluation_budget(p9):
    inst, _ = p9
    a = local_search(inst, 4, restarts=None, max_evaluations=3000)
    b = local_search(inst, 4, restarts=None, max_evaluations=3000)
    assert a["best"] == b["best"] and a["evaluations"] == b["evaluations"]
    assert a["evaluations"] <= 3000
    assert a["evaluations"] > 3000 - a["neighbourhood_size"] - 1  # budget used up to one step
    assert a["restarts_incomplete"] == 1  # the last restart was cut short
    with pytest.raises(ValueError):
        local_search(inst, 4, restarts=10, max_evaluations=10)


def test_local_search_finds_the_triangle_optimum():
    inst = load_instance("cases/triangle.json")
    m_opt = inst.mass(milp_lightest(inst, "gurobi")["design"])
    r = local_search(inst, 1, restarts=100, m_opt=m_opt)
    assert r["best"]["exact_optimum"] and r["restarts_complete"] == 100


def test_infeasible_designs_are_never_reported():
    inst = load_instance("cases/triangle.json")
    for seed in range(5):
        for r in (random_sampling(inst, seed, checkpoints=(1, 50)), local_search(inst, seed, restarts=2)):
            bests = [c["best"] for c in r.get("checkpoints", [])] or [r["best"]]
            for b in bests:
                if b is not None:
                    assert validate_design(inst, b["design"])["feasible"]
