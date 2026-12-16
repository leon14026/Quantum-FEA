"""Independent validation of solver answers (review of PR #2, comments on exact.py and targets.py)."""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from qfea.exact import enumerate_all, milp_lightest, validate_design
from qfea.problem import load_instance
from qfea.targets import has_feasible_design

ROOT = Path(__file__).resolve().parents[1]
PILOT9 = ROOT / "cases" / "pilot" / "pilot_09b_s10000.json"


def edge_instance(side: str, nudge: float):
    """The 9-bar pilot with its target moved so the lightest admissible design sits on (nudge = 0),
    just inside (nudge < 0 for 'upper') or just outside a band edge. side is 'upper' or 'lower'."""
    inst = load_instance(PILOT9)
    thin = tuple(int(a[np.argmin(inst.areas[a])]) for a in inst.admissible)  # lightest design
    z_ref = inst.z(thin)
    edge = inst.upper if side == "upper" else inst.lower
    # z scales with K: z_new = z_ref * K_new / K_ref, so z_new = edge * (1 + nudge) when:
    K = inst.K_target * edge * (1 + nudge) / z_ref
    return replace(inst, K_target=K), thin


@pytest.mark.parametrize("side", ["upper", "lower"])
@pytest.mark.parametrize("nudge", [-1e-9, 0.0, 1e-9])
@pytest.mark.parametrize("solver", ["cbc", "gurobi"])
def test_references_at_and_around_band_edges(side, nudge, solver):
    inst, thin = edge_instance(side, nudge)
    ref = enumerate_all(inst)  # exact floating-point band test on every design
    r = milp_lightest(inst, solver)
    if ref["n_feasible"] == 0:
        # Lower edge, nudged out: the thinnest (most flexible) design is just too stiff, so nothing
        # qualifies. A backend may still accept it within its tolerance; it must not be certified.
        assert r["design"] is None and not r["certified"]
        assert all(x["reasons"] == ["outside the stiffness band"] for x in r["rejected"])
        return
    v = r["validation"]
    assert v["valid"] and r["certified"]
    assert inst.lower <= v["z"] <= inst.upper  # never certified outside the band, at any margin
    assert v["lower_margin"] >= 0 and v["upper_margin"] >= 0
    assert r["objective"] == pytest.approx(ref["lightest_mass"], rel=1e-12)
    if side == "upper":
        # The thinnest design is the overall lightest: it is the answer exactly when it qualifies.
        assert (tuple(r["design"]) == thin) == inst.feasible(thin)


def test_validate_design_reports_margins_and_problems():
    inst, thin = edge_instance("upper", 1e-6)  # thinnest design just outside the flexible edge
    v = validate_design(inst, thin, objective=inst.mass(thin))
    assert not v["feasible"] and not v["valid"] and v["upper_margin"] < 0
    assert "outside the stiffness band" in v["reasons"]
    v = validate_design(inst, thin, objective=inst.mass(thin) * 1.01)
    assert "solver objective disagrees with the recomputed mass" in v["reasons"]
    bad = list(thin)
    bad[0] = max(set(range(len(inst.areas))) - set(int(k) for k in inst.admissible[0]), default=-1)
    if bad[0] >= 0:
        assert any("inadmissible" in r for r in validate_design(inst, bad)["reasons"])


@pytest.mark.parametrize("solver", ["cbc", "gurobi"])
def test_backend_reported_optimum_that_fails_validation_is_not_certified(solver):
    """Simulate a backend that reports 'optimal' for a design outside the band whose mass does not
    match the reported objective. That is not a tolerance artefact a cut can repair, so the result
    must stay uncertified and keep the evidence."""
    inst = load_instance(PILOT9)
    thin = tuple(int(a[np.argmin(inst.areas[a])]) for a in inst.admissible)
    assert not inst.feasible(thin)
    r = milp_lightest(inst, solver, _decode_hook=lambda d: thin)
    assert not r["certified"]
    bad = r["rejected"][0]
    assert bad["design"] == list(thin) and bad["upper_margin"] < 0
    assert set(bad["reasons"]) == {"outside the stiffness band", "solver objective disagrees with the recomputed mass"}


@pytest.mark.parametrize("solver", ["cbc", "gurobi"])
def test_tolerance_accepted_design_just_outside_is_cut_and_resolved(solver):
    """Both backends accept the thinnest design 1e-9 beyond the flexible edge and call it optimal.
    Validation rejects it, cuts it and re-solves to the true optimum."""
    inst, thin = edge_instance("upper", 1e-9)
    assert not inst.feasible(thin)
    r = milp_lightest(inst, solver)
    assert [x["design"] for x in r["rejected"]] == [list(thin)]
    assert all(x["cuttable"] for x in r["rejected"])  # only band-only failures are cut
    assert r["certified"] and r["objective"] == pytest.approx(enumerate_all(inst)["lightest_mass"], rel=1e-12)


def test_backend_answer_with_wrong_size_is_never_certified():
    inst = load_instance(PILOT9)
    missing = next((i, k) for i, a in enumerate(inst.admissible) for k in range(len(inst.areas)) if k not in set(a))
    r = milp_lightest(inst, "gurobi", _decode_hook=lambda d: tuple(missing[1] if i == missing[0] else k for i, k in enumerate(d)))
    assert not r["certified"]
    assert any("inadmissible" in x for x in r["rejected"][0]["reasons"])


def test_feasibility_check_is_three_way():
    inst = load_instance(PILOT9)
    assert has_feasible_design(inst) is True
    far = replace(inst, K_target=inst.K_target * 100)  # far stiffer than any design
    assert has_feasible_design(far) is False
    with pytest.raises(RuntimeError, match="unresolved"):
        has_feasible_design(inst, time_limit=0.0)  # interrupted before any witness


# ---------------------------------------------------------------------- malformed designs
def _base():
    inst = load_instance(PILOT9)
    d = tuple(milp_lightest(inst, "gurobi")["design"])
    excl = next(((i, k) for i, a in enumerate(inst.admissible)
                 for k in range(len(inst.areas)) if k not in set(int(x) for x in a)), None)
    return inst, d, excl


def _malformed(kind, inst, d, excl):
    """(design, bar flagged or None for whole-design problems)."""
    one = lambda bar, v: tuple(v if i == bar else k for i, k in enumerate(d))  # noqa: E731
    return {
        "fractional": (one(0, 0.9), 0),  # int(0.9) would silently become 0
        "integral float": (one(1, float(d[1])), 1),
        "negative": (one(2, -1), 2),
        "out of range": (one(3, len(inst.areas)), 3),
        "excluded by screening": (one(excl[0], excl[1]), excl[0]) if excl else (None, None),
        "boolean": (one(4, True), 4),
        "numpy boolean": (one(5, np.bool_(True)), 5),
        "string": (one(6, "1"), 6),
        "none entry": (one(7, None), 7),
        "too short": (d[:-1], None),
        "too long": (d + (d[0],), None),
        "not a sequence": (5, None),
    }[kind]


KINDS = ["fractional", "integral float", "negative", "out of range", "excluded by screening", "boolean",
         "numpy boolean", "string", "none entry", "too short", "too long", "not a sequence"]


@pytest.mark.parametrize("kind", KINDS)
def test_malformed_design_is_refused_before_any_model_indexing(kind):
    inst, d, excl = _base()
    design, bar = _malformed(kind, inst, d, excl)
    if design is None:
        pytest.skip("no screened-out size on this pilot")
    v = validate_design(inst, design, objective=inst.mass(d))
    assert v["valid"] is False and v["cuttable"] is False and v["feasible"] is False
    assert "mass" not in v and "z" not in v  # nothing was computed from it
    if bar is not None:
        assert [b["bar"] for b in v["bad_entries"]] == [bar]
    import json
    json.dumps(v)  # the record stays serializable


@pytest.mark.parametrize("cast", [lambda d: np.array(d, dtype=np.int64), lambda d: [np.int32(k) for k in d],
                                  lambda d: list(np.array(d, dtype=np.uint8))], ids=["int64 array", "int32 list", "uint8"])
def test_numpy_integer_designs_are_valid(cast):
    inst, d, _ = _base()
    v = validate_design(inst, cast(d), objective=inst.mass(d))
    assert v["valid"] and v["cuttable"] is False and v["design"] == list(d)
    assert v["mass"] == inst.mass(d)


def test_non_finite_objective_is_never_valid():
    inst, d, _ = _base()
    for obj in (float("nan"), float("inf"), "abc"):
        v = validate_design(inst, d, objective=obj)
        assert not v["valid"] and "solver objective is not a finite number" in v["reasons"]


@pytest.mark.parametrize("solver", ["cbc", "gurobi"])
@pytest.mark.parametrize("kind", ["fractional", "negative", "out of range", "excluded by screening", "boolean", "too short"])
def test_malformed_backend_answer_is_never_certified_or_cut(kind, solver):
    inst, d, excl = _base()
    design, _ = _malformed(kind, inst, d, excl)
    if design is None:
        pytest.skip("no screened-out size on this pilot")
    r = milp_lightest(inst, solver, _decode_hook=lambda dec: design)
    assert not r["certified"] and r["design"] is None
    assert len(r["rejected"]) == 1 and not r["rejected"][0]["cuttable"]
