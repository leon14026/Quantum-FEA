import pytest

from qfea.exact import enumerate_all, milp_lightest
from qfea.problem import load_instance

TRI = "cases/triangle.json"
PILOT = "cases/pilot7.json"


def test_triangle_regression():
    """EXPERIMENT_PROTOCOL.md triangle test. Catalogue indices 0, 1, 2 are areas 1, 2, 4."""
    inst = load_instance(TRI)
    assert (inst.lower, inst.upper) == pytest.approx((1 / 1.1, 1 / 0.9))
    ref = enumerate_all(inst)
    assert ref["n_designs"] == 27
    assert ref["n_feasible"] == 5
    feasible = {tuple(map(int, d)) for d, f in zip(ref["designs"], ref["feasible"]) if f}
    assert feasible == {(1, 1, 1), (0, 1, 2), (0, 2, 1), (2, 0, 2), (2, 2, 0)}

    # Lightest feasible: areas (2, 2, 2)
    assert ref["lightest_feasible"] == [(1, 1, 1)]
    assert ref["lightest_mass"] == pytest.approx(9.65685, abs=1e-5)
    assert inst.z((1, 1, 1)) == pytest.approx(0.95711, abs=1e-5)

    # Closest stiffness: areas (4, 1, 4) and (4, 4, 1)
    assert set(ref["closest"]) == {(2, 0, 2), (2, 2, 0)}
    assert inst.z((2, 0, 2)) == pytest.approx(1.00888, abs=1e-5)
    assert inst.mass((2, 0, 2)) == pytest.approx(15.07107, abs=1e-5)

    # The two objectives must disagree.
    assert set(ref["lightest_feasible"]).isdisjoint(ref["closest"])


@pytest.mark.parametrize("path", [TRI, PILOT])
@pytest.mark.parametrize("solver", ["cbc", "gurobi"])
def test_milp_matches_enumeration(path, solver):
    inst = load_instance(path)
    ref = enumerate_all(inst)
    res = milp_lightest(inst, solver)
    assert res["certified"], res
    assert res["design"] in ref["lightest_feasible"]
    assert res["objective"] == pytest.approx(ref["lightest_mass"], rel=1e-9)


@pytest.mark.parametrize("size", [9, 14, 27, 44])
def test_cbc_matches_gurobi_on_every_pilot_target(size):
    """Regression: with CBC's default objective cutoff increment, the 44-bar easy pilot came back
    from CBC 0.021% heavier than the true optimum, reported optimal (gap 6e-14). Both backends
    must now return the same mass on every pilot instance."""
    from qfea.timing import load_pilot

    for level in ("easy", "medium", "hard"):
        inst = load_pilot(size, level)
        cbc, grb = milp_lightest(inst, "cbc"), milp_lightest(inst, "gurobi")
        assert cbc["certified"] and grb["certified"]
        assert inst.mass(cbc["design"]) == pytest.approx(inst.mass(grb["design"]), rel=1e-12), (size, level)
