import pytest

from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, decode
from qfea.solvers import SAMPLERS


@pytest.mark.parametrize("name", sorted(SAMPLERS))
def test_samplers_find_triangle_optimum(name):
    """Smoke test: both samplers accept the mixed tuple labels and find the known optimum."""
    inst = load_instance("cases/triangle.json")
    form = Formulation("Q4", 10, 50, bits=4)
    bqm = build_bqm(inst, form)
    result = SAMPLERS[name](bqm, num_reads=100, num_sweeps=1000, seed=1)
    assert len(result["reads"]) == 100
    best = min(result["reads"], key=lambda r: r["energy"])
    assert best["energy"] == pytest.approx(bqm.energy(best["sample"]), abs=1e-9)
    assert decode(inst, form, best["sample"])["design"] == (1, 1, 1)
