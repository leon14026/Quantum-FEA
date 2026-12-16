import itertools
import math

import numpy as np
import pytest

from qfea import fea
from qfea.problem import load_instance

TRI = "cases/triangle.json"
PILOT = "cases/pilot7.json"


@pytest.mark.parametrize("path", [TRI, PILOT])
def test_determinate_and_stable(path):
    truss = load_instance(path).truss
    rep = truss.determinacy_report()
    assert rep["count_ok"], rep  # m + r = 2j
    assert rep["full_rank"], rep
    assert truss.solve_statics()["residual"] < 1e-12


def test_pilot_has_no_zero_force_bars():
    forces = load_instance(PILOT).truss.bar_forces()
    assert np.min(np.abs(forces)) > 0.05


def _compare_with_fea(truss, areas):
    statics = truss.solve_statics()
    ref = fea.solve(truss, areas)
    assert ref["deflection"] == pytest.approx(truss.deflection(areas), rel=1e-12)
    # Determinate: bar forces and reactions do not depend on the areas.
    np.testing.assert_allclose(ref["bar_forces"], statics["bar_forces"], atol=1e-12)
    np.testing.assert_allclose(ref["reactions"], statics["reactions"], atol=1e-12)
    assert ref["reaction_dofs"] == truss.reaction_dofs


def test_triangle_matches_fea_and_closed_form_for_all_designs():
    inst = load_instance(TRI)
    for design in itertools.product(range(3), repeat=3):
        A = inst.design_areas(design)
        _compare_with_fea(inst.truss, A)
        closed = 0.5 / A[0] + (1 / A[1] + 1 / A[2]) / math.sqrt(2)
        assert inst.truss.deflection(A) == pytest.approx(closed, rel=1e-12)


def test_pilot_matches_fea_for_random_designs():
    inst = load_instance(PILOT)
    rng = np.random.default_rng(1)
    for _ in range(50):
        design = rng.integers(0, len(inst.areas), inst.truss.n_bars)
        _compare_with_fea(inst.truss, inst.design_areas(design))


def test_deflection_coefficients_are_nonnegative():
    # Single load measured along itself: every term is F^2 L / (P E A) >= 0.
    for path in (TRI, PILOT):
        assert np.all(load_instance(path).a >= 0)
