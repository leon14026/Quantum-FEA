import numpy as np
import pytest

from qfea.problem import load_instance
from qfea.qubo import (
    Formulation,
    build_bqm,
    midpoint_centre,
    min_residual,
    slack_step,
    unbalanced_centre,
)
from qfea.verify import energy_check

TRI = "cases/triangle.json"
PILOT = "cases/pilot7.json"


def forms_for(inst):
    return [
        Formulation("Q1", 3.0, 40.0),
        Formulation("Q2", 3.0, 20.0, bits=3),
        Formulation("Q3", 3.0, 40.0, centre=midpoint_centre(inst), label="Q3b"),
        Formulation("Q4", 3.0, 40.0, bits=4),
    ]


@pytest.mark.parametrize("path", [TRI, PILOT])
def test_bqm_energy_matches_direct_objective(path):
    """Expanded QUBO energy equals the objective computed term by term, offsets included,
    on random bitstrings that include invalid one-hot states."""
    inst = load_instance(path)
    for form in forms_for(inst):
        bqm = build_bqm(inst, form)
        assert energy_check(inst, form, bqm, n_samples=400) < 1e-9, form.name


def test_q3_with_centre_one_equals_q1():
    inst = load_instance(PILOT)
    q1 = build_bqm(inst, Formulation("Q1", 5.0, 30.0))
    q3a = build_bqm(inst, Formulation("Q3", 5.0, 30.0, centre=1.0, label="Q3a"))
    assert q1.offset == pytest.approx(q3a.offset)
    for v in q1.variables:
        assert q1.get_linear(v) == pytest.approx(q3a.get_linear(v))
    for (u, v), w in q1.quadratic.items():
        assert q3a.get_quadratic(u, v) == pytest.approx(w)


def test_midpoint_centre_and_edge_penalty_ratio():
    inst = load_instance(TRI)  # t = 0.10
    l, u = inst.lower, inst.upper
    assert midpoint_centre(inst) == pytest.approx(1.0101, abs=1e-4)
    assert (u - 1) ** 2 / (1 - l) ** 2 == pytest.approx(1.49, abs=0.01)


def test_unbalanced_penalty_is_a_shifted_square():
    a, b, u = 0.3, 2.0, 1.1
    c = unbalanced_centre(a, b, u)
    z = np.linspace(0.5, 1.5, 11)
    diff = (-a * (u - z) + b * (u - z) ** 2) - b * (z - c) ** 2
    assert np.ptp(diff) < 1e-12  # differs only by a constant


@pytest.mark.parametrize("bits", [1, 2, 3, 4, 6])
def test_slack_residual_bounds(bits):
    inst = load_instance(TRI)
    l, u = inst.lower, inst.upper
    d = slack_step(inst, bits)
    z = np.linspace(l, u, 4001)
    q4 = min_residual(inst, Formulation("Q4", 1.0, 1.0, bits=bits), z)
    q2 = min_residual(inst, Formulation("Q2", 1.0, 1.0, bits=bits), z)
    assert q4.max() <= d * d / 4 + 1e-15
    assert q4.max() == pytest.approx(d * d / 4, rel=1e-3)  # bound is attained
    np.testing.assert_allclose(q2, 2 * q4, atol=1e-15)  # mirrored grids: Q2 = 2 x Q4


def test_formulation_validation():
    with pytest.raises(ValueError):
        Formulation("Q3", 1.0, 1.0)
    with pytest.raises(ValueError):
        Formulation("Q4", 1.0, 1.0)
    with pytest.raises(ValueError):
        Formulation("Q5", 1.0, 1.0)
