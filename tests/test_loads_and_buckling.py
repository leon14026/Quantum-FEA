import json
from pathlib import Path

import numpy as np
import pytest

from qfea import fea
from qfea.catalogue import Material, admissible_sizes, critical_load, euler_load, slenderness
from qfea.problem import load_instance
from qfea.truss import Truss

ROOT = Path(__file__).resolve().parents[1]
TI = Material("Ti-6Al-4V", E=110000.0, rho=0.00443, sigma_allow=760 / 1.5, buckling_k=1.0, buckling_fos=1.5, sigma_yield=760.0)


def two_post_frame(P=10.0, E=200.0, H=3.0, W=2.0):
    """Two vertical posts on a fully supported base, tied top and bottom, one diagonal,
    equal loads on the two top nodes (uniform pressure)."""
    return Truss.from_dict({
        "name": "two-post",
        "nodes": [[0, 0], [W, 0], [0, H], [W, H]],
        "bars": [[0, 1], [2, 3], [0, 2], [1, 3], [0, 3]],
        "supports": {"0": [True, True], "1": [False, True]},
        "loads": {"2": [0, -P / 2], "3": [0, -P / 2]},
        "E": E,
    })


def test_uniform_pressure_on_two_posts_matches_closed_form():
    t, A = two_post_frame(), 0.5
    rep = t.determinacy_report()
    assert rep["count_ok"] and rep["full_rank"]  # m + r = 5 + 3 = 2j
    np.testing.assert_allclose(t.bar_forces(), [0, 0, -5, -5, 0], atol=1e-12)
    # Each post shortens by (P/2) H / (E A); equal nodal loads -> deflection is their mean.
    assert t.deflection([A] * 5) == pytest.approx(5 * 3 / (200 * A))
    assert t.load_magnitude / t.deflection([A] * 5) == pytest.approx(2 * 200 * A / 3)  # K = 2EA/H
    assert fea.solve(t, [A] * 5)["deflection"] == pytest.approx(t.deflection([A] * 5), rel=1e-12)


def test_spread_load_deflection_is_work_conjugate_and_matches_fea():
    t = two_post_frame()
    # Skew the frame so every bar carries load, then compare with the stiffness solver.
    d = json.loads(json.dumps({"name": "skew", "nodes": [[0, 0], [2, 0], [0.4, 3], [2.3, 2.8]],
                              "bars": [list(b) for b in t.bars], "supports": {"0": [1, 1], "1": [0, 1]},
                              "loads": {"2": [0, -4], "3": [0, -6]}, "E": 200}))
    s = Truss.from_dict(d)
    areas = np.array([0.3, 0.5, 0.7, 0.4, 0.6])
    ref = fea.solve(s, areas)
    assert s.deflection(areas) == pytest.approx(ref["deflection"], rel=1e-12)
    assert ref["deflection"] == pytest.approx((ref["displacements"] @ s.load_vector) / 10.0, rel=1e-12)
    np.testing.assert_allclose(ref["bar_forces"], s.bar_forces(), atol=1e-10)
    assert np.all(s.flexibility_terms() >= 0)


def test_legacy_single_load_format_is_unchanged():
    case = json.loads((ROOT / "cases" / "pilot7.json").read_text())["truss"]
    legacy = Truss.from_dict(case)
    as_loads = Truss.from_dict({**{k: v for k, v in case.items() if k not in ("load_node", "load")},
                                "loads": {str(case["load_node"]): case["load"]}})
    np.testing.assert_array_equal(legacy.flexibility_terms(), as_loads.flexibility_terms())


def test_loads_must_share_one_direction():
    d = {"name": "bad", "nodes": [[0, 0], [1, 0], [0, 1]], "bars": [[0, 1], [1, 2], [0, 2]],
         "supports": {"0": [1, 1], "1": [0, 1]}, "loads": {"2": [0, -1], "1": [1, 0]}}
    with pytest.raises(ValueError):
        Truss.from_dict(d)


def test_johnson_meets_euler_at_transition_and_caps_at_yield():
    lam_c = TI.johnson_slenderness
    assert lam_c == pytest.approx(np.pi * np.sqrt(2 * 110000 / 760))  # about 53.5, L/d about 13.4
    d = 0.6
    L_c = lam_c * d / 4
    assert critical_load(TI, d, L_c * (1 - 1e-9)) == pytest.approx(euler_load(TI, d, L_c), rel=1e-6)
    A = np.pi * d**2 / 4
    for L in (0.5, 2.0, 5.0, L_c * 0.99):
        assert slenderness(TI, d, L) < lam_c
        assert critical_load(TI, d, L) < A * 760  # never above squash load
        assert critical_load(TI, d, L) <= euler_load(TI, d, L)  # stricter than Euler
    assert critical_load(TI, d, 2 * L_c) == euler_load(TI, d, 2 * L_c)  # Euler range unchanged


def test_without_yield_stress_screening_falls_back_to_euler():
    euler_only = Material(**{**TI.__dict__, "sigma_yield": None})
    assert critical_load(euler_only, 0.5, 5.8) == euler_load(euler_only, 0.5, 5.8)
    # Pilot bar 2 (F = -62.85 N, L = 5.80 mm): Euler keeps 0.5 mm, Johnson rejects it.
    assert admissible_sizes([-62.85], [5.80], [0.4, 0.5, 0.6, 0.8], euler_only)[0].tolist() == [1, 2, 3]
    assert admissible_sizes([-62.85], [5.80], [0.4, 0.5, 0.6, 0.8], TI)[0].tolist() == [2, 3]
