import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from qfea import fea
from qfea import geometry as G
from qfea.inputs import EngineeringInputs
from qfea.problem import load_instance
from qfea.truss import Truss

ROOT = Path(__file__).resolve().parents[1]
INPUTS = EngineeringInputs.load(ROOT / "inputs" / "engineering_v1.json")
EVAL = sorted((ROOT / "cases" / "eval").glob("*.json"))
PILOT = sorted((ROOT / "cases" / "pilot").glob("*.json"))
ALL = EVAL + PILOT


def test_bar_count_formula_gives_the_approved_sizes():
    assert {G.bar_count(nx, ny): (nx, ny) for nx, ny in G.SIZES.values()} == G.SIZES
    for (nx, ny) in G.SIZES.values():
        shape = G.storey_lattice(nx, ny, 0, 10.0, 10.0)
        assert len(shape["bars"]) == G.bar_count(nx, ny)
        assert len(shape["bars"]) + (nx + 1) == 2 * nx * ny  # m + r = 2j


def test_same_seed_same_layout_and_seeds_differ():
    a = G.storey_lattice(4, 4, 7, 10.0, 10.0)
    b = G.storey_lattice(4, 4, 7, 10.0, 10.0)
    c = G.storey_lattice(4, 4, 8, 10.0, 10.0)
    assert a == b
    assert a["nodes"] != c["nodes"]


def test_untilted_unjittered_lattice_leaves_ties_idle():
    """Why the rules tilt the posts: straight posts carry everything, so ties and diagonals
    get no force and their sizes would not matter."""
    shape = G.storey_lattice(3, 3, 0, 10.0, 10.0, tilt=0.0, jitter=0.0)
    t = Truss.from_dict({"name": "straight", **{k: shape[k] for k in ("nodes", "bars", "supports", "loads")}})
    f = t.unit_load_forces()
    posts = [i for i, (a, b) in enumerate(t.bars) if abs(t.nodes[a][0] - t.nodes[b][0]) < 1e-12]
    others = [i for i in range(t.n_bars) if i not in posts]
    assert np.allclose(f[others], 0, atol=1e-12)
    assert np.all(np.abs(f[posts]) > 0.3)


def test_segment_meeting_rules():
    assert G._segments_meet([0, 0], [2, 2], [0, 2], [2, 0])  # crossing
    assert G._segments_meet([0, 0], [2, 0], [1, 0], [1, 2])  # node touching a bar
    assert not G._segments_meet([0, 0], [1, 0], [0, 1], [1, 1])  # parallel apart
    assert not G._segments_meet([0, 0], [1, 1], [2, 0], [3, 1])


def test_expected_case_counts_and_disjoint_seeds():
    assert len(EVAL) == G.EVAL_PER_SIZE * len(G.SIZES)
    assert len(PILOT) == G.PILOT_PER_SIZE * len(G.SIZES)
    seed = lambda p: json.loads(p.read_text())["notes"]["seed"]  # noqa: E731
    assert all(seed(p) < G.PILOT_SEED_START for p in EVAL)
    assert all(seed(p) >= G.PILOT_SEED_START for p in PILOT)


@pytest.mark.parametrize("path", ALL, ids=lambda p: p.stem)
def test_case_meets_every_rule(path):
    d = json.loads(path.read_text())
    inst = load_instance(path)
    t = inst.truss
    nx, ny = d["notes"]["grid_nodes"]
    # Geometry inside the block, flat top, base on the support line.
    assert np.all(np.abs(t.nodes[:, 0]) <= INPUTS.width / 2 + 1e-9)
    assert np.allclose(t.nodes[:nx, 1], 0) and np.allclose(t.nodes[-nx:, 1], INPUTS.height)
    # Full base support: pin at node 0, vertical rollers at the other base nodes.
    assert t.supports == {0: (True, True), **{i: (False, True) for i in range(1, nx)}}
    # Uniform pressure: equal downward forces on every top node, resultant = design load.
    assert sorted(t.loads) == list(range(nx * (ny - 1), nx * ny))
    assert np.allclose([f for f in t.loads.values()], [0, -INPUTS.design_load / nx])
    assert t.load_magnitude == pytest.approx(INPUTS.design_load)
    # Re-running the acceptance checks accepts it.
    res = G.assess(t, INPUTS.material(), INPUTS.diameters, INPUTS.K_target, INPUTS.tolerance)
    assert res.accepted, res.reason
    assert np.all(inst.a >= 0)
    # Exact integer count (an int64 product wraps around at 44 bars).
    assert math.log10(inst.n_valid_designs()) == pytest.approx(d["notes"]["checks"]["log10_valid_designs"])


@pytest.mark.parametrize("path", [EVAL[0], EVAL[-1], PILOT[-1]], ids=lambda p: p.stem)
def test_case_matches_independent_fea(path):
    inst = load_instance(path)
    rng = np.random.default_rng(3)
    for _ in range(10):
        design = [int(rng.choice(a)) for a in inst.admissible]
        A = inst.design_areas(design)
        ref = fea.solve(inst.truss, A)
        assert ref["deflection"] == pytest.approx(inst.truss.deflection(A), rel=1e-10)
        np.testing.assert_allclose(ref["bar_forces"], inst.truss.bar_forces(), atol=1e-9)


def test_geometry_files_are_reproducible():
    paths = ALL + [ROOT / "cases" / "geometry_log.json"]
    before = {p: p.read_text() for p in paths}
    subprocess.run([sys.executable, str(ROOT / "scripts" / "build_geometries.py")], check=True, cwd=ROOT, capture_output=True)
    for p, text in before.items():
        assert p.read_text() == text, p
    assert sorted((ROOT / "cases" / "eval").glob("*.json")) == EVAL
