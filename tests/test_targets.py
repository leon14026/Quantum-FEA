import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from qfea import targets as T
from qfea.exact import enumerate_all, milp_lightest
from qfea.problem import load_instance

ROOT = Path(__file__).resolve().parents[1]
TARGETS = json.loads((ROOT / "cases" / "targets.json").read_text())
PILOT9 = ROOT / "cases" / "pilot" / "pilot_09b_s10000.json"
PILOT44 = ROOT / "cases" / "pilot" / "pilot_44b_s10000.json"


def brute_weight(inst):
    """max over designs lighter than the optimum of (saving / m_ref) / dist(z, band)^2, by enumeration."""
    r = enumerate_all(inst)
    m, z, opt = r["mass"], r["z"], r["lightest_mass"]
    miss = np.maximum(inst.lower - z, 0) + np.maximum(z - inst.upper, 0)
    lighter = m < opt * (1 - T.LIGHTER_MARGIN)
    if not lighter.any():
        return 0.0
    return float(np.max((opt - m[lighter]) / inst.heaviest_mass() / miss[lighter] ** 2))


def test_every_case_has_three_targets_at_the_right_share():
    cases = sorted(p.stem for p in (ROOT / "cases" / "eval").glob("*.json")) + \
        sorted(p.stem for p in (ROOT / "cases" / "pilot").glob("*.json"))
    assert sorted(TARGETS["cases"]) == sorted(cases)
    for name, entry in TARGETS["cases"].items():
        Ks = [entry["levels"][lv]["K"] for lv in ("easy", "medium", "hard")]
        assert Ks == sorted(Ks), name  # harder = rarer = stiffer
        for lv, level in T.LEVELS.items():
            e = entry["levels"][lv]
            # The share reaches the level; with exact populations it can overshoot by one design's
            # worth of lumpiness, with sampled ones by a few samples.
            assert level <= e["share"] < level * 1.05, (name, lv, e["share"])
            assert e["lightest_design_excluded"], (name, lv)
            assert e["K"] > entry["peak"]["K"]  # stiff side of the most common stiffness


def test_target_is_the_stiffest_reaching_the_level():
    """Exact population: a slightly stiffer target falls below the level."""
    inst = load_instance(PILOT9)
    z, exact = T.z_distribution(inst, seed=10_000)
    assert exact
    for lv, level in T.LEVELS.items():
        K = TARGETS["cases"]["pilot_09b_s10000"]["levels"][lv]["K"]
        assert T.share(z, inst.lower, inst.upper, inst.K_target / K) >= level
        assert T.share(z, inst.lower, inst.upper, inst.K_target / (K * (1 + 1e-9))) < level


def test_exact_share_matches_enumeration():
    inst = load_instance(PILOT9)
    K = TARGETS["cases"]["pilot_09b_s10000"]["levels"]["medium"]["K"]
    assert enumerate_all(replace(inst, K_target=K))["feasible_fraction"] == pytest.approx(
        TARGETS["cases"]["pilot_09b_s10000"]["levels"]["medium"]["share"], abs=1e-15)


def test_sampling_is_seeded_and_separate_per_geometry():
    inst = load_instance(PILOT44)
    a, exact = T.z_distribution(inst, seed=10_000)
    b, _ = T.z_distribution(inst, seed=10_000)
    c, _ = T.z_distribution(inst, seed=10_001)
    assert not exact and len(a) == T.N_SAMPLES
    np.testing.assert_array_equal(a, b)
    assert not np.array_equal(a, c)


def test_instance_at_levels():
    for lv in ("easy", "medium", "hard"):
        ti = T.instance_at(PILOT44, lv)
        assert ti.K_target == TARGETS["cases"]["pilot_44b_s10000"]["levels"][lv]["K"]
        assert ti.admissible is not None and ti.name.endswith(lv)
    assert T.instance_at(PILOT44, "bone").K_target == pytest.approx(3440.0)


def test_showcase_has_the_eighteen_geometries_with_a_feasible_bone_design():
    elig = {n for n, e in TARGETS["cases"].items() if e.get("showcase_eligible")}
    assert len(elig) == 18
    assert {"eval_14b_s00000", "eval_44b_s00004"}.isdisjoint(elig)  # bone target out of range
    for n, e in TARGETS["cases"].items():
        if n.startswith("eval"):
            assert e["showcase_eligible"] == e["reference"]["has_feasible_design"]


@pytest.mark.parametrize("level", ["easy", "medium", "hard", "bone"])
def test_weight_needed_matches_brute_force(level):
    ti = T.instance_at(PILOT9, level)
    opt = milp_lightest(ti, "gurobi")["objective"]
    w = T.weight_needed(ti, opt)
    assert w["weight"] == pytest.approx(brute_weight(ti), rel=1e-8)
    d = tuple(w["near_miss_design"])
    assert not ti.feasible(d) and ti.mass(d) < opt


def test_weight_needed_is_zero_without_lighter_designs():
    inst = load_instance(ROOT / "cases" / "pilot7.json")  # lightest admissible design is feasible
    w = T.weight_needed(inst, milp_lightest(inst, "gurobi")["objective"])
    assert w["weight"] == 0.0


def test_weight_needed_ignores_mass_ties():
    """The 44-bar pilot has equal-length base ties, so swapping their sizes gives designs with the
    optimum's exact mass. These must not count as lighter near misses."""
    ti = T.instance_at(PILOT44, "bone")
    opt = milp_lightest(ti, "gurobi")["objective"]
    w = T.weight_needed(ti, opt)
    assert w["near_miss_mass_saving"] > T.LIGHTER_MARGIN


def test_targets_file_is_reproducible():
    path = ROOT / "cases" / "targets.json"
    before = path.read_text()
    subprocess.run([sys.executable, str(ROOT / "scripts" / "build_targets.py")], check=True, cwd=ROOT, capture_output=True)
    assert path.read_text() == before
