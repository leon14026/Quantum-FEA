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
            assert e["K_stretch"][1] >= entry["peak"]["K"]  # stiff side of the most common stiffness


@pytest.mark.parametrize("path", [ROOT / "cases" / "pilot7.json", PILOT9], ids=lambda p: p.stem)
def test_event_sweep_matches_brute_force(path):
    """The feasible fraction can fall as well as rise, so check the first stretch reaching each
    level against a brute-force count inside every stretch between consecutive events."""
    inst = load_instance(path)
    z, exact = T.z_distribution(inst, seed=None)
    assert exact
    l, u = inst.lower, inst.upper
    events = np.unique(np.concatenate([z / u, z / l]))
    mids = np.sqrt(events[:-1] * events[1:])
    frac = np.array([np.mean((z >= l * s) & (z <= u * s)) for s in mids])
    assert np.any(np.diff(frac[: int(np.argmax(frac)) + 1]) < 0)  # not monotone before the peak
    for level in T.LEVELS.values():
        t = T.stiff_side_target(z, l, u, level)
        j = int(np.argmax(frac >= level))
        assert t["s_start"] == pytest.approx(events[j], rel=1e-14)
        assert t["s_end"] == pytest.approx(events[j + 1], rel=1e-14)
        assert t["share"] == pytest.approx(frac[j], abs=1e-15)
        # No design of the population sits on a band edge at the chosen target.
        assert np.min(np.abs(np.concatenate([z - l * t["s"], z - u * t["s"]]))) > 0


def test_lattice_targets_sit_inside_their_stretch():
    inst = load_instance(PILOT9)
    z, _ = T.z_distribution(inst, seed=None)
    for lv in T.LEVELS:
        e = TARGETS["cases"]["pilot_09b_s10000"]["levels"][lv]
        K_lo, K_hi = e["K_stretch"]
        assert K_lo < e["K"] < K_hi
        for K in (K_lo * (1 + 1e-9), K_hi * (1 - 1e-9)):  # the whole stretch has the same fraction
            assert T.share(z, inst.lower, inst.upper, inst.K_target / K) == e["share"]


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


@pytest.mark.parametrize("shift", [0.999, 1.0, 1.001])
@pytest.mark.parametrize("level", ["easy", "medium", "hard", "bone"])
def test_weight_needed_matches_brute_force(level, shift):
    base = T.instance_at(PILOT9, level)
    ti = replace(base, K_target=base.K_target * shift)
    opt = milp_lightest(ti, "gurobi")["objective"]
    w = T.weight_needed(ti, opt)
    assert w["weight"] == pytest.approx(brute_weight(ti), rel=1e-10)
    assert w["q2_equivalent_weight"] == w["weight"] / 2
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


def test_success_baseline_matches_enumeration():
    ti = T.instance_at(PILOT9, "medium")
    r = enumerate_all(ti)
    opt = r["lightest_mass"]
    b = T.success_baseline(ti, opt, (0.01, 0.05))
    feas = (r["z"] >= ti.lower) & (r["z"] <= ti.upper)
    assert b["feasible"] == pytest.approx(feas.mean())
    assert b["feasible_within_0.05"] == pytest.approx((feas & (r["mass"] <= opt * 1.05)).mean())
    assert b["feasible_within_0.01"] <= b["feasible_within_0.05"] <= b["feasible"]
