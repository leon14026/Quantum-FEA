"""Synthetic checks for the geometry-level inference (review of PR #3, item 1). No experimental
data is used: every data set here is generated in the test."""

import itertools
from collections import Counter

import numpy as np
import pytest

from qfea import stats as S

SIZES = (9, 14, 27, 44)
LEVELS = ("easy", "medium", "hard")
REPS = 30


def synthetic_rows(seed=0, geometry_effect=0.3, base=(0.6, 0.5)):
    """4 sizes x 5 geometries x 3 targets x 2 methods x 30 replicates. Each geometry shifts both
    methods' success chance by a shared random effect and the A-B gap by another, so targets of
    a geometry are correlated, as in the experiment."""
    rng = np.random.default_rng(seed)
    rows = []
    for size in SIZES:
        for g in range(5):
            geom = f"g{size}_{g}"
            shift = rng.normal(0, geometry_effect)
            gap_shift = rng.normal(0, geometry_effect)
            for level in LEVELS:
                pa = np.clip(base[0] + shift + gap_shift / 2, 0.02, 0.98)
                pb = np.clip(base[1] + shift - gap_shift / 2, 0.02, 0.98)
                for r in range(REPS):
                    rows.append({"size": size, "geometry": geom, "level": level, "method": "A", "replicate": r, "success": rng.random() < pa})
                    rows.append({"size": size, "geometry": geom, "level": level, "method": "B", "replicate": r, "success": rng.random() < pb})
    return rows


def test_resamples_keep_whole_geometries_strata_and_method_pairs():
    rows = synthetic_rows()
    sums = S.cluster_sums(S.paired_differences(rows, "A", "B"))
    rng = np.random.default_rng(1)
    for _ in range(50):
        drawn = S.draw_geometries(sums, rng)
        assert Counter(size for size, _ in drawn) == {s: 5 for s in SIZES}  # five per size
        res = S.expand_resample(rows, drawn)
        for pos, (size, geom) in enumerate(drawn):
            cl = [r for r in res if r["cluster"] == pos]
            assert {r["source_geometry"] for r in cl} == {geom} and {r["size"] for r in cl} == {size}
            # every target, method and replicate of the geometry travels together
            assert len(cl) == len(LEVELS) * 2 * REPS
            keys = Counter((r["level"], r["replicate"]) for r in cl)
            assert set(keys.values()) == {2}  # each (target, replicate) keeps its A-B pair
            assert {(r["level"], r["method"]) for r in cl} == {(lv, m) for lv in LEVELS for m in "AB"}
        # The resampled data still pairs cleanly and its estimate equals the bootstrap formula.
        d = S.paired_differences(res, "A", "B")
        assert len(d) == 3 * len(drawn)
        direct = S.estimate(S.cluster_sums(d))
        formula = sum(sums[k][0] for k in drawn) / sum(sums[k][1] for k in drawn)
        assert direct == pytest.approx(formula, abs=1e-12)


def test_paired_differences_refuse_broken_pairs():
    rows = synthetic_rows()
    with pytest.raises(ValueError, match="unpaired"):
        S.paired_differences([r for r in rows if not (r["method"] == "B" and r["replicate"] == 7 and r["geometry"] == "g9_0")], "A", "B")
    with pytest.raises(ValueError, match="duplicate"):
        S.paired_differences(rows + [rows[0]], "A", "B")


def test_unresolved_targets_get_weight_zero_and_their_geometry_is_still_drawn():
    rows = synthetic_rows()
    d = S.paired_differences(rows, "A", "B")
    resolved = {k: True for k in d}
    resolved[(9, "g9_0", "hard")] = False
    for lv in LEVELS:  # a geometry with no resolved target at all
        resolved[(14, "g14_2", lv)] = False
    sums = S.cluster_sums(d, resolved)
    kept = [v for k, v in d.items() if resolved[k]]
    assert S.estimate(sums) == pytest.approx(np.mean(kept), abs=1e-12)
    assert sums[(14, "g14_2")] == (0.0, 0)
    # Changing an unresolved target's value changes nothing.
    d2 = dict(d)
    d2[(9, "g9_0", "hard")] = 99.0
    assert S.estimate(S.cluster_sums(d2, resolved)) == S.estimate(sums)
    # The empty geometry is still a candidate in every draw for its size.
    rng = np.random.default_rng(3)
    seen = Counter(k for _ in range(400) for k in S.draw_geometries(sums, rng))
    assert seen[(14, "g14_2")] > 0


def test_sign_flip_is_exact_and_two_sided():
    sums = {(9, f"g{i}"): (float(v), 3) for i, v in enumerate([0.5, -0.2, 0.9, 0.1])}
    vals = np.array([v[0] for v in sums.values()])
    obs = abs(vals.sum())
    brute = np.mean([abs(np.dot(sg, vals)) >= obs - 1e-12 for sg in itertools.product((-1, 1), repeat=4)])
    r = S.sign_flip_pvalue(sums)
    assert r["method"] == "exact" and r["patterns"] == 16 and r["p"] == pytest.approx(brute)
    flipped = {k: (-v[0], v[1]) for k, v in sums.items()}
    assert S.sign_flip_pvalue(flipped)["p"] == r["p"]  # two-sided
    zero = {k: (0.0, 3) for k in sums}
    assert S.sign_flip_pvalue(zero)["p"] == 1.0


def test_sign_flip_with_twenty_geometries_enumerates_every_pattern():
    sums = S.cluster_sums(S.paired_differences(synthetic_rows(), "A", "B"))
    r = S.sign_flip_pvalue(sums)
    assert len(sums) == 20 and r["method"] == "exact" and r["patterns"] == 2**20
    assert 2 / 2**20 <= r["p"] <= 1.0


def test_holm_step_down():
    adj = S.holm({"a": 0.01, "b": 0.04, "c": 0.03, "d": 0.20, "e": 0.001, "f": 0.5})
    assert adj["e"] == pytest.approx(0.006)
    assert adj["a"] == pytest.approx(0.05)
    assert adj["c"] == pytest.approx(0.12)
    assert adj["b"] == pytest.approx(0.12)  # monotone: never below an earlier step
    assert adj["d"] == pytest.approx(0.40)
    assert adj["f"] == pytest.approx(0.5)


def test_geometry_bootstrap_is_wider_than_resampling_targets_when_targets_are_correlated():
    """Why the unit is the geometry: with a shared geometry effect, resampling the 60 targets
    independently understates the uncertainty."""
    rows = synthetic_rows(seed=4, geometry_effect=0.35)
    d = S.paired_differences(rows, "A", "B")
    sums = S.cluster_sums(d)
    cl = S.bootstrap(sums, n_resamples=4000, seed=(S.BOOTSTRAP_STREAM, 1))
    as_targets = {(k[0], f"{k[1]}:{k[2]}"): (v, 1) for k, v in d.items()}  # every target its own cluster
    naive = S.bootstrap(as_targets, n_resamples=4000, seed=(S.BOOTSTRAP_STREAM, 1))
    width = lambda r: r["ci"][1] - r["ci"][0]
    assert cl["estimate"] == pytest.approx(naive["estimate"])
    assert width(cl) > 1.3 * width(naive)
    assert cl["empty_resamples"] == 0


def test_bootstrap_is_reproducible_from_its_seed():
    sums = S.cluster_sums(S.paired_differences(synthetic_rows(), "A", "B"))
    a = S.bootstrap(sums, n_resamples=500, seed=(S.BOOTSTRAP_STREAM, 2))
    b = S.bootstrap(sums, n_resamples=500, seed=(S.BOOTSTRAP_STREAM, 2))
    c = S.bootstrap(sums, n_resamples=500, seed=(S.BOOTSTRAP_STREAM, 3))
    assert np.array_equal(a["draws"], b["draws"]) and not np.array_equal(a["draws"], c["draws"])


# ---------------------------------------------------------------------- Decision 11 reporting
def test_practical_classes_follow_the_interval_and_the_5pp_reference():
    from qfea.stats import PRACTICAL_PP, practical_class

    assert PRACTICAL_PP == 5.0
    assert practical_class((5.5, 12.0)).startswith("practically meaningful: above")
    assert practical_class((-20.0, -6.0)).startswith("practically meaningful: below")
    assert practical_class((-4.0, 4.9)).startswith("practically negligible")
    assert practical_class((-1.0, 8.0)).startswith("inconclusive")
    assert practical_class((5.0, 9.0)).startswith("inconclusive")  # touching the threshold is not above it


def test_family_report_applies_holm_over_the_six_contrasts_and_keeps_every_difference():
    from qfea.stats import family_report

    rng = np.random.default_rng(1)
    sizes = (9, 27, 44, 60)
    fam = {}
    for i, name in enumerate(["SA Q4-Q1", "SA Q2-Q4", "SA Q3c-Q1", "SQA Q4-Q1", "SQA Q2-Q4", "SQA Q3c-Q1"]):
        shift = 0.3 if i == 0 else 0.0  # one clear effect, five nulls
        fam[name] = {(s, g): (float(np.sum(rng.normal(shift, 0.05, 3))), 3) for s in sizes for g in range(5)}
    rep = family_report(fam, n_resamples=500)
    c = rep["contrasts"]
    assert len(c) == 6 and rep["correction"] == "Holm step-down" and rep["alpha"] == 0.05
    assert c["SA Q4-Q1"]["statistically_significant"] and c["SA Q4-Q1"]["estimate_pp"] > 25
    assert c["SA Q4-Q1"]["practical"].startswith("practically meaningful: above")
    for k, v in c.items():
        assert v["p_holm"] >= v["p_raw"]  # Holm never lowers a p-value
        assert "estimate_pp" in v and "ci95_pp" in v  # every difference reported, significant or not
    assert c["SA Q4-Q1"]["patterns"] == 2 ** 20
    again = family_report(fam, n_resamples=500)
    assert again["contrasts"]["SQA Q2-Q4"]["ci95_pp"] == c["SQA Q2-Q4"]["ci95_pp"]  # seeded
