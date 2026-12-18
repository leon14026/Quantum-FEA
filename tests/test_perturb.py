"""Simulated coefficient perturbations (Decision 9) and their plan. Pilot models only."""

import dataclasses
import json
from pathlib import Path

import numpy as np
import pytest

from qfea import perturb as P
from qfea.qubo import build_bqm, lam_one_by_rule
from qfea.timing import formulation, load_pilot

ROOT = Path(__file__).resolve().parents[1]
CFG = json.loads((ROOT / "configs" / "experiment-v1.0-rc2.json").read_text())["experiments"]["quantization_noise"]


def _model(level="medium", kind="Q4"):
    inst = load_pilot(9, level)
    f = formulation(kind, inst, 1000.0, 9)
    f = dataclasses.replace(f, lam_one=lam_one_by_rule(inst, f, 1.5))
    return build_bqm(inst, f)


def test_quantization_is_deterministic_and_on_its_grid():
    bqm = _model()
    cm = P.c_max(bqm)
    for bits in CFG["settings"]["quantization_bits"]:
        a, b = P.quantize(bqm, bits), P.quantize(bqm, bits)
        assert P.model_key(a) == P.model_key(b)  # repeating it gives the same model
        assert P.model_key(P.quantize(a, bits)) == P.model_key(a)  # idempotent
        L = 2 ** (bits - 1) - 1
        coeffs = np.array(list(a.linear.values()) + list(a.quadratic.values()))
        assert np.allclose(coeffs / cm * L, np.rint(coeffs / cm * L), atol=1e-9)
        err = [abs(a.linear[v] - c) for v, c in bqm.linear.items()]
        err += [abs(a.quadratic[k] - c) for k, c in bqm.quadratic.items()]
        assert max(err) <= cm / (2 * L) + 1e-9 * cm  # rounding error at most half a level
        assert a.offset == bqm.offset


def test_noise_draws_are_independent_and_reproducible():
    bqm = _model()
    keys = set()
    for setting, (kind, f) in enumerate((("additive", P.additive_noise), ("relative", P.relative_noise))):
        for draw in range(3):
            m1 = f(bqm, 0.02, P.noise_rng(0, 1, 3, setting, draw))
            m2 = f(bqm, 0.02, P.noise_rng(0, 1, 3, setting, draw))
            assert P.model_key(m1) == P.model_key(m2)  # same seed, same draw
            keys.add(P.model_key(m1))
    assert len(keys) == 6  # every draw distinct
    rel = P.relative_noise(bqm, 0.0, P.noise_rng(0, 0, 0, 0, 0))
    assert P.model_key(rel) == P.model_key(bqm)  # zero noise changes nothing


def test_plan_matches_the_approved_settings_and_counts():
    assert CFG["settings"] == {"quantization_bits": [4, 6, 8], "additive_noise": [0.001, 0.005, 0.01, 0.02, 0.05],
                               "relative_noise": [0.01, 0.02, 0.05]}
    jobs = P.plan(CFG["settings"], CFG["noise_draws_per_setting"], CFG["sampling_seeds_per_draw"],
                  CFG["sampling_seeds_per_deterministic_setting"])
    assert len(jobs) == CFG["distinct_models_per_instance_formulation"] == 27  # 3 + 8 x 3
    assert sum(j["seeds"] for j in jobs) == CFG["runs_per_instance_formulation_sampler"] == 165  # 11 x 15
    quant = [j for j in jobs if j["kind"] == "quantization_bits"]
    assert len(quant) == 3 and all(j["draw"] == 0 and j["seeds"] == 15 for j in quant)  # never regenerated
    for j in jobs:
        if j["kind"] != "quantization_bits":
            assert j["seeds"] == 5
    assert sorted({j["setting"] for j in jobs}) == list(range(11))
    # 9-bar exact solves before deduplication: 3 levels x 4 formulations x 27 models = 324
    assert 3 * 4 * len(jobs) == CFG["exact_solves_9_bar"] == 324
    # sampled runs: 12 instances x 4 formulations x 2 annealers x 165 = 15,840
    assert CFG["instances"] * 4 * 2 * sum(j["seeds"] for j in jobs) == 15_840


def test_setting_order_is_fixed_and_unknown_settings_are_refused():
    order = P.setting_list(CFG["settings"])
    assert order[:3] == [("quantization_bits", 4), ("quantization_bits", 6), ("quantization_bits", 8)]
    assert order[3][0] == "additive_noise" and order[-1] == ("relative_noise", 0.05)
    shuffled = dict(reversed(list(CFG["settings"].items())))
    assert P.setting_list(shuffled) == order  # dict order does not move a setting's seed index
    with pytest.raises(ValueError):
        P.setting_list({**CFG["settings"], "bit_flips": [0.1]})


def test_additive_noise_scales_with_the_largest_coefficient_and_keeps_structure():
    bqm = _model()
    cm = P.c_max(bqm)
    m = P.additive_noise(bqm, 0.05, P.noise_rng(0, 1, 3, 7, 0))
    assert {frozenset(k) for k in m.quadratic} == {frozenset(k) for k in bqm.quadratic}  # absent couplings stay absent
    assert m.offset == bqm.offset  # the offset is never perturbed
    d = np.array([m.linear[v] - bqm.linear[v] for v in bqm.linear] + [m.quadratic[k] - bqm.quadratic[k] for k in bqm.quadratic])
    assert 0.03 * cm < d.std() < 0.07 * cm  # sigma x c_max, sample of hundreds of coefficients
    r = P.relative_noise(bqm, 0.05, P.noise_rng(0, 1, 3, 10, 0))
    zero = [v for v, c in bqm.linear.items() if c == 0.0]
    assert all(r.linear[v] == 0.0 for v in zero)  # zeros stay zero under relative noise


def test_the_cache_key_finds_repeated_models():
    bqm = _model()
    jobs = P.plan(CFG["settings"])
    models = [P.perturbed_model(bqm, j, 0, 1, 3, s) for s, j in enumerate(jobs)]
    models.append(P.quantize(bqm, 4))  # a repeat of the first deterministic setting
    keys = [P.model_key(m) for m in models]
    assert len(set(keys)) == len(jobs)  # the repeat is recognized


def test_sampling_seeds_are_distinct_within_a_setting():
    seeds = {P.sampling_seed(0, 1, 2, 0, 0, k) for k in range(15)}
    assert len(seeds) == 15


@pytest.mark.parametrize("bits", [1, 0])
def test_quantization_needs_a_sign_bit(bits):
    with pytest.raises(ValueError):
        P.quantize(_model(), bits)
