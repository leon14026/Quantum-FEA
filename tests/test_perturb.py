"""Perturbation definitions and their plan (review of PR #3, item 3). Pilot models only."""

import dataclasses
import json
from pathlib import Path

import numpy as np
import pytest

from qfea import perturb as P
from qfea.qubo import build_bqm, lam_one_by_rule
from qfea.timing import formulation, load_pilot

ROOT = Path(__file__).resolve().parents[1]
CFG = json.loads((ROOT / "configs" / "experiment-v1.0-rc1.json").read_text())["experiments"]["quantization_noise"]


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


def test_plan_matches_the_configuration_and_the_review_count():
    jobs = P.plan(CFG["settings"], CFG["noise_draws_per_setting"], CFG["sampling_seeds_per_draw"],
                  CFG["sampling_seeds_per_deterministic_setting"])
    assert len(jobs) == CFG["distinct_models_per_instance_formulation"] == 21  # 3 + 6 x 3
    assert sum(j["seeds"] for j in jobs) == CFG["runs_per_instance_formulation_sampler"] == 135
    quant = [j for j in jobs if j["kind"] == "quantization_bits"]
    assert len(quant) == 3 and all(j["draw"] == 0 and j["seeds"] == 15 for j in quant)
    # 9-bar exact solves: 3 levels x 4 formulations x 21 models = 252 (was 324)
    assert 3 * 4 * len(jobs) == CFG["exact_solves_9_bar"] == 252
    # Sampled runs are unchanged: 12 instances x 4 formulations x 2 samplers x 135 = 12,960
    assert CFG["instances"] * 4 * 2 * sum(j["seeds"] for j in jobs) == 12_960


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
