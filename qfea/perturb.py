"""Coefficient perturbations for the quantization and noise experiments, and their plan.

Proposed definitions (configs/experiment-v1.0-rc1.json, experiments.quantization_noise); the noise
scale is still an owner decision. Written for the review of PR #3, item 3.

Common scaling: c_max is the largest absolute linear or quadratic coefficient of the model (the
constant offset is not a coefficient and is left unchanged).

  - Quantization to b bits is DETERMINISTIC: each coefficient c becomes c_max * rint(c/c_max * L)/L
    with L = 2^(b-1) - 1 signed levels per side (round half to even). Repeating it repeats the
    same model, so a quantization setting has one model and 15 distinct sampling seeds.
  - Additive noise is STOCHASTIC: c + sigma * c_max * N(0, 1), independently per coefficient.
  - Relative noise is STOCHASTIC: c * (1 + sigma * N(0, 1)), independently per coefficient.
    Each noise setting has 3 independent draws (noise stream 60000) and 5 sampling seeds each.

Exact solves are cached by model_key, a SHA-256 of the canonical coefficients, so any model that
repeats (for example the same deterministic setting) is solved once.
"""

from __future__ import annotations

import hashlib
import struct

import dimod
import numpy as np

NOISE_STREAM = 60_000
SAMPLING_STREAM = 50_000
DETERMINISTIC = ("quantization_bits",)
STOCHASTIC = ("additive_noise", "relative_noise")


def c_max(bqm: dimod.BinaryQuadraticModel) -> float:
    vals = [abs(v) for v in bqm.linear.values()] + [abs(v) for v in bqm.quadratic.values()]
    m = max(vals) if vals else 0.0
    if m == 0:
        raise ValueError("model has no nonzero coefficient")
    return float(m)


def _map(bqm: dimod.BinaryQuadraticModel, f) -> dimod.BinaryQuadraticModel:
    lin = {v: f(c) for v, c in bqm.linear.items()}
    quad = {k: f(c) for k, c in bqm.quadratic.items()}
    return dimod.BinaryQuadraticModel(lin, quad, bqm.offset, bqm.vartype)


def quantize(bqm: dimod.BinaryQuadraticModel, bits: int) -> dimod.BinaryQuadraticModel:
    if bits < 2:
        raise ValueError("need at least 2 bits (one sign bit)")
    cm = c_max(bqm)
    levels = 2 ** (bits - 1) - 1
    return _map(bqm, lambda c: float(cm * np.rint(c / cm * levels) / levels))


def _noisy(bqm, sigma: float, rng, additive: bool) -> dimod.BinaryQuadraticModel:
    cm = c_max(bqm)
    lin_keys, quad_keys = list(bqm.linear), list(bqm.quadratic)
    eps = rng.standard_normal(len(lin_keys) + len(quad_keys))
    new = {}
    for i, k in enumerate(lin_keys):
        c = bqm.linear[k]
        new[k] = c + sigma * cm * eps[i] if additive else c * (1 + sigma * eps[i])
    nq = {}
    for j, k in enumerate(quad_keys):
        c = bqm.quadratic[k]
        e = eps[len(lin_keys) + j]
        nq[k] = c + sigma * cm * e if additive else c * (1 + sigma * e)
    return dimod.BinaryQuadraticModel(new, nq, bqm.offset, bqm.vartype)


def additive_noise(bqm, sigma: float, rng) -> dimod.BinaryQuadraticModel:
    return _noisy(bqm, sigma, rng, additive=True)


def relative_noise(bqm, sigma: float, rng) -> dimod.BinaryQuadraticModel:
    return _noisy(bqm, sigma, rng, additive=False)


def noise_rng(case: int, level: int, formulation: int, setting: int, draw: int):
    return np.random.default_rng(np.random.SeedSequence([NOISE_STREAM, case, level, formulation, setting, draw]))


def sampling_seed(case: int, level: int, method: int, setting: int, draw: int, k: int) -> int:
    return int(np.random.SeedSequence([SAMPLING_STREAM, case, level, method, setting, draw, k]).generate_state(1)[0])


def model_key(bqm: dimod.BinaryQuadraticModel) -> str:
    """SHA-256 of the canonical model: sorted labels with float64 coefficients, and the offset."""
    h = hashlib.sha256()
    h.update(str(bqm.vartype).encode())
    for v in sorted(bqm.linear, key=repr):
        h.update(repr(v).encode() + struct.pack("<d", float(bqm.linear[v])))
    for k in sorted(bqm.quadratic, key=lambda uv: tuple(sorted(map(repr, uv)))):
        u, v = sorted(map(repr, k))
        h.update((u + "|" + v).encode() + struct.pack("<d", float(bqm.quadratic[k])))
    h.update(struct.pack("<d", float(bqm.offset)))
    return h.hexdigest()


def plan(settings: dict, noise_draws: int = 3, seeds_per_draw: int = 5, deterministic_seeds: int = 15) -> list[dict]:
    """Jobs for one (instance, formulation, sampler): one entry per (setting, draw) with its
    sampling seeds. Deterministic settings get a single draw with deterministic_seeds seeds;
    stochastic settings get noise_draws independent draws with seeds_per_draw seeds each."""
    jobs = []
    for kind, values in settings.items():
        for v in values:
            if kind in DETERMINISTIC:
                jobs.append({"kind": kind, "value": v, "draw": 0, "seeds": deterministic_seeds})
            elif kind in STOCHASTIC:
                jobs.extend({"kind": kind, "value": v, "draw": d, "seeds": seeds_per_draw} for d in range(noise_draws))
            else:
                raise ValueError(f"unknown perturbation {kind}")
    return jobs


def perturbed_model(bqm, job: dict, case: int, level: int, formulation: int, setting: int):
    if job["kind"] == "quantization_bits":
        return quantize(bqm, int(job["value"]))
    rng = noise_rng(case, level, formulation, setting, job["draw"])
    f = additive_noise if job["kind"] == "additive_noise" else relative_noise
    return f(bqm, float(job["value"]), rng)
