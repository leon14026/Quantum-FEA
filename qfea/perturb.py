"""Simulated coefficient perturbations for the quantization and noise experiments (Decision 9),
and their plan. These are perturbations of the QUBO's numbers on a classical computer; they are
not a model of, or a claim about, any quantum device.

Definitions (configs/experiment-v1.0-rc2.json, experiments.quantization_noise):

  Coefficients: every linear bias (one per variable, including biases that are exactly zero)
    and every quadratic coupling stored in the model. Couplings absent from the model stay
    absent; no new couplings are created. The constant offset is never perturbed (it does not
    change which state is lowest) and energies keep it.
  Common scaling: c_max = the largest absolute coefficient of the unperturbed model.
  1. Quantization to b bits (b = 4, 6, 8) is DETERMINISTIC:
       c -> c_max * rint(c / c_max * L) / L,  L = 2^(b-1) - 1 levels per sign,
     round half to even; zero stays zero; |c| <= c_max, so no clipping is needed. One model per
     setting, sampled with 15 distinct seeds; never regenerated.
  2. Additive noise (sigma = 0.1%, 0.5%, 1%, 2%, 5% of c_max) is STOCHASTIC:
       c -> c + sigma * c_max * e,  e ~ N(0, 1) independently per coefficient (zero biases
     become nonzero). Gaussian, no clipping.
  3. Relative noise (sigma = 1%, 2%, 5%) is STOCHASTIC:
       c -> c * (1 + sigma * e),  e ~ N(0, 1) independently per coefficient (zeros stay zero).
     No clipping: a sign flip needs e < -1/sigma = -20 at 5%, probability about 1e-88.
  Draws: 3 independent draws per stochastic setting x 5 sampling seeds each; draw d of setting
    s on (case, level, formulation) uses SeedSequence([60000, case, level, formulation, s, d]).
    Coefficients are drawn in a fixed order: linear biases in the model's variable order, then
    couplings in the model's coupling order.
  Engineering metrics of every read are computed on the clean instance; only the sampled model
    is perturbed.

Exact solves are cached by model_key, a SHA-256 of the canonical coefficients, so a model that
repeats is solved once.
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
    return int(np.random.SeedSequence([SAMPLING_STREAM, case, level, method, setting, draw, k]).generate_state(1)[0]) & 0x7FFFFFFF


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


def setting_list(settings: dict) -> list[tuple[str, float]]:
    """All settings in a fixed order (quantization, additive, relative); the position is the
    setting index used in seeds."""
    out = []
    for kind in DETERMINISTIC + STOCHASTIC:
        out.extend((kind, v) for v in settings.get(kind, []))
    unknown = set(settings) - set(DETERMINISTIC + STOCHASTIC)
    if unknown:
        raise ValueError(f"unknown perturbation {sorted(unknown)}")
    return out


def plan(settings: dict, noise_draws: int = 3, seeds_per_draw: int = 5, deterministic_seeds: int = 15) -> list[dict]:
    """Jobs for one (instance, formulation, sampler): one entry per (setting, draw) with its
    sampling seeds. Deterministic settings get a single draw with deterministic_seeds seeds;
    stochastic settings get noise_draws independent draws with seeds_per_draw seeds each."""
    jobs = []
    for idx, (kind, v) in enumerate(setting_list(settings)):
        if kind in DETERMINISTIC:
            jobs.append({"kind": kind, "value": v, "setting": idx, "draw": 0, "seeds": deterministic_seeds})
        else:
            jobs.extend({"kind": kind, "value": v, "setting": idx, "draw": d, "seeds": seeds_per_draw} for d in range(noise_draws))
    return jobs


def perturbed_model(bqm, job: dict, case: int, level: int, formulation: int, setting: int):
    if job["kind"] == "quantization_bits":
        return quantize(bqm, int(job["value"]))
    rng = noise_rng(case, level, formulation, setting, job["draw"])
    f = additive_noise if job["kind"] == "additive_noise" else relative_noise
    return f(bqm, float(job["value"]), rng)
