"""QUBO formulations Q1-Q4 (see EXPERIMENT_PROTOCOL.md, "Four formulations").

Every formulation minimizes

    m / m_ref + lam_one * sum_i (sum_k x_ik - 1)^2 + lam_target * R

with normalized deflection z = sum_ik a_ik x_ik and band [l, u]:

    Q1  R = (z - 1)^2
    Q2  R = (z - l - s_L)^2 + (u - z - s_U)^2     two slacks
    Q3  R = (z - c)^2                             shifted centre c
    Q4  R = (z - l - s)^2                         one slack covering the band

Each slack uses B bits: s = Delta * sum_b 2^b y_b with Delta = (u - l) / (2^B - 1),
so s runs over a mirrored grid from 0 to u - l.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import dimod
import numpy as np

from .problem import Instance

KINDS = ("Q1", "Q2", "Q3", "Q4")


@dataclass(frozen=True)
class Formulation:
    kind: str
    lam_one: float
    lam_target: float
    centre: float | None = None  # Q3 only
    bits: int | None = None  # Q2 and Q4 only
    m_ref: float | None = None  # default: heaviest valid design
    label: str = ""  # display name, e.g. "Q3b"

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}")
        if self.kind == "Q3" and self.centre is None:
            raise ValueError("Q3 needs a centre")
        if self.kind in ("Q2", "Q4") and (self.bits is None or self.bits < 1):
            raise ValueError(f"{self.kind} needs bits >= 1")
        if self.lam_one <= 0 or self.lam_target <= 0:
            raise ValueError("penalty weights must be positive")

    @property
    def name(self) -> str:
        return self.label or self.kind


# ---------------------------------------------------------------------- centres for Q3
def midpoint_centre(inst: Instance) -> float:
    """Q3b: arithmetic midpoint of the band, which equalizes the two edge penalties."""
    return 0.5 * (inst.lower + inst.upper)


def unbalanced_centre(a: float, b: float, upper: float) -> float:
    """Q3 centre from the one-sided unbalanced penalty -a(u - z) + b(u - z)^2, b > 0."""
    if b <= 0:
        raise ValueError("b must be positive")
    return upper - a / (2.0 * b)


# ---------------------------------------------------------------------- variables
def xvar(i: int, k: int):
    return ("x", int(i), int(k))


def slack_vars(prefix: str, bits: int):
    return [(prefix, b) for b in range(bits)]


def slack_step(inst: Instance, bits: int) -> float:
    return (inst.upper - inst.lower) / (2**bits - 1)


def m_ref_of(inst: Instance, form: Formulation) -> float:
    return form.m_ref if form.m_ref is not None else inst.heaviest_mass()


def heaviest_design(inst: Instance) -> tuple:
    """The all-heaviest valid design: each bar at its heaviest admissible size."""
    return tuple(int(adm[int(np.argmax(inst.mcoef[i, adm]))]) for i, adm in enumerate(inst.admissible))


def u_ref(inst: Instance, form: Formulation) -> float:
    """Encoded objective of the heaviest design with its best slack setting (the lam_one rule's
    reference value; see configs/experiment-v1.0-rc1.json, formulations.lam_one_rule)."""
    d = heaviest_design(inst)
    return inst.mass(d) / m_ref_of(inst, form) + form.lam_target * float(min_residual(inst, form, inst.z(d)))


def lam_one_by_rule(inst: Instance, form: Formulation, kappa: float) -> float:
    """lam_one = kappa * U_ref. For kappa > 1 every invalid assignment (at least one violated
    one-hot group, all other terms nonnegative) costs at least kappa * U_ref > U_ref, which is no
    less than the valid minimum, so no invalid state can be a minimum."""
    if kappa <= 1:
        raise ValueError("kappa must exceed 1")
    return kappa * u_ref(inst, form)


# ---------------------------------------------------------------------- building
def _add_square(bqm: dimod.BinaryQuadraticModel, terms: dict, const: float, weight: float) -> None:
    """Add weight * (sum_v w_v v + const)^2 for binary v, using v^2 = v."""
    bqm.offset += weight * const * const
    items = list(terms.items())
    for v, w in items:
        bqm.add_linear(v, weight * (w * w + 2.0 * const * w))
    for (u, wu), (v, wv) in itertools.combinations(items, 2):
        bqm.add_quadratic(u, v, weight * 2.0 * wu * wv)


def build_bqm(inst: Instance, form: Formulation) -> dimod.BinaryQuadraticModel:
    bqm = dimod.BinaryQuadraticModel("BINARY")
    m_ref = m_ref_of(inst, form)
    xs = {xvar(i, k): (i, k) for i, adm in enumerate(inst.admissible) for k in adm}
    for v, (i, k) in xs.items():
        bqm.add_linear(v, inst.mcoef[i, k] / m_ref)
    for i, adm in enumerate(inst.admissible):
        _add_square(bqm, {xvar(i, k): 1.0 for k in adm}, -1.0, form.lam_one)

    zterms = {v: float(inst.a[i, k]) for v, (i, k) in xs.items()}
    l, u, lam = inst.lower, inst.upper, form.lam_target
    if form.kind == "Q1":
        _add_square(bqm, zterms, -1.0, lam)
    elif form.kind == "Q3":
        _add_square(bqm, zterms, -form.centre, lam)
    elif form.kind == "Q4":
        d = slack_step(inst, form.bits)
        terms = dict(zterms)
        terms.update({s: -d * 2**b for b, s in enumerate(slack_vars("s", form.bits))})
        _add_square(bqm, terms, -l, lam)
    elif form.kind == "Q2":
        d = slack_step(inst, form.bits)
        lower_terms = dict(zterms)
        lower_terms.update({s: -d * 2**b for b, s in enumerate(slack_vars("sL", form.bits))})
        _add_square(bqm, lower_terms, -l, lam)
        upper_terms = {v: -w for v, w in zterms.items()}
        upper_terms.update({s: -d * 2**b for b, s in enumerate(slack_vars("sU", form.bits))})
        _add_square(bqm, upper_terms, u, lam)
    return bqm


# ---------------------------------------------------------------------- direct evaluation
def _slack_value(sample: dict, prefix: str, bits: int, step: float) -> float:
    return step * sum(2**b * int(sample[(prefix, b)]) for b in range(bits))


def decode(inst: Instance, form: Formulation, sample: dict) -> dict:
    """Interpret a bitstring: chosen sizes, validity, z, mass, feasibility and slack values."""
    chosen = [[k for k in adm if int(sample[xvar(i, k)])] for i, adm in enumerate(inst.admissible)]
    counts = np.array([len(c) for c in chosen])
    valid = bool(np.all(counts == 1))
    z = sum(inst.a[i, k] for i, ks in enumerate(chosen) for k in ks)
    mass = sum(inst.mcoef[i, k] for i, ks in enumerate(chosen) for k in ks)
    out = {
        "valid": valid,
        "design": tuple(int(c[0]) for c in chosen) if valid else None,
        "counts": counts.tolist(),
        "z": float(z),
        "mass": float(mass),
        "feasible": bool(valid and inst.lower <= z <= inst.upper),
        "stiffness_error": float(abs(1.0 / z - 1.0)) if z > 0 else float("inf"),
    }
    if form.kind in ("Q2", "Q4"):
        d = slack_step(inst, form.bits)
        if form.kind == "Q4":
            out["s"] = _slack_value(sample, "s", form.bits, d)
        else:
            out["s_L"] = _slack_value(sample, "sL", form.bits, d)
            out["s_U"] = _slack_value(sample, "sU", form.bits, d)
    return out


def residual(inst: Instance, form: Formulation, z: float, slacks: dict) -> float:
    l, u = inst.lower, inst.upper
    if form.kind == "Q1":
        return (z - 1.0) ** 2
    if form.kind == "Q3":
        return (z - form.centre) ** 2
    if form.kind == "Q4":
        return (z - l - slacks["s"]) ** 2
    return (z - l - slacks["s_L"]) ** 2 + (u - z - slacks["s_U"]) ** 2


def direct_objective(inst: Instance, form: Formulation, sample: dict) -> float:
    """The objective computed term by term from its definition (independent of build_bqm)."""
    info = decode(inst, form, sample)
    one_hot = float(np.sum((np.array(info["counts"]) - 1.0) ** 2))
    return info["mass"] / m_ref_of(inst, form) + form.lam_one * one_hot + form.lam_target * residual(
        inst, form, info["z"], info
    )


def min_residual(inst: Instance, form: Formulation, z) -> np.ndarray:
    """Smallest residual over slack settings for each z (vectorized), used for valid designs."""
    z = np.asarray(z, dtype=float)
    l, u = inst.lower, inst.upper
    if form.kind == "Q1":
        return (z - 1.0) ** 2
    if form.kind == "Q3":
        return (z - form.centre) ** 2
    d = slack_step(inst, form.bits)
    top = 2**form.bits - 1

    def nearest(target):
        return d * np.clip(np.rint(target / d), 0, top)

    if form.kind == "Q4":
        return (z - l - nearest(z - l)) ** 2
    return (z - l - nearest(z - l)) ** 2 + (u - z - nearest(u - z)) ** 2


def logical_size(bqm: dimod.BinaryQuadraticModel) -> dict:
    n = bqm.num_variables
    q = bqm.num_interactions
    return {"variables": n, "couplings": q, "density": q / (n * (n - 1) / 2) if n > 1 else 0.0}
