"""Three ways to pick one design from an annealing run's reads (Decision 5).

  A  lowest QUBO energy across all reads (pure-QUBO view; the read may be invalid or infeasible)
  B  lowest QUBO energy among engineering-feasible reads
  C  lightest engineering-feasible design across all reads (PRIMARY)

Energies are recomputed from the model, never taken from the sampler. Engineering feasibility
is the exact check of qfea.exact.validate_design: a valid one-hot assignment over the frozen
admissible sizes (strength and buckling screening) and the exact stiffness band test. No read is
repaired.

Deterministic tie-breaking. Every comparison of a floating-point quantity uses a tolerance
(energies: absolute TIE_TOL; masses: relative EXACT_REL), so designs equal in exact arithmetic
(for example mirror images) are never separated by rounding; only the final keys are exact:
  A  energies within TIE_TOL of the lowest are tied; then valid before invalid; then masses
     within EXACT_REL of the lightest tied valid read; then the lexicographically smallest
     design (invalid reads: smallest bit string); then the lowest read index.
  B  energies within TIE_TOL of the lowest feasible energy are tied; then masses within
     EXACT_REL; then the smallest design; then the lowest read index.
  C  masses within EXACT_REL of the lightest feasible mass are tied; then energies within
     TIE_TOL; then the smallest design; then the lowest read index.

score_selection adds what needs references kept outside the runner: the mass gap and success
flags against the certified engineering optimum, and the energy gap and ground/excited status
against the certified encoded minimum. Ground-state status is given only when the minimum is
certified for the full binary model (encoded_minimizers' "unrestricted"); otherwise it is
"unresolved", and with no certificate at all "not certified". Success never depends on it.
"""

from __future__ import annotations

import numpy as np

from .exact import validate_design
from .problem import Instance
from .qubo import Formulation, decode
from .verify import TIE_TOL

EXACT_REL = 1e-9
STRATEGIES = ("A", "B", "C")
PRIMARY = "C"


def _read_info(inst: Instance, form: Formulation, sample: dict, energy: float, index: int) -> dict:
    d = decode(inst, form, sample)
    rec = {"read": index, "energy": float(energy), "valid": d["valid"], "z": d["z"], "mass": d["mass"],
           "design": list(d["design"]) if d["valid"] else None, "feasible": False}
    if d["valid"]:
        v = validate_design(inst, d["design"])
        rec["feasible"] = bool(v["valid"] and v["feasible"])
        rec["z"], rec["mass"] = v["z"], v["mass"]
    z = rec["z"]
    rec["stiffness_error"] = (1.0 / z - 1.0) if z > 0 else None  # K/K* - 1, signed
    rec["band_violation"] = max(0.0, inst.lower - z, z - inst.upper)
    return rec


def _bits(sample: dict, order: list) -> tuple:
    return tuple(int(sample[v]) for v in order)


def select_reads(inst: Instance, form: Formulation, bqm, samples: list[dict]) -> dict:
    """Pick A, B and C from a run's reads. Returns per-strategy records (None where no read
    qualifies) and read-level rates."""
    if not samples:
        raise ValueError("a run needs at least one read")
    order = sorted(bqm.variables, key=repr)
    energies = [float(bqm.energy(s)) for s in samples]
    info = [_read_info(inst, form, s, e, i) for i, (s, e) in enumerate(zip(samples, energies))]

    def design_key(r):
        return tuple(r["design"]) if r["design"] is not None else (float("inf"),) + _bits(samples[r["read"]], order)

    def near_min(rows, field, rel=0.0, ab=0.0):
        m = min(r[field] for r in rows)
        return [r for r in rows if r[field] <= m + ab + rel * abs(m)]

    def last(rows):  # final, exact tie-breaks: design key, then read index
        return min(rows, key=lambda r: (design_key(r), r["read"]))

    out = {}
    tied = near_min(info, "energy", ab=TIE_TOL)
    if any(r["valid"] for r in tied):
        tied = near_min([r for r in tied if r["valid"]], "mass", rel=EXACT_REL)
    out["A"] = last(tied)
    feas = [r for r in info if r["feasible"]]
    if feas:
        out["B"] = last(near_min(near_min(feas, "energy", ab=TIE_TOL), "mass", rel=EXACT_REL))
        out["C"] = last(near_min(near_min(feas, "mass", rel=EXACT_REL), "energy", ab=TIE_TOL))
    else:
        out["B"] = out["C"] = None
    return {
        "selections": out,
        "n_reads": len(samples),
        "valid_rate": sum(r["valid"] for r in info) / len(info),
        "feasible_rate": len(feas) / len(info),
        "lowest_observed_energy": min(energies),
    }


def score_selection(sel: dict, m_opt: float | None, ground: dict | None = None,
                    thresholds=(0.005, 0.01, 0.02), tie_tol: float = TIE_TOL) -> dict:
    """Mass gap, success and ground/excited status for each strategy's pick.

    Certificate check (the classify_run safeguard of PR #3, kept here): a certified minimum E*
    says no state of the certified domain lies below it. So
      - with a full-model certificate, the lowest observed energy or any pick below E* - tie_tol
        is a contradiction;
      - with a certificate on valid one-hot designs only, a VALID pick below E* - tie_tol is a
        contradiction, while an invalid read below E* is recorded (sampled_below_valid_minimum),
        which is what such a certificate allows.
    A contradiction makes every energy diagnostic of the run unresolved (no ground/excited label,
    no energy gap) and is recorded with its values in certificate_check. Engineering scores (mass
    gap, feasibility, success, exact optimum) do not use energies and are kept. Energies within
    tie_tol below E* count as E* (ground)."""
    certified = bool(ground and ground.get("certified") and ground.get("energy") is not None)
    full = bool(certified and ground.get("unrestricted"))
    e_star = ground["energy"] if certified else None
    lowest = sel["lowest_observed_energy"]
    picks = {s: sel["selections"].get(s) for s in STRATEGIES}
    contradictions = []
    if certified:
        floor = e_star - tie_tol
        if full and lowest < floor:
            contradictions.append({"what": "lowest observed energy", "energy": lowest})
        for s, r in picks.items():
            if r is not None and r["energy"] < floor and (full or r["valid"]):
                contradictions.append({"what": f"strategy {s} pick", "energy": r["energy"], "valid": r["valid"]})
    check = {"status": "not certified" if not certified else ("contradiction" if contradictions else "consistent"),
             "domain": "full binary model" if full else ("valid one-hot designs" if certified else None),
             "certified_minimum": e_star, "tie_tol": tie_tol, "contradictions": contradictions}
    if contradictions:
        check["note"] = ("energies below the certified minimum: the certificate or the energy evaluation is wrong for "
                         "this model; energy diagnostics unresolved, engineering scores kept")
    resolved = certified and not contradictions
    scored = {}
    for s in STRATEGIES:
        r = picks[s]
        if r is None:
            scored[s] = {"exists": False, "feasible": False, "success": {str(t): False for t in thresholds},
                         "exact_optimum": False}
            continue
        rec = {"exists": True, "read": r["read"], "valid": r["valid"], "feasible": r["feasible"], "design": r["design"],
               "mass": r["mass"], "energy": r["energy"], "stiffness_error": r["stiffness_error"],
               "band_violation": r["band_violation"]}
        if m_opt is not None:
            gap = (r["mass"] - m_opt) / m_opt
            rec["mass_gap"] = gap if r["valid"] else None
            # engineering feasibility is mandatory under every success definition
            rec["success"] = {str(t): bool(r["feasible"] and gap <= t + 1e-12) for t in thresholds}
            rec["exact_optimum"] = bool(r["feasible"] and abs(r["mass"] - m_opt) <= EXACT_REL * m_opt)
        if not certified:
            rec["energy_gap"], rec["state"] = None, "not certified"
        elif contradictions:
            rec["energy_gap"], rec["state"] = None, "unresolved: certificate contradiction"
        elif full:
            rec["energy_gap"] = r["energy"] - e_star
            rec["state"] = "ground" if r["energy"] - e_star <= tie_tol else "excited"
        else:
            rec["energy_gap"] = None
            rec["energy_gap_to_valid_minimum"] = r["energy"] - e_star
            rec["state"] = "unresolved"
        scored[s] = rec
    return {"primary": PRIMARY, "strategies": scored, "valid_rate": sel["valid_rate"],
            "feasible_rate": sel["feasible_rate"], "lowest_observed_energy": lowest,
            "lowest_energy_gap": (lowest - e_star) if (full and resolved) else None,
            "sampled_below_valid_minimum": bool(certified and not full and lowest < e_star - tie_tol),
            "certificate_check": check}


def pack_reads(samples: list[dict], energies: list[float] | None, bqm) -> dict:
    """Bit-packed raw reads for storage: variable order (repr-sorted), packbits rows, energies."""
    order = sorted(bqm.variables, key=repr)
    bits = np.array([[int(s[v]) for v in order] for s in samples], dtype=np.uint8)
    import base64

    return {"n_reads": len(samples), "n_vars": len(order), "order_repr": [repr(v) for v in order],
            "bits_b64": base64.b64encode(np.packbits(bits, axis=1).tobytes()).decode(),
            "energies": [float(bqm.energy(s)) for s in samples] if energies is None else list(map(float, energies))}


def unpack_reads(packed: dict, bqm) -> list[dict]:
    import base64

    order = sorted(bqm.variables, key=repr)
    if [repr(v) for v in order] != packed["order_repr"]:
        raise ValueError("stored variable order does not match the model")
    raw = np.frombuffer(base64.b64decode(packed["bits_b64"]), dtype=np.uint8)
    rows = raw.reshape(packed["n_reads"], -1)
    bits = np.unpackbits(rows, axis=1)[:, : packed["n_vars"]]
    return [{v: int(b) for v, b in zip(order, row)} for row in bits]
