"""Per-run scoring against the certified ground state of the model that was sampled.

The run result is the lightest verified-feasible read (protocol). Two energies are kept apart:

  - the lowest energy observed in the run, which can itself belong to an excited state, and
  - the certified ground energy E* of the encoded model (qfea.verify.encoded_minimizers).

A read counts as a ground-state read only when its energy is within TIE_TOL of E*, never merely
because it is the lowest energy the run saw. A success is attributed to a ground-state read or
to an excited read on that basis.
"""

from __future__ import annotations

import numpy as np

from .problem import Instance
from .qubo import Formulation, decode
from .verify import TIE_TOL


def classify_run(inst: Instance, form: Formulation, bqm, samples: list[dict], ground: dict,
                 m_opt: float, threshold: float = 0.01, tie_tol: float = TIE_TOL) -> dict:
    """Score one run's reads.

    samples: the run's reads as variable -> 0/1 dicts (any order). ground: the result of
    encoded_minimizers for this exact model. Energies are recomputed from the model so that a
    sampler's own reporting is not trusted.

    Returns the lowest observed energy and its gap to E*, whether any read is a ground state,
    the run result (lightest verified-feasible read) with its mass gap, energy gap and success,
    and success_source: "ground-state read", "excited read" or None (no success).
    """
    if not samples:
        raise ValueError("a run needs at least one read")
    e_star = ground.get("energy")
    if e_star is None or not ground.get("certified"):
        raise ValueError("the model's ground energy is not certified; attribution is unresolved")
    energies = np.array([bqm.energy(s) for s in samples], dtype=float)
    info = [decode(inst, form, s) for s in samples]
    lowest = float(energies.min())
    feasible = [i for i, d in enumerate(info) if d["feasible"]]
    out = {
        "ground_energy": e_star,
        "lowest_observed_energy": lowest,
        "lowest_energy_gap": lowest - e_star,
        "ground_state_hit": bool(lowest - e_star <= tie_tol),
        "n_reads": len(samples),
        "n_valid": sum(d["valid"] for d in info),
        "n_feasible": len(feasible),
        "result": None,
        "success": False,
        "success_source": None,
    }
    if lowest < e_star - tie_tol:
        raise ValueError(f"a read scores {lowest!r}, below the certified minimum {e_star!r}")
    if not feasible:
        return out
    best = min(feasible, key=lambda i: (info[i]["mass"], energies[i]))
    gap = (info[best]["mass"] - m_opt) / m_opt
    egap = float(energies[best] - e_star)
    success = bool(gap <= threshold + 1e-12)
    out["result"] = {"read": int(best), "design": list(info[best]["design"]), "mass_gap": gap,
                     "energy_gap": egap, "is_ground_state": bool(egap <= tie_tol),
                     "is_lowest_observed": bool(energies[best] <= lowest + tie_tol)}
    out["success"] = success
    if success:
        out["success_source"] = "ground-state read" if egap <= tie_tol else "excited read"
    return out


def model_ground_class(ground: dict, threshold: float = 0.01) -> str:
    """What a perfect ground-state sampler would achieve on this model at the threshold:
    "all minimizers succeed", "no minimizer succeeds", "mixed" (tied minimizers differ), or
    "unresolved" (the tie set is incomplete, or a near tie would change the answer)."""
    k = str(threshold)
    if ground.get("certified") and "any_success" in ground and k not in ground["any_success"]:
        raise ValueError(f"threshold {threshold} was not evaluated for this model")
    if ground.get("attribution", {}).get(k) != "resolved":
        return "unresolved"
    if ground["all_success"][k]:
        return "all minimizers succeed"
    if not ground["any_success"][k]:
        return "no minimizer succeeds"
    return "mixed"
