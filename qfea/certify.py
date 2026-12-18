"""Exact certification of perturbed (quantized or noisy) models (Decision 10).

A perturbed model is a generic QUBO: the convex MIQP of qfea.verify does not apply, so its
minimum is sought by Gurobi over all binaries (the full binary model; no one-hot restriction).

Policy
  1. Solve with an initial limit of 120 s (one thread).
  2. If not certified optimal, apply the extension rule. If it says extend, continue the SAME
     solve (Gurobi resumes its search tree) up to a cumulative 300 s.
  3. Anything not certified by then is "unresolved". Never imputed; ordinary engineering
     success of the sampled runs is scored regardless.

Extension rule (proposed for independent review): extend if and only if, at the end of the
initial limit,
    absolute gap = best incumbent energy - best bound <= EXTENSION_GAP = 0.01,
in the model's own energy units, where the mass term spans [0, 1] (m/m_ref). 0.01 is the size of
the primary success threshold in those units. The rule uses only the solver's progress on that
model: it is the same for every formulation and never looks at a sampler result, a design's
feasibility or which formulation would gain. It is invariant to the energy offset (a relative
gap would not be).

Determinism: a wall-clock limit makes where Gurobi stops depend on machine speed and load, so a
rerun elsewhere can certify a different set of models. limit="work" uses Gurobi's deterministic
WorkLimit instead (work units, about a second each on a reference machine). The approved design
is wall-clock seconds; the work-unit variant is offered for review, not used by default.

Recorded: best incumbent and its energy, certified bound, absolute and relative gap, status
per stage, runtime per stage and cumulative, whether the rule fired, the certification domain
and the final classification.
"""

from __future__ import annotations

import time

import numpy as np

from .verify import bqm_arrays

INITIAL_LIMIT = 120.0
MAX_CUMULATIVE = 300.0
EXTENSION_GAP = 0.01


def extension_rule(stage: dict, gap_threshold: float = EXTENSION_GAP) -> bool:
    """Extend only an uncertified solve whose absolute gap is already within gap_threshold."""
    if stage["certified"] or stage["incumbent"] is None or stage["bound"] is None:
        return False
    return (stage["incumbent"] - stage["bound"]) <= gap_threshold


def certify_perturbed(bqm, initial_limit: float = INITIAL_LIMIT, max_cumulative: float = MAX_CUMULATIVE,
                      limit: str = "time", threads: int = 1, gap_threshold: float = EXTENSION_GAP) -> dict:
    import gurobipy as gp
    from gurobipy import GRB

    if limit not in ("time", "work"):
        raise ValueError("limit must be 'time' or 'work'")
    if max_cumulative < initial_limit:
        raise ValueError("max_cumulative must be at least initial_limit")
    order, h, J, offset = bqm_arrays(bqm)
    md = gp.Model("perturbed")
    md.Params.OutputFlag = 0
    md.Params.MIPGap = 0.0
    md.Params.Threads = threads
    x = md.addVars(len(order), vtype=GRB.BINARY)
    quad = gp.QuadExpr()
    rows, cols = np.nonzero(J)
    for a, b in zip(rows, cols):
        quad.add(x[int(a)] * x[int(b)], float(J[a, b]))
    md.setObjective(gp.quicksum(float(h[i]) * x[i] for i in range(len(order))) + quad + offset, GRB.MINIMIZE)
    param = "TimeLimit" if limit == "time" else "WorkLimit"

    def run(cap):
        setattr(md.Params, param, cap)
        t0 = time.perf_counter()
        md.optimize()
        inc = md.ObjVal if md.SolCount else None
        bnd = md.ObjBound if md.Status in (GRB.OPTIMAL, GRB.TIME_LIMIT, GRB.WORK_LIMIT, GRB.INTERRUPTED, GRB.SUBOPTIMAL) else None
        if md.Status == GRB.OPTIMAL and bnd is None:
            bnd = inc
        names = {GRB.OPTIMAL: "Optimal", GRB.TIME_LIMIT: "TimeLimit", GRB.WORK_LIMIT: "WorkLimit"}
        return {"status": names.get(md.Status, str(md.Status)),
                "certified": bool(md.Status == GRB.OPTIMAL), "incumbent": inc, "bound": bnd,
                "abs_gap": (inc - bnd) if (inc is not None and bnd is not None) else None,
                "rel_gap": md.MIPGap if md.SolCount else None, "seconds": time.perf_counter() - t0,
                "work": float(md.Work) if hasattr(md, "Work") else None, "limit": cap}

    stages = [run(initial_limit)]
    extended = False
    if not stages[0]["certified"] and max_cumulative > initial_limit and extension_rule(stages[0], gap_threshold):
        extended = True
        stages.append(run(max_cumulative))  # cumulative cap: Gurobi's limit counts the whole solve
    final = stages[-1]
    sample = {v: int(round(x[i].X)) for i, v in enumerate(order)} if md.SolCount else None
    energy = float(bqm.energy(sample)) if sample else None
    return {
        "domain": "full binary model (unrestricted BQP over all binaries)",
        "limit_type": limit, "initial_limit": initial_limit, "max_cumulative": max_cumulative,
        "extension_rule": f"extend iff uncertified and incumbent - bound <= {gap_threshold}",
        "extended": extended, "stages": stages,
        "certified": final["certified"],
        "classification": "certified" if final["certified"] else "unresolved",
        "incumbent_energy": energy,
        # JSON-safe: one character per variable, variables in repr-sorted order (as pack_reads)
        "incumbent_bits": "".join(str(sample[v]) for v in sorted(sample, key=repr)) if sample else None,
        "variable_order": "repr-sorted",
        "bound": final["bound"], "abs_gap": final["abs_gap"], "rel_gap": final["rel_gap"],
        "seconds_total": sum(s["seconds"] for s in stages),
    }
