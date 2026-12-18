"""Exact certification of perturbed (quantized or noisy) models (Decision 10).

A perturbed model is a generic QUBO: the convex MIQP of qfea.verify does not apply, so its
minimum is sought by Gurobi over all binaries (the full binary model; no one-hot restriction).

Policy
  1. Solve with an initial limit of 120 s (one thread).
  2. If not optimal, apply the extension rule. If it says extend, continue the SAME solve
     (Gurobi resumes its search tree) with only the REMAINING budget: Gurobi 14's TimeLimit and
     WorkLimit apply to each optimize() call separately (measured: a 1 s stage then a 2.5 s
     "cumulative" stage ran 3.5 s), so stage 2 gets max_cumulative minus what stage 1 used.
     The actual total and any overrun are recorded.
  3. Certified only if the solver reports optimality AND the incumbent is integral AND its
     energy recomputed from the model, the solver objective and the solver bound agree within
     AGREE_REL * max(1, |E|) (the same 1e-9 relative tolerance as the encoded-minimum MIQP; the
     model-aware tolerance of owner decision O1 is separate and not applied here).
  4. Anything not certified is "unresolved", with the reason. Never imputed; ordinary
     engineering success of the sampled runs is scored regardless.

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
AGREE_REL = 1e-9  # agreement of recomputed energy, objective and bound (O1 is decided separately)
INTEGRALITY_TOL = 1e-6
MIN_STAGE = {"time": 0.05, "work": 0.01}  # smallest remaining budget worth a second stage


def extension_rule(stage: dict, gap_threshold: float = EXTENSION_GAP) -> bool:
    """Extend only a solve that is not yet optimal and whose absolute gap is already within
    gap_threshold."""
    if stage.get("optimal", stage.get("certified")) or stage["incumbent"] is None or stage["bound"] is None:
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
    t_build = time.perf_counter()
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
    build_seconds = time.perf_counter() - t_build

    def run(cap):
        setattr(md.Params, param, cap)
        t0 = time.perf_counter()
        md.optimize()
        wall = time.perf_counter() - t0
        inc = md.ObjVal if md.SolCount else None
        bnd = md.ObjBound if md.Status in (GRB.OPTIMAL, GRB.TIME_LIMIT, GRB.WORK_LIMIT, GRB.INTERRUPTED, GRB.SUBOPTIMAL) else None
        names = {GRB.OPTIMAL: "Optimal", GRB.TIME_LIMIT: "TimeLimit", GRB.WORK_LIMIT: "WorkLimit"}
        return {"status": names.get(md.Status, str(md.Status)), "optimal": bool(md.Status == GRB.OPTIMAL),
                "incumbent": inc, "bound": bnd,
                "abs_gap": (inc - bnd) if (inc is not None and bnd is not None) else None,
                "rel_gap": md.MIPGap if md.SolCount else None, "limit_given": cap,
                "seconds": wall, "solver_runtime": float(md.Runtime),
                # Work is reported per optimize() call in Gurobi 14 (like Runtime)
                "work": float(md.Work)}

    stages = [run(initial_limit)]
    extended, skipped = False, None
    if not stages[0]["optimal"] and max_cumulative > initial_limit and extension_rule(stages[0], gap_threshold):
        used = stages[0]["seconds"] if limit == "time" else stages[0]["work"]
        remaining = max_cumulative - used
        if remaining >= MIN_STAGE[limit]:
            extended = True
            stages.append(run(remaining))  # limits reset per call: give only what is left
        else:
            skipped = f"cumulative budget exhausted by stage 1 ({used:.3f} of {max_cumulative})"
    final = stages[-1]
    sample, frac = None, None
    if md.SolCount:
        xs = [x[i].X for i in range(len(order))]
        frac = max((abs(v - round(v)) for v in xs), default=0.0)
        sample = {v: int(round(xs[i])) for i, v in enumerate(order)}
    energy = float(bqm.energy(sample)) if sample else None
    used_total = sum(st["seconds"] for st in stages) if limit == "time" else sum(st["work"] for st in stages)
    agreement = None
    if final["optimal"]:
        tol = AGREE_REL * max(1.0, abs(energy)) if energy is not None else None
        agreement = {"recomputed_energy": energy, "objective": final["incumbent"], "bound": final["bound"],
                     "tolerance": tol, "integrality_violation": frac,
                     "energy_vs_objective": (energy - final["incumbent"]) if energy is not None else None,
                     "objective_vs_bound": (final["incumbent"] - final["bound"]) if final["bound"] is not None else None}
        problems = []
        if frac is None or frac > INTEGRALITY_TOL:
            problems.append("incumbent not integral")
        if energy is None or abs(agreement["energy_vs_objective"]) > tol:
            problems.append("recomputed energy disagrees with the solver objective")
        if final["bound"] is None or abs(agreement["objective_vs_bound"]) > tol:
            problems.append("objective and bound disagree")
        agreement["problems"] = problems
        agreement["passed"] = not problems
    certified = bool(final["optimal"] and agreement and agreement["passed"])
    if certified:
        classification, reason = "certified", None
    elif final["optimal"]:
        classification, reason = "unresolved", "agreement check failed: " + "; ".join(agreement["problems"])
    else:
        classification, reason = "unresolved", f"not optimal within the limit ({final['status']})"
    return {
        "domain": "full binary model (unrestricted BQP over all binaries)",
        "limit_type": limit, "initial_limit": initial_limit, "max_cumulative": max_cumulative,
        "extension_rule": f"extend iff not optimal and incumbent - bound <= {gap_threshold}",
        "extended": extended, "extension_skipped": skipped, "stages": stages,
        "certified": certified, "classification": classification, "unresolved_reason": reason,
        "agreement": agreement,
        "incumbent_energy": energy,
        # JSON-safe: one character per variable, variables in repr-sorted order (as pack_reads)
        "incumbent_bits": "".join(str(sample[v]) for v in sorted(sample, key=repr)) if sample else None,
        "variable_order": "repr-sorted",
        "bound": final["bound"], "abs_gap": final["abs_gap"], "rel_gap": final["rel_gap"],
        "build_seconds": build_seconds,
        "seconds_total": sum(st["seconds"] for st in stages),
        "budget_used": used_total,
        "overrun": used_total - max_cumulative,  # positive: past the cumulative cap (wall seconds or work units)
    }
