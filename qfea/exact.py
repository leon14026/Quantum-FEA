"""Exact engineering references: enumeration and mixed-integer linear programming.

The engineering problem is: minimize mass subject to l <= z <= u and one size per bar.
Because z and mass are linear in the binary size choices, this is an exact MILP.
"""

from __future__ import annotations

import numpy as np

from .problem import Instance

REL_TIE = 1e-9
CERT_GAP = 1e-9  # a MILP result counts as certified optimal when its relative gap is at most this


def enumerate_all(inst: Instance, max_designs: int = 5_000_000) -> dict:
    """Score every valid design. Returns arrays plus the lightest-feasible and closest designs."""
    n = inst.n_valid_designs()
    if n > max_designs:
        raise ValueError(f"{n} designs exceeds max_designs={max_designs}")
    grids = np.meshgrid(*inst.admissible, indexing="ij")
    designs = np.stack([g.ravel() for g in grids], axis=1)  # (n, bars)
    rows = np.arange(inst.truss.n_bars)
    z = inst.a[rows, designs].sum(axis=1)
    mass = inst.mcoef[rows, designs].sum(axis=1)
    feasible = (z >= inst.lower) & (z <= inst.upper)
    stiff_err = np.abs(1.0 / z - 1.0)

    out = {
        "n_designs": int(n),
        "n_feasible": int(feasible.sum()),
        "feasible_fraction": float(feasible.mean()),
        "designs": designs,
        "z": z,
        "mass": mass,
        "feasible": feasible,
        "lightest_feasible": [],
        "lightest_mass": None,
        "closest": [],
        "closest_error": float(stiff_err.min()),
    }
    if feasible.any():
        m_opt = mass[feasible].min()
        tie = feasible & (mass <= m_opt * (1 + REL_TIE))
        out["lightest_feasible"] = [tuple(map(int, d)) for d in designs[tie]]
        out["lightest_mass"] = float(m_opt)
    e_min = stiff_err.min()
    close = stiff_err <= e_min + REL_TIE * max(e_min, 1e-12)
    out["closest"] = [tuple(map(int, d)) for d in designs[close]]
    return out


MASS_RTOL = 1e-9  # solver objective vs mass recomputed from the decoded design
MAX_CUTS = 50  # designs a backend may return that fail independent validation before giving up


def _plain(v):
    """A JSON-safe copy of one raw design entry, for the record of what a backend returned."""
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v)
    return repr(v)


def _entry_problem(v, n_sizes: int) -> str | None:
    """Why a raw design entry is not a usable catalogue index, or None if it is one.
    Integers only (Python or NumPy); booleans, floats (even 1.0) and anything else are refused."""
    if isinstance(v, (bool, np.bool_)):
        return "boolean, not an index"
    if not isinstance(v, (int, np.integer)):
        return f"not an integer ({type(v).__name__})"
    if not 0 <= int(v) < n_sizes:
        return f"index out of range 0..{n_sizes - 1}"
    return None


def _invalid(out: dict, reason: str) -> dict:
    out["reasons"].append(reason)
    out.update({"valid": False, "feasible": False, "cuttable": False})
    return out


def validate_design(inst: Instance, design, objective: float | None = None) -> dict:
    """Recompute a decoded design independently of the solver.

    First the raw design is checked without touching the model: it must be a sequence with one
    entry per bar, each entry an integer catalogue index (Python or NumPy integer, not a boolean
    or float) in range and admissible for its bar. A design that fails returns a structured
    invalid result at once, with the offending entries listed, and is never certified or cut.

    Only then are mass, normalized deflection z and stiffness recomputed, the margins to both
    band edges recorded (negative = outside), and the solver's objective compared with the
    recomputed mass. Feasibility is the exact band test l <= z <= u in floating point, with no
    solver tolerance. "cuttable" is true only for an otherwise valid design whose sole failure is
    the band test: the one case a no-good cut and re-solve may repair.
    """
    out: dict = {"reasons": []}
    try:
        raw = list(design)
    except TypeError:
        out["design"] = _plain(design)
        return _invalid(out, "design is not a sequence")
    out["design"] = [_plain(v) for v in raw]
    n = inst.truss.n_bars
    if len(raw) != n:
        return _invalid(out, f"design has {len(raw)} entries for {n} bars")
    n_sizes = len(inst.areas)
    bad = []
    for i, v in enumerate(raw):
        problem = _entry_problem(v, n_sizes)
        if problem is None and int(v) not in set(int(a) for a in inst.admissible[i]):
            problem = "size excluded by screening for this bar"
        if problem:
            bad.append({"bar": i, "value": _plain(v), "problem": problem})
    if bad:
        out["bad_entries"] = bad
        return _invalid(out, f"invalid or inadmissible size on bars {[b['bar'] for b in bad]}")

    d = tuple(int(v) for v in raw)
    out["design"] = list(d)
    z = inst.z(d)
    out.update({
        "mass": inst.mass(d),
        "z": z,
        "stiffness": inst.stiffness(d),
        "lower_margin": z - inst.lower,  # < 0: too stiff (below the band in z)
        "upper_margin": inst.upper - z,  # < 0: too flexible
    })
    out["feasible"] = bool(inst.lower <= z <= inst.upper)
    if not out["feasible"]:
        out["reasons"].append("outside the stiffness band")
    if objective is not None:
        try:
            obj = float(objective)
        except (TypeError, ValueError):
            obj = float("nan")
        if not np.isfinite(obj):
            out["reasons"].append("solver objective is not a finite number")
        else:
            out["objective_error"] = abs(obj - out["mass"]) / max(1.0, abs(out["mass"]))
            if out["objective_error"] > MASS_RTOL:
                out["reasons"].append("solver objective disagrees with the recomputed mass")
    out["valid"] = not out["reasons"]
    out["cuttable"] = out["reasons"] == ["outside the stiffness band"]
    return out


def milp_lightest(inst: Instance, solver: str = "cbc", time_limit: float | None = None, _decode_hook=None) -> dict:
    """Minimum-mass design in the stiffness band. solver: 'cbc' (PuLP) or 'gurobi'.

    The decoded design is validated independently (validate_design). An otherwise valid design
    whose only failure is the exact band test (one the backend accepted within its tolerance) is
    recorded under "rejected", excluded with a no-good cut, and the model is re-solved. Any
    other failure, including a malformed design, stops the loop and leaves the result
    uncertified; a malformed design is kept only in the record ("design" becomes None).
    "certified" needs a gap of at most CERT_GAP and a valid decoded design whose mass matches
    the objective. _decode_hook (tests only) may alter the decoded design to simulate a bad
    backend answer.
    """
    res = _milp_once(inst, solver, time_limit, cuts=[], decode_hook=_decode_hook)
    rejected = []
    while res["design"] is not None:
        v = validate_design(inst, res["design"], res["objective"])
        res["validation"] = v
        if v["valid"]:
            break
        rejected.append(v)
        if "bad_entries" in v or "mass" not in v:
            res["design"] = None  # malformed: never usable downstream
        if not v["cuttable"] or len(rejected) >= MAX_CUTS:
            break  # not a pure band-tolerance artefact a cut can fix, or too many: leave uncertified
        cuts = [r["design"] for r in rejected if r["cuttable"]]
        res = _milp_once(inst, solver, time_limit, cuts=cuts, decode_hook=_decode_hook)
    res["rejected"] = rejected
    ok = res["design"] is not None and res.get("validation", {}).get("valid", False)
    res["certified"] = bool(res.pop("gap_ok") and ok)
    return res


def _milp_once(inst: Instance, solver: str, time_limit, cuts, decode_hook) -> dict:
    bars = range(inst.truss.n_bars)
    if solver == "cbc":
        import pulp

        prob = pulp.LpProblem("lightest_in_band", pulp.LpMinimize)
        x = {(i, k): prob.add_variable(f"x_{i}_{k}", cat="Binary") for i in bars for k in inst.admissible[i]}
        prob += pulp.lpSum(inst.mcoef[i, k] * v for (i, k), v in x.items())
        for i in bars:
            prob += pulp.lpSum(x[i, k] for k in inst.admissible[i]) == 1
        zexpr = pulp.lpSum(inst.a[i, k] * v for (i, k), v in x.items())
        prob += zexpr >= inst.lower
        prob += zexpr <= inst.upper
        for d in cuts:  # no-good cut: exclude a design that failed independent validation
            prob += pulp.lpSum(x[i, int(k)] for i, k in enumerate(d)) <= len(d) - 1
        # PuLP 4 ships CBC as the optional `pulp[cbc]` extra, run through COIN_CMD.
        # "increment 0": by default CBC prunes nodes that cannot beat the incumbent by its
        # objective cutoff increment. Masses here differ by as little as ~1e-5 (absolute units),
        # and with the default increment CBC returned the second-lightest design of the 44-bar
        # easy pilot as optimal with a reported gap of 6e-14 (found in the timing pilot, Dec 2026).
        kwargs = {"msg": False, "gapRel": 0.0, "options": ["increment 0"]}
        if time_limit:
            kwargs["timeLimit"] = time_limit
        stats = prob.solve(pulp.getSolver("COIN_CMD", **kwargs))
        design = None
        if stats.has_solution:
            design = tuple(int(next(k for k in inst.admissible[i] if x[i, k].value() > 0.5)) for i in bars)
            if decode_hook:
                design = decode_hook(design)
        return {
            "solver": "cbc",
            "status": stats.status_str,
            "objective": stats.objective if stats.has_solution else None,
            "bound": stats.best_bound,
            "gap": stats.gap_rel,
            # CBC often reports "GapLimit" with a gap at floating-point noise (~1e-14).
            "gap_ok": bool(stats.has_solution and stats.gap_rel is not None and stats.gap_rel <= CERT_GAP),
            "design": design,
        }
    if solver == "gurobi":
        import gurobipy as gp
        from gurobipy import GRB

        m = gp.Model("lightest_in_band")
        m.Params.OutputFlag = 0
        m.Params.MIPGap = 0.0
        if time_limit:
            m.Params.TimeLimit = time_limit
        x = {(i, k): m.addVar(vtype=GRB.BINARY, name=f"x_{i}_{k}") for i in bars for k in inst.admissible[i]}
        m.setObjective(gp.quicksum(inst.mcoef[i, k] * v for (i, k), v in x.items()), GRB.MINIMIZE)
        for i in bars:
            m.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
        zexpr = gp.quicksum(inst.a[i, k] * v for (i, k), v in x.items())
        m.addConstr(zexpr >= inst.lower)
        m.addConstr(zexpr <= inst.upper)
        for d in cuts:  # no-good cut: exclude a design that failed independent validation
            m.addConstr(gp.quicksum(x[i, int(k)] for i, k in enumerate(d)) <= len(d) - 1)
        m.optimize()
        names = {GRB.OPTIMAL: "Optimal", GRB.INFEASIBLE: "Infeasible", GRB.TIME_LIMIT: "TimeLimit"}
        status = names.get(m.Status, str(m.Status))
        design = None
        if m.SolCount > 0:
            design = tuple(int(next(k for k in inst.admissible[i] if x[i, k].X > 0.5)) for i in bars)
            if decode_hook:
                design = decode_hook(design)
        return {
            "solver": "gurobi",
            "status": status,
            "objective": m.ObjVal if m.SolCount > 0 else None,
            "bound": m.ObjBound if m.SolCount > 0 else None,
            "gap": m.MIPGap if m.SolCount > 0 else None,
            "gap_ok": bool(m.Status == GRB.OPTIMAL and m.MIPGap <= CERT_GAP),
            "design": design,
        }
    raise ValueError(f"unknown solver {solver}")
