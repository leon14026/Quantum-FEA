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


def milp_lightest(inst: Instance, solver: str = "cbc", time_limit: float | None = None) -> dict:
    """Minimum-mass design in the stiffness band. solver: 'cbc' (PuLP) or 'gurobi'."""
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
        # PuLP 4 ships CBC as the optional `pulp[cbc]` extra, run through COIN_CMD.
        kwargs = {"msg": False, "gapRel": 0.0}
        if time_limit:
            kwargs["timeLimit"] = time_limit
        stats = prob.solve(pulp.getSolver("COIN_CMD", **kwargs))
        design = None
        if stats.has_solution:
            design = tuple(int(next(k for k in inst.admissible[i] if x[i, k].value() > 0.5)) for i in bars)
        return {
            "solver": "cbc",
            "status": stats.status_str,
            "objective": stats.objective if stats.has_solution else None,
            "bound": stats.best_bound,
            "gap": stats.gap_rel,
            # CBC often reports "GapLimit" with a gap at floating-point noise (~1e-14).
            "certified": bool(stats.has_solution and stats.gap_rel is not None and stats.gap_rel <= CERT_GAP),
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
        m.optimize()
        names = {GRB.OPTIMAL: "Optimal", GRB.INFEASIBLE: "Infeasible", GRB.TIME_LIMIT: "TimeLimit"}
        status = names.get(m.Status, str(m.Status))
        design = None
        if m.SolCount > 0:
            design = tuple(int(next(k for k in inst.admissible[i] if x[i, k].X > 0.5)) for i in bars)
        return {
            "solver": "gurobi",
            "status": status,
            "objective": m.ObjVal if m.SolCount > 0 else None,
            "bound": m.ObjBound if m.SolCount > 0 else None,
            "gap": m.MIPGap if m.SolCount > 0 else None,
            "certified": bool(m.Status == GRB.OPTIMAL and m.MIPGap <= CERT_GAP),
            "design": design,
        }
    raise ValueError(f"unknown solver {solver}")
