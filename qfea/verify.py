"""Exact verification of QUBO formulations (EXPERIMENT_PROTOCOL.md, "Exact verification").

Three independent ways to find a QUBO's exact minimum:

1. brute_force: every bitstring, including invalid one-hot states (small models only).
2. certified_valid_minimum: every valid size assignment with slack minimized analytically.
   Every term of the objective is nonnegative, and any invalid assignment pays at least
   lam_one for its one-hot penalty, so if lam_one > U_best (the best valid objective) no
   invalid assignment can beat it. The result is then a certified unrestricted optimum.
3. gurobi_minimum / cbc_linearized_minimum: exact binary quadratic optimization.
"""

from __future__ import annotations

import dimod
import numpy as np

from .exact import enumerate_all
from .problem import Instance
from .qubo import Formulation, direct_objective, m_ref_of, min_residual

ABS_TIE = 1e-9


def bqm_arrays(bqm: dimod.BinaryQuadraticModel):
    order = list(bqm.variables)
    index = {v: n for n, v in enumerate(order)}
    h = np.array([bqm.get_linear(v) for v in order])
    J = np.zeros((len(order), len(order)))
    for (u, v), w in bqm.quadratic.items():
        a, b = sorted((index[u], index[v]))
        J[a, b] += w
    return order, h, J, bqm.offset


def brute_force(bqm: dimod.BinaryQuadraticModel, max_vars: int = 26, chunk: int = 1 << 16) -> dict:
    order, h, J, offset = bqm_arrays(bqm)
    n = len(order)
    if n > max_vars:
        raise ValueError(f"{n} variables is too many for brute force (max {max_vars})")
    best = np.inf
    best_ints: list[int] = []
    shifts = np.arange(n, dtype=np.int64)
    for start in range(0, 1 << n, chunk):
        ints = np.arange(start, min(start + chunk, 1 << n), dtype=np.int64)
        X = ((ints[:, None] >> shifts) & 1).astype(float)
        e = X @ h + np.einsum("ij,jk,ik->i", X, J, X) + offset
        lo = e.min()
        if lo < best - ABS_TIE:
            best = lo
            best_ints = ints[e <= lo + ABS_TIE].tolist()
        elif lo <= best + ABS_TIE:
            best_ints += ints[e <= best + ABS_TIE].tolist()
    samples = [{v: int((x >> idx) & 1) for idx, v in enumerate(order)} for x in best_ints]
    return {"energy": float(best), "samples": samples, "n_variables": n, "states": 1 << n}


def certified_valid_minimum(inst: Instance, form: Formulation) -> dict:
    ref = enumerate_all(inst)
    obj = ref["mass"] / m_ref_of(inst, form) + form.lam_target * min_residual(inst, form, ref["z"])
    u_best = float(obj.min())
    ties = obj <= u_best + ABS_TIE
    designs = [tuple(map(int, d)) for d in ref["designs"][ties]]
    return {
        "objective": u_best,
        "designs": designs,
        "certified": bool(form.lam_one > u_best),
        "lam_one": form.lam_one,
        "feasible": [bool(f) for f in ref["feasible"][ties]],
        "n_valid": ref["n_designs"],
    }


def gurobi_minimum(bqm: dimod.BinaryQuadraticModel, time_limit: float | None = None) -> dict:
    import gurobipy as gp
    from gurobipy import GRB

    order, h, J, offset = bqm_arrays(bqm)
    m = gp.Model("qubo")
    m.Params.OutputFlag = 0
    m.Params.MIPGap = 0.0
    if time_limit:
        m.Params.TimeLimit = time_limit
    x = m.addVars(len(order), vtype=GRB.BINARY)
    quad = gp.QuadExpr()
    rows, cols = np.nonzero(J)
    for a, b in zip(rows, cols):
        quad.add(x[int(a)] * x[int(b)], float(J[a, b]))
    m.setObjective(gp.quicksum(float(h[i]) * x[i] for i in range(len(order))) + quad + offset, GRB.MINIMIZE)
    m.optimize()
    sample = {v: int(round(x[i].X)) for i, v in enumerate(order)} if m.SolCount else None
    return {
        "status": "Optimal" if m.Status == GRB.OPTIMAL else str(m.Status),
        "energy": m.ObjVal if m.SolCount else None,
        "bound": m.ObjBound if m.SolCount else None,
        "gap": m.MIPGap if m.SolCount else None,
        "certified": bool(m.Status == GRB.OPTIMAL),
        "sample": sample,
    }


def cbc_linearized_minimum(bqm: dimod.BinaryQuadraticModel, time_limit: float | None = None) -> dict:
    """Exact QUBO minimum with CBC: each product x_i x_j becomes y with
    0 <= y <= x_i, y <= x_j, y >= x_i + x_j - 1 (exact for binaries)."""
    import pulp

    order, h, J, offset = bqm_arrays(bqm)
    prob = pulp.LpProblem("qubo_linearized", pulp.LpMinimize)
    x = [prob.add_variable(f"x{i}", cat="Binary") for i in range(len(order))]
    expr = [float(h[i]) * x[i] for i in range(len(order))]
    rows, cols = np.nonzero(J)
    for a, b in zip(rows, cols):
        y = prob.add_variable(f"y{a}_{b}", lowBound=0, upBound=1)
        prob += y <= x[a]
        prob += y <= x[b]
        prob += y >= x[a] + x[b] - 1
        expr.append(float(J[a, b]) * y)
    prob += pulp.lpSum(expr) + offset
    # "increment 0": CBC's default objective cutoff increment can prune the true minimum when
    # energies differ by less than it (see qfea.exact._milp_once).
    kwargs = {"msg": False, "gapRel": 0.0, "options": ["increment 0"]}
    if time_limit:
        kwargs["timeLimit"] = time_limit
    stats = prob.solve(pulp.getSolver("COIN_CMD", **kwargs))
    sample = {v: int(round(x[i].value())) for i, v in enumerate(order)} if stats.has_solution else None
    return {
        "status": stats.status_str,
        "energy": stats.objective if stats.has_solution else None,
        "bound": stats.best_bound,
        "gap": stats.gap_rel,
        "certified": bool(stats.has_solution and stats.gap_rel is not None and stats.gap_rel <= 1e-9),
        "sample": sample,
    }


def energy_check(inst: Instance, form: Formulation, bqm, n_samples: int = 2000, seed: int = 0) -> float:
    """Largest |BQM energy - direct objective| over random bitstrings (valid and invalid)."""
    rng = np.random.default_rng(seed)
    order = list(bqm.variables)
    worst = 0.0
    for _ in range(n_samples):
        sample = dict(zip(order, rng.integers(0, 2, len(order)).tolist()))
        worst = max(worst, abs(bqm.energy(sample) - direct_objective(inst, form, sample)))
    return worst


def encoded_minimum_miqp(inst: Instance, form: Formulation, time_limit: float | None = None,
                         threads: int | None = None) -> dict:
    """Exact minimum of an encoded model over valid one-hot assignments, as a convex MIQP.

    For a valid assignment the objective is m/m_ref + lam * R, with R convex quadratic in
    z = sum a_ik x_ik and in the slack values. Slack bit strings are replaced by one integer per
    slack, s in {0, ..., 2^B - 1}, which spans exactly the same values. Gurobi solves this
    convex model quickly at every pilot size, where the unrestricted binary quadratic program
    (gurobi_minimum) does not certify beyond the smallest models.

    The valid-only minimum is the unrestricted minimum when lam_one exceeds it (every invalid
    assignment costs at least lam_one, since every other term is nonnegative); "unrestricted"
    reports that condition. The decoded minimizer is re-evaluated with direct_objective.
    """
    import gurobipy as gp
    from gurobipy import GRB

    from .qubo import direct_objective, m_ref_of, slack_step, slack_vars, xvar

    bars = range(inst.truss.n_bars)
    md = gp.Model(env=gp.Env(params={"OutputFlag": 0}))
    md.Params.MIPGap = 0.0
    md.Params.FeasibilityTol = 1e-9
    md.Params.IntFeasTol = 1e-9
    if threads is not None:
        md.Params.Threads = threads
    if time_limit:
        md.Params.TimeLimit = time_limit
    x = {(i, k): md.addVar(vtype=GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    mass = gp.quicksum(float(inst.mcoef[i, k]) * v for (i, k), v in x.items())
    m_ref = m_ref_of(inst, form)
    lam, l, u = form.lam_target, inst.lower, inst.upper
    slacks = {}
    if form.kind in ("Q2", "Q4"):
        d = slack_step(inst, form.bits)
        top = 2**form.bits - 1
        names = ("s",) if form.kind == "Q4" else ("sL", "sU")
        slacks = {n: md.addVar(vtype=GRB.INTEGER, lb=0, ub=top) for n in names}
    if form.kind == "Q1":
        r = (z - 1.0) * (z - 1.0)
    elif form.kind == "Q3":
        r = (z - form.centre) * (z - form.centre)
    elif form.kind == "Q4":
        e = z - l - d * slacks["s"]
        r = e * e
    else:
        e1 = z - l - d * slacks["sL"]
        e2 = u - z - d * slacks["sU"]
        r = e1 * e1 + e2 * e2
    md.setObjective(mass / m_ref + lam * r, GRB.MINIMIZE)
    md.optimize()
    if md.SolCount == 0:
        return {"status": str(md.Status), "certified": False, "objective": None}
    design = tuple(int(max(inst.admissible[i], key=lambda k: x[i, k].X)) for i in bars)
    sample = {xvar(i, k): int(k == design[i]) for i in bars for k in inst.admissible[i]}
    slack_ints = {n: int(round(v.X)) for n, v in slacks.items()}
    for n, val in slack_ints.items():
        for b, var in enumerate(slack_vars(n, form.bits)):
            sample[var] = (val >> b) & 1
    direct = direct_objective(inst, form, sample)
    certified = bool(md.Status == GRB.OPTIMAL and abs(direct - md.ObjVal) <= 1e-9 * max(1.0, abs(direct)))
    return {
        "status": "Optimal" if md.Status == GRB.OPTIMAL else str(md.Status),
        "certified": certified,
        "objective": direct,
        "solver_objective": md.ObjVal,
        "bound": md.ObjBound,
        "design": list(design),
        "slack": slack_ints,
        "feasible": bool(inst.feasible(design)),
        "mass": inst.mass(design),
        "unrestricted": bool(certified and form.lam_one > direct),
        "sample": sample,
    }
