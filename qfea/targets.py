"""Target selection by difficulty, and the penalty weight each instance needs (rules approved 2026-12-15).

Difficulty of a stiffness target is the share of random valid designs (each bar's size drawn
uniformly from its admissible sizes) whose stiffness falls inside the +-t band. Geometries with at
most EXACT_LIMIT valid designs are counted exactly; larger ones use N_SAMPLES designs drawn from
numpy.random.default_rng([TARGET_SEED_BASE, geometry seed]), a stream separate from the geometry
and solver seeds.

Each geometry gets three targets, at feasible fractions of 10% (easy), 1% (medium) and 0.1% (hard).
Targets sit on the stiff side: scanning from the stiffest possible target towards more flexible
ones, the target is placed in the first stretch where the feasible fraction reaches the level, at
the geometric middle of that stretch, so the all-thinnest design never qualifies, the stiffness
constraint binds and no design of the population sits exactly on a band edge.

In terms of the reference instance (target K_ref, normalized deflections z_ref), a target
K = K_ref / s has band l s <= z_ref <= u s. As s grows, design k enters the band at s = z_k / u
and leaves it just after s = z_k / l, so the feasible fraction is piecewise constant and can fall
as well as rise. The search sweeps these entry and exit events exactly; there is no grid.

Weight needed is an instance descriptor, not a verdict on any encoded model: the smallest target
weight lam at which, with valid one-hot assignments and continuous slack, no design lighter than
the true optimum scores m / m_ref + lam * dist(z, [l, u])^2 below the optimum. That is Q4 with
continuous slack; Q2's continuous penalty is twice as large, so its equivalent weight is half.
It does not describe Q1 or Q3, which penalize distance to a centre, nor finite slack grids,
which can reorder feasible designs. Computed by bisection with Gurobi (convex MIQP).

Gurobi is needed for weight_needed and for has_feasible_design (used only when no sampled design
meets a target); the free size-limited licence bundled with `pip install gurobipy` suffices.
"""

from __future__ import annotations

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np

from .problem import Instance, load_instance

LEVELS = {"easy": 1e-1, "medium": 1e-2, "hard": 1e-3}
EXACT_LIMIT = 1_000_000
N_SAMPLES = 1_000_000
TARGET_SEED_BASE = 20_000
LIGHTER_MARGIN = 1e-6  # relative mass margin for "lighter than the optimum" in weight_needed
CHUNK = 100_000


# ---------------------------------------------------------------------- difficulty
def z_distribution(inst: Instance, seed: int | None) -> tuple[np.ndarray, bool]:
    """Sorted normalized deflections z (relative to inst's own target) of the design population.

    Returns (z_sorted, exact). Exact enumeration when the instance has at most EXACT_LIMIT valid
    designs, otherwise N_SAMPLES uniform random valid designs, drawn in chunks bar by bar.
    """
    rows = np.arange(inst.truss.n_bars)
    if inst.n_valid_designs() <= EXACT_LIMIT:
        grids = np.meshgrid(*inst.admissible, indexing="ij")
        designs = np.stack([g.ravel() for g in grids], axis=1)
        return np.sort(inst.a[rows, designs].sum(axis=1)), True
    if seed is None:
        raise ValueError("sampling needs a geometry seed")
    rng = np.random.default_rng([TARGET_SEED_BASE, int(seed)])
    z = np.empty(N_SAMPLES)
    for start in range(0, N_SAMPLES, CHUNK):
        n = min(CHUNK, N_SAMPLES - start)
        designs = np.stack([adm[rng.integers(0, len(adm), n)] for adm in inst.admissible], axis=1)
        z[start : start + n] = inst.a[rows, designs].sum(axis=1)
    return np.sort(z), False


def share(z_sorted: np.ndarray, lower: float, upper: float, s: float) -> float:
    """Feasible fraction of the population for the target K_ref / s."""
    hi = np.searchsorted(z_sorted, upper * s, side="right")
    lo = np.searchsorted(z_sorted, lower * s, side="left")
    return float((hi - lo) / len(z_sorted))


def _events(z_sorted, lower, upper):
    """Entry scales z/u, exit scales z/l (both sorted), and for each entry scale e the count in
    the band on the open stretch just after it: entries at or below e minus exits at or below e.
    The fraction is constant on each open stretch between consecutive events."""
    entry = z_sorted / upper
    exit_ = z_sorted / lower
    counts = np.searchsorted(entry, entry, side="right") - np.searchsorted(exit_, entry, side="right")
    return entry, exit_, counts


def peak(z_sorted, lower, upper) -> tuple[float, float]:
    """Largest feasible fraction over all targets, and the scale where it is first reached."""
    entry, _, counts = _events(z_sorted, lower, upper)
    j = int(np.argmax(counts))
    return float(entry[j]), float(counts[j] / len(z_sorted))


def stiff_side_target(z_sorted, lower, upper, level) -> dict | None:
    """First stretch of scales (stiffest first) where the feasible fraction reaches the level.

    Returns the stretch [s_start, s_end), the target scale at its geometric middle, and the
    fraction there; None if the fraction never reaches the level. The fraction only changes at
    entry and exit events, so it is constant inside the stretch and no design lies on a band
    edge at the middle.
    """
    n = len(z_sorted)
    need = math.ceil(level * n - 1e-9)
    entry, exit_, counts = _events(z_sorted, lower, upper)
    hits = np.nonzero(counts >= need)[0]
    if len(hits) == 0:
        return None
    s_start = float(entry[hits[0]])
    nxt_entry = entry[np.searchsorted(entry, s_start, side="right")] if entry[-1] > s_start else math.inf
    k = np.searchsorted(exit_, s_start, side="right")  # first exit after the start
    nxt_exit = float(exit_[k]) if k < n else math.inf
    s_end = float(min(nxt_entry, nxt_exit))
    s_mid = math.sqrt(s_start * s_end) if math.isfinite(s_end) else s_start * (1 + 1e-6)
    f = share(z_sorted, lower, upper, s_mid)
    if f < level:  # cannot happen if the event logic is right; fail loudly rather than mislabel
        raise RuntimeError(f"target search: fraction {f} below level {level} inside the stretch")
    return {"s": s_mid, "s_start": s_start, "s_end": s_end, "share": f}


def select_targets(inst: Instance, seed: int | None) -> dict:
    """Targets for every level plus the reference (bone) target's share, for one geometry."""
    z_sorted, exact = z_distribution(inst, seed)
    l, u = inst.lower, inst.upper
    s_peak, f_peak = peak(z_sorted, l, u)
    # The lightest design: every bar at its thinnest admissible size (largest deflection share).
    z_thin = float(sum(inst.a[i, adm[np.argmin(inst.areas[adm])]] for i, adm in enumerate(inst.admissible)))
    out = {
        "population": "exact enumeration" if exact else f"{N_SAMPLES} samples, seed [{TARGET_SEED_BASE}, {seed}]",
        "population_size": len(z_sorted),
        "reference": {"K": inst.K_target, "share": share(z_sorted, l, u, 1.0)},
        "peak": {"K": inst.K_target / s_peak, "share": f_peak},
        "lightest_design_K": inst.K_target / z_thin,
        "levels": {},
    }
    for name, level in LEVELS.items():
        t = stiff_side_target(z_sorted, l, u, level)
        if t is None:
            out["levels"][name] = {"level": level, "status": "unreachable"}
            continue
        K = inst.K_target / t["s"]
        out["levels"][name] = {
            "level": level,
            "K": K,
            "K_over_reference": K / inst.K_target,
            "share": share(z_sorted, l, u, inst.K_target / K),
            # Targets in this range give the same feasible set as K.
            "K_stretch": [inst.K_target / t["s_end"], inst.K_target / t["s_start"]],
            # Stiff-side check: the all-thinnest (lightest) design is more flexible than the band.
            "lightest_design_excluded": bool(z_thin * K / inst.K_target > u),
        }
    return out


def instance_at(case_path: str | Path, level: str, targets_path: str | Path | None = None) -> Instance:
    """The case's instance at a target level: 'easy', 'medium', 'hard' or 'bone' (the case file's own)."""
    case_path = Path(case_path)
    inst = load_instance(case_path)
    if level == "bone":
        return replace(inst, name=f"{inst.name}@bone")
    targets_path = Path(targets_path) if targets_path else case_path.parents[1] / "targets.json"
    entry = json.loads(targets_path.read_text())["cases"][case_path.stem]["levels"][level]
    if "K" not in entry:
        raise ValueError(f"{case_path.stem} {level}: {entry.get('status')}")
    return replace(inst, K_target=float(entry["K"]), name=f"{inst.name}@{level}")


def has_feasible_design(inst: Instance, time_limit: float | None = None, max_cuts: int = 50) -> bool:
    """Whether any valid design lies in the band. A feasibility model with no objective, so it
    does not reveal the optimum.

    True only with a witness that passes the exact band test; False only when Gurobi proves the
    model infeasible. Any other outcome (time limit, interruption, repeated witnesses outside the
    band) raises, so an unresolved case is never silently dropped.
    """
    import gurobipy as gp

    bars = range(inst.truss.n_bars)
    md = gp.Model(env=gp.Env(params={"OutputFlag": 0}))
    if time_limit is not None:
        md.Params.TimeLimit = time_limit
    x = {(i, k): md.addVar(vtype=gp.GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    md.addConstr(z >= inst.lower)
    md.addConstr(z <= inst.upper)
    for _ in range(max_cuts + 1):
        md.optimize()
        if md.Status in (gp.GRB.INFEASIBLE, gp.GRB.INF_OR_UNBD) and md.SolCount == 0:
            return False
        if md.SolCount == 0:
            raise RuntimeError(f"{inst.name}: feasibility unresolved (Gurobi status {md.Status})")
        design = tuple(max(inst.admissible[i], key=lambda k: x[i, k].X) for i in bars)
        if inst.feasible(design):
            return True
        # Accepted only within Gurobi's tolerance: exclude it and look again.
        md.addConstr(gp.quicksum(x[i, k] for i, k in enumerate(design)) <= len(design) - 1)
    raise RuntimeError(f"{inst.name}: feasibility unresolved (witnesses kept failing the exact band test)")


def success_baseline(inst: Instance, opt_mass: float, gaps) -> dict:
    """Chance baseline for the success criterion: the fraction of all valid designs that are
    feasible and within each relative mass gap of the optimum. Exact enumeration only."""
    if inst.n_valid_designs() > EXACT_LIMIT:
        raise ValueError("too many designs to enumerate")
    rows = np.arange(inst.truss.n_bars)
    grids = np.meshgrid(*inst.admissible, indexing="ij")
    designs = np.stack([g.ravel() for g in grids], axis=1)
    z = inst.a[rows, designs].sum(axis=1)
    m = inst.mcoef[rows, designs].sum(axis=1)
    feas = (z >= inst.lower) & (z <= inst.upper)
    n = len(z)
    return {"feasible": float(feas.sum() / n),
            **{f"feasible_within_{g:g}": float((feas & (m <= opt_mass * (1 + g))).sum() / n) for g in gaps}}


# ---------------------------------------------------------------------- weight needed
def weight_needed(inst: Instance, opt_mass: float, m_ref: float | None = None, iters: int = 60) -> dict:
    """Smallest lam such that no design lighter than opt_mass scores
    m/m_ref + lam * dist(z, [l, u])^2 below opt_mass/m_ref (continuous-slack Q4; see the module
    docstring for what it does and doesn't describe).

    Gurobi only proposes candidate designs. Each decoded design is judged in exact arithmetic
    here: one the solver passed off as lighter through its integrality or feasibility tolerance
    is excluded with a no-good cut (it is not in the lighter set at any lam) and the model is
    re-solved. The reported weight is computed exactly from the near-miss design that sets it,
    and a final solve just above it confirms that no lighter design still wins.
    """
    import gurobipy as gp

    m_ref = inst.heaviest_mass() if m_ref is None else m_ref
    bars = range(inst.truss.n_bars)
    env = gp.Env(params={"OutputFlag": 0})
    md = gp.Model(env=env)
    md.Params.MIPGap = 1e-10
    md.Params.FeasibilityTol = 1e-9
    md.Params.IntFeasTol = 1e-9
    x = {(i, k): md.addVar(vtype=gp.GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    m = gp.quicksum(float(inst.mcoef[i, k]) * v for (i, k), v in x.items())
    below = md.addVar(lb=0.0)  # l - z when z < l
    above = md.addVar(lb=0.0)  # z - u when z > u
    md.addConstr(z + below >= inst.lower)
    md.addConstr(z - above <= inst.upper)
    # Lighter means at least LIGHTER_MARGIN (relative) lighter; closer designs count as mass ties.
    limit = opt_mass * (1 - LIGHTER_MARGIN)
    md.addConstr(m <= limit)
    target = opt_mass / m_ref
    cut = 0

    def dist(d):
        zd = inst.z(d)
        return max(inst.lower - zd, zd - inst.upper, 0.0)

    def candidate(lam):
        """Best lighter design at lam, as proposed by Gurobi and checked exactly; None if none."""
        nonlocal cut
        md.setObjective(m / m_ref + lam * (below * below + above * above))
        while True:
            md.optimize()
            if md.Status in (gp.GRB.INFEASIBLE, gp.GRB.INF_OR_UNBD):
                return None
            if md.Status != gp.GRB.OPTIMAL:
                raise RuntimeError(f"{inst.name}: Gurobi status {md.Status}")
            d = tuple(max(inst.admissible[i], key=lambda k: x[i, k].X) for i in bars)
            if inst.mass(d) <= limit:
                if dist(d) == 0.0:
                    raise RuntimeError(f"{inst.name}: a lighter design is feasible, so opt_mass is not the optimum")
                return d
            md.addConstr(gp.quicksum(x[i, k] for i, k in enumerate(d)) <= len(d) - 1)
            cut += 1

    def beaten(lam):
        d = candidate(lam)
        if d is None:
            return None, None
        return inst.mass(d) / m_ref + lam * dist(d) ** 2 < target, d

    first, _ = beaten(1e-6)
    if first is None:
        return {"weight": 0.0, "note": "no admissible design is lighter than the optimum"}
    if first is False:
        return {"weight": 1e-6, "note": "upper bound: every lighter design already loses at lam = 1e-6"}
    lo, hi = 1e-6, 1e15
    if beaten(hi)[0]:
        return {"weight": math.inf, "note": "a lighter design still wins at lam = 1e15"}
    for _ in range(iters):
        mid = math.sqrt(lo * hi)
        if beaten(mid)[0]:
            lo = mid
        else:
            hi = mid
    won, design = beaten(lo)
    if not won or inst.feasible(design):
        raise RuntimeError(f"{inst.name}: near-miss design is not a lighter infeasible design")
    weight = (target - inst.mass(design) / m_ref) / dist(design) ** 2  # exact threshold for this design
    if beaten(weight * (1 + 1e-9))[0]:
        raise RuntimeError(f"{inst.name}: another lighter design still wins just above the computed weight")
    zd = inst.z(design)
    edge = inst.lower if zd < inst.lower else inst.upper
    hi = weight
    return {
        "weight": hi,
        "q2_equivalent_weight": hi / 2,
        "near_miss_design": [int(k) for k in design],
        "near_miss_mass_saving": (opt_mass - inst.mass(design)) / opt_mass,
        "near_miss_stiffness_outside_band": abs(1 / zd - 1 / edge) * edge,  # |K - K_edge| / K_edge
        "tolerance_cuts": cut,  # candidates Gurobi passed off as lighter within its tolerances
    }
