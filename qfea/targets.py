"""Target selection by difficulty, and the penalty weight each instance needs (rules approved 2026-12-15).

Difficulty of a stiffness target is the share of random valid designs (each bar's size drawn
uniformly from its admissible sizes) whose stiffness falls inside the +-t band. Geometries with at
most EXACT_LIMIT valid designs are counted exactly; larger ones use N_SAMPLES designs drawn from
numpy.random.default_rng([TARGET_SEED_BASE, geometry seed]), a stream separate from the geometry
and solver seeds.

Each geometry gets three targets: the shares 10% (easy), 1% (medium) and 0.1% (hard). Targets sit
on the stiff side of the most common stiffness: for each level the target is the stiffest one at
which the share first reaches the level, so the all-thinnest design never qualifies and the
stiffness constraint always binds.

In terms of the reference instance (target K_ref, normalized deflections z_ref), a target
K = K_ref / s has band l s <= z_ref <= u s, so the share is F(u s) - F(l s) for the empirical
distribution F of z_ref. Stiffer targets mean smaller s.

Weight needed: the smallest Q4 target weight, in the continuous-slack limit where the penalty is
lam * dist(z, [l, u])^2 next to m / m_ref, at which no design lighter than the true optimum has a
lower penalized objective. Below it the formulation's own minimum is a lighter design just
outside the band. Computed by bisection on lam with Gurobi (convex MIQP).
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
PEAK_GRID = 4_000
SEARCH_GRID = 20_000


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
    """Share of the population inside the band of the target K_ref / s."""
    hi = np.searchsorted(z_sorted, upper * s, side="right")
    lo = np.searchsorted(z_sorted, lower * s, side="left")
    return float((hi - lo) / len(z_sorted))


def _peak(z_sorted, lower, upper):
    grid = np.exp(np.linspace(np.log(z_sorted[0] / upper), np.log(z_sorted[-1] / lower), PEAK_GRID))
    f = np.array([share(z_sorted, lower, upper, s) for s in grid])
    i = int(np.argmax(f))
    return float(grid[i]), float(f[i])


def stiff_side_scale(z_sorted, lower, upper, level) -> float | None:
    """inf{s : share(s) >= level}, i.e. the stiffest target at which the share reaches the level.
    None if the share never reaches it."""
    s_peak, f_peak = _peak(z_sorted, lower, upper)
    if f_peak < level:
        return None
    s_lo = z_sorted[0] / upper * (1 - 1e-12)  # share is zero at and below this scale
    grid = np.exp(np.linspace(np.log(s_lo), np.log(s_peak), SEARCH_GRID))
    f = np.array([share(z_sorted, lower, upper, s) for s in grid])
    j = int(np.argmax(f >= level))  # first grid point reaching the level (exists: last point is the peak)
    lo, hi = float(grid[j - 1]), float(grid[j])
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if mid <= lo or mid >= hi:
            break
        if share(z_sorted, lower, upper, mid) >= level:
            hi = mid
        else:
            lo = mid
    return hi


def select_targets(inst: Instance, seed: int | None) -> dict:
    """Targets for every level plus the reference (bone) target's share, for one geometry."""
    z_sorted, exact = z_distribution(inst, seed)
    l, u = inst.lower, inst.upper
    s_peak, f_peak = _peak(z_sorted, l, u)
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
        s = stiff_side_scale(z_sorted, l, u, level)
        if s is None:
            out["levels"][name] = {"level": level, "status": "unreachable"}
            continue
        # Nudge into the reached side so that K -> K_ref / K round-tripping in floating point
        # cannot drop the share back below the level (one sample can sit exactly on the edge).
        K = inst.K_target / s
        while share(z_sorted, l, u, inst.K_target / K) < level:
            s *= 1 + 1e-12
            K = inst.K_target / s
        out["levels"][name] = {
            "level": level,
            "K": K,
            "K_over_reference": K / inst.K_target,
            "share": share(z_sorted, l, u, inst.K_target / K),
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


def has_feasible_design(inst: Instance) -> bool:
    """Whether any valid design lies in the band (a feasibility check, no objective, so it does
    not reveal the optimum)."""
    import gurobipy as gp

    bars = range(inst.truss.n_bars)
    md = gp.Model(env=gp.Env(params={"OutputFlag": 0}))
    x = {(i, k): md.addVar(vtype=gp.GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    md.addConstr(z >= inst.lower)
    md.addConstr(z <= inst.upper)
    md.optimize()
    return md.Status == gp.GRB.OPTIMAL


# ---------------------------------------------------------------------- weight needed
def weight_needed(inst: Instance, opt_mass: float, m_ref: float | None = None, iters: int = 60) -> dict:
    """Smallest lam such that min over designs lighter than opt_mass of m/m_ref + lam dist(z,[l,u])^2
    is not below opt_mass/m_ref. Returns lam (0 if no lighter design exists) and the near-miss design
    that sets it."""
    import gurobipy as gp

    m_ref = inst.heaviest_mass() if m_ref is None else m_ref
    bars = range(inst.truss.n_bars)
    env = gp.Env(params={"OutputFlag": 0})
    md = gp.Model(env=env)
    md.Params.MIPGap = 1e-10
    md.Params.FeasibilityTol = 1e-9
    x = {(i, k): md.addVar(vtype=gp.GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    m = gp.quicksum(float(inst.mcoef[i, k]) * v for (i, k), v in x.items())
    below = md.addVar(lb=0.0)  # l - z when z < l
    above = md.addVar(lb=0.0)  # z - u when z > u
    md.addConstr(z + below >= inst.lower)
    md.addConstr(z - above <= inst.upper)
    # Strictly lighter: the margin must exceed Gurobi's tolerances (FeasibilityTol 1e-9 absolute on
    # masses near 0.1 g), or the optimum itself or a mass tie can slip in. Designs within LIGHTER_MARGIN
    # of the optimum's mass count as ties.
    md.addConstr(m <= opt_mass * (1 - LIGHTER_MARGIN))
    target = opt_mass / m_ref

    def beaten(lam):
        md.setObjective(m / m_ref + lam * (below * below + above * above))
        md.optimize()
        if md.Status in (gp.GRB.INFEASIBLE, gp.GRB.INF_OR_UNBD):
            return None  # no admissible design is lighter than the optimum
        if md.Status != gp.GRB.OPTIMAL:
            raise RuntimeError(f"{inst.name}: Gurobi status {md.Status}")
        return md.ObjVal < target

    first = beaten(1e-6)
    if first is None:
        return {"weight": 0.0, "note": "no admissible design is lighter than the optimum"}
    if first is False:
        return {"weight": 1e-6, "note": "upper bound: every lighter design already loses at lam = 1e-6"}
    if beaten(1e15):
        return {"weight": math.inf, "note": "a lighter design lies inside the band (optimum is wrong)"}
    lo, hi = 1e-6, 1e15
    for _ in range(iters):
        mid = math.sqrt(lo * hi)
        if beaten(mid):
            lo = mid
        else:
            hi = mid
    beaten(lo)
    design = tuple(max(inst.admissible[i], key=lambda k: x[i, k].X) for i in bars)
    zd = inst.z(design)
    edge = inst.lower if zd < inst.lower else inst.upper
    if inst.feasible(design) or inst.mass(design) > opt_mass * (1 - LIGHTER_MARGIN / 2):
        raise RuntimeError(f"{inst.name}: near-miss design is not a lighter infeasible design")
    return {
        "weight": hi,
        "near_miss_design": [int(k) for k in design],
        "near_miss_mass_saving": (opt_mass - inst.mass(design)) / opt_mass,
        "near_miss_stiffness_outside_band": abs(1 / zd - 1 / edge) * edge,  # |K - K_edge| / K_edge
    }
