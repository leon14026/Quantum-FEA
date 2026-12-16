"""Storey-lattice geometry family for the evaluation instances (rules approved 2026-12-14).

A W x H block (the approved 10 x 10 mm specimen) on a rigid base, pressed evenly on top:

- Nodes: nx columns x ny rows. Rows are evenly spaced in height. Bays are cw = W / (nx - 1 + tilt)
  wide and every odd row is shifted right by tilt x cw, so the pattern spans exactly [-W/2, W/2].
  The shift tilts the posts away from the load line ("strut tilt").
- Jitter: nodes in the inner rows move by U(-jitter, +jitter) x bay in x and y; top-row nodes move
  in x only, so the top stays flat; base nodes stay on the support line. Nodes are clipped to the
  block.
- Bars: horizontal ties in every row, posts between vertically neighbouring nodes, and one diagonal
  per storey in a random bay with a random direction.
- Supports: pin at the bottom-left node, vertical rollers at every other base node.
- Load: equal downward forces on every top node (uniform pressure) with resultant P.

Counts: m = nx (2 ny - 1) - 1 bars, r = nx + 1 reactions, so m + r = 2 nx ny = 2j. Each storey
sits on a row that is already fixed and adds nx nodes held by nx posts, nx - 1 ties and one
diagonal (2 nx bars), so a generic layout is determinate by construction; the rank check
confirms it for every layout.

Random draws happen in a fixed order (row by row, x then y per node, then one bay and one
direction per storey) from numpy.random.default_rng(seed), so a seed always gives the same layout.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np

from .catalogue import Material, admissible_sizes, circular_areas
from .truss import Truss

# Approved rule parameters.
TILT = 0.3
JITTER = 0.10
MIN_ANGLE_DEG = 20.0
MIN_FORCE_SHARE = 0.02  # every bar must carry at least this fraction of the total load
SIZES = {9: (2, 3), 14: (3, 3), 27: (4, 4), 44: (5, 5)}  # bars -> (nx, ny)
EVAL_SEED_START = 0
PILOT_SEED_START = 10_000
EVAL_PER_SIZE = 5
PILOT_PER_SIZE = 1

CHECKS = (
    "not determinate",
    "crossing or touching bars",
    "sharp angle",
    "near-zero-force bar",
    "bar with no admissible size",
)


def bar_count(nx: int, ny: int) -> int:
    return nx * (2 * ny - 1) - 1


def storey_lattice(nx: int, ny: int, seed: int, width: float, height: float,
                   tilt: float = TILT, jitter: float = JITTER) -> dict:
    """Unit-load shape: nodes, bars, supports and a load pattern with unit resultant."""
    if nx < 2 or ny < 2:
        raise ValueError("need at least 2 x 2 nodes")
    rng = np.random.default_rng(seed)
    cw = width / (nx - 1 + tilt)
    ch = height / (ny - 1)
    idx = lambda i, j: j * nx + i  # noqa: E731

    nodes = []
    for j in range(ny):
        offset = tilt * cw if j % 2 else 0.0
        for i in range(nx):
            x, y = -width / 2 + offset + i * cw, j * ch
            if j > 0:
                x += rng.uniform(-jitter, jitter) * cw
                if j < ny - 1:
                    y += rng.uniform(-jitter, jitter) * ch
                x = min(max(x, -width / 2), width / 2)
            nodes.append([x, y])

    bars = [[idx(i, j), idx(i + 1, j)] for j in range(ny) for i in range(nx - 1)]
    bars += [[idx(i, j), idx(i, j + 1)] for j in range(ny - 1) for i in range(nx)]
    for j in range(ny - 1):
        i = int(rng.integers(0, nx - 1))
        if rng.random() < 0.5:
            bars.append([idx(i, j), idx(i + 1, j + 1)])
        else:
            bars.append([idx(i + 1, j), idx(i, j + 1)])

    supports = {"0": [True, True]}
    supports.update({str(i): [False, True] for i in range(1, nx)})
    top = [idx(i, ny - 1) for i in range(nx)]
    loads = {str(n): [0.0, -1.0 / nx] for n in top}
    return {"nodes": nodes, "bars": bars, "supports": supports, "loads": loads,
            "grid": [nx, ny], "seed": int(seed), "tilt": tilt, "jitter": jitter}


# ---------------------------------------------------------------------- acceptance checks
def _orient(a, b, c) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _segments_meet(p1, p2, p3, p4, eps: float = 1e-9) -> bool:
    """True if two segments cross or touch (including a node lying on the other bar)."""
    d1, d2 = _orient(p3, p4, p1), _orient(p3, p4, p2)
    d3, d4 = _orient(p1, p2, p3), _orient(p1, p2, p4)
    if ((d1 > eps and d2 < -eps) or (d1 < -eps and d2 > eps)) and ((d3 > eps and d4 < -eps) or (d3 < -eps and d4 > eps)):
        return True

    def on_segment(a, b, c):  # c collinear with a-b and inside its box
        return (min(a[0], b[0]) - eps <= c[0] <= max(a[0], b[0]) + eps
                and min(a[1], b[1]) - eps <= c[1] <= max(a[1], b[1]) + eps)

    return ((abs(d1) <= eps and on_segment(p3, p4, p1)) or (abs(d2) <= eps and on_segment(p3, p4, p2))
            or (abs(d3) <= eps and on_segment(p1, p2, p3)) or (abs(d4) <= eps and on_segment(p1, p2, p4)))


def min_angle_deg(nodes: np.ndarray, bars) -> float:
    best = 180.0
    for n in range(len(nodes)):
        dirs = []
        for a, b in bars:
            if n in (a, b):
                v = nodes[b if a == n else a] - nodes[n]
                dirs.append(v / np.linalg.norm(v))
        for u, v in itertools.combinations(dirs, 2):
            best = min(best, float(np.degrees(np.arccos(np.clip(u @ v, -1.0, 1.0)))))
    return best


@dataclass
class Assessment:
    accepted: bool
    reason: str  # "accepted" or the first failed check, in CHECKS order
    metrics: dict


def assess(truss: Truss, material: Material, diameters, K_target: float, tol: float) -> Assessment:
    """Run the acceptance checks in a fixed order and stop at the first failure."""
    metrics: dict = {"bars": truss.n_bars, "joints": truss.n_joints}
    rep = truss.determinacy_report()
    metrics["condition_number"] = rep["condition_number"]
    if not (rep["count_ok"] and rep["full_rank"]):
        return Assessment(False, CHECKS[0], metrics)

    P = truss.nodes
    for (a, b), (c, d) in itertools.combinations(truss.bars, 2):
        if len({a, b, c, d}) == 4 and _segments_meet(P[a], P[b], P[c], P[d]):
            return Assessment(False, CHECKS[1], metrics)

    metrics["min_angle_deg"] = min_angle_deg(P, truss.bars)
    if metrics["min_angle_deg"] < MIN_ANGLE_DEG:
        return Assessment(False, CHECKS[2], metrics)

    share = np.abs(truss.unit_load_forces())  # bar force / total load
    metrics["min_force_share"] = float(share.min())
    if share.min() < MIN_FORCE_SHARE:
        return Assessment(False, CHECKS[3], metrics)

    diameters = np.asarray(diameters, dtype=float)
    L = truss.lengths
    adm = admissible_sizes(truss.bar_forces(), L, diameters, material)
    metrics["size_choices"] = int(sum(len(a) for a in adm))
    if any(len(a) == 0 for a in adm):
        return Assessment(False, CHECKS[4], metrics)

    areas = circular_areas(diameters)
    flex = truss.flexibility_terms()
    d_min = sum(flex[i] / areas[a].max() for i, a in enumerate(adm))
    d_max = sum(flex[i] / areas[a].min() for i, a in enumerate(adm))
    Pt = truss.load_magnitude
    K_lo, K_hi = Pt / d_max, Pt / d_min
    metrics.update({
        "length_range_mm": [float(L.min()), float(L.max())],
        "min_L_over_d": float(min(L[i] / diameters[a].max() for i, a in enumerate(adm))),
        "log10_valid_designs": float(np.sum(np.log10([len(a) for a in adm]))),
        "K_range_N_per_mm": [float(K_lo), float(K_hi)],
        # Range check only: an overlap is necessary, not sufficient, for a feasible discrete design.
        "reference_target_in_range": bool(K_lo <= K_target * (1 + tol) and K_hi >= K_target * (1 - tol)),
    })
    return Assessment(True, "accepted", metrics)
