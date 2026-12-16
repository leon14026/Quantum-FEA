"""Evidence behind the approved geometry rules (strut tilt and full base support).

Runs the acceptance checks on 100 seeds per size for several strut tilts, and compares full base
support with the pilot's corner pin + roller on the same layouts. Writes
results/phase0/geometry_rationale.json. Exploratory: these seeds are not the evaluation set.

Usage: python scripts/geometry_rationale.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qfea import geometry as G  # noqa: E402
from qfea.inputs import EngineeringInputs  # noqa: E402
from qfea.truss import Truss  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SEEDS = range(50_000, 50_100)  # outside both the evaluation and pilot streams


def make_truss(shape, inputs, supports=None, bars=None):
    return Truss.from_dict({
        "name": "probe", "nodes": shape["nodes"], "bars": bars or shape["bars"],
        "supports": supports or shape["supports"],
        "loads": {k: [0.0, v[1] * inputs.design_load] for k, v in shape["loads"].items()},
        "E": inputs.material().E, "rho": inputs.material().rho,
    })


def corner_variant(shape, nx, ny, seed):
    """Pilot-style supports (pin bottom-left, roller bottom-right). With 3 reactions the
    lattice needs m = 2j - 3, i.e. nx - 2 more diagonals, added in random unbraced bays."""
    rng = np.random.default_rng(seed + 1_000_000)
    idx = lambda i, j: j * nx + i  # noqa: E731
    bars = [list(b) for b in shape["bars"]]
    braced = {(min(a, b), max(a, b)) for a, b in bars}
    bays = [(i, j) for j in range(ny - 1) for i in range(nx - 1)]
    rng.shuffle(bays)
    need = nx - 2
    for i, j in bays:
        if need == 0:
            break
        diag = {(idx(i, j), idx(i + 1, j + 1)), (idx(i + 1, j), idx(i, j + 1))}
        if any(tuple(sorted(d)) in braced for d in diag):
            continue
        bars.append([idx(i, j), idx(i + 1, j + 1)] if rng.random() < 0.5 else [idx(i + 1, j), idx(i, j + 1)])
        need -= 1
    return bars, {"0": [True, True], str(nx - 1): [False, True]}


def tally(results):
    out = {}
    for r in results:
        out[r.reason] = out.get(r.reason, 0) + 1
    acc = [r for r in results if r.accepted]
    return {
        "accepted": len(acc),
        "results": out,
        "reference_target_in_range": sum(r.metrics["reference_target_in_range"] for r in acc),
        "median_K_range_N_per_mm": (np.median([r.metrics["K_range_N_per_mm"] for r in acc], axis=0).round(0).tolist() if acc else None),
    }


def main():
    inp = EngineeringInputs.load(ROOT / "inputs" / "engineering_v1.json")
    mat, D, K, tol = inp.material(), inp.diameters, inp.K_target, inp.tolerance
    out = {"seeds": [SEEDS.start, SEEDS.stop - 1], "tilt_scan": {}, "supports": {}}
    for m, (nx, ny) in G.SIZES.items():
        out["tilt_scan"][str(m)] = {}
        for tilt in (0.0, 0.1, 0.2, 0.3, 0.5):
            res = [G.assess(make_truss(G.storey_lattice(nx, ny, s, inp.width, inp.height, tilt=tilt), inp), mat, D, K, tol)
                   for s in SEEDS]
            out["tilt_scan"][str(m)][str(tilt)] = tally(res)
        base, corner = [], []
        for s in SEEDS:
            shape = G.storey_lattice(nx, ny, s, inp.width, inp.height)
            base.append(G.assess(make_truss(shape, inp), mat, D, K, tol))
            bars, sup = corner_variant(shape, nx, ny, s)
            corner.append(G.assess(make_truss(shape, inp, supports=sup, bars=bars), mat, D, K, tol))
        out["supports"][str(m)] = {"full_base": tally(base), "corner_pin_roller": tally(corner)}
    path = ROOT / "results" / "phase0" / "geometry_rationale.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2) + "\n")
    for m in out["tilt_scan"]:
        row = "  ".join(f"tilt {t}: {v['accepted']:3d} acc, {v['reference_target_in_range']:3d} in range"
                        for t, v in out["tilt_scan"][m].items())
        print(f"{m:>2} bars | {row}")
    for m, v in out["supports"].items():
        print(f"{m:>2} bars | full base {v['full_base']['accepted']}/100 accepted, corner {v['corner_pin_roller']['accepted']}/100 {v['corner_pin_roller']['results']}")


if __name__ == "__main__":
    main()
