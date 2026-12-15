"""Generate the storey-lattice evaluation and pilot cases (rules in qfea/geometry.py).

For each size, seeds are tried in order from the start of the stream; a layout is kept if it
passes every acceptance check. Evaluation seeds start at 0 and pilot seeds at 10,000, so the two
sets never share a seed. Every tried seed is logged with its result in cases/geometry_log.json.

Usage: python scripts/build_geometries.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qfea import geometry as G  # noqa: E402
from qfea.inputs import EngineeringInputs  # noqa: E402
from qfea.truss import Truss  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
MAX_TRIES = 1000


def to_case(name: str, shape: dict, inputs: EngineeringInputs, assessment: G.Assessment, role: str) -> dict:
    mat = inputs.material()
    P = inputs.design_load
    return {
        "name": name,
        "notes": {
            "inputs": f"inputs/engineering_{inputs.raw['version']}.json",
            "units": "mm, N, MPa, g",
            "role": role,
            "family": "storey lattice, full base support, uniform top pressure (qfea/geometry.py)",
            "grid_nodes": shape["grid"],
            "seed": shape["seed"],
            "tilt": shape["tilt"],
            "jitter": shape["jitter"],
            "screening": "axial stress (yield / 1.5) and pinned Johnson/Euler buckling (critical load / 1.5) at the design load",
            "target_note": "Bone reference target only. Difficulty targets come from the target-selection rules (pending).",
            "checks": assessment.metrics,
        },
        "truss": {
            "name": name,
            "nodes": [[round(x, 10), round(y, 10)] for x, y in shape["nodes"]],
            "bars": shape["bars"],
            "supports": shape["supports"],
            "loads": {k: [0.0, round(v[1] * P, 10)] for k, v in shape["loads"].items()},
            "E": mat.E,
            "rho": mat.rho,
        },
        "catalogue": {"diameters": inputs.diameters.tolist()},
        "material": {
            "name": mat.name, "E": mat.E, "rho": mat.rho, "sigma_allow": mat.sigma_allow,
            "buckling_k": mat.buckling_k, "buckling_fos": mat.buckling_fos, "sigma_yield": mat.sigma_yield,
        },
        "target": {"K": inputs.K_target, "tol": inputs.tolerance},
    }


def build(inputs, role: str, seed_start: int, per_size: int, outdir: Path, log: dict) -> list[str]:
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for m, (nx, ny) in G.SIZES.items():
        tried = []
        kept = 0
        for seed in range(seed_start, seed_start + MAX_TRIES):
            shape = G.storey_lattice(nx, ny, seed, inputs.width, inputs.height)
            # Screening and the reference range use the real design load.
            truss = Truss.from_dict({"name": "candidate", "nodes": shape["nodes"], "bars": shape["bars"],
                                     "supports": shape["supports"],
                                     "loads": {k: [0.0, v[1] * inputs.design_load] for k, v in shape["loads"].items()},
                                     "E": inputs.material().E, "rho": inputs.material().rho})
            res = G.assess(truss, inputs.material(), inputs.diameters, inputs.K_target, inputs.tolerance)
            tried.append({"seed": seed, "result": res.reason})
            if res.accepted:
                name = f"{role}_{m:02d}b_s{seed:05d}"
                case = to_case(name, shape, inputs, res, role)
                path = outdir / f"{name}.json"
                path.write_text(json.dumps(case, indent=2) + "\n")
                written.append(str(path.relative_to(ROOT)))
                tried[-1]["case"] = written[-1]
                tried[-1]["metrics"] = res.metrics
                kept += 1
                if kept == per_size:
                    break
        else:
            raise RuntimeError(f"{role} {m} bars: only {kept} accepted in {MAX_TRIES} seeds")
        counts = {}
        for t in tried:
            counts[t["result"]] = counts.get(t["result"], 0) + 1
        log[role][str(m)] = {"grid_nodes": [nx, ny], "seeds_tried": len(tried), "results": counts, "seeds": tried}
    return written


def main():
    inputs = EngineeringInputs.load(ROOT / "inputs" / "engineering_v1.json")
    log = {
        "rules": "qfea/geometry.py (approved 2026-12-14)",
        "parameters": {
            "tilt": G.TILT, "jitter": G.JITTER, "min_angle_deg": G.MIN_ANGLE_DEG,
            "min_force_share": G.MIN_FORCE_SHARE, "sizes_bars_to_grid": {str(k): v for k, v in G.SIZES.items()},
            "eval_seed_start": G.EVAL_SEED_START, "pilot_seed_start": G.PILOT_SEED_START,
            "eval_per_size": G.EVAL_PER_SIZE, "pilot_per_size": G.PILOT_PER_SIZE,
            "checks_in_order": list(G.CHECKS),
        },
        "eval": {},
        "pilot": {},
    }
    ev = build(inputs, "eval", G.EVAL_SEED_START, G.EVAL_PER_SIZE, ROOT / "cases" / "eval", log)
    pi = build(inputs, "pilot", G.PILOT_SEED_START, G.PILOT_PER_SIZE, ROOT / "cases" / "pilot", log)
    (ROOT / "cases" / "geometry_log.json").write_text(json.dumps(log, indent=2) + "\n")
    print(f"wrote {len(ev)} evaluation and {len(pi)} pilot cases")
    for role in ("eval", "pilot"):
        for m, entry in log[role].items():
            print(f"  {role:5s} {int(m):2d} bars: {entry['seeds_tried']} seeds tried, {entry['results']}")


if __name__ == "__main__":
    main()
