"""Select the easy, medium and hard stiffness targets for every lattice case (rules in qfea/targets.py).

Writes cases/targets.json. It holds targets and population shares only, no optima: evaluation
optima and their weight needed are computed after calibration is frozen.

Usage: python scripts/build_targets.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qfea import targets as T  # noqa: E402
from qfea.problem import load_instance  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def main():
    out = {
        "rules": "qfea/targets.py (approved 2026-12-15)",
        "parameters": {
            "levels": T.LEVELS, "side": "stiff (stiffest target at which the share first reaches the level)",
            "exact_limit": T.EXACT_LIMIT, "n_samples": T.N_SAMPLES, "target_seed_base": T.TARGET_SEED_BASE,
        },
        "showcase": "bone reference target on evaluation geometries with at least one feasible design",
        "cases": {},
    }
    for path in sorted((ROOT / "cases" / "eval").glob("*.json")) + sorted((ROOT / "cases" / "pilot").glob("*.json")):
        inst = load_instance(path)
        seed = json.loads(path.read_text())["notes"]["seed"]
        entry = T.select_targets(inst, seed)
        entry["reference"]["has_feasible_design"] = entry["reference"]["share"] > 0 or T.has_feasible_design(inst)
        if path.parent.name == "eval":
            entry["showcase_eligible"] = entry["reference"]["has_feasible_design"]
        out["cases"][path.stem] = entry
        lv = entry["levels"]
        print(f"{path.stem}: " + "  ".join(
            f"{n} {v['K']:6.0f} ({v['share']:.2e})" if "K" in v else f"{n} {v['status']}" for n, v in lv.items())
            + f"  | bone share {entry['reference']['share']:.2e}")
    (ROOT / "cases" / "targets.json").write_text(json.dumps(out, indent=2) + "\n")
    elig = sum(e.get("showcase_eligible", False) for e in out["cases"].values())
    print(f"showcase-eligible evaluation geometries: {elig}")


if __name__ == "__main__":
    main()
