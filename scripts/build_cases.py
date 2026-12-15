"""Generate real-unit case files from the approved engineering inputs.

Usage: python scripts/build_cases.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qfea.inputs import EngineeringInputs, scaled_case  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

# Splayed two-panel tower. The apex is offset so every bar carries force under a vertical
# load (a symmetric tower had two zero-force bars). Pin at node 0, vertical roller at node 1.
PILOT7_SHAPE = {
    "nodes": [[-1.2, 0], [1.2, 0], [-0.8, 1], [0.8, 1], [0.2, 1.8]],
    "bars": [[0, 1], [0, 2], [1, 3], [2, 3], [0, 3], [2, 4], [3, 4]],
    "supports": {"0": [True, True], "1": [False, True]},
    "load_node": 4,
}


def main():
    inputs = EngineeringInputs.load(ROOT / "inputs" / "engineering_v1.json")
    case = scaled_case(
        "pilot7",
        PILOT7_SHAPE,
        inputs,
        notes={
            "purpose": "Seven-bar Phase 0 pilot in real units, stiffness target from vertebral cancellous bone",
            "geometry": "PILOT7_SHAPE in scripts/build_cases.py stretched to the 10 x 10 mm specimen",
            "screening": "axial stress (yield / 1.5) and pinned Johnson/Euler buckling (critical load / 1.5) at the design load",
            "role": "regression test only; calibration uses the storey-lattice pilots in cases/pilot/",
            "derived": inputs.summary(),
        },
    )
    out = ROOT / "cases" / "pilot7.json"
    out.write_text(json.dumps(case, indent=2) + "\n")
    print(f"wrote {out.relative_to(ROOT)}: K* = {inputs.K_target:.1f} N/mm, P = {inputs.design_load:.2f} N")


if __name__ == "__main__":
    main()
