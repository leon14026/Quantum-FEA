"""Conditioning of the pilot QUBO models over the approved calibration grid (Decision 7).

Pilot geometries only; builds models, solves nothing, samples nothing. For every pilot instance,
formulation (Q1, Q2, Q3c at f = 0.5 and 0.75, Q4), target weight and kappa in configs rc2:
  - dynamic range: largest / smallest nonzero absolute coefficient (linear and quadratic);
  - size: variables, couplers, slack bits from the precision rule (and whether max_bits caps them);
  - quantization reach (Decision 9): share of nonzero coefficients that 4-, 6- and 8-bit
    symmetric quantization (qfea.perturb.quantize) rounds to zero.

Exploratory: reported to document numerical limits at the new weights (316,000 and 1,000,000);
nothing here is used to choose a setting. Output: results/phase0/conditioning_rc2.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from qfea import timing as TM  # noqa: E402
from qfea.calibration import build_formulation  # noqa: E402
from qfea.qubo import build_bqm  # noqa: E402

OUT = ROOT / "results" / "phase0" / "conditioning_rc2.json"
KINDS = (("Q1", {}), ("Q2", {}), ("Q3c f=0.5", {"centre_fraction": 0.5}), ("Q3c f=0.75", {"centre_fraction": 0.75}), ("Q4", {}))


def main():
    cfg = json.loads((ROOT / "configs" / "experiment-v1.0-rc2.json").read_text())
    cal = cfg["calibration"]
    g, max_bits = cfg["formulations"]["slack_precision"]["g"], cfg["formulations"]["slack_precision"]["max_bits"]
    t0 = time.perf_counter()
    rows = []
    for size in TM.PILOTS:
        for level in ("easy", "medium", "hard"):
            inst = TM.load_pilot(size, level)
            for name, extra in KINDS:
                kind = name.split()[0]
                for lam in cal["lam_target_grid"]:
                    for kappa in cal["kappa_grid"]:
                        form, info = build_formulation(inst, kind, {"lam_target": lam, "kappa": kappa, **extra}, g, max_bits)
                        bqm = build_bqm(inst, form)
                        c = np.abs(np.array(list(bqm.linear.values()) + list(bqm.quadratic.values())))
                        nz = c[c > 0]
                        cmax, cmin = float(nz.max()), float(nz.min())
                        zeroed = {}
                        for b in (4, 6, 8):
                            L = 2 ** (b - 1) - 1
                            zeroed[str(b)] = float(np.mean(np.rint(nz / cmax * L) == 0))
                        rows.append({"instance": f"{size}b-{level}", "size": size, "kind": name, "lam_target": lam, "kappa": kappa,
                                     "variables": len(bqm.variables), "couplers": len(bqm.quadratic), "bits": form.bits,
                                     "capped_bits": info["capped_bits"], "lam_one": form.lam_one, "c_max": cmax, "c_min_nonzero": cmin,
                                     "dynamic_range": cmax / cmin, "log2_dynamic_range": math.log2(cmax / cmin),
                                     "share_zeroed_by_quantization": zeroed})
    summary = defaultdict(dict)
    for lam in cal["lam_target_grid"]:
        sel = [r for r in rows if r["lam_target"] == lam]
        summary[str(lam)] = {
            "max_log2_dynamic_range": max(r["log2_dynamic_range"] for r in sel),
            "median_log2_dynamic_range": float(np.median([r["log2_dynamic_range"] for r in sel])),
            "max_bits": max((r["bits"] or 0) for r in sel), "any_capped": any(r["capped_bits"] for r in sel),
            "max_variables": max(r["variables"] for r in sel),
            "max_share_zeroed": {b: max(r["share_zeroed_by_quantization"][b] for r in sel) for b in ("4", "6", "8")},
        }
    out = {"note": __doc__.split("\n\n")[2].replace("\n", " "), "g": g, "max_bits": max_bits, "models": len(rows),
           "seconds": time.perf_counter() - t0, "summary_by_lam": summary, "rows": rows}
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1))


if __name__ == "__main__":
    main()
