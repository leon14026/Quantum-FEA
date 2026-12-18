"""Build the frozen calibration record from completed pilot campaigns.

  python scripts/build_calibration_record.py calibration --campaign-dir results/campaigns/calibration \
      --out records/calibration-stage1.json
  python scripts/build_calibration_record.py final --record records/calibration-stage1.json \
      --matching-dir results/campaigns/runtime-matching --out records/calibration-record.json

Refuses incomplete or smoke campaigns (unless --allow-smoke, which marks the record unusable
for a freeze) and campaigns run under another configuration.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qfea.experiment import load_config, sha256_file  # noqa: E402
from qfea.records import calibration_record, final_record  # noqa: E402
from qfea.runner import atomic_write_json  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="stage", required=True)
    for name in ("calibration", "final"):
        s = sub.add_parser(name)
        s.add_argument("--config", default=str(ROOT / "configs" / "experiment-v1.0-rc2.json"))
        s.add_argument("--out", required=True)
        s.add_argument("--allow-smoke", action="store_true")
    sub.choices["calibration"].add_argument("--campaign-dir", required=True)
    sub.choices["final"].add_argument("--record", required=True)
    sub.choices["final"].add_argument("--matching-dir", required=True)
    a = ap.parse_args(argv)
    cfg, sha = load_config(a.config)
    out = Path(a.out)
    if out.exists():
        raise SystemExit(f"{out} exists; records are never overwritten")
    if a.stage == "calibration":
        rec = calibration_record(cfg, sha, a.campaign_dir, allow_smoke=a.allow_smoke)
    else:
        rec = final_record(json.loads(Path(a.record).read_text()), sha256_file(a.record), sha, a.matching_dir,
                           allow_smoke=a.allow_smoke)
    out.parent.mkdir(parents=True, exist_ok=True)
    atomic_write_json(out, rec)
    print(json.dumps({"out": str(out), "sha256": sha256_file(out), "stage": rec["stage"], "selected": rec["selected"],
                      "best_formulation": rec["best_formulation"], "usable_for_freeze": rec["usable_for_freeze"]}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
