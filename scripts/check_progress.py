"""Experiment progress and completeness checker.

  python scripts/check_progress.py results/campaigns/<campaign> [--config configs/experiment-v1.0-rc2.json] [--json]

Reports completed, missing, corrupted (hash mismatch, wrong config, unreadable), extra and
failed jobs, live and stale claims and leftover temp files, by experiment and job type. Read
only: it never changes the campaign. Exit code 0 only when the campaign is complete and clean.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qfea.runner import audit  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("campaign_dir")
    ap.add_argument("--config", default=None)
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    rep = audit(a.campaign_dir, a.config)
    if a.json:
        print(json.dumps(rep, indent=1, default=list))
    else:
        print(f"campaign {rep['campaign']}{' (smoke)' if rep['smoke'] else ''}: {rep['completed']}/{rep['n_jobs']} complete, "
              f"{rep['missing']} missing, {len(rep['corrupted'])} corrupted, {len(rep['extra_results'])} extra")
        for k, v in sorted(rep["by_type"].items()):
            print(f"  {k}: {v['done']}/{v['total']}")
        if rep["failed_attempts"]:
            print(f"  failed attempts: {sum(rep['failed_attempts'].values())} over {len(rep['failed_attempts'])} jobs")
        if rep["claims_live"] or rep["claims_stale"]:
            print(f"  claims: {len(rep['claims_live'])} live, {len(rep['claims_stale'])} stale")
        if "config_matches" in rep:
            print(f"  config matches: {rep['config_matches']}")
        print("COMPLETE" if rep["complete"] else "INCOMPLETE")
    return 0 if rep["complete"] else 1


if __name__ == "__main__":
    sys.exit(main())
