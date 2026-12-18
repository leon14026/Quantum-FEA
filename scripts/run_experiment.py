"""Experiment runner CLI. See docs/execution-guide.md.

  init      create a campaign (frozen job list) from the configuration
  run       execute pending jobs in one window (<= 2 h), resumable
  status    completeness audit (same as scripts/check_progress.py)
  sync      push completed results to durable git storage
  restore   rebuild a campaign directory from durable storage
  resources show detected CPUs, memory and the worker count that would be used
  counts    job counts per experiment from the configuration

Examples
  python scripts/run_experiment.py init --campaign cal-v1 --experiment calibration
  python scripts/run_experiment.py run --campaign-dir results/campaigns/cal-v1 --workers 4 --window 7200
  python scripts/run_experiment.py sync --campaign-dir results/campaigns/cal-v1 --remote origin-url
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qfea import durable, runner  # noqa: E402
from qfea.experiment import counts, load_config  # noqa: E402

DEFAULT_CONFIG = ROOT / "configs" / "experiment-v1.0-rc2.json"
DEFAULT_ROOT = ROOT / "results" / "campaigns"


def _kv(items):
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        try:
            v = json.loads(v)
        except ValueError:
            pass
        out[k] = v
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("init")
    a.add_argument("--campaign", required=True)
    a.add_argument("--experiment", action="append", required=True)
    a.add_argument("--config", default=str(DEFAULT_CONFIG))
    a.add_argument("--record", default=None, help="frozen calibration record (needed for calibrated jobs)")
    a.add_argument("--root", default=str(DEFAULT_ROOT))
    a.add_argument("--filter", nargs="*", help="smoke only: key=value job filters")
    a.add_argument("--override", nargs="*", help="smoke only: key=value job overrides, e.g. reads=10 sweeps=50")
    a.add_argument("--limit", type=int, default=None, help="smoke only: first N jobs")
    a.add_argument("--types", nargs="*", default=None,
                   help="split an experiment into complete parts by job type (not smoke), e.g. perturbed_certification")
    r = sub.add_parser("run")
    r.add_argument("--campaign-dir", required=True)
    r.add_argument("--config", default=str(DEFAULT_CONFIG))
    r.add_argument("--record", default=None)
    r.add_argument("--workers", type=int, default=None)
    r.add_argument("--window", type=float, default=runner.MAX_WINDOW)
    r.add_argument("--margin", type=float, default=60.0)
    r.add_argument("--max-retries", type=int, default=2)
    r.add_argument("--auth", default=None)
    r.add_argument("--sync-remote", default=None, help="push results to durable storage when the window ends")
    s = sub.add_parser("status")
    s.add_argument("--campaign-dir", required=True)
    s.add_argument("--config", default=None)
    y = sub.add_parser("sync")
    y.add_argument("--campaign-dir", required=True)
    y.add_argument("--remote", required=True)
    y.add_argument("--branch", default=None)
    t = sub.add_parser("restore")
    t.add_argument("--campaign-dir", required=True)
    t.add_argument("--remote", required=True)
    t.add_argument("--branch", required=True)
    sub.add_parser("resources")
    c = sub.add_parser("counts")
    c.add_argument("--config", default=str(DEFAULT_CONFIG))
    args = ap.parse_args(argv)

    if args.cmd == "init":
        d = runner.init_campaign(args.root, args.campaign, args.config, args.experiment, record_path=args.record,
                                 overrides=_kv(args.override) or None, filters=_kv(args.filter) or None, limit=args.limit,
                                 types=args.types)
        m = json.loads((d / "manifest.json").read_text())
        print(f"created {d}: {m['n_jobs']} jobs{' (SMOKE: not confirmatory)' if m['smoke'] else ''}")
    elif args.cmd == "run":
        sess = runner.run(args.campaign_dir, args.config, record_path=args.record, workers=args.workers,
                          window=args.window, margin=args.margin, max_retries=args.max_retries, auth_path=args.auth)
        print(json.dumps({k: sess[k] for k in ("exit_reason", "workers", "completed_in_session", "completed_total",
                                                "total", "failed_attempts_in_session")}, indent=1))
        if args.sync_remote:
            print(json.dumps(durable.sync(args.campaign_dir, args.sync_remote), indent=1))
        return 0 if sess["completed_total"] == sess["total"] else 3  # 3: campaign not yet complete
    elif args.cmd == "status":
        rep = runner.audit(args.campaign_dir, args.config)
        print(json.dumps(rep, indent=1, default=list))
        return 0 if rep["complete"] else 1
    elif args.cmd == "sync":
        print(json.dumps(durable.sync(args.campaign_dir, args.remote, args.branch), indent=1))
    elif args.cmd == "restore":
        print(json.dumps(durable.restore(args.campaign_dir, args.remote, args.branch), indent=1))
    elif args.cmd == "resources":
        res = runner.detect_resources()
        print(json.dumps({**res, "workers": runner.choose_workers(None, res)}, indent=1))
    elif args.cmd == "counts":
        cfg, _ = load_config(args.config)
        print(json.dumps(counts(cfg), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
