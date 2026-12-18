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

import time

T0 = time.time()  # the run window counts from the command's start

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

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
    r.add_argument("--margin", type=float, default=60.0,
                   help="seconds reserved at the end of the window for shutdown (inside the window)")
    r.add_argument("--max-retries", type=int, default=2)
    r.add_argument("--auth", default=None)
    r.add_argument("--sync-remote", default=None, help="push results to durable storage before the window ends")
    r.add_argument("--sync-reserve", type=float, default=300.0,
                   help="with --sync-remote: extra seconds reserved inside the window for the sync")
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
        # the window counts from here; with --sync-remote the sync comes out of the reserved time
        window = min(args.window, runner.MAX_WINDOW)
        reserve = args.margin + (args.sync_reserve if args.sync_remote else 0.0)
        sess = runner.run(args.campaign_dir, args.config, record_path=args.record, workers=args.workers,
                          window=window, margin=reserve, max_retries=args.max_retries, auth_path=args.auth,
                          started_at=T0)
        print(json.dumps({k: sess[k] for k in ("exit_reason", "workers", "completed_in_session", "completed_total",
                                                "total", "failed_attempts_in_session", "session_seconds",
                                                "window_overrun_seconds")}, indent=1))
        if args.sync_remote:
            try:
                print(json.dumps(durable.sync(args.campaign_dir, args.sync_remote, deadline=T0 + window), indent=1))
            except durable.SyncTimeout as e:
                print(json.dumps({"sync": "deferred to the next session", "reason": str(e)}, indent=1))
        elapsed = time.time() - T0
        print(json.dumps({"command_seconds": elapsed, "window_seconds": window,
                          "window_overrun_seconds": max(0.0, elapsed - window)}, indent=1))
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
