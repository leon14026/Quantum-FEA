"""Timing pilot on the pilot geometries (never evaluation geometries).

Plans (see PLANS below):
  core      every pilot size and level, Q1-Q4, SA and SQA, at reads=100, sweeps=1000
  scaling   reads x sweeps on the 9- and 44-bar pilots (medium target, Q4, 8 slack bits)
  bits      slack bits 4, 8, 12 and 16 for Q2 and Q4 on the 9- and 44-bar pilots
  weights   target weight 10, 1e3 and 1e5 on the 44-bar pilot (sequential; confounded with drift)
  interleaved  the same weights alternated in random order within one process (separates drift)
  trotter   SQA Trotter number 4, 8 and 16 on the 27-bar pilot
  threads   SQA on 1 and 2 threads on the 44-bar pilot (wall time only)
  parallel  throughput of one versus two concurrent worker processes on identical work
  onetime   import times and first-call overhead in fresh interpreters

Each (plan, size, solver) group runs in its own worker process, one group at a time, so timings
are not disturbed by concurrent work and each group's peak memory can be read from the process.
Raw measurements go to results/timing/timing_pilot.json.

Usage:
  python scripts/timing_pilot.py            # all plans
  python scripts/timing_pilot.py --quick    # tiny smoke run (used by the tests)
  python scripts/timing_pilot.py --plans core scaling
"""

from __future__ import annotations

import argparse
import itertools
import json
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qfea import timing as T

LEVELS = ("easy", "medium", "hard")
KINDS = ("Q1", "Q2", "Q3", "Q4")
SOLVERS = ("SA", "SQA")
BASE = {"lam_target": 1000.0, "bits": 8, "reads": 100, "sweeps": 1000, "warmup": 1, "reps": 5}


def plan_cells(plan: str, quick: bool = False) -> list[dict]:
    cells = []
    if quick:
        for kind, solver in itertools.product(("Q1", "Q4"), SOLVERS):
            cells.append({"plan": "quick", "size": 9, "level": "medium", "kind": kind, "solver": solver,
                          "lam_target": 1000.0, "bits": 4, "reads": 5, "sweeps": 50, "warmup": 1, "reps": 1,
                          "build_reps": 1})
        return cells
    if plan == "core":
        for size, level, kind, solver in itertools.product(T.PILOTS, LEVELS, KINDS, SOLVERS):
            cells.append({"plan": plan, "size": size, "level": level, "kind": kind, "solver": solver, **BASE})
    elif plan == "scaling":
        for size, solver in itertools.product((9, 44), SOLVERS):
            for reads, sweeps in itertools.product((10, 100, 1000), (100, 1000, 10000)):
                if solver == "SQA" and size == 44 and reads * sweeps > 100 * 10000:
                    continue  # keep the pilot reasonable: SQA 1000 reads x 10000 sweeps ~ 15 min per run
                cells.append({"plan": plan, "size": size, "level": "medium", "kind": "Q4", "solver": solver,
                              **BASE, "reads": reads, "sweeps": sweeps, "reps": 3})
    elif plan == "bits":
        for size, kind, bits, solver in itertools.product((9, 44), ("Q2", "Q4"), (4, 8, 12, 16), SOLVERS):
            cells.append({"plan": plan, "size": size, "level": "medium", "kind": kind, "solver": solver,
                          **BASE, "bits": bits, "reps": 3})
    elif plan == "weights":
        for lam, solver in itertools.product((10.0, 1e3, 1e5), SOLVERS):
            cells.append({"plan": plan, "size": 44, "level": "medium", "kind": "Q4", "solver": solver,
                          **BASE, "lam_target": lam, "reps": 3})
    elif plan == "trotter":
        for trotter in (4, 8, 16):
            cells.append({"plan": plan, "size": 27, "level": "medium", "kind": "Q4", "solver": "SQA",
                          **BASE, "trotter": trotter, "reps": 3})
    elif plan == "threads":
        for threads in (1, 2):
            cells.append({"plan": plan, "size": 44, "level": "medium", "kind": "Q4", "solver": "SQA",
                          **BASE, "threads": threads, "reps": 3})
    else:
        raise ValueError(plan)
    return cells


def run_group(cells: list[dict]) -> dict:
    """Run cells in a fresh worker process; returns its results and peak memory."""
    res = subprocess.run([sys.executable, str(Path(__file__)), "--worker"], input=json.dumps(cells),
                         cwd=ROOT, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(res.stderr[-2000:])
    return json.loads(res.stdout.strip().splitlines()[-1])


def worker() -> None:
    cells = json.loads(sys.stdin.read())
    base_rss = T.peak_rss_mb()
    import openjij  # noqa: F401
    from dwave.samplers import (
        SimulatedAnnealingSampler,  # noqa: F401  (imports counted in base)
    )

    import_rss = T.peak_rss_mb()
    out = [T.time_cell(c) for c in cells]
    print(json.dumps({"results": out, "rss_mb": {"start": base_rss, "after_imports": import_rss, "peak": T.peak_rss_mb()}}))


def parallel_probe(n_runs: int = 6) -> dict:
    """Throughput of identical batches run by one worker versus two concurrent workers."""
    cell = {"plan": "parallel", "size": 27, "level": "medium", "kind": "Q4", "lam_target": 1000.0, "bits": 8,
            "reads": 100, "sweeps": 1000, "warmup": 1, "reps": n_runs, "build_reps": 1}
    out = {}
    for solver in SOLVERS:
        c = {**cell, "solver": solver}
        t = time.perf_counter()
        run_group([c])
        one = time.perf_counter() - t
        procs = []
        t = time.perf_counter()
        for _ in range(2):
            procs.append(subprocess.Popen([sys.executable, str(Path(__file__)), "--worker"], stdin=subprocess.PIPE,
                                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=ROOT, text=True))
        for p in procs:
            p.stdin.write(json.dumps([c]))
            p.stdin.close()
        for p in procs:
            p.wait()
            if p.returncode != 0:
                raise RuntimeError(p.stderr.read()[-2000:])
        two = time.perf_counter() - t
        # Two workers did twice the work; efficiency = speed-up / 2.
        out[solver] = {"one_worker_seconds": one, "two_workers_seconds": two,
                       "speedup": 2 * one / two, "efficiency": one / two}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--plans", nargs="*", default=["onetime", "core", "scaling", "bits", "weights", "trotter", "threads", "parallel", "interleaved"])
    ap.add_argument("--merge", action="store_true", help="add the requested plans to the existing output file")
    ap.add_argument("--out", default=str(ROOT / "results" / "timing" / "timing_pilot.json"))
    args = ap.parse_args()
    if args.worker:
        worker()
        return
    started = datetime.now(UTC).isoformat(timespec="seconds")
    previous = json.loads(Path(args.out).read_text()) if args.merge and Path(args.out).exists() else None
    report = {"started_utc": started, "hardware": T.hardware_info(), "base_settings": BASE,
              "timing_seed_base": T.TIMING_SEED_BASE, "lam_one": T.LAM_ONE, "groups": [], "onetime": None, "parallel": None,
              "note": "Pilot geometries only. Costs and sizes only; sample quality is not recorded."}
    plans = ["quick"] if args.quick else args.plans
    for plan in plans:
        if plan == "onetime":
            report["onetime"] = {"imports": T.import_times(), "first_call": {s: T.first_call_overhead(s) for s in SOLVERS}}
            print("onetime done", flush=True)
            continue
        if plan == "interleaved":
            report["interleaved"] = [T.interleaved_weights(44, s) for s in SOLVERS]
            print("interleaved done", [x["ratio_to_1000"] for x in report["interleaved"]], flush=True)
            continue
        if plan == "parallel":
            report["parallel"] = parallel_probe()
            print("parallel done", report["parallel"], flush=True)
            continue
        cells = plan_cells(plan, quick=(plan == "quick"))
        groups = {}
        for c in cells:
            groups.setdefault((c["size"], c["solver"]), []).append(c)
        for (size, solver), cs in sorted(groups.items()):
            t = time.perf_counter()
            res = run_group(cs)
            report["groups"].append({"plan": plan, "size": size, "solver": solver, "wall_seconds": time.perf_counter() - t, **res})
            print(f"{plan} size={size} {solver}: {len(cs)} cells in {time.perf_counter() - t:.1f}s, peak RSS {res['rss_mb']['peak']:.0f} MB", flush=True)
    report["finished_utc"] = datetime.now(UTC).isoformat(timespec="seconds")
    if previous:  # keep earlier plans, add or replace the ones just run
        for key in ("onetime", "parallel", "interleaved"):
            if report.get(key) is None and previous.get(key) is not None:
                report[key] = previous[key]
        run_plans = {g["plan"] for g in report["groups"]}
        report["groups"] = [g for g in previous["groups"] if g["plan"] not in run_plans] + report["groups"]
        report["merged_runs"] = previous.get("merged_runs", [previous["started_utc"]]) + [started]
        report["hardware_previous_runs"] = previous.get("hardware_previous_runs", [previous["hardware"]])
        report["started_utc"] = previous["started_utc"]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
