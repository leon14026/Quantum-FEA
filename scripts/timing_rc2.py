"""Small timing measurements for the rc2 budget (pilot and synthetic only; about 3 minutes).

  controls       random sampling (100,000 designs) and local search A (100 restarts) on every
                 pilot size and level, 2 seeds: seconds per run, evaluations, seconds per evaluation
  production     one SA and one SQA run at the production settings (100 reads, 1,000 sweeps,
                 Trotter 8) on the 44-bar pilot through the job handler: wall time, sealed record
                 size, peak memory; compared with the PR #3 timing pilot's cell
  runner         per-job scheduling, claiming, checkpointing and atomic-write overhead with
                 zero-second synthetic jobs on 2 workers
  certification  perturbed 9-bar Q2 and Q4 models under a short 15 s limit, to see whether the
                 gap after the limit is near the extension threshold (0.01)

Nothing here touches evaluation cases or outcomes. Output: results/timing/timing_rc2.json.
"""

from __future__ import annotations

import json
import resource
import statistics
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

OUT = ROOT / "results" / "timing" / "timing_rc2.json"
CFG = ROOT / "configs" / "experiment-v1.0-rc2.json"


def controls():
    from qfea import timing as TM
    from qfea.controls import local_search, random_sampling

    out = {}
    for size in TM.PILOTS:
        rs, ls = [], []
        for level in ("easy", "medium", "hard"):
            inst = TM.load_pilot(size, level)
            for seed in (1, 2):
                r = random_sampling(inst, seed)
                rs.append(r["checkpoints"][-1]["seconds"])
                l_ = local_search(inst, seed, restarts=100)
                ls.append({"seconds": l_["seconds"], "evaluations": l_["evaluations"]})
        out[f"{size}b"] = {"random_100k_seconds": {"median": statistics.median(rs), "max": max(rs)},
                           "local_search_A_seconds": {"median": statistics.median(x["seconds"] for x in ls), "max": max(x["seconds"] for x in ls)},
                           "local_search_A_evaluations_median": statistics.median(x["evaluations"] for x in ls),
                           "seconds_per_evaluation_median": statistics.median(x["seconds"] / x["evaluations"] for x in ls), "runs": len(rs)}
        print(size, out[f"{size}b"], flush=True)
    return out


def production():
    from qfea.experiment import load_config
    from qfea.jobs import HANDLERS, JobContext
    from qfea.runner import canonical, seal

    cfg, sha = load_config(CFG)
    ctx = JobContext(cfg, sha, None, None)
    out = {}
    for solver in ("SA", "SQA"):
        job = {"id": "t", "experiment": "calibration", "type": "anneal", "split": "pilot", "case": "pilot_44b_s10000",
               "level": "medium", "formulation": "Q4", "solver": solver, "config": {"lam_target": 1000, "kappa": 1.5},
               "replicate": 0, "reads": 100, "sweeps": 1000, "trotter": 8 if solver == "SQA" else None, "seed": 12345}
        t = time.perf_counter()
        p = HANDLERS["anneal"](job, ctx)
        wall = time.perf_counter() - t
        rec = seal({"job": job, "payload": p})
        out[solver] = {"wall_seconds": wall, "end_to_end": p["timing"]["end_to_end"], "sample_seconds": p["timing"]["sample"],
                       "record_bytes": len(json.dumps(rec, indent=1, default=str).encode()), "canonical_bytes": len(canonical(rec)),
                       "variables": p["n_variables"]}
        print(solver, out[solver], flush=True)
    out["peak_rss_mb_this_process"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    sys.path.insert(0, str(ROOT / "scripts"))
    from budget_report import load_cells

    cells = load_cells(json.loads((ROOT / "results" / "timing" / "timing_pilot.json").read_text()))
    ref = {}
    for c in cells:
        if c["plan"] == "core" and c["size"] == 44 and c["kind"] == "Q4" and c["level"] == "medium":
            ref[c["solver"]] = statistics.median(r["run_total"] for r in c["runs"])
    out["timing_pilot_reference_median"] = ref
    out["ratio_to_timing_pilot"] = {s: out[s]["end_to_end"] / ref[s] for s in ref if s in out}
    return out


def runner_overhead():
    from qfea import runner
    from qfea.experiment import job_id

    with tempfile.TemporaryDirectory() as tmp:
        jobs = []
        for i in range(150):
            ident = {"experiment": "synthetic", "type": "synthetic", "split": "synthetic", "case": "none", "seconds": 0.0, "seed": i}
            jobs.append({**ident, "id": job_id(ident), "requires_gurobi": False})
        d = runner.init_campaign(tmp, "o", CFG, ["synthetic"], jobs=jobs)
        t = time.perf_counter()
        s = runner.run(d, CFG, workers=2, window=600, margin=1, log=None)
        wall = time.perf_counter() - t
        t2 = time.perf_counter()
        runner.audit(d)
        audit_s = time.perf_counter() - t2
        size = sum(p.stat().st_size for p in (d / "runs").glob("*.json"))
    return {"jobs": 150, "workers": 2, "wall_seconds": wall, "per_job_wall_seconds": wall / 150, "exit": s["exit_reason"],
            "audit_seconds_150_records": audit_s, "synthetic_record_bytes_mean": size / 150,
            "note": "includes pool start-up (two spawned workers importing the solver stack)"}


def certification():
    import dataclasses

    from qfea import perturb as P
    from qfea import timing as TM
    from qfea.certify import certify_perturbed
    from qfea.qubo import build_bqm, lam_one_by_rule

    out = {}
    inst = TM.load_pilot(9, "medium")
    for kind in ("Q2", "Q4"):
        f = TM.formulation(kind, inst, 1000.0, 10 if kind == "Q4" else 9)
        f = dataclasses.replace(f, lam_one=lam_one_by_rule(inst, f, 1.5))
        bqm = build_bqm(inst, f)
        for label, pm in (("quant8", P.quantize(bqm, 8)), ("add1%", P.additive_noise(bqm, 0.01, P.noise_rng(0, 1, 3, 5, 0)))):
            r = certify_perturbed(pm, initial_limit=15, max_cumulative=15)
            out[f"{kind} {label}"] = {"certified": r["certified"], "seconds": r["seconds_total"], "abs_gap": r["abs_gap"],
                                      "would_extend_at_0.01": (not r["certified"]) and r["abs_gap"] is not None and r["abs_gap"] <= 0.01,
                                      "variables": len(pm.variables)}
            print(kind, label, out[f"{kind} {label}"], flush=True)
    return out


def record_sizes():
    """Sealed record size of one job of each non-annealing type on the 9- and 44-bar pilots
    (sizes do not depend on the sampling budget)."""
    import copy

    from qfea import experiment as X
    from qfea.jobs import HANDLERS, JobContext
    from qfea.runner import seal

    cfg, sha = X.load_config(CFG)
    cfg = copy.deepcopy(cfg)
    cfg["certification"]["perturbed_models"].update(initial_limit_seconds=5, max_cumulative_seconds=5)
    sel = {f"{k},{a}": ({"lam_target": 1000, "kappa": 1.5, "centre_fraction": 0.75} if k == "Q3c" else {"lam_target": 1000, "kappa": 1.5})
           for k in X.FORMULATIONS for a in X.ANNEALERS}
    ctx = JobContext(cfg, sha, {"selected": sel, "best_formulation": "Q4",
                                "runtime_matching": {"budgets_evaluations": {s: {"SA": 100000, "SQA": 100000} for s in ("9", "44")}}},
                     tempfile.mkdtemp())
    proto = {}
    for e in ("main", "quantization_noise", "embedding"):
        for j in X.enumerate_jobs(cfg, e):
            proto.setdefault((j["type"], j.get("variant")), j)
    out = {}
    for case in ("pilot_09b_s10000", "pilot_44b_s10000"):
        for (t, v), j in proto.items():
            if t in ("anneal", "perturbed_anneal") or (t == "perturbed_certification" and not case.startswith("pilot_09b")):
                continue
            jj = {**j, "case": case, "level": "medium", "timeout": 5}
            p = HANDLERS[t](jj, ctx)
            out[f"{case[6:9]} {t}{'-' + v if v else ''}"] = len(json.dumps(seal({"job": jj, "payload": p}), indent=1, default=str).encode())
    print(out, flush=True)
    return out


def main():
    from qfea.timing import hardware_info

    t0 = time.perf_counter()
    out = {"note": __doc__.split("\n\n")[1], "hardware": hardware_info()}
    out["controls"] = controls()
    out["production"] = production()
    out["runner"] = runner_overhead()
    print("runner", out["runner"], flush=True)
    out["certification_short_limit"] = certification()
    out["record_bytes"] = record_sizes()
    out["seconds_total"] = time.perf_counter() - t0
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print("wrote", OUT, f"in {out['seconds_total']:.0f} s")


if __name__ == "__main__":
    main()
