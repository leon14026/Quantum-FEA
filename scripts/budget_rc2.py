"""Computational budget for the approved design (configs/experiment-v1.0-rc2.json).

Run counts come from the job enumeration itself (qfea.experiment), so the budget and the runner
cannot disagree. Costs per job:

  MEASURED      annealer runs at 100 reads x 1,000 sweeps, per size, solver and formulation
                (PR #3 timing pilot; re-checked today at 44 bars: 0.67-0.79x of those medians);
                random sampling and local search A (results/timing/timing_rc2.json); MILP
                references and embedding (PR #3 probe); convex-MIQP certification (660 pilot
                models, including the new weights); runner overhead; record sizes
  EXTRAPOLATED  other sweeps (scaling fit) and slack bits (bits plan, measured 4-16 bits, so
                interpolated); calibrated weights are unknown until calibration, so each
                scenario assumes a weight (optimistic 1,000, expected 31,600, conservative
                1,000,000) for the slack bits of calibrated Q2/Q4 models
  POLICY BOUND  perturbed-model certification: up to 2 models per job (SA and SQA calibrated
                settings may differ), each up to 120 s, extended to 300 s cumulative (stage 1 plus
                stage 2, enforced in qfea.certify) only under the gap rule, plus model building and
                job overhead; the 9-bar measurements certified in 4-15 s. The policy maximum
                (qfea.runner.policy_bound, 630 s a job) is reported separately as a ceiling
  ASSUMPTION    4-worker parallel efficiency (measured 0.85-0.91 for 2 workers here), future
                session drift (measured between sessions in PR #3), scheduling overhead

Matched local search (B) costs what its annealer costs per run, by construction.
Output: results/timing/budget_rc2.json; the report is docs/computational-budget.md.
"""

from __future__ import annotations

import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from budget_report import (SCENARIOS, annealer_seconds, core_table, efficiency, fit_scaling,  # noqa: E402
                           load_cells, miqp_seconds, required_bits, session_drift, weight_factors)

from qfea import experiment as X  # noqa: E402
from qfea.runner import policy_bound  # noqa: E402
from qfea.runtime_match import size_of  # noqa: E402

CONFIG = ROOT / "configs" / "experiment-v1.0-rc2.json"
OUT = ROOT / "results" / "timing" / "budget_rc2.json"
CAL_WEIGHT = {"optimistic": 1000.0, "expected": 31600.0, "conservative": 1_000_000.0}
WINDOW_S = 7200.0
WORKERS = 4


def kind_of(form: str) -> str:
    return "Q3" if form in ("Q3c", "Q3b") else form


def main():
    cfg, sha = X.load_config(CONFIG)
    timing = json.loads((ROOT / "results" / "timing" / "timing_pilot.json").read_text())
    probe = json.loads((ROOT / "results" / "timing" / "exact_and_embedding_probe.json").read_text())
    new = json.loads((ROOT / "results" / "timing" / "timing_rc2.json").read_text())
    cells = load_cells(timing)
    fits = fit_scaling(cells)
    drift = session_drift(cells, timing)
    measured_eff = min(timing["parallel"][s]["efficiency"] for s in ("SA", "SQA"))
    g = cfg["formulations"]["slack_precision"]["g"]
    jobs = {e: X.enumerate_jobs(cfg, e) for e in X.EXPERIMENTS}
    counts = X.counts(cfg)
    out = {"config": str(CONFIG.relative_to(ROOT)), "config_sha256": sha, "counts": counts,
           "total_jobs": sum(len(v) for v in jobs.values()), "scenarios": {}, "measured_inputs": {
               "two_worker_efficiency": measured_eff, "runner_overhead_s_per_job": new["runner"]["per_job_wall_seconds"],
               "production_check_44b": new["production"], "controls": new["controls"],
               "certification_9b_short_limit": new["certification_short_limit"], "record_bytes": new["record_bytes"]}}

    for name, scen in SCENARIOS.items():
        which = scen["timing_stat"]
        factor = {"none": 1.0, "median": drift["median_factor"], "max": drift["max_factor"]}[scen["drift"]]
        wf = weight_factors(timing.get("interleaved"), scen["weights"])
        core = {k: v * factor * wf[k[1]] for k, v in core_table(cells, which).items()}
        lam_c = CAL_WEIGHT[name]
        cal_bits = {"Q4": required_bits(g, lam_c, "Q4"), "Q2": required_bits(g, lam_c / 2, "Q2")}
        pick = {"median": min, "q3": lambda xs: sum(xs) / len(xs), "max": max}[which]
        ctl_stat = "median" if which == "median" else "max"

        def anneal_s(j):
            size = size_of(j["case"])
            setting = str(j.get("setting") or "")
            if isinstance(j.get("config"), dict):  # calibration: weight known
                lam = j["config"]["lam_target"]
                bits = {"Q4": required_bits(g, lam, "Q4"), "Q2": required_bits(g, lam / 2, "Q2")}
            else:
                bits = dict(cal_bits)
            if setting.startswith("bit_offset="):
                bits = {k: max(1, v + int(setting.split("=")[1])) for k, v in bits.items()}
            if j["formulation"] == "best":
                return pick([annealer_seconds(cells, core, fits, size, j["solver"], k, j["sweeps"], bits.get(k, 8), which)
                             for k in ("Q1", "Q2", "Q3", "Q4")])
            k = kind_of(j["formulation"])
            return annealer_seconds(cells, core, fits, size, j["solver"], k, j["sweeps"], bits.get(k, 8), which)

        def matched_s(j):  # matched local search costs what its annealer costs
            size = size_of(j["case"])
            return float(np.median([annealer_seconds(cells, core, fits, size, j["matched_to"], k, 1000, cal_bits.get(k, 8), which)
                                    for k in ("Q1", "Q2", "Q3", "Q4")]))

        cert_measured = [v["seconds"] for v in new["certification_short_limit"].values()]
        pmc = cfg["certification"]["perturbed_models"]
        n_mod, init_s, cap_s = pmc["max_models_per_job"], pmc["initial_limit_seconds"], pmc["max_cumulative_seconds"]
        ovh_m, ovh_j = pmc["model_overhead_seconds"], pmc["job_overhead_seconds"]
        cert_breakdown = {
            "optimistic": "1 model x median measured 9-bar certification (one stage)",
            "expected": "1.5 models x slowest measured 9-bar certification (one stage)",
            "conservative": (f"{n_mod} models x (90% stop at stage 1 = {init_s:g} s, 10% extended to the "
                             f"{cap_s:g} s cumulative cap = stage 1 + stage 2, + {ovh_m:g} s building per model) "
                             f"+ {ovh_j:g} s per job"),
        }[name]
        cert_per_job = {"optimistic": 1.0 * float(np.median(cert_measured)),
                        "expected": 1.5 * max(cert_measured),
                        "conservative": n_mod * (0.9 * init_s + 0.1 * cap_s + ovh_m) + ovh_j}[name]
        heur = [v["seconds"] for v in probe["embedding"]["heuristic"].values()]
        emb_timeout = cfg["experiments"]["embedding"]["heuristic_embeddings"]["timeout_seconds"]
        emb_per = {"median": float(np.median(heur)), "q3": (emb_timeout + float(np.median(heur))) / 2, "max": float(emb_timeout)}[which]

        def cost(j):
            t, size = j["type"], size_of(j["case"])
            if t in ("anneal", "perturbed_anneal"):
                return anneal_s(j), "measured (bits/sweeps extrapolated)"
            if t == "random_sampling":
                return new["controls"][f"{size}b"]["random_100k_seconds"][ctl_stat], "measured"
            if t == "local_search" and j["variant"] == "A":
                return new["controls"][f"{size}b"]["local_search_A_seconds"][ctl_stat], "measured"
            if t == "local_search":
                return matched_s(j), "matched to the annealer (measured annealer cost)"
            if t == "engineering_reference":
                e = probe["exact"][f"{size}b"]
                return e["milp_gurobi"]["seconds"] + e["milp_cbc"]["seconds"] + 3 * e["weight_needed"]["seconds"], "measured"
            if t == "encoded_minimum":
                return miqp_seconds(probe, size, which), "measured (convex MIQP, 660 pilot models)"
            if t == "perturbed_certification":
                return cert_per_job, "policy bound (measured 9-bar certifications for optimistic/expected)"
            if t == "embedding":
                return emb_per, "measured, bounded by the 60 s timeout"
            raise ValueError(t)

        comp = defaultdict(lambda: {"cpu_seconds": 0.0, "jobs": 0, "basis": None, "max_job_seconds": 0.0})
        by_exp = defaultdict(float)
        for e, js in jobs.items():
            for j in js:
                s, basis = cost(j)
                label = f"{e} / {j['type']}{'-' + j['variant'] if j.get('variant') else ''}"
                c = comp[label]
                c["cpu_seconds"] += s
                c["jobs"] += 1
                c["basis"] = basis
                c["max_job_seconds"] = max(c["max_job_seconds"], s)
                by_exp[e] += s
        n_jobs = sum(c["jobs"] for c in comp.values())
        raw = sum(c["cpu_seconds"] for c in comp.values())
        runner_s = n_jobs * new["runner"]["per_job_wall_seconds"] * 2  # 2 workers measured -> CPU-seconds
        cpu = (raw + runner_s) * scen["overhead"]
        eff = efficiency(scen, measured_eff)
        e4 = eff["4"]
        wall4 = cpu / (WORKERS * e4)
        # sessions: each 2 h window loses its start-up and the drain at the end (dispatch stops
        # when the next job cannot finish; about half a job per worker), plus the margin
        typical_job = raw / n_jobs
        margin = 60.0
        usable = WINDOW_S - margin - 30.0 - 0.5 * typical_job
        cert_jobs = [j for j in jobs["quantization_noise"] if j["type"] == "perturbed_certification"]
        bound = policy_bound(cert_jobs[0], cfg)  # the runner's dispatch rule for these jobs
        cert_sessions_wall = comp["quantization_noise / perturbed_certification"]["cpu_seconds"] * scen["overhead"] / (WORKERS * e4)
        # a certification job starts only if its maximum ends before the hard stop: up to one
        # bound of idle time per worker at the end of each window
        cert_usable = WINDOW_S - margin - 30.0 - bound
        sessions_main = math.ceil((wall4 - cert_sessions_wall) / usable)
        sessions_cert = math.ceil(cert_sessions_wall / cert_usable) if cert_sessions_wall > 0 else 0
        max_wall = len(cert_jobs) * bound * scen["overhead"] / (WORKERS * e4)
        cert_ceiling = {"seconds_per_job": bound, "jobs": len(cert_jobs), "cpu_hours": len(cert_jobs) * bound / 3600,
                        "wall_hours_4_workers_with_overhead": max_wall / 3600,
                        "sessions_2h": math.ceil(max_wall / cert_usable),
                        "rule": "every job certifies 2 distinct models and both run both stages to the 300 s cap"}
        rss_worker = max(timing_peak(timing), new["production"]["peak_rss_mb_this_process"])
        mem = {"optimistic": 1.0, "expected": 1.25, "conservative": 2.0}[name] * (WORKERS * rss_worker + 150)
        # storage: sealed records (indent=1) and compressed durable archives (about 4x)
        sizes = record_size_table(new)
        bytes_total = sum(sizes(j) for js in jobs.values() for j in js)
        out["scenarios"][name] = {
            "assumptions": {**scen, "calibrated_weight_assumed": lam_c, "calibrated_bits_assumed": cal_bits,
                            "drift_factor": factor, "weight_factors": wf, "parallel_efficiency_4_workers": e4,
                            "certification_seconds_per_job": cert_per_job, "certification_estimate": cert_breakdown},
            "components": {k: {**v, "cpu_hours": v["cpu_seconds"] / 3600} for k, v in sorted(comp.items())},
            "by_experiment_cpu_hours": {k: v / 3600 for k, v in sorted(by_exp.items())},
            "runner_overhead_cpu_hours": runner_s / 3600,
            "cpu_hours_with_overhead": cpu / 3600, "wall_hours_4_workers": wall4 / 3600,
            "sessions_2h": {"general": sessions_main, "certification (dispatch bound %d s)" % bound: sessions_cert,
                            "total": sessions_main + sessions_cert},
            "certification_policy_maximum": cert_ceiling,
            "peak_memory_gb_4_workers": mem / 1024,
            "storage": {"records_gb": bytes_total / 1e9, "durable_archives_gb_approx": bytes_total / 4 / 1e9,
                        "note": "records measured per type; archives are tar.gz of the same records (about 4x smaller)"},
        }
        print(f"{name}: {n_jobs:,} jobs, {cpu / 3600:.1f} CPU-h, {wall4 / 3600:.1f} h on 4 workers, "
              f"{sessions_main + sessions_cert} sessions, {mem / 1024:.2f} GB, {bytes_total / 1e9:.2f} GB records", flush=True)
    out["recommended_order"] = ORDER
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print("wrote", OUT)


def timing_peak(timing) -> float:
    return max(grp["rss_mb"]["peak"] for grp in timing["groups"])


def record_size_table(new):
    rb = new["record_bytes"]
    anneal = max(new["production"]["SA"]["record_bytes"], new["production"]["SQA"]["record_bytes"])

    def size(j):
        t = j["type"]
        if t in ("anneal", "perturbed_anneal"):
            return anneal + (600 if t == "perturbed_anneal" else 0)
        key = f"{'09b' if size_of(j['case']) <= 14 else '44b'} {t}{'-' + j['variant'] if j.get('variant') else ''}"
        return rb.get(key) or rb.get(key.replace("44b", "09b")) or 2500

    return size


ORDER = [
    "0. Independent implementation review of this branch; owner decisions listed in docs/protocol-freeze-proposal.md",
    "1. Formal freeze of the protocol (config status FROZEN, version 1.0) - before any calibration run",
    "2. Calibration campaign on the pilots (21,120 annealing runs, 1,056 encoded minima, 12 references) on Cursor",
    "3. Calibration record, stage 1 (scripts/build_calibration_record.py calibration)",
    "4. Runtime-matching campaign on the pilots (480 annealing runs, 60 local-search runs), same hardware",
    "5. Final calibration record (stage final); its SHA-256 is frozen",
    "6. Evaluation authorization (authorizations/evaluation.json naming the config and record SHA-256) - owner",
    "7. Evaluation: main (annealers, random sampling, local search A and B) and references, then the showcase",
    "8. Sensitivity: schedule check, penalty, slack precision, band tolerance, Q3b control",
    "9. Simulated coefficient perturbations (annealing), then their 9-bar certification in dedicated sessions",
    "10. Embedding; completeness audit; durable sync after every session; analysis",
]

if __name__ == "__main__":
    main()
