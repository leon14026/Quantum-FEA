"""Job handlers: turn one job dict into one result payload.

Handlers never score success against an engineering optimum they did not compute themselves:
annealing and control runs store their selections, raw reads and timings, and success is
scored at analysis time against the certified references (qfea.selection.score_selection),
so a run's result never depends on another job having finished.

Every handler is pure given its job, the configuration and the frozen calibration record.
"""

from __future__ import annotations

import dataclasses
import time

from .calibration import build_formulation
from .experiment import FORMULATIONS, LEVELS, case_path
from .problem import Instance
from .qubo import Formulation, build_bqm, lam_one_by_rule, midpoint_centre


class JobContext:
    def __init__(self, cfg: dict, cfg_sha: str, record: dict | None = None, cache_dir=None):
        self.cfg = cfg
        self.cfg_sha = cfg_sha
        self.record = record  # frozen calibration record (selected configs, matching budgets)
        self.cache_dir = cache_dir
        self.g = cfg["formulations"]["slack_precision"]["g"]
        self.max_bits = cfg["formulations"]["slack_precision"]["max_bits"]


# ---------------------------------------------------------------------- models
def load_job_instance(job: dict) -> Instance:
    from .targets import instance_at

    inst = instance_at(case_path(job["case"]), job["level"])
    setting = str(job.get("setting", ""))
    if setting.startswith("tolerance="):
        inst = dataclasses.replace(inst, tol=float(setting.split("=")[1]))
    return inst


def resolve_config(job: dict, ctx: JobContext, solver: str | None = None) -> tuple[str, dict]:
    form = job["formulation"]
    conf = job.get("config")
    solver = solver or job.get("solver")
    if isinstance(conf, dict):
        return form, conf
    if ctx.record is None:
        raise RuntimeError(f"{job['id']}: needs the frozen calibration record")
    sel = ctx.record["selected"]
    if form == "best":
        form = ctx.record["best_formulation"]
    if conf == "calibrated":
        return form, dict(sel[f"{form},{solver}"])
    if conf == "midpoint":  # Q3b control: calibrated Q3c weights, centre at the band midpoint
        base = dict(sel[f"Q3c,{solver}"])
        base.pop("centre_fraction", None)
        return "Q3b", base
    raise ValueError(f"unknown config {conf!r}")


def build_job_model(job: dict, ctx: JobContext, inst: Instance | None = None, solver: str | None = None):
    inst = inst or load_job_instance(job)
    kind, conf = resolve_config(job, ctx, solver)
    setting = str(job.get("setting", ""))
    conf = dict(conf)
    if setting.startswith("multiplier="):
        conf["lam_target"] = conf["lam_target"] * float(setting.split("=")[1])
    if kind == "Q3b":
        base = Formulation("Q3", 1.0, float(conf["lam_target"]), centre=midpoint_centre(inst), label="Q3b")
        form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, float(conf["kappa"])))
        info = {"capped_bits": False}
    else:
        form, info = build_formulation(inst, kind, conf, ctx.g, ctx.max_bits)
    if setting.startswith("bit_offset=") and form.bits is not None:
        b = max(1, form.bits + int(setting.split("=")[1]))
        base = dataclasses.replace(form, bits=b, lam_one=1.0)
        form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, float(conf["kappa"])))
    return inst, form, build_bqm(inst, form), {"formulation": kind, "config": conf, **info,
                                              "bits": form.bits, "lam_one": form.lam_one, "lam_target_model": form.lam_target}


def case_index(ctx: JobContext, case: str) -> int:
    key = "evaluation_cases" if case.startswith("eval_") else "pilot_cases"
    return ctx.cfg["instances"][key].index(case)


# ---------------------------------------------------------------------- handlers
def h_anneal(job, ctx, perturbed=False):
    from .perturb import model_key, perturbed_model
    from .selection import pack_reads, select_reads
    from .solvers import SAMPLERS

    t0 = time.perf_counter()
    inst, form, bqm, minfo = build_job_model(job, ctx)
    clean_key = model_key(bqm)
    sampled = bqm
    if perturbed:
        ci = case_index(ctx, job["case"])
        sampled = perturbed_model(bqm, {"kind": job["perturbation"], "value": job["value"], "draw": job["draw"]},
                                  ci, LEVELS.index(job["level"]), FORMULATIONS.index(minfo["formulation"]) if minfo["formulation"] in FORMULATIONS else 9,
                                  job["setting"])
    t_build = time.perf_counter() - t0
    kw = {"trotter": job["trotter"]} if job["solver"] == "SQA" and job.get("trotter") else {}
    out = SAMPLERS[job["solver"]](sampled, job["reads"], job["sweeps"], job["seed"], **kw)
    samples = [r["sample"] for r in out["reads"]]
    t1 = time.perf_counter()
    sel = select_reads(inst, form, sampled, samples)
    payload = {"model": minfo, "model_key": model_key(sampled), "clean_model_key": clean_key,
               "n_variables": len(bqm.variables), "selection": sel, "solver_info": out.get("info"),
               "reads": pack_reads(samples, None, sampled),
               "timing": {"build": t_build, "sample": out["seconds"], "select": time.perf_counter() - t1,
                          "end_to_end": time.perf_counter() - t0}}
    if perturbed:
        payload["perturbation"] = {"kind": job["perturbation"], "value": job["value"], "setting": job["setting"], "draw": job["draw"]}
        payload["selection_clean_energy"] = {s: (float(bqm.energy(samples[r["read"]])) if r else None)
                                             for s, r in sel["selections"].items()}
    return payload


def h_random_sampling(job, ctx):
    from .controls import random_sampling

    inst = load_job_instance(job)
    return random_sampling(inst, job["seed"], checkpoints=job.get("checkpoints", (100, 100_000)))


def h_local_search(job, ctx):
    from .controls import local_search
    from .runtime_match import evaluation_budget

    inst = load_job_instance(job)
    if job["variant"] == "A":
        return local_search(inst, job["seed"], restarts=job.get("restarts", 100))
    if ctx.record is None or "runtime_matching" not in ctx.record:
        raise RuntimeError(f"{job['id']}: matched local search needs the frozen runtime-matching record")
    budget = job.get("max_evaluations") or evaluation_budget(ctx.record["runtime_matching"], job["case"], job["matched_to"])
    return local_search(inst, job["seed"], restarts=None, max_evaluations=int(budget))


def h_engineering_reference(job, ctx):
    from .exact import milp_lightest
    from .targets import weight_needed

    inst = load_job_instance(job)
    t0 = time.perf_counter()
    g, c = milp_lightest(inst, "gurobi"), milp_lightest(inst, "cbc")
    mg = inst.mass(g["design"]) if g.get("design") is not None else None
    mc = inst.mass(c["design"]) if c.get("design") is not None else None
    agree = bool(g["certified"] and c["certified"] and mg is not None and mc is not None and abs(mg - mc) <= 1e-12 * mg)
    out = {"gurobi": {k: g.get(k) for k in ("certified", "gap", "status")} | {"design": list(g["design"]) if g.get("design") else None, "mass": mg},
           "cbc": {k: c.get(k) for k in ("certified", "gap", "status")} | {"design": list(c["design"]) if c.get("design") else None, "mass": mc},
           "agree": agree, "resolved": agree, "m_opt": mg if agree else None}
    if agree:
        wn = {}
        for shift in (0.0, -0.001, 0.001):
            sh = dataclasses.replace(inst, K_target=inst.K_target * (1 + shift)) if shift else inst
            ref = milp_lightest(sh, "gurobi")
            if ref.get("certified"):
                w = weight_needed(sh, sh.mass(ref["design"]))
                wn[f"{shift:+g}"] = {k: v for k, v in w.items() if isinstance(v, (int, float, str, bool, type(None)))}
        out["weight_needed"] = wn
    out["seconds"] = time.perf_counter() - t0
    return out


def h_encoded_minimum(job, ctx):
    from .attribution import model_ground_class
    from .exact import milp_lightest
    from .perturb import model_key
    from .verify import encoded_minimizers

    solvers = [job["solver"]] if job.get("solver") else [None]
    inst = load_job_instance(job)
    ref = milp_lightest(inst, "gurobi")
    m_opt = inst.mass(ref["design"]) if ref.get("certified") else None
    results = {}
    for s in solvers:
        _, form, bqm, minfo = build_job_model(job, ctx, inst=inst, solver=s)
        t0 = time.perf_counter()
        g = encoded_minimizers(inst, form, m_opt=m_opt, thresholds=tuple(ctx.cfg["metrics"]["thresholds"]))
        g["ground_class"] = {str(t): model_ground_class(g, t) for t in ctx.cfg["metrics"]["thresholds"]} if m_opt else None
        g["seconds"] = time.perf_counter() - t0
        results[s or "-"] = {"model": minfo, "model_key": model_key(bqm), "ground": g}
    return {"m_opt": m_opt, "results": results}


def h_perturbed_certification(job, ctx):
    import json
    from pathlib import Path

    from .certify import certify_perturbed
    from .perturb import model_key, perturbed_model

    inst = load_job_instance(job)
    keys, out = set(), {}
    for solver in ("SA", "SQA"):
        _, form, bqm, minfo = build_job_model(job, ctx, inst=inst, solver=solver)
        ci = case_index(ctx, job["case"])
        pm = perturbed_model(bqm, {"kind": job["perturbation"], "value": job["value"], "draw": job["draw"]},
                             ci, LEVELS.index(job["level"]), FORMULATIONS.index(minfo["formulation"]), job["setting"])
        key = model_key(pm)
        if key in keys:
            out[solver] = {"model_key": key, "same_model_as": "SA"}
            continue
        keys.add(key)
        cached = Path(ctx.cache_dir) / f"cert-{key}.json" if ctx.cache_dir else None
        if cached and cached.exists():
            res = json.loads(cached.read_text())
            res["from_cache"] = True
        else:
            c = ctx.cfg["certification"]["perturbed_models"]
            res = certify_perturbed(pm, initial_limit=c["initial_limit_seconds"], max_cumulative=c["max_cumulative_seconds"],
                                    gap_threshold=c.get("extension_gap", 0.01))
            if cached:
                from .runner import atomic_write_json

                atomic_write_json(cached, res)
        out[solver] = {"model_key": key, "model": minfo, "certification": res}
    return out


def h_embedding(job, ctx):
    import dwave_networkx as dnx
    import minorminer

    # Embedding depends only on the coupling graph. Q1 and Q3c have the same graph whatever their
    # weights; Q2 and Q4 grow with their slack bits, so the larger of the two annealers' calibrated
    # models is embedded (an upper bound on what either needs); ties go to SA.
    inst = load_job_instance(job)
    cands = []
    for solver in ("SA", "SQA"):
        _, f, b, mi = build_job_model(job, ctx, inst=inst, solver=solver)
        cands.append((len(b.variables), len(b.quadratic), solver, b, mi))
    n_var, n_cpl, chosen, bqm, minfo = max(cands, key=lambda c: (c[0], c[1], c[2] == "SA"))
    minfo = {**minfo, "embedded_model_of": chosen, "sizes": {c[2]: [c[0], c[1]] for c in cands}}
    graph = dnx.pegasus_graph(16) if job["graph"].startswith("pegasus") else dnx.zephyr_graph(12, t=4)
    src = list(bqm.quadratic)
    t0 = time.perf_counter()
    emb = minorminer.find_embedding(src, graph.edges, random_seed=job["seed"], timeout=job["timeout"])
    sec = time.perf_counter() - t0
    chains = [len(c) for c in emb.values()]
    return {"embedded": bool(emb), "seconds": sec, "physical_qubits": sum(chains), "max_chain": max(chains) if chains else None,
            "mean_chain": (sum(chains) / len(chains)) if chains else None, "n_variables": len(bqm.variables), "model": minfo}


def h_synthetic(job, ctx):
    """Test-only job: sleeps, optionally fails its first attempts, returns a value from its seed."""
    import os

    t_start = time.time()
    # "seconds" is what the scheduler expects; "actual_seconds" (tests only) lets a job overrun it,
    # unless "fast_marker" names an existing file (lets a terminated job finish on restart)
    from pathlib import Path as _P

    fast = job.get("fast_marker") and _P(job["fast_marker"]).exists()
    time.sleep(float(job.get("seconds", 0.0) if fast else job.get("actual_seconds", job.get("seconds", 0.0))))
    if job.get("trace_dir"):  # one file per execution, to prove each job ran exactly once
        from pathlib import Path

        Path(job["trace_dir"], f"{job['id']}.{os.getpid()}.{time.time_ns()}").write_text(f"{t_start} {time.time()}")
    marker = job.get("fail_marker")
    if marker:
        from pathlib import Path

        p = Path(marker)
        n = int(p.read_text()) if p.exists() else 0
        if n < int(job.get("fail_attempts", 0)):
            p.write_text(str(n + 1))
            raise RuntimeError(f"synthetic failure {n + 1}")
    return {"value": (job["seed"] * 2654435761) % 2**32, "pid": os.getpid()}


HANDLERS = {
    "anneal": h_anneal,
    "perturbed_anneal": lambda j, c: h_anneal(j, c, perturbed=True),
    "random_sampling": h_random_sampling,
    "local_search": h_local_search,
    "engineering_reference": h_engineering_reference,
    "encoded_minimum": h_encoded_minimum,
    "perturbed_certification": h_perturbed_certification,
    "embedding": h_embedding,
    "synthetic": h_synthetic,
}
