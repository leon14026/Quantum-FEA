"""Every job of every experiment, enumerated from the machine-readable configuration.

A job is a plain dict. Its id is a hash of its identity (experiment, type, case, level, method,
setting, replicate, ...), so it never depends on enumeration or execution order, and neither
does its seed: SeedSequence([stream, case_index, level_index, method_index, replicate, extra...]).

Calibration and runtime matching run on pilot geometries only. Every other experiment uses
evaluation geometries and is refused by assert_authorized until the protocol is formally frozen
and an evaluation authorization naming this config's SHA-256 exists. Enumerating evaluation jobs
(ids and counts) reads only case names; it opens no instance data and no outcome.

Seeds use common random numbers across calibration configurations: the seed of a calibration run
depends on the instance, method and replicate, not on the configuration, so configurations are
compared on the same random streams.
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from .calibration import configurations

ROOT = Path(__file__).resolve().parents[1]
LEVELS = ("easy", "medium", "hard", "bone")
FORMULATIONS = ("Q1", "Q2", "Q3c", "Q4")
ANNEALERS = ("SA", "SQA")
METHODS = tuple(f"{a}:{f}" for a in ANNEALERS for f in FORMULATIONS) + (
    "RS", "LS-A", "LS-B-SA", "LS-B-SQA", "SA:Q3b", "SQA:Q3b", "SA:best", "SQA:best", "EMB")
METHOD_INDEX = {m: i for i, m in enumerate(METHODS)}
PILOT_EXPERIMENTS = ("calibration", "runtime_matching")
GUROBI_TYPES = ("encoded_minimum", "perturbed_certification", "engineering_reference")


class EvaluationNotAuthorized(RuntimeError):
    pass


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_config(path):
    path = Path(path)
    return json.loads(path.read_text()), sha256_file(path)


SEED_MASK = 0x7FFFFFFF  # dwave-samplers' SA accepts 0 <= seed < 2^31


def derive_seed(stream: int, *parts: int) -> int:
    """31-bit seed: SeedSequence([stream, *parts]).generate_state(1)[0] with the top bit cleared."""
    return int(np.random.SeedSequence([int(stream)] + [int(p) for p in parts]).generate_state(1)[0]) & SEED_MASK


def job_id(identity: dict) -> str:
    canon = json.dumps(identity, sort_keys=True, separators=(",", ":"), default=str)
    return f"{identity['experiment'][:4]}-{hashlib.sha256(canon.encode()).hexdigest()[:20]}"


def _job(**identity) -> dict:
    j = dict(identity)
    j["id"] = job_id(identity)
    j["requires_gurobi"] = identity["type"] in GUROBI_TYPES
    return j


def _cases(cfg, split):
    return cfg["instances"]["pilot_cases"] if split == "pilot" else cfg["instances"]["evaluation_cases"]


def case_path(case: str) -> Path:
    sub = "pilot" if case.startswith("pilot_") else "eval"
    return ROOT / "cases" / sub / f"{case}.json"


# ---------------------------------------------------------------------- per experiment
def _anneal_jobs(cfg, experiment, split, cases, levels, formulations, annealers, replicates, stream,
                 reads, sweeps, config=None, extra=None):
    jobs = []
    all_cases = _cases(cfg, split)
    for case in cases:
        ci = all_cases.index(case)
        for level in levels:
            li = LEVELS.index(level)
            for form in formulations:
                for solver in annealers:
                    mi = METHOD_INDEX[f"{solver}:{form}"]
                    for r in range(replicates):
                        jobs.append(_job(experiment=experiment, type="anneal", split=split, case=case, level=level,
                                         formulation=form, solver=solver, config=config, replicate=r,
                                         reads=reads, sweeps=sweeps, trotter=cfg["solvers"]["SQA"]["trotter"] if solver == "SQA" else None,
                                         seed=derive_seed(stream, ci, li, mi, r), **(extra or {})))
    return jobs


def enumerate_jobs(cfg: dict, experiment: str) -> list[dict]:
    ex = cfg["experiments"]
    st = cfg["seeds"]["streams"]
    inst = cfg["instances"]
    levels = inst["levels"]
    sa, sqa = cfg["solvers"]["SA"], cfg["solvers"]["SQA"]
    reads, sweeps = sa["num_reads"], sa["num_sweeps"]
    jobs = []
    if experiment == "calibration":
        cal = cfg["calibration"]
        pilots = inst["pilot_cases"]
        for form in FORMULATIONS:
            for conf in configurations(cal, form):
                jobs += _anneal_jobs(cfg, "calibration", "pilot", pilots, levels, [form], ANNEALERS,
                                     cal["seeds_per_configuration_instance"], st["calibration"], reads, sweeps, config=conf)
                for case in pilots:
                    for level in levels:
                        jobs.append(_job(experiment="calibration", type="encoded_minimum", split="pilot", case=case,
                                         level=level, formulation=form, config=conf))
        for case in pilots:
            for level in levels:
                jobs.append(_job(experiment="calibration", type="engineering_reference", split="pilot", case=case, level=level))
    elif experiment == "runtime_matching":
        e = ex["runtime_matching"]
        jobs += _anneal_jobs(cfg, "runtime_matching", "pilot", inst["pilot_cases"], levels, FORMULATIONS, ANNEALERS,
                             e["timing_repeats"], 90_500, reads, sweeps, config="calibrated")
        for case in inst["pilot_cases"]:
            ci = inst["pilot_cases"].index(case)
            for level in levels:
                for r in range(e["local_search_repeats"]):
                    jobs.append(_job(experiment="runtime_matching", type="local_search", split="pilot", case=case, level=level,
                                     variant="A", restarts=100, replicate=r,
                                     seed=derive_seed(90_500, ci, LEVELS.index(level), METHOD_INDEX["LS-A"], r)))
    elif experiment == "main":
        c = ex["core"]
        cases = inst["evaluation_cases"]
        jobs += _anneal_jobs(cfg, "main", "evaluation", cases, levels, FORMULATIONS, ANNEALERS, c["replicates"],
                             st["main_experiment"], reads, sweeps, config="calibrated")
        for case in cases:
            ci = cases.index(case)
            for level in levels:
                li = LEVELS.index(level)
                for r in range(c["replicates"]):
                    def seed(m):
                        return derive_seed(st["main_experiment"], ci, li, METHOD_INDEX[m], r)
                    jobs.append(_job(experiment="main", type="random_sampling", split="evaluation", case=case, level=level,
                                     checkpoints=cfg["solvers"]["random_sampling"]["checkpoints"], replicate=r, seed=seed("RS")))
                    jobs.append(_job(experiment="main", type="local_search", split="evaluation", case=case, level=level,
                                     variant="A", restarts=100, replicate=r, seed=seed("LS-A")))
                    for a in ANNEALERS:
                        jobs.append(_job(experiment="main", type="local_search", split="evaluation", case=case, level=level,
                                         variant=f"B-{a}", matched_to=a, replicate=r, seed=seed(f"LS-B-{a}")))
                jobs.append(_job(experiment="main", type="engineering_reference", split="evaluation", case=case, level=level))
                for form in FORMULATIONS:
                    for a in ANNEALERS:  # calibrated settings are per formulation x annealer
                        jobs.append(_job(experiment="main", type="encoded_minimum", split="evaluation", case=case, level=level,
                                         formulation=form, solver=a, config="calibrated"))
    elif experiment == "showcase":
        s = ex["showcase"]
        cases = inst["bone_showcase_cases"]
        for case in cases:
            ci = inst["evaluation_cases"].index(case)
            for solver in ANNEALERS:
                for r in range(s["replicates"]):
                    jobs.append(_job(experiment="showcase", type="anneal", split="evaluation", case=case, level="bone",
                                     formulation="best", solver=solver, config="calibrated", replicate=r, reads=reads,
                                     sweeps=sweeps, trotter=sqa["trotter"] if solver == "SQA" else None,
                                     seed=derive_seed(st["main_experiment"], ci, LEVELS.index("bone"), METHOD_INDEX[f"{solver}:best"], r)))
            jobs.append(_job(experiment="showcase", type="engineering_reference", split="evaluation", case=case, level="bone"))
            for a in ANNEALERS:
                jobs.append(_job(experiment="showcase", type="encoded_minimum", split="evaluation", case=case, level="bone",
                                 formulation="best", solver=a, config="calibrated"))
    else:
        jobs = _sensitivity_jobs(cfg, experiment)
    return jobs


def _sensitivity_jobs(cfg, experiment):
    ex = cfg["experiments"]
    st = cfg["seeds"]["streams"]
    inst = cfg["instances"]
    sub = inst["sensitivity_subset"]["cases"]
    levels = inst["levels"]
    reads, sweeps = cfg["solvers"]["SA"]["num_reads"], cfg["solvers"]["SA"]["num_sweeps"]
    stream = st["sensitivity_and_sweeps"]
    jobs = []

    def models(form, setting, config="calibrated"):
        for case in sub:
            for level in levels:
                for a in ANNEALERS:  # calibrated settings are per formulation x annealer
                    jobs.append(_job(experiment=experiment, type="encoded_minimum", split="evaluation", case=case,
                                     level=level, formulation=form, solver=a, config=config, setting=setting))

    if experiment == "schedule_check":
        e = ex["schedule_check"]
        for sw in e["sweeps"]:
            jobs += _anneal_jobs(cfg, experiment, "evaluation", sub, levels, FORMULATIONS, e["annealers"], e["seeds"],
                                 stream, e.get("reads", reads), sw, config="calibrated", extra={"setting": f"sweeps={sw}"})
    elif experiment == "penalty_sensitivity":
        e = ex["penalty_sensitivity"]
        for mlt in e["multipliers"]:
            jobs += _anneal_jobs(cfg, experiment, "evaluation", sub, levels, FORMULATIONS, e["annealers"], e["seeds"],
                                 stream, reads, sweeps, config="calibrated", extra={"setting": f"multiplier={mlt}"})
            for form in FORMULATIONS:
                models(form, f"multiplier={mlt}")
    elif experiment == "slack_precision_sweep":
        e = ex["slack_precision_sweep"]
        for off in e["bit_offsets"]:
            jobs += _anneal_jobs(cfg, experiment, "evaluation", sub, levels, ["Q2", "Q4"], e["annealers"], e["seeds"],
                                 stream, reads, sweeps, config="calibrated", extra={"setting": f"bit_offset={off}"})
            for form in ("Q2", "Q4"):
                models(form, f"bit_offset={off}")
    elif experiment == "band_tolerance_sensitivity":
        e = ex["band_tolerance_sensitivity"]
        for tol in e["tolerances"]:
            jobs += _anneal_jobs(cfg, experiment, "evaluation", sub, levels, FORMULATIONS, e["annealers"], e["seeds"],
                                 stream, reads, sweeps, config="calibrated", extra={"setting": f"tolerance={tol}"})
            for form in FORMULATIONS:
                models(form, f"tolerance={tol}")
            for case in sub:
                for level in levels:
                    jobs.append(_job(experiment=experiment, type="engineering_reference", split="evaluation", case=case,
                                     level=level, setting=f"tolerance={tol}"))
    elif experiment == "q3_controls":
        e = ex["q3_controls"]
        jobs += _anneal_jobs(cfg, experiment, "evaluation", sub, levels, ["Q3b"], e["annealers"], e["seeds"],
                             stream, reads, sweeps, config="midpoint")
        models("Q3b", None, config="midpoint")
    elif experiment == "quantization_noise":
        from .perturb import plan

        e = ex["quantization_noise"]
        p = plan(e["settings"], e["noise_draws_per_setting"], e["sampling_seeds_per_draw"], e["sampling_seeds_per_deterministic_setting"])
        for case in sub:
            ci = inst["evaluation_cases"].index(case)
            for level in levels:
                li = LEVELS.index(level)
                for form in FORMULATIONS:
                    for item in p:
                        for solver in e["annealers"]:
                            mi = METHOD_INDEX[f"{solver}:{form}"]
                            for k in range(item["seeds"]):
                                jobs.append(_job(experiment=experiment, type="perturbed_anneal", split="evaluation", case=case,
                                                 level=level, formulation=form, solver=solver, config="calibrated",
                                                 perturbation=item["kind"], value=item["value"], setting=item["setting"],
                                                 draw=item["draw"], replicate=k, reads=reads, sweeps=sweeps,
                                                 trotter=cfg["solvers"]["SQA"]["trotter"] if solver == "SQA" else None,
                                                 seed=derive_seed(stream, ci, li, mi, item["setting"], item["draw"], k)))
                        if case.startswith("eval_09b"):
                            # one model per (formulation, setting, draw); if SA and SQA calibrate to different
                            # settings the job certifies both models (model-key cache dedups identical ones)
                            jobs.append(_job(experiment=experiment, type="perturbed_certification", split="evaluation", case=case,
                                             level=level, formulation=form, config="calibrated", perturbation=item["kind"],
                                             value=item["value"], setting=item["setting"], draw=item["draw"]))
    elif experiment == "embedding":
        e = ex["embedding"]["heuristic_embeddings"]
        for case in sub:
            ci = inst["evaluation_cases"].index(case)
            for level in levels:
                for form in FORMULATIONS:
                    for graph in ex["embedding"]["graphs"]:
                        for s in range(e["seeds"]):
                            jobs.append(_job(experiment=experiment, type="embedding", split="evaluation", case=case, level=level,
                                             formulation=form, config="calibrated", model_rule="larger of the SA and SQA calibrated models",
                                             graph=graph, replicate=s,
                                             timeout=e["timeout_seconds"],
                                             seed=derive_seed(st["embedding"], ci, LEVELS.index(level), METHOD_INDEX["EMB"], s)))
    else:
        raise ValueError(f"unknown experiment {experiment!r}")
    return jobs


EXPERIMENTS = ("calibration", "runtime_matching", "main", "showcase", "schedule_check", "penalty_sensitivity",
               "slack_precision_sweep", "band_tolerance_sensitivity", "q3_controls", "quantization_noise", "embedding")


def counts(cfg: dict) -> dict:
    """Job counts by experiment and type, from the configuration alone."""
    out = {}
    for e in EXPERIMENTS:
        js = enumerate_jobs(cfg, e)
        ids = [j["id"] for j in js]
        if len(set(ids)) != len(ids):
            raise ValueError(f"duplicate job ids in {e}")
        out[e] = dict(Counter(j["type"] if j["type"] != "local_search" else f"local_search_{j['variant']}" for j in js))
    return out


# ---------------------------------------------------------------------- authorization
def assert_authorized(job: dict, cfg: dict, cfg_sha: str, auth_path=None, calibration_sha: str | None = None) -> None:
    """Pilot jobs always pass. Evaluation jobs need a FROZEN config and an authorization file
    naming this config's SHA-256 (and the calibration record's SHA-256)."""
    if job.get("split") == "pilot" and job["experiment"] in PILOT_EXPERIMENTS:
        if job["case"].startswith("eval_"):
            raise EvaluationNotAuthorized(f"pilot experiment job {job['id']} names an evaluation case")
        return
    if job.get("split") == "synthetic" or job.get("type") == "synthetic":
        if job.get("split") != "synthetic" or job.get("type") != "synthetic" or job.get("case", "none") != "none":
            raise EvaluationNotAuthorized(f"{job['id']}: only synthetic jobs (no case) may use the synthetic split")
        return
    if not str(cfg.get("status", "")).startswith("FROZEN"):
        raise EvaluationNotAuthorized(f"{job['id']}: evaluation jobs need a FROZEN protocol; status is {cfg.get('status')!r}")
    auth_path = Path(auth_path) if auth_path else ROOT / "authorizations" / "evaluation.json"
    if not auth_path.exists():
        raise EvaluationNotAuthorized(f"{job['id']}: no evaluation authorization at {auth_path}")
    auth = json.loads(auth_path.read_text())
    if auth.get("config_sha256") != cfg_sha:
        raise EvaluationNotAuthorized("the evaluation authorization names a different configuration")
    if calibration_sha is None or auth.get("calibration_record_sha256") != calibration_sha:
        raise EvaluationNotAuthorized("the evaluation authorization names a different (or no) calibration record")
