"""Timing pilot: measured costs of building, sampling and scoring QUBOs on the pilot geometries.

Pilot geometries only. Every case path is checked to live under cases/pilot/ (or to be one of the
regression cases); evaluation geometries are refused, so no evaluation outcome is ever produced.

A run here mirrors one benchmark run: convert the model to integer labels, construct the sampler,
sample, collect the sample set into per-read records, then decode every read and validate every
valid design independently (qfea.exact.validate_design). The QUBO build is timed separately,
because the benchmark builds each (instance, formulation) model once and reuses it across seeds
and solvers.

Only costs and sizes are recorded. Sample quality (validity rates, feasibility, masses) is
deliberately not recorded: the timing pilot must not become an informal solver comparison. The
one count kept is the number of valid designs per run, because validation cost depends on it.
"""

from __future__ import annotations

import importlib.metadata as md
import json
import os
import platform
import resource
import subprocess
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np

from .exact import validate_design
from .problem import Instance
from .qubo import Formulation, build_bqm, decode, logical_size, midpoint_centre
from .solvers import SQA_DEFAULT_TROTTER, _collect, _relabelled
from .targets import instance_at

ROOT = Path(__file__).resolve().parents[1]
PILOTS = {9: "pilot_09b_s10000", 14: "pilot_14b_s10000", 27: "pilot_27b_s10000", 44: "pilot_44b_s10000"}
TIMING_SEED_BASE = 90_000  # separate from geometry (0+, 10,000+), target (20,000) and experiment seeds
LAM_ONE = 2.0  # timing only. Runtime does depend on the weights (acceptance rates); see interleaved_weights
PACKAGES = ("numpy", "dimod", "dwave-samplers", "openjij", "PuLP", "gurobipy", "minorminer", "dwave-networkx")


def pilot_path(size: int) -> Path:
    path = ROOT / "cases" / "pilot" / f"{PILOTS[size]}.json"
    assert_pilot(path)
    return path


def assert_pilot(path) -> None:
    """Refuse anything that is not a pilot geometry."""
    p = Path(path).resolve()
    if p.parent.name != "pilot" or "eval" in p.parts:
        raise ValueError(f"timing pilot uses pilot geometries only, not {p}")


def load_pilot(size: int, level: str) -> Instance:
    return instance_at(pilot_path(size), level)


def formulation(kind: str, inst: Instance, lam_target: float, bits: int) -> Formulation:
    """Representative formulations. Q2 uses half the target weight (the protocol's matched
    comparison) and Q3 the band midpoint (Q3b); slack bits apply to Q2 and Q4 only."""
    if kind == "Q1":
        return Formulation("Q1", LAM_ONE, lam_target)
    if kind == "Q2":
        return Formulation("Q2", LAM_ONE, lam_target / 2, bits=bits)
    if kind == "Q3":
        return Formulation("Q3", LAM_ONE, lam_target, centre=midpoint_centre(inst), label="Q3b")
    if kind == "Q4":
        return Formulation("Q4", LAM_ONE, lam_target, bits=bits)
    raise ValueError(kind)


def bqm_stats(bqm) -> dict:
    """Size, density and coefficient dynamic range of a model."""
    s = logical_size(bqm)
    lin = np.abs(np.fromiter(bqm.linear.values(), float))
    quad = np.abs(np.fromiter(bqm.quadratic.values(), float))
    allc = np.concatenate([lin, quad])
    nz = allc[allc > 0]
    s.update({
        "max_abs_coefficient": float(nz.max()) if nz.size else 0.0,
        "min_abs_nonzero_coefficient": float(nz.min()) if nz.size else 0.0,
        "dynamic_range": float(nz.max() / nz.min()) if nz.size else 0.0,
        "max_abs_linear": float(lin.max()) if lin.size else 0.0,
        "max_abs_quadratic": float(quad.max()) if quad.size else 0.0,
    })
    return s


def hardware_info() -> dict:
    cpu = ""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    mem_gb = None
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemTotal"):
                mem_gb = round(int(line.split()[1]) / 1024**2, 2)
    except OSError:
        pass
    versions = {}
    for p in PACKAGES:
        try:
            versions[p] = md.version(p)
        except md.PackageNotFoundError:
            versions[p] = None
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True).stdout.strip())
    except OSError:
        commit, dirty = None, None
    return {
        "cpu_model": cpu,
        "logical_cpus": os.cpu_count(),
        "memory_gb": mem_gb,
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "packages": versions,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "git_commit": commit,
        "git_dirty": dirty,
    }


def peak_rss_mb() -> float:
    """Peak resident set size of this process so far (Linux reports kilobytes)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


# ---------------------------------------------------------------------- measurements
def time_build(inst: Instance, form: Formulation, reps: int) -> dict:
    """Build time (after one warm-up build) and the Python-heap peak of one traced build."""
    build_bqm(inst, form)
    times = []
    for _ in range(reps):
        t = time.perf_counter()
        bqm = build_bqm(inst, form)
        times.append(time.perf_counter() - t)
    tracemalloc.start()
    build_bqm(inst, form)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return {"seconds": times, "python_heap_peak_mb": peak / 1024**2, "stats": bqm_stats(bqm)}


def _sampler(solver: str):
    if solver == "SA":
        from dwave.samplers import SimulatedAnnealingSampler

        return SimulatedAnnealingSampler()
    if solver == "SQA":
        import openjij as oj

        return oj.SQASampler()
    raise ValueError(solver)


def one_run(inst: Instance, form: Formulation, bqm, solver: str, reads: int, sweeps: int, seed: int,
            trotter: int = SQA_DEFAULT_TROTTER, threads: int = 1) -> dict:
    """Time the recurring stages of one benchmark run on an already built model."""
    t0 = time.perf_counter()
    int_bqm, order = _relabelled(bqm)
    t1 = time.perf_counter()
    sampler = _sampler(solver)
    t2 = time.perf_counter()
    c0 = time.process_time()
    if solver == "SA":
        ss = sampler.sample(int_bqm, num_reads=reads, num_sweeps=sweeps, seed=seed)
    else:
        ss = sampler.sample(int_bqm, num_reads=reads, num_sweeps=sweeps, seed=seed, trotter=trotter, num_threads=threads)
    cpu = time.process_time() - c0
    t3 = time.perf_counter()
    records = _collect(ss, order, t3 - t2)["reads"]
    t4 = time.perf_counter()
    n_valid = 0
    for r in records:
        info = decode(inst, form, r["sample"])
        if info["valid"]:
            n_valid += 1
            validate_design(inst, info["design"])
    t5 = time.perf_counter()
    return {
        "convert": t1 - t0,
        "sampler_init": t2 - t1,
        "sample": t3 - t2,
        "sample_cpu": cpu,
        "collect": t4 - t3,
        "decode_validate": t5 - t4,
        "run_total": t5 - t0,
        "n_reads": len(records),
        "n_valid": n_valid,
    }


def time_cell(cell: dict) -> dict:
    """One cell: a (pilot size, level, formulation, solver, settings) combination, timed with
    warm-up runs followed by repeated measurements on fixed timing seeds."""
    inst = load_pilot(cell["size"], cell["level"])
    form = formulation(cell["kind"], inst, cell["lam_target"], cell["bits"])
    build = time_build(inst, form, cell.get("build_reps", 5))
    bqm = build_bqm(inst, form)
    runs = []
    for r in range(cell["warmup"] + cell["reps"]):
        out = one_run(inst, form, bqm, cell["solver"], cell["reads"], cell["sweeps"],
                      seed=TIMING_SEED_BASE + r, trotter=cell.get("trotter", SQA_DEFAULT_TROTTER),
                      threads=cell.get("threads", 1))
        out["warmup"] = r < cell["warmup"]
        runs.append(out)
    return {"cell": cell, "build": build, "runs": runs}


def import_times(reps: int = 3) -> dict:
    """One-time cost of importing each solver stack in a fresh interpreter."""
    code = {
        "SA": "from dwave.samplers import SimulatedAnnealingSampler",
        "SQA": "import openjij",
        "qfea": "import qfea.qubo, qfea.exact, qfea.targets",
    }
    out = {}
    for name, stmt in code.items():
        ts = []
        for _ in range(reps):
            prog = f"import time;t=time.perf_counter();{stmt};print(time.perf_counter()-t)"
            res = subprocess.run([sys.executable, "-c", prog], cwd=ROOT, capture_output=True, text=True, check=True)
            ts.append(float(res.stdout.strip().splitlines()[-1]))
        out[name] = ts
    return out


def first_call_overhead(solver: str, reps: int = 3) -> dict:
    """Cold first sample in a fresh interpreter versus a second identical call (one-time costs
    beyond imports, such as library initialization)."""
    prog = f"""
import sys, time, json
sys.path.insert(0, {str(ROOT)!r})
from qfea.timing import load_pilot, formulation, one_run
from qfea.qubo import build_bqm
inst = load_pilot(9, "medium"); form = formulation("Q4", inst, 1000.0, 8); bqm = build_bqm(inst, form)
a = one_run(inst, form, bqm, {solver!r}, 10, 100, 1)
b = one_run(inst, form, bqm, {solver!r}, 10, 100, 1)
print(json.dumps({{"first": a["run_total"], "second": b["run_total"]}}))
"""
    firsts, seconds = [], []
    for _ in range(reps):
        res = subprocess.run([sys.executable, "-c", prog], cwd=ROOT, capture_output=True, text=True, check=True)
        d = json.loads(res.stdout.strip().splitlines()[-1])
        firsts.append(d["first"])
        seconds.append(d["second"])
    return {"first": firsts, "second": seconds}


def interleaved_weights(size: int, solver: str, lams=(10.0, 1e3, 1e5), kappas=(1.5, 4.0), rounds: int = 6,
                        reads: int = 100, sweeps: int = 1000, bits: int = 8, kind: str = "Q4") -> dict:
    """Separate the effect of the penalty weights on run time from machine drift. Arms: the target
    weight at 10, 1e3 and 1e5 with lam_one = LAM_ONE (as in every other timing cell), and
    lam_target = 1e3 with lam_one from the proposed rule (kappa * U_ref). All arms run in
    alternation, in a seeded random order within each round, in one process. Samplers update
    neighbouring local fields only when a spin flips, so coefficient values (through acceptance
    rates) can change the cost of a sweep. Bits are held fixed so that only the weights change."""
    import dataclasses

    from .qubo import lam_one_by_rule

    rng = np.random.default_rng(TIMING_SEED_BASE + 777)
    inst = load_pilot(size, "medium")
    arms = {f"{lam:g}": formulation(kind, inst, lam, bits) for lam in lams}
    base = formulation(kind, inst, 1e3, bits)
    for kappa in kappas:
        arms[f"1000,kappa={kappa:g}"] = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, kappa))
    models = {k: (f, build_bqm(inst, f)) for k, f in arms.items()}
    for f, bqm in models.values():  # warm-up
        one_run(inst, f, bqm, solver, reads, sweeps, seed=TIMING_SEED_BASE)
    names = list(models)
    times = {k: [] for k in names}
    order_log = []
    load = [os.getloadavg()[0]]
    for r in range(rounds):
        order = [names[i] for i in rng.permutation(len(names))]
        order_log.append(order)
        for k in order:
            f, bqm = models[k]
            times[k].append(one_run(inst, f, bqm, solver, reads, sweeps, seed=TIMING_SEED_BASE + 1 + r)["run_total"])
        load.append(os.getloadavg()[0])
    ref = np.median(times["1000"])
    return {"size": size, "solver": solver, "kind": kind, "bits": bits, "reads": reads, "sweeps": sweeps,
            "lam_one": {k: f.lam_one for k, (f, _) in models.items()},
            "dynamic_range": {k: bqm_stats(b)["dynamic_range"] for k, (_, b) in models.items()},
            "order": order_log, "load_average_1min": load, "run_total": times,
            "ratio_to_1000": {k: float(np.median(t) / ref) for k, t in times.items()}}


def summarize(values) -> dict:
    v = np.asarray(values, float)
    if v.size == 0:
        return {}
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    return {"n": int(v.size), "median": float(med), "q1": float(q1), "q3": float(q3), "min": float(v.min()),
            "max": float(v.max()), "mean": float(v.mean()), "cv": float(v.std(ddof=1) / v.mean()) if v.size > 1 and v.mean() > 0 else 0.0}
