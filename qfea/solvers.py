"""Thin, seeded wrappers around the annealing samplers used in the benchmark.

OpenJij's C++ core needs integer variable labels, so every sampler receives a copy of
the model relabelled 0..n-1 and samples are mapped back to the original labels.

SQA runs on one thread by default. OpenJij otherwise uses every CPU core (or OMP_NUM_THREADS),
which makes wall times depend on the machine and unfair against single-threaded SA. With a
fixed seed its samples do not depend on the thread count (tests/test_solvers.py), so the
benchmark parallelizes across runs instead. Its Trotter number defaults to 8 in OpenJij 0.13;
it is passed explicitly so a library default change cannot alter the experiment silently.
"""

from __future__ import annotations

import time

import dimod


def _relabelled(bqm: dimod.BinaryQuadraticModel):
    order = list(bqm.variables)
    mapping = {v: n for n, v in enumerate(order)}
    return bqm.relabel_variables(mapping, inplace=False), order


def _plain(v):
    """JSON-safe copy of sampler info (numbers, strings, lists, dicts); arrays summarized."""
    import numpy as np

    if isinstance(v, dict):
        # dropped: per-sweep timings and OpenJij's per-read Trotter-replica dump ("system", ~20 kB
        # a run); kept: schedule, sampling and execution times
        return {str(k): _plain(x) for k, x in v.items() if k not in ("list_exec_times", "system")}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if isinstance(v, np.ndarray):
        return {"array_len": int(v.size)}
    if isinstance(v, (np.floating, float)):
        return float(v)
    if isinstance(v, (np.integer, int, bool)):
        return v.item() if hasattr(v, "item") else v
    return str(v)


def _collect(sampleset, order, seconds: float) -> dict:
    records = []
    for datum in sampleset.data(["sample", "energy", "num_occurrences"]):
        sample = {order[n]: int(val) for n, val in datum.sample.items()}
        for _ in range(int(datum.num_occurrences)):
            records.append({"sample": sample, "energy": float(datum.energy)})
    return {"reads": records, "seconds": seconds, "info": _plain(dict(sampleset.info))}


def simulated_annealing(bqm, num_reads: int, num_sweeps: int, seed: int) -> dict:
    from dwave.samplers import SimulatedAnnealingSampler

    int_bqm, order = _relabelled(bqm)
    t0 = time.perf_counter()
    ss = SimulatedAnnealingSampler().sample(int_bqm, num_reads=num_reads, num_sweeps=num_sweeps, seed=seed)
    return _collect(ss, order, time.perf_counter() - t0)


SQA_DEFAULT_TROTTER = 8  # OpenJij 0.13's own default, made explicit


def simulated_quantum_annealing(bqm, num_reads: int, num_sweeps: int, seed: int,
                                trotter: int = SQA_DEFAULT_TROTTER, num_threads: int = 1) -> dict:
    import openjij as oj

    int_bqm, order = _relabelled(bqm)
    kwargs = {"num_reads": num_reads, "num_sweeps": num_sweeps, "seed": seed,
              "trotter": trotter, "num_threads": num_threads}
    t0 = time.perf_counter()
    ss = oj.SQASampler().sample(int_bqm, **kwargs)
    return _collect(ss, order, time.perf_counter() - t0)


SAMPLERS = {"SA": simulated_annealing, "SQA": simulated_quantum_annealing}
