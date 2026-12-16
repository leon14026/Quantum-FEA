"""Thin, seeded wrappers around the annealing samplers used in the benchmark.

OpenJij's C++ core needs integer variable labels, so every sampler receives a copy of
the model relabelled 0..n-1 and samples are mapped back to the original labels.
"""

from __future__ import annotations

import time

import dimod


def _relabelled(bqm: dimod.BinaryQuadraticModel):
    order = list(bqm.variables)
    mapping = {v: n for n, v in enumerate(order)}
    return bqm.relabel_variables(mapping, inplace=False), order


def _collect(sampleset, order, seconds: float) -> dict:
    records = []
    for datum in sampleset.data(["sample", "energy", "num_occurrences"]):
        sample = {order[n]: int(val) for n, val in datum.sample.items()}
        for _ in range(int(datum.num_occurrences)):
            records.append({"sample": sample, "energy": float(datum.energy)})
    return {"reads": records, "seconds": seconds}


def simulated_annealing(bqm, num_reads: int, num_sweeps: int, seed: int) -> dict:
    from dwave.samplers import SimulatedAnnealingSampler

    int_bqm, order = _relabelled(bqm)
    t0 = time.perf_counter()
    ss = SimulatedAnnealingSampler().sample(int_bqm, num_reads=num_reads, num_sweeps=num_sweeps, seed=seed)
    return _collect(ss, order, time.perf_counter() - t0)


def simulated_quantum_annealing(bqm, num_reads: int, num_sweeps: int, seed: int, trotter: int | None = None) -> dict:
    import openjij as oj

    int_bqm, order = _relabelled(bqm)
    kwargs = {"num_reads": num_reads, "num_sweeps": num_sweeps, "seed": seed}
    if trotter is not None:
        kwargs["trotter"] = trotter
    t0 = time.perf_counter()
    ss = oj.SQASampler().sample(int_bqm, **kwargs)
    return _collect(ss, order, time.perf_counter() - t0)


SAMPLERS = {"SA": simulated_annealing, "SQA": simulated_quantum_annealing}
