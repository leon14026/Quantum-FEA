"""Cost probe for the exact references and offline embedding, on pilot geometries only.

Exact references (medium target of each pilot, representative weights):
  - certified engineering optimum (milp_lightest, Gurobi and CBC, independently validated)
  - weight needed (Gurobi bisection)
  - exact QUBO minimum of each encoded model (Q1, Q2, Q3b, Q4) with Gurobi as a binary
    quadratic program under a time limit, the step the protocol needs for formulation fidelity;
    unresolved results are reported as such, never as optima
  - valid-only certified minimum where the design space is small enough to enumerate

Embedding (complete graphs, since the encoded models are essentially fully connected):
  - clique embeddings with minorminer.busclique on fixed graph versions: Pegasus P16
    (Advantage-scale) and Zephyr Z12 with t = 4 (Advantage2-scale); first call includes building
    the clique cache, so a second call is timed too
  - heuristic minorminer.find_embedding with fixed seeds and a timeout, on the smaller pilots
Graph sizes are estimates on topology graphs, not device results.

Encoded minima by convex MIQP (qfea.verify.encoded_minimum_miqp): every pilot, level and
formulation at two representative weights with slack bits from the precision rule (g = 0.001).

Writes results/timing/exact_and_embedding_probe.json. Parts can be run separately and are merged
into the existing file: python scripts/exact_and_embedding_probe.py --parts miqp
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from qfea import timing as TM
from qfea.exact import milp_lightest
from qfea.qubo import build_bqm
from qfea.targets import weight_needed
from qfea.verify import (
    certified_valid_minimum,
    encoded_minimum_miqp,
    gurobi_minimum,
)

QUBO_TIME_LIMIT = 120.0
EMBED_TIMEOUT = 60.0
EMBED_SEEDS = (1, 2, 3)


def exact_probe() -> dict:
    out = {}
    for size in TM.PILOTS:
        inst = TM.load_pilot(size, "medium")
        entry = {}
        for solver in ("gurobi", "cbc"):
            t = time.perf_counter()
            r = milp_lightest(inst, solver)
            entry[f"milp_{solver}"] = {"seconds": time.perf_counter() - t, "certified": r["certified"]}
        opt = milp_lightest(inst, "gurobi")["objective"]
        t = time.perf_counter()
        w = weight_needed(inst, opt)
        entry["weight_needed"] = {"seconds": time.perf_counter() - t, "weight": w["weight"]}
        entry["qubo_minimum"] = {}
        for kind in ("Q1", "Q2", "Q3", "Q4"):
            form = TM.formulation(kind, inst, 1000.0, 8)
            bqm = build_bqm(inst, form)
            t = time.perf_counter()
            g = gurobi_minimum(bqm, time_limit=QUBO_TIME_LIMIT)
            rec = {"seconds": time.perf_counter() - t, "variables": bqm.num_variables,
                   **{k: g.get(k) for k in ("status", "certified", "gap", "bound", "energy") if k in g}}
            if inst.n_valid_designs() <= 16_384:
                t = time.perf_counter()
                c = certified_valid_minimum(inst, form)
                rec["valid_only_certificate"] = {"seconds": time.perf_counter() - t,
                                                 **{k: c.get(k) for k in ("certified", "objective", "lam_one", "n_valid") if k in c}}
            entry["qubo_minimum"][form.name] = rec
            print(f"exact {size}b {form.name}: gurobi QUBO {rec.get('status')} certified={rec.get('certified')} "
                  f"gap={rec.get('gap')} in {rec['seconds']:.1f}s", flush=True)
        out[f"{size}b"] = entry
    return out


def embedding_probe() -> dict:
    import dwave_networkx as dnx
    import minorminer
    import networkx as nx
    from minorminer import busclique

    graphs = {"pegasus_p16": dnx.pegasus_graph(16), "zephyr_z12_t4": dnx.zephyr_graph(12, 4)}
    out = {"graphs": {k: {"qubits": g.number_of_nodes(), "couplers": g.number_of_edges()} for k, g in graphs.items()},
           "clique": {}, "heuristic": {}}
    sizes = {}
    for size in TM.PILOTS:
        inst = TM.load_pilot(size, "medium")
        for kind in ("Q1", "Q2", "Q4"):
            bqm = build_bqm(inst, TM.formulation(kind, inst, 1000.0, 8))
            sizes[f"{size}b,{kind}"] = bqm
    for gname, G in graphs.items():
        for key, bqm in sizes.items():
            n = bqm.num_variables
            rec = {"variables": n}
            for attempt in ("first", "second"):
                t = time.perf_counter()
                emb = busclique.find_clique_embedding(n, G)
                rec[f"{attempt}_seconds"] = time.perf_counter() - t
            if emb:
                chains = [len(c) for c in emb.values()]
                rec.update({"embedded": True, "physical_qubits": int(sum(chains)),
                            "mean_chain": float(np.mean(chains)), "max_chain": int(max(chains))})
            else:
                rec["embedded"] = False
            out["clique"][f"{gname},{key}"] = rec
            print(f"clique {gname} {key}: n={n} embedded={rec['embedded']} "
                  + (f"qubits={rec.get('physical_qubits')} max chain={rec.get('max_chain')}" if rec["embedded"] else ""), flush=True)
    # Heuristic embedding of the actual (essentially complete) source graphs, small pilots only.
    for key in ("9b,Q4", "14b,Q4"):
        bqm = sizes[key]
        src = nx.Graph()
        src.add_nodes_from(range(bqm.num_variables))
        index = {v: i for i, v in enumerate(bqm.variables)}
        src.add_edges_from((index[u], index[v]) for (u, v) in bqm.quadratic)
        for gname, G in graphs.items():
            for seed in EMBED_SEEDS:
                t = time.perf_counter()
                emb = minorminer.find_embedding(src, G, random_seed=seed, timeout=EMBED_TIMEOUT)
                sec = time.perf_counter() - t
                rec = {"seconds": sec, "embedded": bool(emb)}
                if emb:
                    chains = [len(c) for c in emb.values()]
                    rec.update({"physical_qubits": int(sum(chains)), "mean_chain": float(np.mean(chains)), "max_chain": int(max(chains))})
                out["heuristic"][f"{gname},{key},seed={seed}"] = rec
                print(f"heuristic {gname} {key} seed {seed}: {rec}", flush=True)
    return out


def controls_microbench(n_designs: int = 100_000, reps: int = 5) -> dict:
    """Primitive costs for the two controls, which are not implemented yet. Their run costs in
    the budget are extrapolated from these primitives and are labelled as such.

    random: score n_designs uniformly random valid designs (vectorized z and mass, feasibility).
    move: evaluate every single-bar size change of one design incrementally (one local-search step).
    """
    out = {}
    rng = np.random.default_rng(TM.TIMING_SEED_BASE + 500)
    for size in TM.PILOTS:
        inst = TM.load_pilot(size, "medium")
        rows = np.arange(inst.truss.n_bars)
        adm = inst.admissible
        ts = []
        for _ in range(reps + 1):
            t = time.perf_counter()
            d = np.stack([a[rng.integers(0, len(a), n_designs)] for a in adm], axis=1)
            z = inst.a[rows, d].sum(axis=1)
            m = inst.mcoef[rows, d].sum(axis=1)
            ok = (z >= inst.lower) & (z <= inst.upper)
            _ = m[ok].min() if ok.any() else None
            ts.append(time.perf_counter() - t)
        design = np.array([a[0] for a in adm])
        z0 = inst.a[rows, design].sum()
        m0 = inst.mcoef[rows, design].sum()
        cand = [(i, int(k)) for i, a in enumerate(adm) for k in a if k != design[i]]
        ci = np.array([c[0] for c in cand]); ck = np.array([c[1] for c in cand])
        mv = []
        for _ in range(reps * 20 + 1):
            t = time.perf_counter()
            dz = inst.a[ci, ck] - inst.a[ci, design[ci]]
            dm = inst.mcoef[ci, ck] - inst.mcoef[ci, design[ci]]
            znew = z0 + dz
            pen = np.maximum(inst.lower - znew, 0) + np.maximum(znew - inst.upper, 0)
            _ = int(np.argmin((m0 + dm) / 1.0 + 1e3 * pen))
            mv.append(time.perf_counter() - t)
        out[f"{size}b"] = {"random_designs": n_designs, "random_seconds": TM.summarize(ts[1:]),
                           "moves_per_step": len(cand), "step_seconds": TM.summarize(mv[1:])}
        print(f"controls {size}b: random {n_designs} designs {np.median(ts[1:]):.3f}s, local step {np.median(mv[1:])*1e6:.1f} us", flush=True)
    return out


def miqp_probe() -> dict:
    """Cost of certifying the encoded minimum by convex MIQP (one Gurobi thread), at the slack bits
    the precision rule gives for g = 0.001. Records whether each encoded minimum is feasible: an
    exact property of the encoded model on pilots, reported as a finding and used for no tuning."""
    import budget_report as B

    out = {}
    for size in TM.PILOTS:
        for level in ("easy", "medium", "hard"):
            inst = TM.load_pilot(size, level)
            for lam in (1000.0, 1e5):
                for kind in ("Q1", "Q2", "Q3", "Q4"):
                    bits = B.required_bits(0.001, lam if kind != "Q2" else lam / 2, "Q4" if kind != "Q2" else "Q2")
                    form = TM.formulation(kind, inst, lam, bits)
                    t = time.perf_counter()
                    r = encoded_minimum_miqp(inst, form, threads=1)
                    out[f"{size}b,{level},{form.name},lam={lam:g}"] = {
                        "seconds": time.perf_counter() - t, "bits": bits if kind in ("Q2", "Q4") else None,
                        "certified": r["certified"], "status": r["status"], "feasible": r["feasible"]}
            print(f"miqp {size}b {level} done", flush=True)
    return out


def main():
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="*", default=["controls", "exact", "miqp", "embedding"])
    args = ap.parse_args()
    path = ROOT / "results" / "timing" / "exact_and_embedding_probe.json"
    report = json.loads(path.read_text()) if path.exists() else {}
    report.update({"hardware": TM.hardware_info(), "qubo_time_limit": QUBO_TIME_LIMIT, "embed_timeout": EMBED_TIMEOUT,
                   "note": "Pilot geometries only. Embedding results are topology-graph estimates, not device runs. "
                           "Gurobi runs with its default thread count (all cores)."})
    parts = {"controls": controls_microbench, "exact": exact_probe, "miqp": miqp_probe, "embedding": embedding_probe}
    for name in args.parts:
        report[name] = parts[name]()
    path.write_text(json.dumps(report, indent=1) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
