"""Classical controls (Decisions 3 and 4 of configs/experiment-v1.0-rc2.json).

Both controls work directly on the engineering problem: every candidate is an admissible design
(one size per bar, from the frozen screened catalogue), scored by exact stiffness feasibility and
mass. Nothing is repaired and nothing uses the QUBO.

Random sampling (Decision 3)
    One random sequence per run. Design j picks, for every bar i, admissible size
    floor(u_ij * n_i) with u_ij uniform on [0, 1) from numpy's default PCG64 generator, drawn
    row by row (one 64-bit draw per entry, so the sequence does not depend on the chunk size).
    The best feasible design is recorded after the first 100 designs and after all 100,000:
    the two checkpoints share the same sequence, so the 100-design result is a prefix of the
    100,000-design result (success at 100 implies success at 100,000; they are not independent).

Local search (Decision 4)
    Objective: lexicographic (v, m), v = band violation max(0, l - z, z - u) and m = mass; a
    design with smaller v is always better, and among equal v the lighter is better. This is the
    exact (infinite-weight) penalty form: no penalty parameter to tune.
    Neighbourhood: every single-member size change, i.e. each bar i to each other admissible size
    (sum_i (n_i - 1) neighbours).
    Move: steepest improvement. All neighbours are evaluated and the best is taken if it is
    strictly better than the current design; ties between neighbours go to the lowest bar index,
    then the smallest catalogue index.
    Stopping: a restart ends at a local optimum (no strictly better neighbour) or after
    max_steps moves (recorded as incomplete; strict improvement guarantees termination anyway).
    Restarts: independent, each from a uniform random admissible design drawn from its own
    generator, SeedSequence([run_seed, restart]).
    Budget: either a fixed number of restarts (A: 100) or a fixed number of objective
    evaluations (B: runtime-matched; qfea.runtime_match turns the matched wall time into an
    evaluation count before evaluation). A step runs only if its whole neighbourhood fits in the
    remaining evaluations; the restart cut short this way is recorded as incomplete, and its
    candidates still count.
    Evaluations: one per design scored (the start of a restart and each neighbour).
    Best design: the lightest exactly feasible design among ALL evaluated candidates, including
    neighbours that were never moved to.

Feasibility is always confirmed with the exact band test of qfea.exact.validate_design before a
design is reported; vectorized arithmetic only proposes candidates.
"""

from __future__ import annotations

import time

import numpy as np

from .exact import validate_design
from .problem import Instance

EDGE_TOL = 1e-12  # widen the band this much when proposing candidates; the exact test decides
EXACT_REL = 1e-9  # the project's exact-optimum convention


class _Tables:
    """Per-bar admissible sizes with their z and mass contributions, padded into matrices."""

    def __init__(self, inst: Instance):
        self.inst = inst
        self.n = inst.truss.n_bars
        self.sizes = [np.asarray(a, dtype=int) for a in inst.admissible]
        self.counts = np.array([len(a) for a in self.sizes])
        w = int(self.counts.max())
        self.size_idx = np.zeros((self.n, w), dtype=int)
        self.za = np.zeros((self.n, w))
        self.ma = np.zeros((self.n, w))
        for i, adm in enumerate(self.sizes):
            self.size_idx[i, : len(adm)] = adm
            self.za[i, : len(adm)] = inst.a[i, adm]
            self.ma[i, : len(adm)] = inst.mcoef[i, adm]
        self.lower, self.upper = inst.lower, inst.upper

    def positions_from_uniform(self, u: np.ndarray) -> np.ndarray:
        pos = np.floor(u * self.counts[None, :]).astype(int)
        return np.minimum(pos, self.counts[None, :] - 1)

    def design(self, pos) -> tuple:
        return tuple(int(self.size_idx[i, p]) for i, p in enumerate(pos))


def _confirm(inst: Instance, design: tuple) -> dict | None:
    v = validate_design(inst, design)
    return v if v["valid"] and v["feasible"] else None


def _score(mass: float | None, m_opt: float | None, thresholds) -> dict:
    if mass is None or m_opt is None:
        return {}
    gap = (mass - m_opt) / m_opt
    out = {"mass_gap": gap, "success": {str(t): bool(gap <= t + 1e-12) for t in thresholds},
           "exact_optimum": bool(abs(mass - m_opt) <= EXACT_REL * m_opt)}
    return out


# ---------------------------------------------------------------------- random sampling
def random_sampling(inst: Instance, seed: int, checkpoints=(100, 100_000), chunk: int = 4096,
                    m_opt: float | None = None, thresholds=(0.005, 0.01, 0.02)) -> dict:
    """Uniform random admissible designs with the best feasible design at each checkpoint."""
    checkpoints = sorted(int(c) for c in checkpoints)
    if not checkpoints or checkpoints[0] < 1:
        raise ValueError("checkpoints must be positive")
    tab = _Tables(inst)
    rng = np.random.default_rng(seed)
    total = checkpoints[-1]
    t0, c0 = time.perf_counter(), time.process_time()
    best = None  # (mass, index, design, validation)
    n_feasible = 0
    done = 0
    results = []
    rows = np.arange(tab.n)
    next_cp = 0
    while done < total:
        # never let a chunk cross a checkpoint, so each checkpoint sees exactly its prefix
        take = min(chunk, total - done, checkpoints[next_cp] - done)
        u = rng.random((take, tab.n))
        pos = tab.positions_from_uniform(u)
        z = tab.za[rows[None, :], pos].sum(axis=1)
        m = tab.ma[rows[None, :], pos].sum(axis=1)
        cand = (z >= tab.lower - EDGE_TOL) & (z <= tab.upper + EDGE_TOL)
        idx = np.nonzero(cand)[0]
        # exact confirmation, lightest first; count feasibility exactly for the candidates
        for j in idx[np.lexsort((idx, m[idx]))]:
            d = tab.design(pos[j])
            v = _confirm(inst, d)
            if v is None:
                continue
            n_feasible += 1
            key = (v["mass"], done + int(j))
            if best is None or key < (best[0], best[1]):
                best = (v["mass"], done + int(j), d, v)
        done += take
        if done == checkpoints[next_cp]:
            rec = {"designs": done, "n_feasible": n_feasible, "feasible_rate": n_feasible / done,
                   "seconds": time.perf_counter() - t0, "cpu_seconds": time.process_time() - c0,
                   "best": None}
            if best is not None:
                rec["best"] = {"design": list(best[2]), "index": best[1], "mass": best[0], "z": best[3]["z"],
                               "stiffness_error": 1.0 / best[3]["z"] - 1.0, **_score(best[0], m_opt, thresholds)}
            results.append(rec)
            next_cp += 1
    return {"control": "random_sampling", "seed": int(seed), "checkpoints": results,
            "dependence": "checkpoints share one random sequence; each earlier checkpoint is a prefix of the later"}


# ---------------------------------------------------------------------- local search
def _violation(z, lower, upper):
    return np.maximum(0.0, np.maximum(lower - z, z - upper))


def local_search(inst: Instance, seed: int, restarts: int | None = 100, max_evaluations: int | None = None,
                 max_steps: int | None = None, m_opt: float | None = None, thresholds=(0.005, 0.01, 0.02),
                 trace: bool = False) -> dict:
    """Steepest-improvement single-member local search with independent restarts.

    Give exactly one budget: restarts (fixed-budget mode A) or max_evaluations (matched mode B).
    trace=True also returns every evaluated candidate (tests on small instances only)."""
    if (restarts is None) == (max_evaluations is None):
        raise ValueError("give exactly one of restarts or max_evaluations")
    tab = _Tables(inst)
    n, lower, upper = tab.n, tab.lower, tab.upper
    max_steps = max_steps or 50 * int(tab.counts.sum())
    # neighbour list in tie-break order: bar index, then catalogue index
    nb_bar, nb_pos = [], []
    for i in range(n):
        order = np.argsort(tab.size_idx[i, : tab.counts[i]], kind="stable")
        for p in order:
            nb_bar.append(i)
            nb_pos.append(int(p))
    nb_bar, nb_pos = np.array(nb_bar), np.array(nb_pos)
    n_nb = len(nb_bar) - n  # each bar's current size is excluded
    rows = np.arange(n)
    t0, c0 = time.perf_counter(), time.process_time()
    evals = 0
    best = None  # (mass, design, validation)
    restart_log = []
    traced = [] if trace else None
    r = 0
    while True:
        if restarts is not None and r >= restarts:
            break
        if max_evaluations is not None and max_evaluations - evals < 1:
            break
        rng = np.random.default_rng(np.random.SeedSequence([int(seed), r]))
        pos = tab.positions_from_uniform(rng.random((1, n)))[0]
        evals += 1
        steps, complete, improved_best = 0, False, False

        def offer(cpos, cz, cm):
            nonlocal best, improved_best
            if lower - EDGE_TOL <= cz <= upper + EDGE_TOL and (best is None or cm < best[0] + 1e-15 * max(1.0, cm)):
                d = tab.design(cpos)
                v = _confirm(inst, d)
                if v is not None and (best is None or (v["mass"], d) < (best[0], tuple(best[1]))):
                    best = (v["mass"], d, v)
                    improved_best = True

        z = float(tab.za[rows, pos].sum())
        m = float(tab.ma[rows, pos].sum())
        offer(pos, z, m)
        if trace:
            traced.append(tab.design(pos))
        while True:
            if max_evaluations is not None and max_evaluations - evals < n_nb:
                break  # the next full neighbourhood does not fit: restart cut short
            if steps >= max_steps:
                break
            cur = pos[nb_bar]
            mask = nb_pos != cur  # exclude "change to the same size"
            bars, ps = nb_bar[mask], nb_pos[mask]
            zn = z - tab.za[bars, pos[bars]] + tab.za[bars, ps]
            mn = m - tab.ma[bars, pos[bars]] + tab.ma[bars, ps]
            evals += len(bars)
            if trace:
                for bb, pp in zip(bars, ps):
                    cp = pos.copy()
                    cp[bb] = pp
                    traced.append(tab.design(cp))
            vn = _violation(zn, lower, upper)
            # every evaluated neighbour may be the lightest feasible design seen so far
            feas = np.nonzero((zn >= lower - EDGE_TOL) & (zn <= upper + EDGE_TOL))[0]
            if len(feas):
                j = feas[np.argmin(mn[feas])]
                cpos = pos.copy()
                cpos[bars[j]] = ps[j]
                offer(cpos, float(zn[j]), float(mn[j]))
            # steepest strict improvement in (violation, mass); lexsort keeps tie-break order
            order = np.lexsort((np.arange(len(bars)), mn, vn))
            k = order[0]
            vc = float(_violation(np.array([z]), lower, upper)[0])
            if (vn[k], mn[k]) < (vc, m):
                pos = pos.copy()
                pos[bars[k]] = ps[k]
                z = float(tab.za[rows, pos].sum())  # recompute exactly: no drift along the path
                m = float(tab.ma[rows, pos].sum())
                steps += 1
            else:
                complete = True
                break
        restart_log.append({"restart": r, "steps": steps, "complete": complete, "improved_best": improved_best,
                            "final": tab.design(pos) if trace else None})
        if not complete and max_evaluations is None:
            pass  # max_steps reached in fixed mode: recorded as incomplete
        r += 1
        if max_evaluations is not None and not complete:
            break  # budget exhausted inside this restart
    out = {"control": "local_search", "mode": "fixed restarts" if restarts is not None else "matched evaluations",
           "seed": int(seed), "restarts_started": r,
           "restarts_complete": sum(x["complete"] for x in restart_log),
           "restarts_incomplete": sum(not x["complete"] for x in restart_log),
           "evaluations": evals, "evaluation_budget": max_evaluations, "neighbourhood_size": n_nb,
           "seconds": time.perf_counter() - t0, "cpu_seconds": time.process_time() - c0,
           "steps_total": sum(x["steps"] for x in restart_log), "best": None}
    if best is not None:
        out["best"] = {"design": list(best[1]), "mass": best[0], "z": best[2]["z"],
                       "stiffness_error": 1.0 / best[2]["z"] - 1.0, **_score(best[0], m_opt, thresholds)}
    if trace:
        out["trace"] = traced
        out["restart_log"] = restart_log
    return out
