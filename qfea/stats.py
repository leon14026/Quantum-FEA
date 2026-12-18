"""Inference across geometries for the primary contrasts (configs/experiment-v1.0-rc1.json,
"statistics"). Written for the review of PR #3, item 1; exercised only on synthetic data here.

The 60 core instances are 20 geometries x 3 targets, so targets of one geometry are not
independent. Everything below treats the geometry as the unit of resampling and testing:

  - per instance (geometry, target), the paired difference d = mean over replicates r of
    success_A[r] - success_B[r]; replicate r of both methods is one pair;
  - targets whose engineering optimum or encoded-minimum attribution is unresolved get weight 0
    and are listed; every resolved target gets weight 1, so the estimand is the mean paired
    difference over resolved instances, D = sum_g S_g / sum_g n_g, with S_g the sum of the
    geometry's resolved differences and n_g their number;
  - confidence interval: stratified cluster bootstrap. Within each size, draw that size's
    geometry IDs with replacement (five of five) and carry every resolved target, both methods
    and every replicate of a drawn geometry together; 95% percentile interval;
  - p-value: exact two-sided cluster sign-flip test. Under the null that the two method labels
    are exchangeable within each geometry, every geometry sum S_g is symmetric about 0, so all
    2^G sign patterns of (S_1, ..., S_G) are equally likely; p = share of patterns with
    |D| >= |D_observed|. With G = 20 the 1,048,576 patterns are enumerated exactly;
  - Holm step-down adjustment over the six primary contrasts;
  - effect sizes in absolute percentage points; statistical significance (Holm-adjusted p <=
    alpha) and practical significance (relative to the 5-point reference) are reported side by
    side and never merged (contrast_report, family_report).
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np

BOOTSTRAP_STREAM = 80_000
EXACT_FLIP_LIMIT = 22  # enumerate every sign pattern up to this many geometries


# ---------------------------------------------------------------------- per-instance differences
def paired_differences(rows, method_a: str, method_b: str) -> dict:
    """rows: dicts with size, geometry, level, method, replicate and success (a run with no
    result is a failure, success False). Returns {(size, geometry, level): d}. Every replicate
    must be present for both methods (pairs are never broken or imputed)."""
    by = defaultdict(dict)
    for r in rows:
        if r["method"] in (method_a, method_b):
            key = (r["size"], r["geometry"], r["level"])
            slot = by[key].setdefault(r["method"], {})
            if r["replicate"] in slot:
                raise ValueError(f"duplicate replicate {r['replicate']} for {key} {r['method']}")
            slot[r["replicate"]] = bool(r["success"])
    out = {}
    for key, m in by.items():
        a, b = m.get(method_a, {}), m.get(method_b, {})
        if set(a) != set(b) or not a:
            raise ValueError(f"unpaired replicates for {key}: {sorted(set(a) ^ set(b))}")
        reps = sorted(a)
        out[key] = float(np.mean([a[r] - b[r] for r in reps]))
    return out


def cluster_sums(diffs: dict, resolved: dict | None = None) -> dict:
    """Per geometry (size, geometry): (S_g, n_g) over resolved targets. resolved maps
    (size, geometry, level) -> bool; missing keys count as resolved. Geometries whose targets
    are all unresolved stay in the table with (0, 0) so they are still drawn."""
    out = {}
    for (size, geom, level), d in diffs.items():
        s, n = out.get((size, geom), (0.0, 0))
        if resolved is None or resolved.get((size, geom, level), True):
            s, n = s + d, n + 1
        out[(size, geom)] = (s, n)
    return out


def estimate(sums: dict) -> float:
    n = sum(v[1] for v in sums.values())
    if n == 0:
        raise ValueError("no resolved instances")
    return sum(v[0] for v in sums.values()) / n


# ---------------------------------------------------------------------- bootstrap
def draw_geometries(sums: dict, rng) -> list:
    """One stratified cluster resample: for each size, as many geometry IDs as that size has,
    drawn with replacement. Returns the drawn (size, geometry) keys (repeats allowed)."""
    by_size = defaultdict(list)
    for key in sorted(sums):
        by_size[key[0]].append(key)
    drawn = []
    for size in sorted(by_size):
        keys = by_size[size]
        idx = rng.integers(0, len(keys), len(keys))
        drawn.extend(keys[i] for i in idx)
    return drawn


def expand_resample(rows, drawn: list) -> list:
    """The resampled data set: every row of each drawn geometry, relabelled with the draw's
    position so a geometry drawn twice becomes two clusters. Used to check that clusters and
    method pairs survive resampling."""
    by_geom = defaultdict(list)
    for r in rows:
        by_geom[(r["size"], r["geometry"])].append(r)
    out = []
    for pos, key in enumerate(drawn):
        for r in by_geom[key]:
            out.append({**r, "cluster": pos, "source_geometry": r["geometry"], "geometry": f"{r['geometry']}#{pos}"})
    return out


def bootstrap(sums: dict, n_resamples: int = 10_000, seed=(BOOTSTRAP_STREAM, 0), level: float = 0.95) -> dict:
    """Stratified cluster bootstrap of D. seed: SeedSequence entropy (stream, contrast index)."""
    rng = np.random.default_rng(np.random.SeedSequence(list(seed)))
    keys = sorted(sums)
    pos = {k: i for i, k in enumerate(keys)}
    S = np.array([sums[k][0] for k in keys])
    N = np.array([sums[k][1] for k in keys], dtype=float)
    draws = np.empty(n_resamples)
    empty = 0
    for b in range(n_resamples):
        idx = [pos[k] for k in draw_geometries(sums, rng)]
        n = N[idx].sum()
        if n == 0:
            empty += 1
            draws[b] = np.nan
            continue
        draws[b] = S[idx].sum() / n
    ok = draws[~np.isnan(draws)]
    lo, hi = np.percentile(ok, [50 * (1 - level), 50 * (1 + level)])
    return {"estimate": estimate(sums), "ci": (float(lo), float(hi)), "level": level,
            "n_resamples": n_resamples, "empty_resamples": empty, "draws": draws}


# ---------------------------------------------------------------------- test and multiplicity
def sign_flip_pvalue(sums: dict, n_monte_carlo: int = 200_000, seed=(BOOTSTRAP_STREAM, 999)) -> dict:
    """Two-sided cluster sign-flip p-value for D. Exact (all 2^G patterns) for G up to
    EXACT_FLIP_LIMIT geometries; Monte Carlo with the observed pattern included otherwise."""
    keys = sorted(sums)
    S = np.array([sums[k][0] for k in keys])
    n = sum(sums[k][1] for k in keys)
    if n == 0:
        raise ValueError("no resolved instances")
    obs = abs(S.sum())
    tol = 1e-12 * max(1.0, obs)
    G = len(S)
    if G <= EXACT_FLIP_LIMIT:
        count, total = 0, 1 << G
        shifts = np.arange(G, dtype=np.uint64)
        chunk = 1 << 16
        for start in range(0, total, chunk):
            ints = np.arange(start, min(start + chunk, total), dtype=np.uint64)
            signs = 1.0 - 2.0 * ((ints[:, None] >> shifts) & np.uint64(1)).astype(float)
            count += int(np.count_nonzero(np.abs(signs @ S) >= obs - tol))
        return {"p": count / total, "method": "exact", "patterns": total, "D": S.sum() / n}
    rng = np.random.default_rng(np.random.SeedSequence(list(seed)))
    signs = rng.choice([-1.0, 1.0], size=(n_monte_carlo, G))
    count = int(np.count_nonzero(np.abs(signs @ S) >= obs - tol))
    return {"p": (count + 1) / (n_monte_carlo + 1), "method": "monte carlo", "patterns": n_monte_carlo, "D": S.sum() / n}


def holm(pvalues: dict) -> dict:
    """Holm step-down adjusted p-values (family-wise error control)."""
    items = sorted(pvalues.items(), key=lambda kv: kv[1])
    m = len(items)
    adj, running = {}, 0.0
    for i, (name, p) in enumerate(items):
        running = max(running, min(1.0, (m - i) * p))
        adj[name] = running
    return adj


# ---------------------------------------------------------------------- reporting (Decision 11)
PRACTICAL_PP = 5.0  # practical-significance reference, absolute percentage points
ALPHA = 0.05


def practical_class(ci_pp: tuple, threshold_pp: float = PRACTICAL_PP) -> str:
    """Where the 95% interval sits relative to +/- threshold (percentage points)."""
    lo, hi = ci_pp
    if lo > threshold_pp:
        return "practically meaningful: above +threshold"
    if hi < -threshold_pp:
        return "practically meaningful: below -threshold"
    if -threshold_pp < lo and hi < threshold_pp:
        return "practically negligible: inside +/-threshold"
    return "inconclusive relative to the practical threshold"


def contrast_report(sums: dict, n_resamples: int = 10_000, seed=(BOOTSTRAP_STREAM, 0), threshold_pp: float = PRACTICAL_PP) -> dict:
    """One primary contrast: estimate and 95% interval in percentage points, exact sign-flip p,
    and the practical classification. Holm adjustment is applied across the family."""
    b = bootstrap(sums, n_resamples=n_resamples, seed=seed)
    p = sign_flip_pvalue(sums)
    ci = (100 * b["ci"][0], 100 * b["ci"][1])
    return {"estimate_pp": 100 * b["estimate"], "ci95_pp": ci, "p_raw": p["p"], "test": p["method"],
            "patterns": p["patterns"], "n_resamples": n_resamples, "practical": practical_class(ci, threshold_pp),
            "practical_threshold_pp": threshold_pp,
            "distance_to_threshold_pp": {"lower_ci_minus_threshold": ci[0] - threshold_pp,
                                         "upper_ci_plus_threshold": ci[1] + threshold_pp},
            "n_resolved_instances": sum(v[1] for v in sums.values()), "n_geometries": len(sums)}


def family_report(contrasts: dict, alpha: float = ALPHA, **kw) -> dict:
    """contrasts: name -> cluster sums. Seeds: contrast i uses SeedSequence([80000, i])."""
    reports = {name: contrast_report(s, seed=(BOOTSTRAP_STREAM, i), **kw) for i, (name, s) in enumerate(sorted(contrasts.items()))}
    adj = holm({k: v["p_raw"] for k, v in reports.items()})
    for k, v in reports.items():
        v["p_holm"] = adj[k]
        v["statistically_significant"] = bool(adj[k] <= alpha)
    return {"alpha": alpha, "correction": "Holm step-down", "contrasts": reports,
            "note": "statistical and practical significance are reported separately; every difference is retained"}
