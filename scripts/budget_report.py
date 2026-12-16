"""Computational budget for the planned experiment, from the timing pilot's measurements.

Inputs: results/timing/timing_pilot.json (measured), results/timing/exact_and_embedding_probe.json
(measured), configs/experiment-v1.0-rc1.json (run counts and settings, proposed).
Output: results/timing/budget.json and figures under docs/figures/.

Everything measured is kept apart from everything extrapolated:
  - per-run costs at the planned settings (100 reads x 1000 sweeps) are MEASURED on the pilot of
    the same size, for every formulation and solver;
  - costs at other reads, sweeps, slack bits and Trotter numbers are EXTRAPOLATED with ratios
    fitted on the scaling, bits and trotter plans; the fit is checked on cells it was not fitted on;
  - control costs (random sampling, local search) are EXTRAPOLATED from measured primitives,
    since the controls are not implemented yet;
  - parallel throughput beyond this machine's two cores is an ASSUMPTION, stated per scenario;
  - run time depends on the penalty weights (measured by the interleaved check on the 44-bar
    pilot): optimistic uses the ratio for lam_one by the proposed rule at lam = 1000, expected the
    timing configuration itself, conservative the slowest weight arm (lam = 1e5);
  - the same configuration measured in different sessions differed by up to about 1.5x (shared
    cloud machine); the expected and conservative scenarios scale the core costs by the median and
    largest between-session ratio observed (MEASURED drift, applied as an ASSUMED future drift).
Evaluation instances of a size are costed with that size's pilot (same grid, same model size).
Encoded minima are costed with the convex-MIQP certifier (measured on the pilots); the unrestricted
BQP route is kept only as evidence that it does not scale.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qfea.timing import PILOTS

TIMING = ROOT / "results" / "timing" / "timing_pilot.json"
PROBE = ROOT / "results" / "timing" / "exact_and_embedding_probe.json"
CONFIG = ROOT / "configs" / "experiment-v1.0-rc1.json"
OUT = ROOT / "results" / "timing" / "budget.json"
FIGS = ROOT / "docs" / "figures"
SIZES = tuple(PILOTS)
KINDS = ("Q1", "Q2", "Q3", "Q4")
SOLVERS = ("SA", "SQA")
WIDTH = 1 / 0.9 - 1 / 1.1  # u - l at t = 0.10

SCENARIOS = {
    "optimistic": {"timing_stat": "median", "overhead": 1.05, "sweeps": 1000, "drift": "none", "weights": "rule",
                   "efficiency": {"2": "measured", "4": 0.85, "8": 0.8}},
    "expected": {"timing_stat": "q3", "overhead": 1.25, "sweeps": 1000, "drift": "median", "weights": "timing",
                 "efficiency": {"2": "measured x 0.95", "4": 0.75, "8": 0.7}},
    "conservative": {"timing_stat": "max", "overhead": 1.5, "sweeps": 1000, "drift": "max", "weights": "max",
                     "efficiency": {"2": "measured x 0.85", "4": 0.6, "8": 0.55}},
}


def required_bits(g: float, lam: float, kind: str, max_bits: int = 16) -> int:
    factor = 4.0 if kind == "Q4" else 2.0
    for b in range(1, max_bits + 1):
        d = WIDTH / (2**b - 1)
        if lam * d * d / factor <= 0.1 * g:
            return b
    return max_bits


# ---------------------------------------------------------------------- measured tables
def load_cells(timing: dict) -> list[dict]:
    rows = []
    for grp in timing["groups"]:
        for res in grp["results"]:
            c = res["cell"]
            runs = [r for r in res["runs"] if not r["warmup"]]
            rows.append({**c, "stats": res["build"]["stats"], "build_seconds": res["build"]["seconds"],
                         "build_heap_mb": res["build"]["python_heap_peak_mb"], "runs": runs,
                         "group_peak_rss_mb": grp["rss_mb"]["peak"]})
    return rows


def stat(values, which: str) -> float:
    v = np.asarray(values, float)
    return float({"median": np.median, "q3": lambda x: np.percentile(x, 75), "max": np.max, "min": np.min}[which](v))


def core_table(cells, which: str) -> dict:
    """Measured end-to-end run seconds at 100 x 1000, per (size, solver, kind), pooled over the
    three levels and the repeated runs."""
    out = {}
    for size in SIZES:
        for solver in SOLVERS:
            for kind in KINDS:
                vals = [r["run_total"] for c in cells if c["plan"] == "core" and c["size"] == size
                        and c["solver"] == solver and c["kind"] == kind for r in c["runs"]]
                out[(size, solver, kind)] = stat(vals, which)
    return out


def fit_scaling(cells) -> dict:
    """Per (size, solver): least-squares fit of median run seconds = a + b*R*S + c*R on the
    scaling plan (9 and 44 bars). Also returns the fit's worst relative error on its own cells."""
    fits = {}
    for size in (9, 44):
        for solver in SOLVERS:
            pts = [(c["reads"], c["sweeps"], np.median([r["run_total"] for r in c["runs"]]))
                   for c in cells if c["plan"] == "scaling" and c["size"] == size and c["solver"] == solver]
            if not pts:
                continue
            A = np.array([[1.0, R * S, R] for R, S, _ in pts])
            y = np.array([t for *_, t in pts])
            w = 1 / y  # relative least squares
            coef, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
            pred = A @ coef
            fits[(size, solver)] = {"a": float(coef[0]), "b": float(coef[1]), "c": float(coef[2]),
                                    "max_rel_error": float(np.max(np.abs(pred / y - 1))), "points": len(pts)}
    return fits


def settings_ratio(fits, size: int, solver: str, reads: int, sweeps: int) -> float:
    """Run-time ratio between (reads, sweeps) and the planned 100 x 1000, from the scaling fit
    of the nearest fitted size (9 for 9/14 bars, 44 for 27/44 bars)."""
    f = fits[(9 if size <= 14 else 44, solver)]
    t = lambda R, S: f["a"] + f["b"] * R * S + f["c"] * R
    return t(reads, sweeps) / t(100, 1000)


def bits_ratio(cells, size: int, solver: str, kind: str, bits: int) -> float:
    """Run-time ratio between `bits` and 8 slack bits, interpolated on the bits plan (9 and 44 bars;
    the nearest is used). Q1 and Q3 have no slack: ratio 1."""
    if kind in ("Q1", "Q3"):
        return 1.0
    ref = 9 if size <= 14 else 44
    pts = {c["bits"]: np.median([r["run_total"] for r in c["runs"]]) for c in cells
           if c["plan"] == "bits" and c["size"] == ref and c["solver"] == solver and c["kind"] == kind}
    bs = sorted(pts)
    return float(np.interp(bits, bs, [pts[b] for b in bs]) / np.interp(8, bs, [pts[b] for b in bs]))


def build_seconds(cells, size: int, kind: str, which: str) -> float:
    vals = [t for c in cells if c["plan"] == "core" and c["size"] == size and c["kind"] == kind for t in c["build_seconds"]]
    return stat(vals, which)


def session_drift(cells, timing) -> dict:
    """Between-session variation: the 100 x 1000, B = 8, lam = 1000 configuration of a given
    (size, solver, kind, level) was measured again in later plans. Ratio of each later session's
    median to the core session's median."""
    key = lambda c: (c["size"], c["solver"], c["kind"], c["level"], c["reads"], c["sweeps"], c["bits"],
                     c["lam_target"], c.get("trotter", 8), c.get("threads", 1))
    core = {key(c): np.median([r["run_total"] for r in c["runs"]]) for c in cells if c["plan"] == "core"}
    pairs = []
    for c in cells:
        if c["plan"] != "core" and key(c) in core:
            pairs.append({"plan": c["plan"], "config": f"{c['size']}b {c['solver']} {c['kind']} {c['level']}",
                          "ratio": float(np.median([r["run_total"] for r in c["runs"]]) / core[key(c)])})
    for blk in timing.get("interleaved") or []:  # the lam = 1000 arm of the interleaved check
        k = (blk["size"], blk["solver"], blk["kind"], "medium", blk["reads"], blk["sweeps"], blk["bits"], 1000.0, 8, 1)
        if k in core and "1000" in blk["run_total"]:
            pairs.append({"plan": "interleaved", "config": f"{blk['size']}b {blk['solver']} {blk['kind']} medium",
                          "ratio": float(np.median(blk["run_total"]["1000"]) / core[k])})
    up = [max(1.0, p["ratio"]) for p in pairs]
    return {"pairs": pairs, "median_factor": float(np.median(up)) if up else 1.0, "max_factor": float(max(up)) if up else 1.0}


# ---------------------------------------------------------------------- budget
def annealer_seconds(cells, core, fits, size, solver, kind, sweeps=1000, bits=8, which="median"):
    t = core[(size, solver, kind)]
    if sweeps != 1000:
        t *= settings_ratio(fits, size, solver, 100, sweeps)
    if bits != 8:
        t *= bits_ratio(cells, size, solver, kind, bits)
    return t


GROUND = ROOT / "results" / "phase0" / "encoded_minima_pilot.json"


def miqp_seconds(probe, size: int, which: str) -> float:
    """Seconds to certify one model's minimum AND enumerate its ties (measured on the 540 pilot
    models of encoded_minima_pilot.json, two or more MIQP solves each); falls back to the probe's
    single-solve times if that file is absent."""
    if GROUND.exists():
        g = json.loads(GROUND.read_text())
        vals = [m["seconds"] for name, r in g["instances"].items() if name.startswith(f"{size}b-") for m in r["models"].values()]
        if vals:
            return stat(vals, which)
    vals = [v["seconds"] for k, v in probe["miqp"].items() if k.startswith(f"{size}b,")]
    return stat(vals, which)


def weight_factors(interleaved, mode: str) -> dict:
    """Per-solver run-time factor for the penalty weights, from the interleaved check."""
    out = {s: 1.0 for s in SOLVERS}
    for blk in interleaved or []:
        r = blk["ratio_to_1000"]
        out[blk["solver"]] = {"rule": r.get("1000,kappa=1.5", 1.0), "timing": 1.0, "max": max(r.values())}[mode]
    return out


def components(cells, probe, cfg, scen, drift: dict | None = None, interleaved=None) -> dict:
    which = scen["timing_stat"]
    sweeps = scen["sweeps"]
    factor = {"none": 1.0, "median": (drift or {}).get("median_factor", 1.0), "max": (drift or {}).get("max_factor", 1.0)}[scen.get("drift", "none")]
    wf = weight_factors(interleaved, scen.get("weights", "timing"))
    core = {k: v * factor * wf[k[1]] for k, v in core_table(cells, which).items()}
    fits = fit_scaling(cells)
    ex = cfg["experiments"]
    per_size_core = {9: 15, 14: 15, 27: 15, 44: 15}  # 5 geometries x 3 levels
    per_size_showcase = {9: 5, 14: 4, 27: 5, 44: 4}
    per_size_subset = {9: 3, 14: 3, 27: 3, 44: 3}  # sensitivity subset: one geometry per size x 3 levels
    g = cfg["formulations"]["slack_precision"]["g"]
    comp = {}
    models = {size: 0 for size in SIZES}  # distinct encoded models whose minimum is certified

    def anneal(counts_by_size, reps, kinds=KINDS, sweeps_=sweeps, bits_by_kind=None, solvers=SOLVERS, mult=1.0, new_models=True):
        total, runs = 0.0, 0
        for size, n_inst in counts_by_size.items():
            if new_models:
                models[size] += int(n_inst * len(kinds) * mult)
            for solver in solvers:
                for kind in kinds:
                    b = (bits_by_kind or {}).get(kind, 8)
                    total += n_inst * reps * mult * annealer_seconds(cells, core, fits, size, solver, kind, sweeps_, b, which)
                    runs += int(n_inst * reps * mult)
        return total, runs

    # Bits at a representative calibrated weight: lam = 1000 (Q4), lam/2 (Q2), at the proposed g.
    bits_rep = {"Q4": required_bits(g, 1000.0, "Q4"), "Q2": required_bits(g, 500.0, "Q2")}
    comp["core annealers (measured per-run costs)"] = anneal(per_size_core, ex["core"]["replicates"], bits_by_kind=bits_rep)

    # Controls: extrapolated from primitives (random: 1e5 designs; local search: 100 restarts x 2n steps).
    ctl = probe["controls"]
    tot, runs = 0.0, 0
    for size, n_inst in per_size_core.items():
        c = ctl[f"{size}b"]
        rnd = c["random_seconds"]["median" if which == "median" else "max"] * 1e5 / c["random_designs"]
        ls = 100 * 2 * size * c["step_seconds"]["median" if which == "median" else "max"]
        tot += n_inst * ex["core"]["replicates"] * (rnd + ls)
        runs += n_inst * ex["core"]["replicates"] * 2
    comp["core controls (extrapolated; controls not implemented)"] = (tot, runs)

    tot, runs = 0.0, 0
    for size, n_inst in per_size_showcase.items():
        models[size] += n_inst  # one (calibrated) formulation per showcase case
        for solver in SOLVERS:
            ks = [annealer_seconds(cells, core, fits, size, solver, k, sweeps, bits_rep.get(k, 8), which) for k in KINDS]
            pick = {"median": min, "q3": lambda xs: sum(xs) / len(xs), "max": max}[which]
            tot += n_inst * ex["showcase"]["replicates"] * pick(ks)
            runs += n_inst * ex["showcase"]["replicates"]
    comp["bone showcase (formulation unknown until calibration)"] = (tot, runs)

    # Calibration: pilots x levels x configs x seeds; Q2/Q4 bits follow the lam grid via the rule.
    cal = cfg["calibration"]
    tot, runs = 0.0, 0
    for size in SIZES:
        for solver in SOLVERS:
            for kind in KINDS:
                for lam in cal["lam_target_grid"]:
                    b = required_bits(g, lam if kind != "Q2" else lam / 2, "Q4" if kind != "Q2" else "Q2")
                    t = annealer_seconds(cells, core, fits, size, solver, kind, 1000, b, which)
                    n = 3 * 2 * cal["seeds_per_configuration_instance"]  # 3 levels x 2 (kappa or centre) x seeds
                    tot += n * t
                    runs += n
                    if solver == "SA":
                        models[size] += 3 * 2
    comp["calibration (pilots only)"] = (tot, runs)

    e = ex["penalty_sensitivity"]
    comp["penalty sensitivity"] = anneal(per_size_subset, e["seeds"], bits_by_kind=bits_rep, mult=len(e["multipliers"]))
    e = ex["slack_precision_sweep"]
    tot, runs = 0.0, 0
    for off in e["bit_offsets"]:
        t, r = anneal(per_size_subset, e["seeds"], kinds=("Q2", "Q4"),
                      bits_by_kind={k: max(1, v + off) for k, v in bits_rep.items()})
        tot += t
        runs += r
    comp["slack precision sweep"] = (tot, runs)
    e = ex["band_tolerance_sensitivity"]
    comp["band tolerance sensitivity"] = anneal(per_size_subset, e["seeds"], bits_by_kind=bits_rep, mult=len(e["tolerances"]))
    e = ex["q3_controls"]
    comp["Q3b control"] = anneal(per_size_subset, e["seeds"], kinds=("Q3",))
    e = ex["schedule_check"]
    comp["schedule check (4000 sweeps)"] = anneal(per_size_subset, e["seeds"], bits_by_kind=bits_rep, sweeps_=4000, new_models=False)
    e = ex["quantization_noise"]
    # Deterministic quantization: one model per setting, 15 sampling seeds. Noise: 3 independent
    # draws x 5 seeds per setting. Quantized or noisy models lose the structure the MIQP certifier
    # uses; their exact solves count separately below.
    comp["quantization and noise"] = anneal(per_size_subset, e["runs_per_instance_formulation_sampler"],
                                            bits_by_kind=bits_rep, new_models=False)

    # Engineering references, measured per size on the pilots: MILP lightest feasible design by
    # Gurobi and by CBC (cross-check), and the weight-needed descriptor for three formulations.
    exs = probe["exact"]
    tot = 0.0
    n_ref = {9: 15 + 5 + 6, 14: 15 + 4 + 6, 27: 15 + 5 + 6, 44: 15 + 4 + 6}  # core + showcase + band variants (subset x 2)
    for size, n in n_ref.items():
        e = exs[f"{size}b"]
        tot += n * (e["milp_gurobi"]["seconds"] + e["milp_cbc"]["seconds"] + 3 * e["weight_needed"]["seconds"])
    comp["engineering references (MILP, CBC cross-check, weight needed)"] = (tot, None)

    # Encoded minima of every distinct unperturbed model, by convex MIQP (measured on the pilots).
    tot = sum(n * miqp_seconds(probe, size, which) for size, n in models.items())
    comp["encoded minima (convex MIQP)"] = (tot, None)

    # Quantized and noisy models: generic QUBOs, certified only at 9 bars by Gurobi BQP with the
    # probe's time limit (Q1/Q3 measured; Q2/Q4 hit the limit, so the limit is the cost).
    q = exs["9b"]["qubo_minimum"]
    per_kind = {k: q[name]["seconds"] for k, name in (("Q1", "Q1"), ("Q2", "Q2"), ("Q3", "Q3b"), ("Q4", "Q4"))}
    per_kind_models = 3 * ex["quantization_noise"]["distinct_models_per_instance_formulation"]  # 3 levels x 21 models
    comp["encoded minima of perturbed 9-bar models (Gurobi BQP, time-limited)"] = (per_kind_models * sum(per_kind.values()), None)
    bqp_evidence = {f"{size}b {name}": {"seconds": v["seconds"], "certified": bool(v.get("certified"))}
                    for size in SIZES if f"{size}b" in exs for name, v in exs[f"{size}b"]["qubo_minimum"].items()}

    emb = probe["embedding"]
    clique = sum(v["first_seconds"] for v in emb["clique"].values())
    heur = [v["seconds"] for v in emb["heuristic"].values()]
    timeout = cfg["experiments"]["embedding"]["heuristic_embeddings"]["timeout_seconds"]
    h = cfg["experiments"]["embedding"]["heuristic_embeddings"]
    n_heur = h["instances"] * h["formulations"] * h["seeds"] * len(cfg["experiments"]["embedding"]["graphs"])
    per = {"median": np.median(heur) if heur else timeout, "q3": timeout / 2 + np.median(heur) / 2 if heur else timeout, "max": timeout}[which]
    comp["embedding (clique measured; heuristic bounded by timeout)"] = (clique + n_heur * per, n_heur)

    total_runs = sum(r for _, r in comp.values() if r)
    planned = [k for k in comp if k.startswith(("core annealers", "core controls", "bone showcase"))]
    return {"components": {k: {"cpu_seconds": v[0], "runs": v[1]} for k, v in comp.items()},
            "total_cpu_seconds": sum(v[0] for v in comp.values()), "total_runs": total_runs,
            "planned_19080": {"components": planned, "runs": sum(comp[k][1] for k in planned),
                              "cpu_seconds": sum(comp[k][0] for k in planned)},
            "perturbed_9_bar_exact_solves": per_kind_models * len(per_kind),
            "drift_factor_applied": factor, "weight_factors_applied": wf, "encoded_models_by_size": models,
            "bqp_route_evidence": bqp_evidence, "bits_used": bits_rep, "scaling_fits": {f"{k[0]}b,{k[1]}": v for k, v in fits.items()}}



def efficiency(scen, measured_eff: float) -> dict:
    out = {}
    for k, v in scen["efficiency"].items():
        if isinstance(v, str):
            mult = 1.0 if v == "measured" else float(v.split("x")[1])
            out[k] = measured_eff * mult
        else:
            out[k] = v
    return out


def validate_extrapolation(cells, fits) -> dict:
    """Out-of-sample check: predict the core 100x1000 run time at 14 and 27 bars from the 9- and
    44-bar scaling fits, by interpolating the per-read-sweep cost on (variables + couplings)."""
    out = {}
    for solver in SOLVERS:
        work = {}
        for size in SIZES:
            cs = [c for c in cells if c["plan"] == "core" and c["size"] == size and c["solver"] == solver and c["kind"] == "Q4" and c["level"] == "medium"]
            work[size] = (cs[0]["stats"]["variables"] + cs[0]["stats"]["couplings"], np.median([r["run_total"] for r in cs[0]["runs"]]))
        f9, f44 = fits[(9, solver)], fits[(44, solver)]
        for size in (14, 27):
            w = work[size][0]
            b = np.interp(w, [work[9][0], work[44][0]], [f9["b"], f44["b"]])
            a = np.interp(w, [work[9][0], work[44][0]], [f9["a"], f44["a"]])
            c = np.interp(w, [work[9][0], work[44][0]], [f9["c"], f44["c"]])
            pred = a + b * 1e5 + c * 100
            out[f"{size}b,{solver}"] = {"predicted": float(pred), "measured": float(work[size][1]), "rel_error": float(pred / work[size][1] - 1)}
    return out


def main():
    timing = json.loads(TIMING.read_text())
    probe = json.loads(PROBE.read_text())
    cfg = json.loads(CONFIG.read_text())
    cells = load_cells(timing)
    fits = fit_scaling(cells)
    par = timing["parallel"]
    measured_eff = min(par[s]["efficiency"] for s in SOLVERS)
    peak_rss = max(c["group_peak_rss_mb"] for c in cells)
    drift = session_drift(cells, timing)
    out = {"inputs": {"timing": str(TIMING.relative_to(ROOT)), "probe": str(PROBE.relative_to(ROOT)), "config": str(CONFIG.relative_to(ROOT))},
           "hardware": timing["hardware"], "measured_parallel": par, "measured_two_worker_efficiency": measured_eff,
           "peak_rss_mb_per_worker": peak_rss, "extrapolation_check": validate_extrapolation(cells, fits),
           "session_drift": drift, "interleaved_weights": timing.get("interleaved"), "scenarios": {}}
    for name, scen in SCENARIOS.items():
        b = components(cells, probe, cfg, scen, drift, timing.get("interleaved"))
        cpu = b["total_cpu_seconds"] * scen["overhead"]
        eff = efficiency(scen, measured_eff)
        wall = {f"{k} cores": cpu / (int(k) * e) for k, e in eff.items()}
        wall["1 core"] = cpu
        out["scenarios"][name] = {**scen, **b, "cpu_hours_with_overhead": cpu / 3600,
                                  "parallel_efficiency": eff, "wall_hours": {k: v / 3600 for k, v in wall.items()},
                                  "memory_gb": {f"{k} workers": int(k) * peak_rss / 1024 for k in ("1", "2", "4", "8")}}
        p = b["planned_19080"]
        out["scenarios"][name]["planned_19080"]["cpu_hours_with_overhead"] = p["cpu_seconds"] * scen["overhead"] / 3600
        print(f"{name}: planned {p['runs']:,} runs {p['cpu_seconds'] * scen['overhead'] / 3600:.1f} CPU-h; all {b['total_runs']:,} sampled runs, {cpu/3600:.1f} CPU-h; wall " +
              ", ".join(f"{k} {v/3600:.1f} h" for k, v in wall.items()))
    # What-if, not a scenario: the plan with 4000 sweeps everywhere (a change the owner would have
    # to approve, e.g. if the schedule check showed 1000 sweeps to be inadequate).
    scen = {**SCENARIOS["expected"], "sweeps": 4000}
    b = components(cells, probe, cfg, scen, drift, timing.get("interleaved"))
    out["what_if_4000_sweeps_expected"] = {"cpu_hours_with_overhead": b["total_cpu_seconds"] * scen["overhead"] / 3600,
                                           "planned_19080_cpu_hours": b["planned_19080"]["cpu_seconds"] * scen["overhead"] / 3600}
    print("what-if 4000 sweeps (expected):", {k: round(v, 1) for k, v in out["what_if_4000_sweeps_expected"].items()})
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print("wrote", OUT)
    plots(cells, out)


def plots(cells, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    FIGS.mkdir(parents=True, exist_ok=True)
    ink, ink2, grid = "#191919", "#666666", "#e7e7e7"
    col = {"SA": "#257de0", "SQA": "#f47230"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2})
    # 1. Measured sampling cost against work (reads x sweeps x (variables + couplings)).
    fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=160)
    for solver in SOLVERS:
        xs, ys = [], []
        for c in cells:
            if c["solver"] != solver:
                continue
            w = c["reads"] * c["sweeps"] * (c["stats"]["variables"] + c["stats"]["couplings"]) * (c.get("trotter", 8) if solver == "SQA" else 1)
            xs.append(w)
            ys.append(np.median([r["sample"] for r in c["runs"]]))
        ax.scatter(xs, ys, s=14, color=col[solver], alpha=0.75, edgecolors="none", label=solver)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("work = reads × sweeps × (variables + couplings) (× Trotter for SQA)")
    ax.set_ylabel("measured sampling time per run (s)")
    ax.grid(color=grid, lw=0.6); ax.set_axisbelow(True)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.legend(frameon=False)
    ax.set_title("Sampling time grows roughly in proportion to work; the spread at equal work comes from\npenalty weights and between-session drift (all timing-pilot cells)", loc="left", fontsize=10)
    fig.tight_layout(); fig.savefig(FIGS / "timing_work_scaling.png", facecolor="white"); plt.close(fig)
    # 2. Budget breakdown per scenario (CPU hours by component).
    names = list(out["scenarios"]["expected"]["components"])
    fig, ax = plt.subplots(figsize=(8.2, 4.6), dpi=160)
    scen = list(out["scenarios"])
    y = np.arange(len(names))
    h = 0.26
    shades = {"optimistic": "#9ec5f4", "expected": "#257de0", "conservative": "#0b4a99"}
    for j, s_ in enumerate(scen):
        vals = [out["scenarios"][s_]["components"][n]["cpu_seconds"] * out["scenarios"][s_]["overhead"] / 3600 for n in names]
        ax.barh(y + (j - 1) * h, vals, height=h * 0.92, color=shades[s_], label=s_)
    ax.set_yticks(y, [n.split(" (")[0] for n in names]); ax.invert_yaxis()
    ax.set_xlabel("CPU hours (single-threaded, including overhead)")
    ax.grid(axis="x", color=grid, lw=0.6); ax.set_axisbelow(True)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    ax.set_title("Calibration, core annealing and the perturbation experiments dominate the budget;\nexact references and MIQP-certified minima cost almost nothing", loc="left", fontsize=10)
    fig.tight_layout(); fig.savefig(FIGS / "budget_by_component.png", facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    main()
